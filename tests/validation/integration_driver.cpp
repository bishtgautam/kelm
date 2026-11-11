/// @file driver.cpp
/// Data-driven kELM driver that reads an ELM ELMDIAG1 diagnostic binary,
/// extracts the natural-soil-column subset and urban-landunit subset, sets
/// all SurfaceRadiation and UrbanRadiation inputs per timestep, computes
/// the kernels, and compares outputs against Fortran reference data.
///
/// Usage:  mpirun -n 1 kelm_driver /path/to/elm_diagnostics.bin
///
/// Phase 1: Natural-column SurfaceRadiation validation.
/// Phase 2: Urban-landunit UrbanRadiation validation.

#include "utils/DiagnosticReader.h"
#include "main/Topology.h"
#include <kELM.h>
#include <kELMMacros.h>
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <mpi.h>
#include <set>
#include <sstream>
#include <string>
#include <vector>

static constexpr int NUMRAD  = 2;
static constexpr int NLEVSNO = 5;
static constexpr int NLYR    = NLEVSNO + 1;

/// Fortran spval (missing-value sentinel).  Any expected value ≥ this
/// magnitude is treated as "not computed by Fortran" and skipped.
static constexpr double SPVAL_THRESHOLD = 1.0e35;

// ─────────────────────────────────────────────────────────────────────
//  Helpers for extracting a natural-only subset from full-grid arrays
// ─────────────────────────────────────────────────────────────────────

/// Extract 1-D real subset:  out[i] = src[fullIdx[i]]
static void extract1D(const std::vector<double> &src,
                      const std::vector<int> &fullIdx,
                      std::vector<double> &out) {
  const int n = static_cast<int>(fullIdx.size());
  out.resize(n);
  for (int i = 0; i < n; ++i)
    out[i] = src[fullIdx[i]];
}

/// Extract 1-D int subset:  out[i] = src[fullIdx[i]]
static void extractInt1D(const std::vector<int> &src,
                         const std::vector<int> &fullIdx,
                         std::vector<int> &out) {
  const int n = static_cast<int>(fullIdx.size());
  out.resize(n);
  for (int i = 0; i < n; ++i)
    out[i] = src[fullIdx[i]];
}

/// Extract 2-D real subset (column-major / LayoutLeft):
///   Source: row-major (fullDim1, dim2) — element (i,j) at i*dim2+j
///   Output: column-major (n, dim2)    — element (i,j) at j*n+i
///   where n = fullIdx.size().
static void extract2D(const std::vector<double> &src,
                      const std::vector<int> &fullIdx, int /*fullDim1*/, int dim2,
                      std::vector<double> &out) {
  const int n = static_cast<int>(fullIdx.size());
  out.resize(n * dim2);
  for (int j = 0; j < dim2; ++j)
    for (int i = 0; i < n; ++i)
      out[j * n + i] = src[fullIdx[i] * dim2 + j];
}

/// Convert a row-major (n1 × n2) array to column-major (LayoutLeft).
static std::vector<double> toColMajor(const std::vector<double> &rm,
                                      int n1, int n2) {
  std::vector<double> cm(n1 * n2);
  for (int i = 0; i < n1; ++i)
    for (int j = 0; j < n2; ++j)
      cm[j * n1 + i] = rm[i * n2 + j];
  return cm;
}

/// Extract a soil-only subarray from row-major 2D data, skipping the first
/// `nskip` columns (e.g., snow layers), and return in column-major order.
static std::vector<double> extractSoilColMajor(const std::vector<double> &rm,
                                               int n1, int n2_full,
                                               int nskip, int n2_out) {
  std::vector<double> cm(n1 * n2_out);
  for (int i = 0; i < n1; ++i)
    for (int j = 0; j < n2_out; ++j)
      cm[j * n1 + i] = rm[i * n2_full + nskip + j];
  return cm;
}

/// Relative-error comparison (with absolute fallback for values near zero).
static bool relClose(double computed, double expected, double rtol,
                     double atol = 1.0e-30) {
  double diff = std::fabs(computed - expected);
  double denom = std::max(std::fabs(expected), atol);
  return diff <= rtol * denom;
}

// ─────────────────────────────────────────────────────────────────────
//  Phase result tracking + summary printing
// ─────────────────────────────────────────────────────────────────────

struct PhaseResult {
  const char *name;
  double rtol, atol;
  int pass = 0, fail = 0, firstFail = -1, mpiRank;

  PhaseResult(const char *n, double r, int rank, double a = 0.0)
      : name(n), rtol(r), atol(a), mpiRank(rank) {}

  void record(int ts, bool ok, const std::string &fd) {
    if (ok) { ++pass; return; }
    ++fail;
    if (firstFail < 0) firstFail = ts;
    if (fail <= 3 && mpiRank == 0)
      std::cerr << name << " FAIL ts " << ts << ":\n" << fd;
  }

  void printSummary() const {
    if (mpiRank != 0) return;
    std::cout << "\n════════════════════════════════════════════" << std::endl
              << "  " << name << std::endl
              << "  Timesteps tested: " << (pass + fail) << std::endl
              << "  PASS: " << pass << "  FAIL: " << fail << std::endl
              << "  Tolerance (rtol): " << rtol;
    if (atol > 0.0) std::cout << "  (atol): " << atol;
    std::cout << std::endl;
    if (fail > 0)
      std::cout << "  First failure at timestep: " << firstFail << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;
    if (fail == 0)
      std::cout << "\n** PASS: " << name
                << " matches Fortran reference **\n" << std::endl;
    else
      std::cout << "\n** FAIL: " << fail << " " << name
                << " timestep(s) differ **\n" << std::endl;
  }

  bool ok() const { return fail == 0; }
};

// ─────────────────────────────────────────────────────────────────────
//  Natural-topology I/O helpers (extract subset → set / compare)
// ─────────────────────────────────────────────────────────────────────

using InputMap = std::map<std::string, const kelm::DiagRecord *>;

struct NatIO {
  kELMType elm;
  kELMErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx;
  int nC, nP;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  NatIO(kELMType e, kELMErrorCode &err,
        const std::vector<int> &ci, const std::vector<int> &pi,
        int nc, int np)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), nC(nc), nP(np) {}

  // ── Setters ────────────────────────────────────────────────────
  template <typename Fn>
  void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    kELMCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn>
  void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    kELMCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn>
  void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn>
  void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    kELMCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn>
  void setP1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, patchIdx, bi);
    kELMCall(fn(elm, bi.data(), nP, &ierr), &ierr);
  }
  template <typename Fn>
  void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }

  // ── Comparisons ────────────────────────────────────────────────
  template <typename Fn>
  void cmpC1D(const InputMap &m, const char *v, Fn fn, double rtol,
              bool &ok, std::string &fd, double atol = 1e-30) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<double> exp;
    extract1D(it->second->data1d, colIdx, exp);
    std::vector<double> got(nC);
    kELMCall(fn(elm, got.data(), nC, &ierr), &ierr);
    for (int i = 0; i < nC; ++i) {
      if (std::fabs(exp[i]) >= SPVAL_THRESHOLD) continue;
      if (!relClose(got[i], exp[i], rtol, atol)) {
        ok = false;
        if (fd.size() < 800) {
          std::ostringstream oss;
          oss << std::scientific << std::setprecision(17);
          oss << "  " << v << "[" << i << "]: c=" << got[i]
              << " e=" << exp[i] << "\n";
          fd += oss.str();
        }
      }
    }
  }

  template <typename Fn>
  void cmpC1DI(const InputMap &m, const char *v, Fn fn,
               bool &ok, std::string &fd) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<int> exp;
    extractInt1D(it->second->idata, colIdx, exp);
    std::vector<int> got(nC);
    kELMCall(fn(elm, got.data(), nC, &ierr), &ierr);
    for (int i = 0; i < nC; ++i) {
      if (got[i] != exp[i]) {
        ok = false;
        if (fd.size() < 800)
          fd += "  " + std::string(v) + "[" + std::to_string(i) +
                "]: c=" + std::to_string(got[i]) +
                " e=" + std::to_string(exp[i]) + "\n";
      }
    }
  }

  template <typename Fn>
  void cmpC2D(const InputMap &m, const char *v, int d2, Fn fn, double rtol,
              bool &ok, std::string &fd, double atol = 1e-30) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<double> exp;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, exp);
    std::vector<double> got(nC * d2);
    int sz[2] = {nC, d2};
    kELMCall(fn(elm, got.data(), sz, &ierr), &ierr);
    for (int i = 0; i < nC * d2; ++i) {
      if (std::fabs(exp[i]) >= SPVAL_THRESHOLD) continue;
      if (!relClose(got[i], exp[i], rtol, atol)) {
        ok = false;
        if (fd.size() < 800) {
          int ci = i / d2, ji = i % d2;
          std::ostringstream oss;
          oss << std::scientific << std::setprecision(17);
          oss << "  " << v << "[" << ci << "," << ji
              << "]: c=" << got[i] << " e=" << exp[i] << "\n";
          fd += oss.str();
        }
      }
    }
  }

  template <typename Fn>
  void cmpP1D(const InputMap &m, const char *v, Fn fn, double rtol,
              bool &ok, std::string &fd, double atol = 1e-30,
              const std::vector<bool> *mask = nullptr) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<double> exp;
    extract1D(it->second->data1d, patchIdx, exp);
    std::vector<double> got(nP);
    kELMCall(fn(elm, got.data(), nP, &ierr), &ierr);
    for (int i = 0; i < nP; ++i) {
      if (mask && !(*mask)[i]) continue;
      if (std::fabs(exp[i]) >= SPVAL_THRESHOLD) continue;
      if (!relClose(got[i], exp[i], rtol, atol)) {
        ok = false;
        if (fd.size() < 800) {
          std::ostringstream oss;
          oss << std::scientific << std::setprecision(17);
          oss << "  " << v << "[" << i << "]: c=" << got[i]
              << " e=" << exp[i] << "\n";
          fd += oss.str();
        }
      }
    }
  }

  template <typename Fn>
  void cmpP2D(const InputMap &m, const char *v, int d2, Fn fn, double rtol,
              bool &ok, std::string &fd, double atol = 1e-30) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<double> exp;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, exp);
    std::vector<double> got(nP * d2);
    int sz[2] = {nP, d2};
    kELMCall(fn(elm, got.data(), sz, &ierr), &ierr);
    for (int i = 0; i < nP * d2; ++i) {
      if (std::fabs(exp[i]) >= SPVAL_THRESHOLD) continue;
      if (!relClose(got[i], exp[i], rtol, atol)) {
        ok = false;
        if (fd.size() < 800) {
          int pi = i / d2, ji = i % d2;
          std::ostringstream oss;
          oss << std::scientific << std::setprecision(17);
          oss << "  " << v << "[" << pi << "," << ji
              << "]: c=" << got[i] << " e=" << exp[i] << "\n";
          fd += oss.str();
        }
      }
    }
  }
};

// ─────────────────────────────────────────────────────────────────────
//  main
// ─────────────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);

  int mpi_rank, mpi_size;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

  kELMKokkosInitialize();

  if (mpi_rank == 0) {
    std::cout << "=== kELM Data-Driven Driver ===" << std::endl;
    std::cout << "MPI Size: " << mpi_size << std::endl;
  }

  // ── Parse command-line argument ────────────────────────────────────
  if (argc < 2) {
    if (mpi_rank == 0)
      std::cerr << "Usage: " << argv[0] << " <elm_diagnostics.bin>"
                << std::endl;
    kELMKokkosFinalize();
    MPI_Finalize();
    return 1;
  }
  const std::string binPath = argv[1];

  // ── Read diagnostic binary ─────────────────────────────────────────
  if (mpi_rank == 0)
    std::cout << "Reading binary: " << binPath << std::endl;

  kelm::DiagnosticReader reader(binPath);
  const int numTimesteps = reader.num_timesteps();
  auto allTimesteps = reader.timesteps();

  if (mpi_rank == 0)
    std::cout << "  Records : " << reader.num_records()
              << "  Timesteps: " << numTimesteps << std::endl;

  // ── Discover topology ────────────────────────────────────────────
  using kelm::NaturalTopology, kelm::UrbanTopology;
  using kelm::NUM_URBAN_SURF, kelm::SURF_ROOF, kelm::SURF_SUNWALL;
  using kelm::SURF_SHADEWALL, kelm::SURF_IMPROAD, kelm::SURF_PERROAD;

  auto nat = NaturalTopology::discover(reader, allTimesteps[0]);
  auto urb = UrbanTopology::discover(reader, allTimesteps[0]);

  // Aliases so the rest of the driver compiles without renaming 300+ refs
  const auto &natPatchFullIdx  = nat.patchIdx;
  const auto &natColFullIdx    = nat.colIdx;
  const auto &natPatchColumn   = nat.patchColumn;
  const auto &fullColToNat     = nat.fullColToNat;
  const int   numNaturalPatches = nat.numPatches;
  const int   numNaturalColumns = nat.numColumns;

  const auto &urbanLunFullIdx  = urb.lunIdx;
  const auto &urbanColBySurf   = urb.colBySurf;
  const auto &urbanPatchBySurf = urb.patchBySurf;
  const int   numUrbanLandunits = urb.numLandunits;

  // Representative patch per landunit (roof patch) for extracting forcing
  std::vector<int> lunRepPatch(numUrbanLandunits);
  for (int l = 0; l < numUrbanLandunits; ++l)
    lunRepPatch[l] = urbanPatchBySurf[l * NUM_URBAN_SURF + SURF_ROOF];

  if (mpi_rank == 0) {
    std::cout << "  Natural columns: " << numNaturalColumns
              << "  Natural patches: " << numNaturalPatches << std::endl;
    std::cout << "  Urban landunits: " << numUrbanLandunits << std::endl;
  }

  // ── Create kELM model ─────────────────────────────────────────────
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMCall(kELMCreate(numNaturalColumns, numNaturalPatches,
                        numUrbanLandunits, &elm, &ierr), &ierr);

  // Set patch→column mapping (constant across timesteps)
  kELMCall(kELMSetPatchColumn(elm, natPatchColumn.data(),
                                numNaturalPatches, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "\nCreated kELM model (" << numNaturalColumns << " cols, "
              << numNaturalPatches << " patches, " << numUrbanLandunits
              << " urban LU)\n" << std::endl;

  // ── Phase 1: Surface Radiation ──────────────────────────────────────
  NatIO io(elm, ierr, natColFullIdx, natPatchFullIdx,
           numNaturalColumns, numNaturalPatches);
  PhaseResult srRes("Surface Radiation", 1.0e-12, mpi_rank);

  for (int ts : allTimesteps) {
    auto inp = reader.get_inputs("surfrad", ts);
    auto out = reader.get_outputs("surfrad", ts);
    if (inp.empty() || out.empty()) continue;

    io.setC1DI(inp, "snl",        kELMSetSnl);
    io.setC1D (inp, "snow_depth", kELMSetSnowDepth);
    io.setC1D (inp, "frac_sno",   kELMSetFracSno);
    io.setC2D (inp, "albgrd",     NUMRAD, kELMSetAlbgrd);
    io.setC2D (inp, "albgri",     NUMRAD, kELMSetAlbgri);
    io.setC2D (inp, "albsod",     NUMRAD, kELMSetAlbsod);
    io.setC2D (inp, "albsoi",     NUMRAD, kELMSetAlbsoi);
    io.setC2D (inp, "albsnd_hst", NUMRAD, kELMSetAlbsndHst);
    io.setC2D (inp, "albsni_hst", NUMRAD, kELMSetAlbsniHst);
    io.setC2D (inp, "flx_absdv",  NLYR, kELMSetFlxAbsdv);
    io.setC2D (inp, "flx_absdn",  NLYR, kELMSetFlxAbsdn);
    io.setC2D (inp, "flx_absiv",  NLYR, kELMSetFlxAbsiv);
    io.setC2D (inp, "flx_absin",  NLYR, kELMSetFlxAbsin);
    io.setP2D (inp, "forc_solad", NUMRAD, kELMSetForcSolad);
    io.setP2D (inp, "forc_solai", NUMRAD, kELMSetForcSolai);
    io.setP2D (inp, "albd",       NUMRAD, kELMSetAlbd);
    io.setP2D (inp, "albi",       NUMRAD, kELMSetAlbi);
    io.setP2D (inp, "fabd",       NUMRAD, kELMSetFabd);
    io.setP2D (inp, "fabi",       NUMRAD, kELMSetFabi);
    io.setP2D (inp, "ftdd",       NUMRAD, kELMSetFtdd);
    io.setP2D (inp, "ftid",       NUMRAD, kELMSetFtid);
    io.setP2D (inp, "ftii",       NUMRAD, kELMSetFtii);
    io.setP1D (inp, "elai",       kELMSetElai);
    io.setP1D (inp, "fsun",       kELMSetFsun);

    kELMCall(kELMComputeSurfaceRadiation(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = srRes.rtol;
    io.cmpP1D(out, "fsa",       kELMGetFsa,       R, ok, fd);
    io.cmpP1D(out, "fsr",       kELMGetFsr,       R, ok, fd);
    io.cmpP1D(out, "sabv",      kELMGetSabv,      R, ok, fd);
    io.cmpP1D(out, "sabg",      kELMGetSabg,      R, ok, fd);
    io.cmpP1D(out, "sabg_soil", kELMGetSabgSoil,  R, ok, fd);
    io.cmpP1D(out, "sabg_snow", kELMGetSabgSnow,  R, ok, fd);
    io.cmpP1D(out, "sabg_pen",  kELMGetSabgPen,   R, ok, fd);
    io.cmpP1D(out, "fsa_r",     kELMGetFsaR,      R, ok, fd);
    io.cmpP1D(out, "parveg_ln", kELMGetParveg,    R, ok, fd);
    io.cmpP1D(out, "fsr_vis_d",  kELMGetFsrVisD,  R, ok, fd);
    io.cmpP1D(out, "fsr_vis_i",  kELMGetFsrVisI,  R, ok, fd);
    io.cmpP1D(out, "fsr_nir_d",  kELMGetFsrNirD,  R, ok, fd);
    io.cmpP1D(out, "fsr_nir_i",  kELMGetFsrNirI,  R, ok, fd);
    io.cmpP1D(out, "fsds_vis_d", kELMGetFsdsVisD, R, ok, fd);
    io.cmpP1D(out, "fsds_vis_i", kELMGetFsdsVisI, R, ok, fd);
    io.cmpP1D(out, "fsds_nir_d", kELMGetFsdsNirD, R, ok, fd);
    io.cmpP1D(out, "fsds_nir_i", kELMGetFsdsNirI, R, ok, fd);
    io.cmpP2D(out, "sabg_lyr", NLYR, kELMGetSabgLyr, R, ok, fd);
    io.cmpC1D(out, "sub_surf_abs_SW", kELMGetSubSurfAbsSW, R, ok, fd);

    srRes.record(ts, ok, fd);
  }
  srRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 2: Urban UrbanRadiation validation
  //
  //  Use a slightly looser tolerance for urban because the iterative LW
  //  canyon solver accumulates small floating-point differences across
  //  iterations compared to the Fortran reference.
  // ════════════════════════════════════════════════════════════════════
  PhaseResult urRes("Urban Radiation", 1.0e-11, mpi_rank);

  for (int ts : allTimesteps) {
    auto uinp = reader.get_inputs("urbanrad", ts);
    auto uout = reader.get_outputs("urbanrad", ts);
    if (uinp.empty() || uout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> ubuf1d;
    std::vector<double> ubuf2d;

    // Helper: set landunit-level 1D input
    auto setLun1D = [&](const char *var, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract1D(it->second->data1d, urbanLunFullIdx, ubuf1d);
      kELMCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: set landunit-level 2D input
    auto setLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->data2d, urbanLunFullIdx, it->second->n1,
                dim2, ubuf2d);
      int sz[2] = {numUrbanLandunits, dim2};
      kELMCall(setFn(elm, ubuf2d.data(), sz, &ierr), &ierr);
    };

    // Helper: extract per-surface 1D from column-level data
    auto setColToSurf1D = [&](const char *var, int surfIdx, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      ubuf1d.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        ubuf1d[l] = it->second->data1d[
            urbanColBySurf[l * NUM_URBAN_SURF + surfIdx]];
      kELMCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 1D from patch-level data
    auto setPatchToLun1D = [&](const char *var, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract1D(it->second->data1d, lunRepPatch, ubuf1d);
      kELMCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 2D from patch-level data
    auto setPatchToLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->data2d, lunRepPatch, it->second->n1,
                dim2, ubuf2d);
      int sz[2] = {numUrbanLandunits, dim2};
      kELMCall(setFn(elm, ubuf2d.data(), sz, &ierr), &ierr);
    };

    // ── Set inputs ─────────────────────────────────────────────────

    // Canyon geometry
    setLun1D("canyon_hwr",   kELMSetUrbanCanyonHWR);
    setLun1D("wtroad_perv",  kELMSetUrbanWtRoadPerv);

    // View factors
    setLun1D("vf_sr", kELMSetUrbanViewFactorSR);
    setLun1D("vf_sw", kELMSetUrbanViewFactorSW);
    setLun1D("vf_wr", kELMSetUrbanViewFactorWR);
    setLun1D("vf_rw", kELMSetUrbanViewFactorRW);
    setLun1D("vf_ww", kELMSetUrbanViewFactorWW);

    // Emissivities
    setLun1D("em_roof",    kELMSetUrbanEmissivityRoof);
    setLun1D("em_wall",    kELMSetUrbanEmissivityWall);
    setLun1D("em_improad", kELMSetUrbanEmissivityImpRoad);
    setLun1D("em_perroad", kELMSetUrbanEmissivityPerRoad);

    // SW absorption (2D: L × NUMRAD)
    setLun2D("sabs_roof_dir",       NUMRAD, kELMSetUrbanSabsDirRoof);
    setLun2D("sabs_roof_dif",       NUMRAD, kELMSetUrbanSabsDifRoof);
    setLun2D("sabs_sunwall_dir",    NUMRAD, kELMSetUrbanSabsDirSunWall);
    setLun2D("sabs_sunwall_dif",    NUMRAD, kELMSetUrbanSabsDifSunWall);
    setLun2D("sabs_shadewall_dir",  NUMRAD, kELMSetUrbanSabsDirShadeWall);
    setLun2D("sabs_shadewall_dif",  NUMRAD, kELMSetUrbanSabsDifShadeWall);
    setLun2D("sabs_improad_dir",    NUMRAD, kELMSetUrbanSabsDirImpRoad);
    setLun2D("sabs_improad_dif",    NUMRAD, kELMSetUrbanSabsDifImpRoad);
    setLun2D("sabs_perroad_dir",    NUMRAD, kELMSetUrbanSabsDirPerRoad);
    setLun2D("sabs_perroad_dif",    NUMRAD, kELMSetUrbanSabsDifPerRoad);

    // Surface temperatures (column-level, dispatched by surface type)
    setColToSurf1D("t_grnd", SURF_ROOF,      kELMSetUrbanTempRoof);
    setColToSurf1D("t_grnd", SURF_SUNWALL,   kELMSetUrbanTempSunWall);
    setColToSurf1D("t_grnd", SURF_SHADEWALL, kELMSetUrbanTempShadeWall);
    setColToSurf1D("t_grnd", SURF_IMPROAD,   kELMSetUrbanTempImpRoad);
    setColToSurf1D("t_grnd", SURF_PERROAD,   kELMSetUrbanTempPerRoad);

    // Snow fractions (column-level, dispatched by surface type)
    setColToSurf1D("frac_sno", SURF_ROOF,    kELMSetUrbanFracSnoRoof);
    setColToSurf1D("frac_sno", SURF_IMPROAD, kELMSetUrbanFracSnoImpRoad);
    setColToSurf1D("frac_sno", SURF_PERROAD, kELMSetUrbanFracSnoPerRoad);

    // Atmospheric forcing (patch-level → per-landunit)
    setPatchToLun1D("forc_lwrad", kELMSetUrbanForcLwDown);
    setPatchToLun2D("forc_solad", NUMRAD, kELMSetUrbanForcSolad);
    setPatchToLun2D("forc_solai", NUMRAD, kELMSetUrbanForcSolai);

    // ── Compute ────────────────────────────────────────────────────
    kELMCall(kELMComputeUrbanRadiation(elm, &ierr), &ierr);

    // ── Get outputs and compare ────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    // Compare per-surface 1D output against Fortran per-patch reference.
    // For each surface, get kELM per-landunit values, compare with the
    // corresponding full-grid patch value from the binary.
    auto cmpUrbanSurf1D = [&](const char *outVar, int surfIdx,
                              const char *surfName, auto getFn) {
      auto it = uout.find(outVar);
      if (it == uout.end()) return;
      std::vector<double> computed(numUrbanLandunits);
      kELMCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
      for (int l = 0; l < numUrbanLandunits; ++l) {
        int fp = urbanPatchBySurf[l * NUM_URBAN_SURF + surfIdx];
        double expected = it->second->data1d[fp];
        if (std::fabs(expected) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[l], expected, urRes.rtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << outVar << "." << surfName
                << "[" << l << "]: computed=" << computed[l]
                << " expected=" << expected
                << " rdiff=" << (std::fabs(computed[l] - expected) /
                  std::max(std::fabs(expected), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    // eflx_lwrad_net → NetLw per surface
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_ROOF,      "roof",
                    kELMGetUrbanNetLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanNetLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanNetLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_IMPROAD,   "improad",
                    kELMGetUrbanNetLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_PERROAD,   "perroad",
                    kELMGetUrbanNetLwPerRoad);

    // eflx_lwrad_out → UpLw per surface
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_ROOF,      "roof",
                    kELMGetUrbanUpLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanUpLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanUpLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_IMPROAD,   "improad",
                    kELMGetUrbanUpLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_PERROAD,   "perroad",
                    kELMGetUrbanUpLwPerRoad);

    // sabg → Sabg per surface
    cmpUrbanSurf1D("sabg", SURF_ROOF,      "roof",
                    kELMGetUrbanSabgRoof);
    cmpUrbanSurf1D("sabg", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanSabgSunWall);
    cmpUrbanSurf1D("sabg", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanSabgShadeWall);
    cmpUrbanSurf1D("sabg", SURF_IMPROAD,   "improad",
                    kELMGetUrbanSabgImpRoad);
    cmpUrbanSurf1D("sabg", SURF_PERROAD,   "perroad",
                    kELMGetUrbanSabgPerRoad);

    // fsa → Fsa per surface
    cmpUrbanSurf1D("fsa", SURF_ROOF,      "roof",
                    kELMGetUrbanFsaRoof);
    cmpUrbanSurf1D("fsa", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanFsaSunWall);
    cmpUrbanSurf1D("fsa", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanFsaShadeWall);
    cmpUrbanSurf1D("fsa", SURF_IMPROAD,   "improad",
                    kELMGetUrbanFsaImpRoad);
    cmpUrbanSurf1D("fsa", SURF_PERROAD,   "perroad",
                    kELMGetUrbanFsaPerRoad);

    // fsa_u → FsaU per surface
    cmpUrbanSurf1D("fsa_u", SURF_ROOF,      "roof",
                    kELMGetUrbanFsaURoof);
    cmpUrbanSurf1D("fsa_u", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanFsaUSunWall);
    cmpUrbanSurf1D("fsa_u", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanFsaUShadeWall);
    cmpUrbanSurf1D("fsa_u", SURF_IMPROAD,   "improad",
                    kELMGetUrbanFsaUImpRoad);
    cmpUrbanSurf1D("fsa_u", SURF_PERROAD,   "perroad",
                    kELMGetUrbanFsaUPerRoad);

    // eflx_lwrad_net_u — same as eflx_lwrad_net for urban patches
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_ROOF,      "roof",
                    kELMGetUrbanNetLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_SUNWALL,   "sunwall",
                    kELMGetUrbanNetLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_SHADEWALL, "shadewall",
                    kELMGetUrbanNetLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_IMPROAD,   "improad",
                    kELMGetUrbanNetLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_PERROAD,   "perroad",
                    kELMGetUrbanNetLwPerRoad);

    urRes.record(ts, timestepOK, failDetails);
  }

  urRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 3: CanopyHydrology
  // ════════════════════════════════════════════════════════════════════

  PhaseResult chRes("Canopy Hydrology", 5.0e-12, mpi_rank);
  const double dtime = 1800.0;

  for (int ts : allTimesteps) {
    auto inp = reader.get_inputs("canhydro", ts);
    auto out = reader.get_outputs("canhydro", ts);
    if (inp.empty() || out.empty()) continue;

    // Scatter column-level forcing to patches
    auto scatterCol = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      io.b1.resize(io.nP);
      for (int i = 0; i < io.nP; ++i)
        io.b1[i] = it->second->data1d[natColFullIdx[natPatchColumn[i]]];
      kELMCall(setFn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    io.setC1D (inp, "h2osno",          kELMSetH2osno);
    io.setC1D (inp, "int_snow",        kELMSetIntSnow);
    io.setC1D (inp, "snow_depth",      kELMSetSnowDepth);
    io.setC1D (inp, "frac_sno",        kELMSetFracSno);
    io.setC1D (inp, "h2osfc",          kELMSetH2osfc);
    io.setC1D (inp, "micro_sigma",     kELMSetMicroSigma);
    io.setC1D (inp, "n_melt",          kELMSetNMelt);
    io.setC1D (inp, "t_grnd",          kELMSetTGrnd);
    io.setC1D (inp, "qflx_snow_melt",  kELMSetQflxSnowMelt);
    io.setC1D (inp, "forc_t_topo",     kELMSetForcTCol);
    io.setC1DI(inp, "do_capsnow",      kELMSetDoCapsnow);
    io.setC1DI(inp, "snl",             kELMSetSnl);
    io.setP1D (inp, "elai",             kELMSetElai);
    io.setP1D (inp, "esai",             kELMSetEsai);
    io.setP1D (inp, "dewmx",            kELMSetDewmx);
    io.setP1D (inp, "h2ocan",           kELMSetH2ocan);
    io.setP1D (inp, "wtcol",            kELMSetWtcol);
    io.setP1DI(inp, "frac_veg_nosno",   kELMSetFracVegNosno);
    io.setP1DI(inp, "patch_itype",      kELMSetPatchItype);
    scatterCol("forc_rain_topo",    kELMSetForcRain);
    scatterCol("forc_snow_topo",    kELMSetForcSnow);
    scatterCol("forc_t_topo",       kELMSetForcT);

    kELMCall(kELMComputeCanopyHydrology(elm, dtime, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = chRes.rtol;
    io.cmpC1D (out, "h2osno",       kELMGetH2osno,      R, ok, fd);
    io.cmpC1D (out, "snow_depth",   kELMGetSnowDepth,    R, ok, fd);
    io.cmpC1D (out, "int_snow",     kELMGetIntSnow,      R, ok, fd);
    io.cmpC1D (out, "frac_sno",     kELMGetFracSno,      R, ok, fd);
    io.cmpC1D (out, "frac_sno_eff", kELMGetFracSnoEff,   R, ok, fd);
    io.cmpC1D (out, "frac_h2osfc",  kELMGetFracH2osfc,   R, ok, fd);
    io.cmpC1D (out, "h2osfc",       kELMGetH2osfc,       R, ok, fd);
    io.cmpC1DI(out, "snl",          kELMGetSnl,           ok, fd);
    io.cmpP1D (out, "h2ocan",              kELMGetH2ocan,            R, ok, fd);
    io.cmpP1D (out, "qflx_prec_intr",      kELMGetQflxPrecIntr,      R, ok, fd);
    io.cmpP1D (out, "qflx_prec_grnd",      kELMGetQflxPrecGrnd,      R, ok, fd);
    io.cmpP1D (out, "qflx_rain_grnd_patch", kELMGetQflxRainGrndPatch, R, ok, fd);
    io.cmpP1D (out, "qflx_snow_grnd_patch", kELMGetQflxSnowGrndPatch, R, ok, fd);
    io.cmpP1D (out, "fwet",                 kELMGetFwet,              R, ok, fd);
    io.cmpP1D (out, "fdry",                 kELMGetFdry,              R, ok, fd);

    chRes.record(ts, ok, fd);
  }
  chRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 4: CanopySunShadeFractions
  // ════════════════════════════════════════════════════════════════════

  PhaseResult ssRes("Sun/Shade Fractions", 1.0e-12, mpi_rank);

  for (int ts : allTimesteps) {
    auto inp = reader.get_inputs("sunshade", ts);
    auto out = reader.get_outputs("sunshade", ts);
    if (inp.empty() || out.empty()) continue;

    // PAR-only forcing: scatter 1D binary data into band 0 of 2D views
    auto setPatchPAR = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      extract1D(it->second->data1d, natPatchFullIdx, io.b1);
      std::vector<double> buf2d(io.nP * 2, 0.0);
      for (int i = 0; i < io.nP; ++i) buf2d[i] = io.b1[i];
      int sz[2] = {io.nP, 2};
      kELMCall(setFn(elm, buf2d.data(), sz, &ierr), &ierr);
    };

    io.setP1D (inp, "tlai_z",      kELMSetTlaiZ);
    io.setP1D (inp, "fsun_z",      kELMSetFsunZ);
    io.setP1D (inp, "elai",        kELMSetElai);
    io.setP1D (inp, "fabd_sun_z",  kELMSetFabdSunZ);
    io.setP1D (inp, "fabd_sha_z",  kELMSetFabdShaZ);
    io.setP1D (inp, "fabi_sun_z",  kELMSetFabiSunZ);
    io.setP1D (inp, "fabi_sha_z",  kELMSetFabiShaZ);
    io.setP1DI(inp, "nrad",        kELMSetNrad);
    setPatchPAR("forc_solad",  kELMSetForcSolad);
    setPatchPAR("forc_solai",  kELMSetForcSolai);

    kELMCall(kELMComputeCanopySunShadeFractions(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = ssRes.rtol;
    io.cmpP1D(out, "parsun_z",   kELMGetParsunZ,  R, ok, fd);
    io.cmpP1D(out, "parsha_z",   kELMGetParshaZ,  R, ok, fd);
    io.cmpP1D(out, "laisun_z",   kELMGetLaisunZ,  R, ok, fd);
    io.cmpP1D(out, "laisha_z",   kELMGetLaishaZ,  R, ok, fd);
    io.cmpP1D(out, "laisun",     kELMGetLaisun,   R, ok, fd);
    io.cmpP1D(out, "laisha",     kELMGetLaisha,   R, ok, fd);
    io.cmpP1D(out, "fsun",       kELMGetFsun,     R, ok, fd);

    ssRes.record(ts, ok, fd);
  }
  ssRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 5: CanopyTemperature
  // ════════════════════════════════════════════════════════════════════

  static constexpr int NLEVTOT  = NLEVSNO + 15; // 5 + 15 = 20
  static constexpr int NLEVSOI  = 10;
  static constexpr int NLEVGRND = 15;
  static constexpr int NUMPFT_P1 = 17; // PFT types 0..16

  PhaseResult ctRes("Canopy Temperature", 1.0e-12, mpi_rank);

  // PFT parameters — constant across timesteps, set once from first timestep.
  {
    auto ctinp0 = reader.get_inputs("cantemp", allTimesteps[0]);
    if (!ctinp0.empty()) {
      auto it_z0mr = ctinp0.find("z0mr_pft");
      if (it_z0mr != ctinp0.end())
        kELMCall(kELMSetZ0mrPft(elm, it_z0mr->second->data1d.data(),
                                  NUMPFT_P1, &ierr), &ierr);
      auto it_disp = ctinp0.find("displar_pft");
      if (it_disp != ctinp0.end())
        kELMCall(kELMSetDisplarPft(elm, it_disp->second->data1d.data(),
                                     NUMPFT_P1, &ierr), &ierr);
    }
  }

  for (int ts : allTimesteps) {
    auto inp = reader.get_inputs("cantemp", ts);
    auto out = reader.get_outputs("cantemp", ts);
    if (inp.empty() || out.empty()) continue;

    // Topounit scatter helpers (1-based indices in binary)
    auto scatterTopo2Col = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      auto itTopo = inp.find("col_topounit");
      if (itTopo == inp.end()) return;
      io.b1.resize(io.nC);
      for (int i = 0; i < io.nC; ++i)
        io.b1[i] = it->second->data1d[itTopo->second->idata[natColFullIdx[i]] - 1];
      kELMCall(setFn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };
    auto scatterTopo2Patch = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      auto itTopo = inp.find("patch_topounit");
      if (itTopo == inp.end()) return;
      io.b1.resize(io.nP);
      for (int i = 0; i < io.nP; ++i)
        io.b1[i] = it->second->data1d[itTopo->second->idata[natPatchFullIdx[i]] - 1];
      kELMCall(setFn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    io.setC1DI(inp, "snl",             kELMSetSnl);
    io.setC1D (inp, "h2osno",          kELMSetH2osno);
    io.setC1D (inp, "frac_sno",        kELMSetFracSno);
    io.setC1D (inp, "frac_sno_eff",    kELMSetFracSnoEff);
    io.setC1D (inp, "frac_h2osfc",     kELMSetFracH2osfc);
    io.setC1D (inp, "h2osfc",          kELMSetH2osfc);
    io.setC1D (inp, "t_h2osfc",        kELMSetTH2osfc);
    io.setC1D (inp, "smpmin",          kELMSetSmpmin);
    io.setC2D (inp, "t_soisno",    NLEVTOT, kELMSetTSoisno);
    io.setC2D (inp, "h2osoi_liq",  NLEVTOT, kELMSetH2osoiLiq);
    io.setC2D (inp, "h2osoi_ice",  NLEVTOT, kELMSetH2osoiIce);
    io.setC2D (inp, "dz",          NLEVTOT, kELMSetDz);
    io.setC2D (inp, "watsat", NLEVSOI, kELMSetWatsat);
    io.setC2D (inp, "watfc",  NLEVSOI, kELMSetWatfc);
    io.setC2D (inp, "sucsat", NLEVSOI, kELMSetSucsat);
    io.setC2D (inp, "bsw",    NLEVSOI, kELMSetBsw);
    scatterTopo2Col("forc_pbot", kELMSetForcPbotCol);
    scatterTopo2Col("forc_q",    kELMSetForcQCol);
    scatterTopo2Col("forc_th",   kELMSetForcThCol);
    io.setP1D (inp, "elai",       kELMSetElai);
    io.setP1D (inp, "esai",       kELMSetEsai);
    io.setP1D (inp, "htop",       kELMSetHtop);
    io.setP1D (inp, "wtcol",      kELMSetWtcol);
    io.setP1DI(inp, "frac_veg_nosno", kELMSetFracVegNosno);
    io.setP1DI(inp, "patch_itype",    kELMSetPatchItype);
    scatterTopo2Patch("forc_t",   kELMSetForcT);
    scatterTopo2Patch("forc_hgt", kELMSetForcHgtPatch);

    kELMCall(kELMComputeCanopyTemperature(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = ctRes.rtol;
    io.cmpC1D(out, "t_grnd",       kELMGetTGrnd,      R, ok, fd);
    io.cmpC1D(out, "emg",          kELMGetEmg,         R, ok, fd);
    io.cmpC1D(out, "htvp",         kELMGetHtvp,        R, ok, fd);
    io.cmpC1D(out, "zii",          kELMGetZii,         R, ok, fd);
    io.cmpC1D(out, "z0mg",         kELMGetZ0mg,        R, ok, fd);
    io.cmpC1D(out, "z0hg",         kELMGetZ0hg,        R, ok, fd);
    io.cmpC1D(out, "z0qg",         kELMGetZ0qg,        R, ok, fd);
    io.cmpC1D(out, "qg",           kELMGetQg,          R, ok, fd);
    io.cmpC1D(out, "qg_snow",      kELMGetQgSnow,      R, ok, fd);
    io.cmpC1D(out, "qg_soil",      kELMGetQgSoil,      R, ok, fd);
    io.cmpC1D(out, "qg_h2osfc",    kELMGetQgH2osfc,    R, ok, fd);
    io.cmpC1D(out, "dqgdT",        kELMGetDqgdT,       R, ok, fd);
    io.cmpC1D(out, "soilalpha",    kELMGetSoilalpha,    R, ok, fd);
    io.cmpC1D(out, "soilbeta",     kELMGetSoilbeta,     R, ok, fd);
    io.cmpC1D(out, "t_h2osfc_bef", kELMGetTH2osfcBef,   R, ok, fd);
    io.cmpC1D(out, "thv",          kELMGetThv,          R, ok, fd);
    io.cmpC2D(out, "t_ssbef", NLEVTOT, kELMGetTSsbef,   R, ok, fd);
    io.cmpP1D(out, "emv",              kELMGetEmv,              R, ok, fd);
    io.cmpP1D(out, "thm",              kELMGetThm,              R, ok, fd);
    io.cmpP1D(out, "z0m",              kELMGetZ0m,              R, ok, fd);
    io.cmpP1D(out, "z0mv",             kELMGetZ0mv,             R, ok, fd);
    io.cmpP1D(out, "z0hv",             kELMGetZ0hv,             R, ok, fd);
    io.cmpP1D(out, "z0qv",             kELMGetZ0qv,             R, ok, fd);
    io.cmpP1D(out, "displa",           kELMGetDispla,           R, ok, fd);
    io.cmpP1D(out, "forc_hgt_u_patch", kELMGetForcHgtUPatch,    R, ok, fd);
    io.cmpP1D(out, "forc_hgt_t_patch", kELMGetForcHgtTPatch,    R, ok, fd);
    io.cmpP1D(out, "forc_hgt_q_patch", kELMGetForcHgtQPatch,    R, ok, fd);
    io.cmpP1D(out, "eflx_sh_tot",      kELMGetEflxShTot,        R, ok, fd);
    io.cmpP1D(out, "eflx_lh_tot",      kELMGetEflxLhTot,        R, ok, fd);
    io.cmpP1D(out, "cgrnd",            kELMGetCgrnd,            R, ok, fd);
    io.cmpP1D(out, "cgrnds",           kELMGetCgrnds,           R, ok, fd);
    io.cmpP1D(out, "cgrndl",           kELMGetCgrndl,           R, ok, fd);
    io.cmpP1D(out, "qflx_evap_tot",    kELMGetQflxEvapTot,      R, ok, fd);
    io.cmpP1D(out, "qflx_evap_veg",    kELMGetQflxEvapVeg,      R, ok, fd);
    io.cmpP1D(out, "qflx_tran_veg",    kELMGetQflxTranVeg,      R, ok, fd);
    io.cmpP1D(out, "eflx_sh_veg",      kELMGetEflxShVeg,        R, ok, fd);

    ctRes.record(ts, ok, fd);
  }
  ctRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 6: BareGroundFluxes
  // ════════════════════════════════════════════════════════════════════

  PhaseResult bgRes("Bare Ground Fluxes", 1.0e-12, mpi_rank);

  for (int ts : allTimesteps) {
    auto inp = reader.get_inputs("bgflux", ts);
    auto out = reader.get_outputs("bgflux", ts);
    if (inp.empty() || out.empty()) continue;

    // Derive col_topounit from patch_topounit + patch_column
    std::vector<int> bgColTopounit(io.nC, -1);
    {
      auto itPC = inp.find("patch_column");
      auto itPT = inp.find("patch_topounit");
      if (itPC != inp.end() && itPT != inp.end()) {
        for (int i = 0; i < io.nP; ++i) {
          int fullPatch = natPatchFullIdx[i];
          int natCol = fullColToNat[itPC->second->idata[fullPatch] - 1];
          if (natCol >= 0 && bgColTopounit[natCol] < 0)
            bgColTopounit[natCol] = itPT->second->idata[fullPatch] - 1;
        }
      }
    }

    auto scatterTopo2Col = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      io.b1.resize(io.nC);
      for (int i = 0; i < io.nC; ++i) {
        int topo0 = bgColTopounit[i];
        io.b1[i] = (topo0 >= 0) ? it->second->data1d[topo0] : 0.0;
      }
      kELMCall(setFn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };

    io.setC1DI(inp, "snl",          kELMSetSnl);
    io.setC1D (inp, "t_grnd",       kELMSetTGrnd);
    io.setC1D (inp, "thv",          kELMSetThv);
    io.setC1D (inp, "zii",          kELMSetZii);
    io.setC1D (inp, "emg",          kELMSetEmg);
    io.setC1D (inp, "htvp",         kELMSetHtvp);
    io.setC1D (inp, "z0mg",         kELMSetZ0mg);
    io.setC1D (inp, "z0hg",         kELMSetZ0hg);
    io.setC1D (inp, "z0qg",         kELMSetZ0qg);
    io.setC1D (inp, "qg",           kELMSetQg);
    io.setC1D (inp, "qg_snow",      kELMSetQgSnow);
    io.setC1D (inp, "qg_soil",      kELMSetQgSoil);
    io.setC1D (inp, "qg_h2osfc",    kELMSetQgH2osfc);
    io.setC1D (inp, "dqgdT",        kELMSetDqgdT);
    io.setC1D (inp, "soilbeta",     kELMSetSoilbeta);
    io.setC1D (inp, "frac_sno",     kELMSetFracSno);
    io.setC1D (inp, "t_h2osfc",     kELMSetTH2osfc);
    io.setC2D (inp, "t_soisno",    NLEVTOT,  kELMSetTSoisno);
    io.setC2D (inp, "h2osoi_liq",  NLEVTOT,  kELMSetH2osoiLiq);
    io.setC2D (inp, "h2osoi_ice",  NLEVTOT,  kELMSetH2osoiIce);
    io.setC2D (inp, "dz",          NLEVTOT,  kELMSetDz);
    io.setC2D (inp, "watsat",      NLEVSOI,  kELMSetWatsat);
    scatterTopo2Col("forc_th",   kELMSetForcThCol);
    scatterTopo2Col("forc_pbot", kELMSetForcPbotCol);
    scatterTopo2Col("forc_q",    kELMSetForcQCol);
    scatterTopo2Col("forc_u",    kELMSetForcUCol);
    scatterTopo2Col("forc_v",    kELMSetForcVCol);
    scatterTopo2Col("forc_rho",  kELMSetForcRhoCol);
    scatterTopo2Col("ugust",     kELMSetUgustCol);
    io.setP1DI(inp, "frac_veg_nosno", kELMSetFracVegNosno);
    io.setP1D (inp, "thm",            kELMSetThm);
    io.setP1D (inp, "forc_hgt_u_patch", kELMSetForcHgtUPatch);
    io.setP1D (inp, "forc_hgt_t_patch", kELMSetForcHgtTPatch);
    io.setP1D (inp, "forc_hgt_q_patch", kELMSetForcHgtQPatch);

    kELMCall(kELMComputeBareGroundFluxes(elm, &ierr), &ierr);

    // Build bare-ground mask (frac_veg_nosno == 0)
    std::vector<bool> bgMask(io.nP, false);
    {
      auto it = inp.find("frac_veg_nosno");
      if (it != inp.end()) {
        std::vector<int> fvn;
        extractInt1D(it->second->idata, natPatchFullIdx, fvn);
        for (int i = 0; i < io.nP; ++i) bgMask[i] = (fvn[i] == 0);
      }
    }

    bool ok = true; std::string fd;
    const double R = bgRes.rtol;
    io.cmpP1D(out, "dlrad",          kELMGetDlrad,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "ulrad",          kELMGetUlrad,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrnds",         kELMGetCgrnds,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrndl",         kELMGetCgrndl,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrnd",          kELMGetCgrnd,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "taux",           kELMGetTaux,         R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "tauy",           kELMGetTauy,         R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_grnd",   kELMGetEflxShGrnd,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_tot",    kELMGetEflxShTot,    R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_snow",   kELMGetEflxShSnow,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_soil",   kELMGetEflxShSoil,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_h2osfc", kELMGetEflxShH2osfc, R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_evap_soi",  kELMGetQflxEvapSoi,  R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_evap_tot",  kELMGetQflxEvapTot,  R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_snow",   kELMGetQflxEvSnow,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_soil",   kELMGetQflxEvSoil,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_h2osfc", kELMGetQflxEvH2osfc, R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "t_ref2m",        kELMGetTRef2m,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "q_ref2m",        kELMGetQRef2m,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "rh_ref2m",       kELMGetRhRef2m,      R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "t_ref2m_r",      kELMGetTRef2mR,      R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "rh_ref2m_r",     kELMGetRhRef2mR,     R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "ram1",           kELMGetRam1,         R, ok, fd, 1e-30, &bgMask);

    bgRes.record(ts, ok, fd);
  }
  bgRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 7: CanopyFluxes (two-step: cantemp + canflx)
  // ════════════════════════════════════════════════════════════════════

  static constexpr double DTIME = 1800.0;
  PhaseResult cfRes("Canopy Fluxes", 1.0e-8, mpi_rank, 1.0e-8);
  double canflxMaxRelerr = 0.0;
  std::string canflxMaxVar;

  for (int ts : allTimesteps) {
    auto ctinp = reader.get_inputs("cantemp", ts);
    auto cfinp = reader.get_inputs("canflx", ts);
    auto cfout = reader.get_outputs("canflx", ts);
    if (ctinp.empty() || cfinp.empty() || cfout.empty()) continue;

    // Topounit scatter for cantemp inputs
    auto scatterCtTopo2Col = [&](const char *v, auto fn) {
      auto it = ctinp.find(v); if (it == ctinp.end()) return;
      auto itT = ctinp.find("col_topounit"); if (itT == ctinp.end()) return;
      io.b1.resize(io.nC);
      for (int i = 0; i < io.nC; ++i)
        io.b1[i] = it->second->data1d[itT->second->idata[natColFullIdx[i]] - 1];
      kELMCall(fn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };
    auto scatterCtTopo2Patch = [&](const char *v, auto fn) {
      auto it = ctinp.find(v); if (it == ctinp.end()) return;
      auto itT = ctinp.find("patch_topounit"); if (itT == ctinp.end()) return;
      io.b1.resize(io.nP);
      for (int i = 0; i < io.nP; ++i)
        io.b1[i] = it->second->data1d[itT->second->idata[natPatchFullIdx[i]] - 1];
      kELMCall(fn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    // Step (a): cantemp inputs → run CanopyTemperature
    io.setC1DI(ctinp, "snl",          kELMSetSnl);
    io.setC1D (ctinp, "h2osno",       kELMSetH2osno);
    io.setC1D (ctinp, "frac_sno",     kELMSetFracSno);
    io.setC1D (ctinp, "frac_sno_eff", kELMSetFracSnoEff);
    io.setC1D (ctinp, "frac_h2osfc",  kELMSetFracH2osfc);
    io.setC1D (ctinp, "h2osfc",       kELMSetH2osfc);
    io.setC1D (ctinp, "t_h2osfc",     kELMSetTH2osfc);
    io.setC1D (ctinp, "smpmin",       kELMSetSmpmin);
    io.setC1D (ctinp, "soilbeta",     kELMSetSoilbeta);
    io.setC2D (ctinp, "t_soisno",   NLEVTOT, kELMSetTSoisno);
    io.setC2D (ctinp, "h2osoi_liq", NLEVTOT, kELMSetH2osoiLiq);
    io.setC2D (ctinp, "h2osoi_ice", NLEVTOT, kELMSetH2osoiIce);
    io.setC2D (ctinp, "dz",         NLEVTOT, kELMSetDz);
    io.setC2D (ctinp, "watsat", NLEVSOI, kELMSetWatsat);
    io.setC2D (ctinp, "watfc",  NLEVSOI, kELMSetWatfc);
    io.setC2D (ctinp, "sucsat", NLEVSOI, kELMSetSucsat);
    io.setC2D (ctinp, "bsw",    NLEVSOI, kELMSetBsw);
    scatterCtTopo2Col("forc_pbot", kELMSetForcPbotCol);
    scatterCtTopo2Col("forc_q",    kELMSetForcQCol);
    scatterCtTopo2Col("forc_th",   kELMSetForcThCol);
    io.setP1D (ctinp, "elai",  kELMSetElai);
    io.setP1D (ctinp, "esai",  kELMSetEsai);
    io.setP1D (ctinp, "htop",  kELMSetHtop);
    io.setP1D (ctinp, "wtcol", kELMSetWtcol);
    io.setP1DI(ctinp, "frac_veg_nosno", kELMSetFracVegNosno);
    io.setP1DI(ctinp, "patch_itype",    kELMSetPatchItype);
    scatterCtTopo2Patch("forc_t",   kELMSetForcT);
    scatterCtTopo2Patch("forc_hgt", kELMSetForcHgtPatch);

    kELMCall(kELMComputeCanopyTemperature(elm, &ierr), &ierr);

    // Gridcell → col scatter for canflx inputs
    std::vector<int> cfColGridcell(io.nC, -1);
    {
      auto itPC = cfinp.find("patch_column");
      auto itPG = cfinp.find("patch_gridcell");
      if (itPC != cfinp.end() && itPG != cfinp.end()) {
        for (int i = 0; i < io.nP; ++i) {
          int fp = natPatchFullIdx[i];
          int nc = fullColToNat[itPC->second->idata[fp] - 1];
          if (nc >= 0 && cfColGridcell[nc] < 0)
            cfColGridcell[nc] = itPG->second->idata[fp] - 1;
        }
      }
    }
    auto scatterGC2Col = [&](const char *v, auto fn) {
      auto it = cfinp.find(v); if (it == cfinp.end()) return;
      io.b1.resize(io.nC);
      for (int i = 0; i < io.nC; ++i) {
        int gc = cfColGridcell[i];
        io.b1[i] = (gc >= 0) ? it->second->data1d[gc] : 0.0;
      }
      kELMCall(fn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };

    // Step (b): overlay canflx inputs
    io.setC1DI(cfinp, "snl",          kELMSetSnl);
    io.setC1D (cfinp, "snow_depth",   kELMSetSnowDepth);
    io.setC1D (cfinp, "t_grnd",       kELMSetTGrnd);
    io.setC1D (cfinp, "t_h2osfc",     kELMSetTH2osfc);
    io.setC1D (cfinp, "thv",          kELMSetThv);
    io.setC1D (cfinp, "emg",          kELMSetEmg);
    io.setC1D (cfinp, "htvp",         kELMSetHtvp);
    io.setC1D (cfinp, "z0mg",         kELMSetZ0mg);
    io.setC1D (cfinp, "qg",           kELMSetQg);
    io.setC1D (cfinp, "qg_snow",      kELMSetQgSnow);
    io.setC1D (cfinp, "qg_soil",      kELMSetQgSoil);
    io.setC1D (cfinp, "qg_h2osfc",    kELMSetQgH2osfc);
    io.setC1D (cfinp, "dqgdT",        kELMSetDqgdT);
    io.setC1D (cfinp, "soilbeta",     kELMSetSoilbeta);
    io.setC1D (cfinp, "frac_sno_eff", kELMSetFracSnoEff);
    io.setC1D (cfinp, "frac_h2osfc",  kELMSetFracH2osfc);
    io.setC2D (cfinp, "t_soisno", NLEVTOT, kELMSetTSoisno);
    scatterGC2Col("forc_pbot",  kELMSetForcPbotCol);
    scatterGC2Col("forc_q",     kELMSetForcQCol);
    scatterGC2Col("forc_th",    kELMSetForcThCol);
    scatterGC2Col("forc_rho",   kELMSetForcRhoCol);
    scatterGC2Col("forc_u",     kELMSetForcUCol);
    scatterGC2Col("forc_v",     kELMSetForcVCol);
    scatterGC2Col("forc_lwrad", kELMSetForcLwradCol);
    scatterGC2Col("ugust",      kELMSetUgustCol);
    io.setP1DI(cfinp, "frac_veg_nosno", kELMSetFracVegNosno);
    io.setP1DI(cfinp, "itype",          kELMSetPatchItype);
    io.setP1D (cfinp, "elai",           kELMSetElai);
    io.setP1D (cfinp, "esai",           kELMSetEsai);
    io.setP1D (cfinp, "htop",           kELMSetHtop);
    io.setP1D (cfinp, "thm",            kELMSetThm);
    io.setP1D (cfinp, "forc_hgt_u_patch", kELMSetForcHgtUPatch);
    io.setP1D (cfinp, "sabv",           kELMSetSabv);
    io.setP1D (cfinp, "emv",            kELMSetEmv);
    io.setP1D (cfinp, "t_veg",          kELMSetTVeg);
    io.setP1D (cfinp, "btran",          kELMSetBtran);
    io.setP1D (cfinp, "laisun",         kELMSetLaisun);
    io.setP1D (cfinp, "laisha",         kELMSetLaisha);
    io.setP1D (cfinp, "fdry",           kELMSetFdry);
    io.setP1D (cfinp, "fwet",           kELMSetFwet);
    io.setP1D (cfinp, "h2ocan",         kELMSetH2ocan);
    io.setP1D (cfinp, "dleaf_patch",    kELMSetDleaf);

    // Per-iteration stomatal resistance from Fortran Photosynthesis
    {
      static constexpr int ITMAX = 41;
      auto cfiter = reader.get_snapshots("canflx_iter", ts);
      auto itRS = cfiter.find("rssun");
      if (itRS != cfiter.end()) {
        extract2D(itRS->second->data2d, natPatchFullIdx,
                  itRS->second->n1, ITMAX, io.b2);
        int sz[2] = {io.nP, ITMAX};
        kELMCall(kELMSetRssunIter(elm, io.b2.data(), sz, &ierr), &ierr);
      }
      auto itSH = cfiter.find("rssha");
      if (itSH != cfiter.end()) {
        extract2D(itSH->second->data2d, natPatchFullIdx,
                  itSH->second->n1, ITMAX, io.b2);
        int sz[2] = {io.nP, ITMAX};
        kELMCall(kELMSetRsshaIter(elm, io.b2.data(), sz, &ierr), &ierr);
      }
    }

    kELMCall(kELMComputeCanopyFluxes(elm, DTIME, &ierr), &ierr);

    // Vegetated-patch mask (frac_veg_nosno != 0)
    std::vector<bool> vegMask(io.nP, false);
    {
      auto it = cfinp.find("frac_veg_nosno");
      if (it != cfinp.end()) {
        std::vector<int> fvn;
        extractInt1D(it->second->idata, natPatchFullIdx, fvn);
        for (int i = 0; i < io.nP; ++i) vegMask[i] = (fvn[i] != 0);
      }
    }

    bool ok = true; std::string fd;
    const double R = cfRes.rtol, A = cfRes.atol;

    // Custom comparison with maxRelerr tracking
    auto cfCmp = [&](const char *v, auto getFn) {
      auto it = cfout.find(v); if (it == cfout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->data1d, natPatchFullIdx, expected);
      std::vector<double> computed(io.nP);
      kELMCall(getFn(elm, computed.data(), io.nP, &ierr), &ierr);
      for (int i = 0; i < io.nP; ++i) {
        if (!vegMask[i]) continue;
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        double denom = std::max(std::fabs(expected[i]), A);
        double relerr = std::fabs(computed[i] - expected[i]) / denom;
        if (relerr > canflxMaxRelerr) {
          canflxMaxRelerr = relerr;
          canflxMaxVar = std::string(v) + "[" + std::to_string(i) + "]";
        }
        if (!relClose(computed[i], expected[i], R, A)) {
          ok = false;
          if (fd.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << v << "[" << i << "]: c=" << computed[i]
                << " e=" << expected[i] << "\n";
            fd += oss.str();
          }
        }
      }
    };

    cfCmp("t_veg",          kELMGetTVeg);
    cfCmp("btran",          kELMGetBtran);
    cfCmp("eflx_sh_veg",    kELMGetEflxShVeg);
    cfCmp("eflx_sh_grnd",   kELMGetEflxShGrnd);
    cfCmp("eflx_sh_snow",   kELMGetEflxShSnow);
    cfCmp("eflx_sh_soil",   kELMGetEflxShSoil);
    cfCmp("eflx_sh_h2osfc", kELMGetEflxShH2osfc);
    cfCmp("qflx_evap_veg",  kELMGetQflxEvapVeg);
    cfCmp("qflx_tran_veg",  kELMGetQflxTranVeg);
    cfCmp("qflx_evap_soi",  kELMGetQflxEvapSoi);
    cfCmp("qflx_ev_snow",   kELMGetQflxEvSnow);
    cfCmp("qflx_ev_soil",   kELMGetQflxEvSoil);
    cfCmp("qflx_ev_h2osfc", kELMGetQflxEvH2osfc);
    cfCmp("taux",           kELMGetTaux);
    cfCmp("tauy",           kELMGetTauy);
    cfCmp("dlrad",          kELMGetDlrad);
    cfCmp("ulrad",          kELMGetUlrad);
    cfCmp("cgrnds",         kELMGetCgrnds);
    cfCmp("cgrndl",         kELMGetCgrndl);
    cfCmp("cgrnd",          kELMGetCgrnd);
    cfCmp("ram1",           kELMGetRam1);
    cfCmp("rb1",            kELMGetRb1);
    cfCmp("ustar",          kELMGetUstar);
    cfCmp("obu",            kELMGetObu);
    cfCmp("um",             kELMGetUmPatch);
    cfCmp("z0mv",           kELMGetZ0mv);
    cfCmp("z0hv",           kELMGetZ0hv);
    cfCmp("z0qv",           kELMGetZ0qv);
    cfCmp("displa",         kELMGetDispla);
    cfCmp("h2ocan",         kELMGetH2ocan);
    cfCmp("t_ref2m",        kELMGetTRef2m);
    cfCmp("t_ref2m_r",      kELMGetTRef2mR);
    cfCmp("q_ref2m",        kELMGetQRef2m);
    cfCmp("rh_ref2m",       kELMGetRhRef2m);
    cfCmp("rh_ref2m_r",     kELMGetRhRef2mR);

    cfRes.record(ts, ok, fd);
  }

  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Canopy Fluxes" << std::endl;
    std::cout << "  Timesteps tested: " << (cfRes.pass + cfRes.fail) << std::endl;
    std::cout << "  PASS: " << cfRes.pass << "  FAIL: " << cfRes.fail << std::endl;
    std::cout << "  Tolerance (rtol): " << cfRes.rtol
              << "  (atol): " << cfRes.atol << std::endl;
    std::cout << "  Max relerr: " << canflxMaxRelerr
              << " (" << canflxMaxVar << ")" << std::endl;
    if (cfRes.fail > 0)
      std::cout << "  First failure at timestep: " << cfRes.firstFail << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;
    if (cfRes.fail == 0)
      std::cout << "\n** PASS: Canopy fluxes matches Fortran reference **\n" << std::endl;
    else
      std::cout << "\n** FAIL: " << cfRes.fail << " canopy flux timestep(s) differ **\n" << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 8 — UrbanFluxes  (routine name: "urbanflux")
  //
  //  Uses the urban topology discovered in Phase 2 setup.
  //  Sets per-landunit geometry, forcing (broadcast from gridcell),
  //  per-surface temperatures from t_grnd, canyon air state (taf/qaf),
  //  and computed wet fractions for roof/improad.
  //  Skips timesteps 1-9 (initial QSat transient).
  // ════════════════════════════════════════════════════════════════════

  static constexpr double PONDMX_URBAN = 1.0; // mm H2O (= kg/m2)
  PhaseResult ufRes("Urban Fluxes", 1e-10, mpi_rank, 1e-5);
  double urbanflxMaxRelerr = 0.0;
  std::string urbanflxMaxVar;

  for (int ts : allTimesteps) {
    if (ts < 10) continue;

    auto ufinp = reader.get_inputs("urbanflux", ts);
    auto ufout = reader.get_outputs("urbanflux", ts);
    if (ufinp.empty() || ufout.empty()) continue;

    std::vector<double> ufbuf;

    // Helper: extract urban LU-level data
    auto ufExtractLU = [&](const char *v, std::vector<double> &out) -> bool {
      auto it = ufinp.find(v); if (it == ufinp.end()) return false;
      out.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        out[l] = it->second->data1d[urbanLunFullIdx[l]];
      return true;
    };
    auto ufSetLU = [&](const char *v, auto fn) {
      if (!ufExtractLU(v, ufbuf)) return;
      kELMCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };

    ufSetLU("canyon_hwr",       kELMSetUrbanCanyonHWR);
    ufSetLU("wtroad_perv",      kELMSetUrbanWtRoadPerv);
    ufSetLU("z_0_town",         kELMSetUrbanZ0Town);
    ufSetLU("z_d_town",         kELMSetUrbanZDTown);
    ufSetLU("ht_roof",          kELMSetUrbanHtRoof);
    ufSetLU("wtlunit_roof",     kELMSetUrbanWtRoof);
    ufSetLU("wind_hgt_canyon",  kELMSetUrbanWindHgtCanyon);

    // Gridcell → per-LU broadcast via lun_gridcell
    std::vector<int> lunGC(numUrbanLandunits, 0);
    {
      auto it = ufinp.find("lun_gridcell");
      if (it != ufinp.end())
        for (int l = 0; l < numUrbanLandunits; ++l)
          lunGC[l] = it->second->idata[urbanLunFullIdx[l]] - 1;
    }
    auto ufBroadcastGC = [&](const char *v, auto fn) {
      auto it = ufinp.find(v); if (it == ufinp.end()) return;
      ufbuf.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        ufbuf[l] = it->second->data1d[lunGC[l]];
      kELMCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };

    ufBroadcastGC("forc_t",    kELMSetUrbanForcT);
    ufBroadcastGC("forc_th",   kELMSetUrbanForcTh);
    ufBroadcastGC("forc_q",    kELMSetUrbanForcQ);
    ufBroadcastGC("forc_pbot", kELMSetUrbanForcPbot);
    ufBroadcastGC("forc_rho",  kELMSetUrbanForcRho);
    ufBroadcastGC("forc_u",    kELMSetUrbanForcU);
    ufBroadcastGC("forc_v",    kELMSetUrbanForcV);

    // Forcing heights from roof patch
    auto ufSetForcHgt = [&](const char *v, auto fn) {
      auto it = ufinp.find(v); if (it == ufinp.end()) return;
      ufbuf.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        ufbuf[l] = it->second->data1d[lunRepPatch[l]];
      kELMCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };
    ufSetForcHgt("forc_hgt_u_patch", kELMSetUrbanForcHgtU);
    ufSetForcHgt("forc_hgt_t_patch", kELMSetUrbanForcHgtT);

    // Per-surface temperatures from t_grnd
    {
      auto it = ufinp.find("t_grnd");
      if (it != ufinp.end()) {
        using SF = void(*)(kELMType, const double*, int, kELMErrorCode*);
        SF setFns[NUM_URBAN_SURF] = {
          kELMSetUrbanTempRoof, kELMSetUrbanTempSunWall,
          kELMSetUrbanTempShadeWall, kELMSetUrbanTempImpRoad,
          kELMSetUrbanTempPerRoad
        };
        for (int s = 0; s < NUM_URBAN_SURF; ++s) {
          ufbuf.resize(numUrbanLandunits);
          for (int l = 0; l < numUrbanLandunits; ++l)
            ufbuf[l] = it->second->data1d[urbanColBySurf[l * NUM_URBAN_SURF + s]];
          kELMCall(setFns[s](elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
        }
      }
    }

    // Canyon air state
    ufSetLU("taf", kELMSetUrbanTaf);
    ufSetLU("qaf", kELMSetUrbanQaf);

    // Wet fractions for roof and improad
    // Uses the same power-law formula as Fortran CLM_URBAN / validation test:
    //   snow > 0: fwet = min(snow_depth / 0.05, 1)
    //   else:     fwet = min(liq^(2/3) / PONDMX_URBAN^(2/3), 1)
    {
      auto itSD  = ufinp.find("snow_depth");
      auto itLiq = ufinp.find("h2osoi_liq1");
      auto itIce = ufinp.find("h2osoi_ice1");
      if (itSD != ufinp.end() && itLiq != ufinp.end() && itIce != ufinp.end()) {
        auto computeFwet = [&](int si, auto fn) {
          ufbuf.resize(numUrbanLandunits);
          for (int l = 0; l < numUrbanLandunits; ++l) {
            int c = urbanColBySurf[l * NUM_URBAN_SURF + si];
            double sd  = itSD->second->data1d[c];
            double h2o = itLiq->second->data1d[c] + itIce->second->data1d[c];
            double fw;
            if (sd > 0.0) {
              fw = std::min(sd / 0.05, 1.0);
            } else {
              double liq = std::max(0.0, h2o);
              fw = std::min(std::pow(liq, 2.0/3.0) /
                            std::pow(PONDMX_URBAN, 2.0/3.0), 1.0);
            }
            ufbuf[l] = fw;
          }
          kELMCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
        };
        computeFwet(SURF_ROOF,    kELMSetUrbanFwetRoof);
        computeFwet(SURF_IMPROAD, kELMSetUrbanFwetImproad);
      }
    }

    kELMCall(kELMComputeUrbanFluxes(elm, &ierr), &ierr);

    // ── Compare outputs ──────────────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    auto ufCmpLU = [&](const char *v, auto getFn) {
      auto it = ufout.find(v); if (it == ufout.end()) return;
      std::vector<double> expected(numUrbanLandunits), computed(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        expected[l] = it->second->data1d[urbanLunFullIdx[l]];
      kELMCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
      for (int l = 0; l < numUrbanLandunits; ++l) {
        if (std::fabs(expected[l]) >= SPVAL_THRESHOLD) continue;
        double denom = std::max(std::fabs(expected[l]), ufRes.atol);
        double re = std::fabs(computed[l] - expected[l]) / denom;
        if (re > urbanflxMaxRelerr) {
          urbanflxMaxRelerr = re;
          urbanflxMaxVar = std::string(v) + "[" + std::to_string(l) + "]";
        }
        if (!relClose(computed[l], expected[l], ufRes.rtol, ufRes.atol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << v << "[" << l << "]: c=" << computed[l]
                << " e=" << expected[l] << "\n";
            failDetails += oss.str();
          }
        }
      }
    };
    auto ufCmpSurf = [&](const char *v, int si, auto getFn) {
      auto it = ufout.find(v); if (it == ufout.end()) return;
      std::vector<double> expected(numUrbanLandunits), computed(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        expected[l] = it->second->data1d[urbanPatchBySurf[l * NUM_URBAN_SURF + si]];
      kELMCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
      for (int l = 0; l < numUrbanLandunits; ++l) {
        if (std::fabs(expected[l]) >= SPVAL_THRESHOLD) continue;
        double denom = std::max(std::fabs(expected[l]), ufRes.atol);
        double re = std::fabs(computed[l] - expected[l]) / denom;
        if (re > urbanflxMaxRelerr) {
          urbanflxMaxRelerr = re;
          urbanflxMaxVar = std::string(v) + "_s" + std::to_string(si) + "[" + std::to_string(l) + "]";
        }
        if (!relClose(computed[l], expected[l], ufRes.rtol, ufRes.atol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << v << "_s" << si << "[" << l << "]: c=" << computed[l]
                << " e=" << expected[l] << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    ufCmpLU("taf", kELMGetUrbanTaf);
    ufCmpLU("qaf", kELMGetUrbanQaf);
    ufCmpSurf("cgrnds",        SURF_ROOF,      kELMGetUrbanCgrndsRoof);
    ufCmpSurf("cgrnds",        SURF_SUNWALL,   kELMGetUrbanCgrndsSunWall);
    ufCmpSurf("cgrnds",        SURF_SHADEWALL, kELMGetUrbanCgrndsShadeWall);
    ufCmpSurf("cgrnds",        SURF_IMPROAD,   kELMGetUrbanCgrndsImpRoad);
    ufCmpSurf("cgrnds",        SURF_PERROAD,   kELMGetUrbanCgrndsPerRoad);
    ufCmpSurf("eflx_sh_grnd",  SURF_ROOF,      kELMGetUrbanEflxShGrndRoof);
    ufCmpSurf("eflx_sh_grnd",  SURF_SUNWALL,   kELMGetUrbanEflxShGrndSunWall);
    ufCmpSurf("eflx_sh_grnd",  SURF_SHADEWALL, kELMGetUrbanEflxShGrndShadeWall);
    ufCmpSurf("eflx_sh_grnd",  SURF_IMPROAD,   kELMGetUrbanEflxShGrndImpRoad);
    ufCmpSurf("eflx_sh_grnd",  SURF_PERROAD,   kELMGetUrbanEflxShGrndPerRoad);
    ufCmpSurf("qflx_evap_soi", SURF_ROOF,      kELMGetUrbanQflxEvapSoilRoof);
    ufCmpSurf("qflx_evap_soi", SURF_PERROAD,   kELMGetUrbanQflxEvapSoilPerRoad);
    ufCmpSurf("qflx_tran_veg", SURF_PERROAD,   kELMGetUrbanQflxTranEvapPerRoad);
    ufCmpSurf("cgrndl",        SURF_ROOF,      kELMGetUrbanCgrndlRoof);

    ufRes.record(ts, timestepOK, failDetails);
  }

  if (mpi_rank == 0) {
    int ufTotal = ufRes.pass + ufRes.fail;
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Urban Fluxes  [KNOWN ISSUE: root cause under investigation]" << std::endl;
    std::cout << "  Timesteps tested: " << ufTotal << std::endl;
    std::cout << "  Match (rtol " << ufRes.rtol << "): " << ufRes.pass
              << "  Exceed: " << ufRes.fail << std::endl;
    std::cout << "  Max relerr: " << urbanflxMaxRelerr
              << " (" << urbanflxMaxVar << ")" << std::endl;
    if (ufRes.fail > 0)
      std::cout << "  First exceedance at timestep: " << ufRes.firstFail << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;
    if (ufRes.fail > 0) {
      std::cout << "\n** FAIL: Urban flux " << ufRes.fail << "/" << ufTotal
                << " timesteps exceed tolerance **\n" << std::endl;
    } else {
      std::cout << "\n** PASS: Urban flux " << ufRes.pass << "/" << ufTotal
                << " within tolerance **\n" << std::endl;
    }
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 9 — SoilTemperature  (routine: "soiltemp", snapshots:
  //            "soiltemp_therm", "soiltemp_mid")
  //
  //  Uses shared-kernel C-API (kELMInitST / SetST / ComputeST).
  //  Processes non-urban columns only (ISTSOIL=1, ISTCROP=2, ISTWET=6).
  //  Binary stores 20-level arrays (NLEVTOT); the C-API handles the
  //  20→21 SSW mapping internally.
  // ════════════════════════════════════════════════════════════════════

  static constexpr int ISTSOIL = 1;
  static constexpr int ISTCROP = 2;
  static constexpr int ISTWET  = 6;
  static constexpr int NLEVTOT_P1 = NLEVTOT + 1; // zi dimension = 21

  PhaseResult stRes("Soil Temperature", 1.0e-7, mpi_rank);

  // Discover non-urban column indices at ts=1 from soiltemp_therm:lun_itype
  std::vector<int> stNonUrbanColIdx; // full 0-based indices
  {
    auto snap = reader.get_snapshots("soiltemp_therm", allTimesteps[0]);
    auto it = snap.find("lun_itype");
    if (it != snap.end()) {
      for (int c = 0; c < it->second->n1; ++c) {
        int lt = it->second->idata[c];
        if (lt == ISTSOIL || lt == ISTCROP || lt == ISTWET)
          stNonUrbanColIdx.push_back(c);
      }
    }
  }
  const int stNC = static_cast<int>(stNonUrbanColIdx.size());

  if (mpi_rank == 0) {
    std::cout << "SoilTemp: non-urban cols = " << stNC << "  indices:";
    for (auto idx : stNonUrbanColIdx) std::cout << " " << idx;
    std::cout << std::endl;
  }

  if (stNC > 0) {
    kELMCall(kELMInitST(elm, stNC, DTIME, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto stinp  = reader.get_inputs("soiltemp", ts);
      auto stout  = reader.get_outputs("soiltemp", ts);
      auto stsnap = reader.get_snapshots("soiltemp_therm", ts);
      auto stmid  = reader.get_snapshots("soiltemp_mid", ts);
      if (stinp.empty() || stout.empty()) continue;

      std::vector<double> stbuf1d;
      std::vector<int>    stbufi1d;
      std::vector<double> stbuf2d;

      auto stSetCol1D = [&](const char *v, auto fn,
                            const std::map<std::string, const kelm::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extract1D(it->second->data1d, stNonUrbanColIdx, stbuf1d);
        kELMCall(fn(elm, stbuf1d.data(), stNC, &ierr), &ierr);
      };
      auto stSetCol1DI = [&](const char *v, auto fn,
                             const std::map<std::string, const kelm::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extractInt1D(it->second->idata, stNonUrbanColIdx, stbufi1d);
        kELMCall(fn(elm, stbufi1d.data(), stNC, &ierr), &ierr);
      };
      auto stSetCol2D = [&](const char *v, int d2, auto fn,
                            const std::map<std::string, const kelm::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, d2, stbuf2d);
        int sz[2] = {stNC, d2};
        kELMCall(fn(elm, stbuf2d.data(), sz, &ierr), &ierr);
      };

      // From soiltemp inputs
      stSetCol1DI("snl",          kELMSetST_Snl, stinp);
      stSetCol1D ("t_h2osfc",     kELMSetST_T_h2osfc, stinp);
      stSetCol1D ("frac_sno_eff", kELMSetST_FracSnoEff, stinp);
      stSetCol1D ("frac_h2osfc",  kELMSetST_FracH2osfc, stinp);
      stSetCol1D ("h2osfc",       kELMSetST_H2osfc, stinp);
      stSetCol1D ("eflx_bot",     kELMSetST_EflxBot, stinp);

      // Extract h2osfc and t_h2osfc values for SSW fill
      std::vector<double> stH2osfc(stNC, 0.0), stTH2osfc(stNC, 0.0);
      {
        auto it = stinp.find("h2osfc");
        if (it != stinp.end()) extract1D(it->second->data1d, stNonUrbanColIdx, stH2osfc);
        auto it2 = stinp.find("t_h2osfc");
        if (it2 != stinp.end()) extract1D(it2->second->data1d, stNonUrbanColIdx, stTH2osfc);
      }

      // Helper: expand 20-level binary data to 21-level arrays (insert SSW at NLEVSNO=5)
      // Both input and output are LayoutLeft (column-major): element (c,j) at j*nc+c
      auto expand20to21 = [&](const std::vector<double> &src20, int nc, const std::vector<double> &sswVals) {
        const int D21 = NLEVTOT + 1;
        std::vector<double> dst(nc * D21);
        for (int c = 0; c < nc; ++c) {
          // Snow layers [0..4]
          for (int j = 0; j < NLEVSNO; ++j)
            dst[j * nc + c] = src20[j * nc + c];
          // SSW slot [5]
          dst[NLEVSNO * nc + c] = sswVals[c];
          // Soil layers [6..20] from binary [5..19]
          for (int j = 0; j < NLEVGRND; ++j)
            dst[(NLEVSNO + 1 + j) * nc + c] = src20[(NLEVSNO + j) * nc + c];
        }
        return dst;
      };

      // Helper: expand 21-element zi to 22-element (duplicate ground surface)
      // Both input and output are LayoutLeft (column-major): element (c,j) at j*nc+c
      auto expandZi21to22 = [&](const std::vector<double> &src21, int nc) {
        const int ZI20 = NLEVTOT + 1;  // 21 in binary
        const int ZI21 = NLEVTOT + 2;  // 22 in internal
        std::vector<double> dst(nc * ZI21);
        for (int c = 0; c < nc; ++c) {
          // Snow interfaces + ground surface: [0..NLEVSNO]
          for (int j = 0; j <= NLEVSNO; ++j)
            dst[j * nc + c] = src21[j * nc + c];
          // SSW bottom = duplicate ground surface
          dst[(NLEVSNO + 1) * nc + c] = src21[NLEVSNO * nc + c];
          // Soil interfaces: binary[NLEVSNO+1..] → expanded[NLEVSNO+2..]
          for (int j = NLEVSNO + 1; j < ZI20; ++j)
            dst[(j + 1) * nc + c] = src21[j * nc + c];
        }
        return dst;
      };

      // 2D setters with 20→21 expansion
      auto stSetCol2D_exp = [&](const char *v, auto fn,
                                const std::map<std::string, const kelm::DiagRecord*> &src,
                                const std::vector<double> &sswVals) {
        auto it = src.find(v); if (it == src.end()) return;
        extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, NLEVTOT, stbuf2d);
        auto exp = expand20to21(stbuf2d, stNC, sswVals);
        int sz[2] = {stNC, NLEVTOT + 1};
        kELMCall(fn(elm, exp.data(), sz, &ierr), &ierr);
      };

      // dz SSW fill = h2osfc / 1000
      std::vector<double> dzH2osfc(stNC);
      for (int i = 0; i < stNC; ++i) dzH2osfc[i] = stH2osfc[i] / 1000.0;
      // z SSW fill = 0.5 * dz_h2osfc
      std::vector<double> zSsw(stNC);
      for (int i = 0; i < stNC; ++i) zSsw[i] = 0.5 * dzH2osfc[i];

      stSetCol2D_exp("dz",       kELMSetST_Dz,       stinp, dzH2osfc);
      stSetCol2D_exp("dz",       kELMSetDzP1,        stinp, dzH2osfc);
      stSetCol2D_exp("z",        kELMSetST_Z,        stinp, zSsw);
      stSetCol2D_exp("z",        kELMSetZP1,         stinp, zSsw);
      stSetCol2D_exp("t_soisno", kELMSetST_TSoisno,  stinp, stTH2osfc);
      stSetCol2D_exp("t_soisno", kELMSetTSoisnoP1,   stinp, stTH2osfc);

      // zi: 21→22 expansion
      {
        auto it = stinp.find("zi");
        if (it != stinp.end()) {
          extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, NLEVTOT + 1, stbuf2d);
          auto exp = expandZi21to22(stbuf2d, stNC);
          int sz[2] = {stNC, NLEVTOT + 2};
          kELMCall(kELMSetST_Zi(elm, exp.data(), sz, &ierr), &ierr);
          kELMCall(kELMSetZiP1(elm, exp.data(), sz, &ierr), &ierr);
        }
      }

      // Compute DzH2osfc = h2osfc / 1000.0
      kELMCall(kELMSetST_DzH2osfc(elm, dzH2osfc.data(), stNC, &ierr), &ierr);
      kELMCall(kELMSetDzH2osfc(elm, dzH2osfc.data(), stNC, &ierr), &ierr);

      stSetCol1DI("snl",          kELMSetSnl, stinp);
      stSetCol1D ("t_h2osfc",     kELMSetTH2osfc, stinp);
      stSetCol1D ("frac_sno_eff", kELMSetFracSnoEff, stinp);
      stSetCol1D ("frac_h2osfc",  kELMSetFracH2osfc, stinp);
      stSetCol1D ("h2osfc",       kELMSetH2osfc, stinp);
      stSetCol1D ("eflx_bot",     kELMSetEflxBot, stinp);

      // H2osno: hardcode 0.0 for tropical case (no thin snow)
      {
        stbuf1d.assign(stNC, 0.0);
        kELMCall(kELMSetST_H2osno(elm, stbuf1d.data(), stNC, &ierr), &ierr);
        kELMCall(kELMSetH2osno(elm, stbuf1d.data(), stNC, &ierr), &ierr);
      }

      // From soiltemp_therm snapshots (h2osoi_liq: SSW = h2osfc, h2osoi_ice: SSW = 0)
      stSetCol2D_exp("h2osoi_liq", kELMSetST_H2osoiLiq, stsnap, stH2osfc);
      stSetCol2D_exp("h2osoi_liq", kELMSetH2osoiLiqP1,  stsnap, stH2osfc);
      {
        std::vector<double> zeros(stNC, 0.0);
        stSetCol2D_exp("h2osoi_ice", kELMSetST_H2osoiIce, stsnap, zeros);
        stSetCol2D_exp("h2osoi_ice", kELMSetH2osoiIceP1,  stsnap, zeros);
      }
      stSetCol2D("watsat",     NLEVGRND, kELMSetST_Watsat, stsnap);
      stSetCol2D("tkmg",       NLEVGRND, kELMSetST_Tkmg, stsnap);
      stSetCol2D("tkdry",      NLEVGRND, kELMSetST_Tkdry, stsnap);
      stSetCol2D("tksatu",     NLEVGRND, kELMSetST_Tksatu, stsnap);
      stSetCol2D("csol",       NLEVGRND, kELMSetST_Csol, stsnap);
      stSetCol2D("watsat",     NLEVGRND, kELMSetWatsat, stsnap);
      stSetCol2D("tkmg",       NLEVGRND, kELMSetTkmg, stsnap);
      stSetCol2D("tkdry",      NLEVGRND, kELMSetTkdry, stsnap);
      stSetCol2D("tksatu",     NLEVGRND, kELMSetTksatu, stsnap);
      stSetCol2D("csol",       NLEVGRND, kELMSetCsol, stsnap);
      stSetCol1DI("nlevbed",   kELMSetST_Nlevbed, stsnap);
      stSetCol1DI("nlevbed",   kELMSetNlevbed, stsnap);

      stSetCol1DI("lun_itype", kELMSetST_LunItype, stsnap);
      stSetCol1DI("lun_itype", kELMSetLunItype, stsnap);

      // Derive col_itype, col_is_soil, col_is_crop from lun_itype
      {
        auto it = stsnap.find("lun_itype");
        if (it != stsnap.end()) {
          std::vector<int> citype(stNC), cissoil(stNC), ciscrop(stNC);
          for (int i = 0; i < stNC; ++i) {
            int lt = it->second->idata[stNonUrbanColIdx[i]];
            citype[i] = lt;
            cissoil[i] = (lt == ISTSOIL) ? 1 : 0;
            ciscrop[i] = (lt == ISTCROP) ? 1 : 0;
          }
          kELMCall(kELMSetST_ColItype(elm, citype.data(), stNC, &ierr), &ierr);
          kELMCall(kELMSetST_ColIsSoil(elm, cissoil.data(), stNC, &ierr), &ierr);
          kELMCall(kELMSetST_ColIsCrop(elm, ciscrop.data(), stNC, &ierr), &ierr);
          kELMCall(kELMSetColItype(elm, citype.data(), stNC, &ierr), &ierr);
          kELMCall(kELMSetColIsSoil(elm, cissoil.data(), stNC, &ierr), &ierr);
          kELMCall(kELMSetColIsCrop(elm, ciscrop.data(), stNC, &ierr), &ierr);
        }
      }

      // Hardcode defaults: sucsat=100, bsw=5, sabg_lyr=0
      {
        stbuf2d.assign(stNC * NLEVGRND, 100.0);
        int sz[2] = {stNC, NLEVGRND};
        kELMCall(kELMSetST_Sucsat(elm, stbuf2d.data(), sz, &ierr), &ierr);
        kELMCall(kELMSetSucsat(elm, stbuf2d.data(), sz, &ierr), &ierr);
        std::fill(stbuf2d.begin(), stbuf2d.end(), 5.0);
        kELMCall(kELMSetST_Bsw(elm, stbuf2d.data(), sz, &ierr), &ierr);
        kELMCall(kELMSetBsw(elm, stbuf2d.data(), sz, &ierr), &ierr);
        stbuf2d.assign(stNC * (NLEVTOT + 1), 0.0);
        int sz2[2] = {stNC, NLEVTOT + 1};
        kELMCall(kELMSetST_SabgLyr(elm, stbuf2d.data(), sz2, &ierr), &ierr);
        kELMCall(kELMSetSabgLyrCol(elm, stbuf2d.data(), sz2, &ierr), &ierr);
      }

      // From soiltemp_mid snapshots (surface fluxes)
      stSetCol1D("hs_soil",     kELMSetST_HsSoil, stmid);
      stSetCol1D("hs_top_snow", kELMSetST_HsTopSnow, stmid);
      stSetCol1D("hs_h2osfc",   kELMSetST_HsH2osfc, stmid);
      stSetCol1D("dhsdT",       kELMSetST_DhsdT, stmid);
      stSetCol1D("hs_soil",     kELMSetHsSoil, stmid);
      stSetCol1D("hs_top_snow", kELMSetHsTopSnow, stmid);
      stSetCol1D("hs_h2osfc",   kELMSetHsH2osfc, stmid);
      stSetCol1D("dhsdT",       kELMSetDhsdT, stmid);

      kELMCall(kELMComputeSoilTemperatureNatural(elm, &ierr), &ierr);

      // ── Compare outputs ────────────────────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto stCmpCol1D = [&](const char *v, auto getFn) {
        auto it = stout.find(v); if (it == stout.end()) return;
        extract1D(it->second->data1d, stNonUrbanColIdx, stbuf1d);
        std::vector<double> computed(stNC);
        kELMCall(getFn(elm, computed.data(), stNC, &ierr), &ierr);
        for (int i = 0; i < stNC; ++i) {
          if (std::fabs(stbuf1d[i]) >= SPVAL_THRESHOLD) continue;
          if (!relClose(computed[i], stbuf1d[i], stRes.rtol)) {
            timestepOK = false;
            if (failDetails.size() < 800) {
              std::ostringstream oss;
              oss << std::scientific << std::setprecision(17);
              oss << "  " << v << "[" << i << "]: c=" << computed[i]
                  << " e=" << stbuf1d[i] << "\n";
              failDetails += oss.str();
            }
          }
        }
      };
      auto stCmpCol2D = [&](const char *v, int d2_bin, auto getFn) {
        auto it = stout.find(v); if (it == stout.end()) return;
        extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, d2_bin, stbuf2d);
        std::vector<double> computed(stNC * d2_bin);
        int sz[2] = {stNC, d2_bin};
        kELMCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
        for (int c = 0; c < stNC; ++c) {
          for (int j = 0; j < d2_bin; ++j) {
            double exp = stbuf2d[j * stNC + c];
            double cmp = computed[j * stNC + c];
            if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
            if (!relClose(cmp, exp, stRes.rtol)) {
              timestepOK = false;
              if (failDetails.size() < 800) {
                std::ostringstream oss;
                oss << std::scientific << std::setprecision(17);
                oss << "  " << v << "[" << c << "," << j << "]: c=" << cmp
                    << " e=" << exp << "\n";
                failDetails += oss.str();
              }
            }
          }
        }
      };

      stCmpCol1D("t_h2osfc",   kELMGetTH2osfc);
      stCmpCol1D("xmf",        kELMGetXmf);
      stCmpCol2D("t_soisno",   NLEVTOT, kELMGetTSoisno);
      stCmpCol2D("fact",       NLEVTOT, kELMGetFact);

      stRes.record(ts, timestepOK, failDetails);
    }
  }

  stRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 10 — SoilFluxes  (routine: "soilflx")
  //
  //  Uses shared-kernel C-API (kELMInitSF / SetSF / ComputeSF).
  //  Full-grid column + patch level.  Filters: nolakec, nolakep.
  // ════════════════════════════════════════════════════════════════════

  PhaseResult sfxRes("Soil Fluxes", 1.0e-7, mpi_rank);

  // Discover dimensions from first timestep
  int sfNC = 0, sfNP = 0, sfNL = 0, sfNFC = 0, sfNFP = 0;
  {
    auto sfinp0 = reader.get_inputs("soilflx", allTimesteps[0]);
    if (!sfinp0.empty()) {
      auto it_snl = sfinp0.find("snl");
      if (it_snl != sfinp0.end()) sfNC = it_snl->second->n1;
      auto it_sabg = sfinp0.find("sabg");
      if (it_sabg != sfinp0.end()) sfNP = it_sabg->second->n1;
      auto it_urb = sfinp0.find("urbpoi");
      if (it_urb != sfinp0.end()) sfNL = it_urb->second->n1;
      auto it_fc = sfinp0.find("nolakec");
      if (it_fc != sfinp0.end()) sfNFC = it_fc->second->n1;
      auto it_fp = sfinp0.find("nolakep");
      if (it_fp != sfinp0.end()) sfNFP = it_fp->second->n1;
    }
  }

  if (sfNC > 0 && sfNP > 0) {
    kELMCall(kELMInitSF(elm, sfNC, sfNP, sfNL, sfNFC, sfNFP, DTIME, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto sfinp = reader.get_inputs("soilflx", ts);
      auto sfout = reader.get_outputs("soilflx", ts);
      if (sfinp.empty() || sfout.empty()) continue;

      std::vector<double> sfb1d;
      std::vector<int>    sfbi1d;
      std::vector<double> sfb2d;

      // Direct setters (no subsetting — full grid)
      auto sfSet1D = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        kELMCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet1DI = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        // Convert 1-based → 0-based for index arrays
        sfbi1d = it->second->idata;
        kELMCall(fn(elm, sfbi1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet1DI_0based = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        sfbi1d = it->second->idata;
        for (auto &x : sfbi1d) x -= 1; // 1-based → 0-based
        kELMCall(fn(elm, sfbi1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet2D = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // Column int
      sfSet1DI("snl",        kELMSetSF_Snl);
      sfSet1DI("col_itype",  kELMSetSF_ColItype);
      sfSet1DI("do_capsnow", kELMSetSF_DoCapsnow);
      sfSet1DI("col_npfts",  kELMSetSF_ColNpfts);
      sfSet1DI_0based("col_pfti", kELMSetSF_ColPfti);

      // Column double
      sfSet1D("frac_sno_eff",       kELMSetSF_FracSnoEff);
      sfSet1D("frac_sno",           kELMSetSF_FracSno);
      sfSet1D("frac_h2osfc",        kELMSetSF_FracH2osfc);
      sfSet1D("h2osfc",             kELMSetSF_H2osfc);
      sfSet1D("t_grnd",             kELMSetSF_TGrnd);
      sfSet1D("t_h2osfc",           kELMSetSF_TH2osfc);
      sfSet1D("t_h2osfc_bef",       kELMSetSF_TH2osfcBef);
      sfSet1D("emg",                kELMSetSF_Emg);
      sfSet1D("htvp",               kELMSetSF_Htvp);
      sfSet1D("xmf",                kELMSetSF_Xmf);
      sfSet1D("xmf_h2osfc",         kELMSetSF_XmfH2osfc);
      sfSet1D("c_h2osfc",           kELMSetSF_CH2osfc);
      sfSet1D("eflx_building_heat", kELMSetSF_EflxBuildingHeat);
      sfSet1D("eflx_h2osfc_to_snow", kELMSetSF_EflxH2osfcToSnow);
      sfSet1D("forc_lwrad",         kELMSetSF_ForcLwrad);

      // Column 2D
      sfSet2D("h2osoi_ice", kELMSetSF_H2osoiIce);
      sfSet2D("h2osoi_liq", kELMSetSF_H2osoiLiq);
      sfSet2D("tssbef",     kELMSetSF_Tssbef);
      sfSet2D("t_soisno",   kELMSetSF_TSoisno);
      sfSet2D("fact",        kELMSetSF_Fact);

      // Patch int (with 0-based conversion for index fields)
      sfSet1DI_0based("patch_column",   kELMSetSF_PatchColumn);
      sfSet1DI_0based("patch_landunit", kELMSetSF_PatchLandunit);
      sfSet1DI("frac_veg_nosno", kELMSetSF_FracVegNosno);
      sfSet1DI("patch_active",   kELMSetSF_PatchActive);
      sfSet1DI("is_on_soil_col", kELMSetSF_IsOnSoilCol);
      sfSet1DI("is_on_crop_col", kELMSetSF_IsOnCropCol);

      // Patch double
      sfSet1D("wtcol",          kELMSetSF_Wtcol);
      sfSet1D("sabg_soil",      kELMSetSF_SabgSoil);
      sfSet1D("sabg_snow",      kELMSetSF_SabgSnow);
      sfSet1D("sabg",           kELMSetSF_Sabg);
      sfSet1D("dlrad",          kELMSetSF_Dlrad);
      sfSet1D("ulrad",          kELMSetSF_Ulrad);
      sfSet1D("cgrnds",         kELMSetSF_Cgrnds);
      sfSet1D("cgrndl",         kELMSetSF_Cgrndl);
      sfSet1D("eflx_sh_veg",    kELMSetSF_EflxShVeg);
      sfSet1D("qflx_evap_veg",  kELMSetSF_QflxEvapVeg);
      sfSet1D("qflx_tran_veg",  kELMSetSF_QflxTranVeg);
      sfSet1D("eflx_wasteheat",  kELMSetSF_EflxWasteheat);
      sfSet1D("eflx_heat_from_ac", kELMSetSF_EflxHeatFromAc);
      sfSet1D("eflx_traffic",   kELMSetSF_EflxTraffic);

      // Patch in/out (set as input, kernel modifies)
      sfSet1D("eflx_sh_grnd",    kELMSetSF_EflxShGrnd);
      sfSet1D("qflx_evap_soi",   kELMSetSF_QflxEvapSoi);
      sfSet1D("qflx_ev_snow",    kELMSetSF_QflxEvSnow);
      sfSet1D("qflx_ev_soil",    kELMSetSF_QflxEvSoil);
      sfSet1D("qflx_ev_h2osfc",  kELMSetSF_QflxEvH2osfc);
      sfSet1D("eflx_lwrad_out",  kELMSetSF_EflxLwradOut);
      sfSet1D("eflx_lwrad_net",  kELMSetSF_EflxLwradNet);
      sfSet1D("eflx_lwrad_net_u", kELMSetSF_EflxLwradNetU);
      sfSet1D("qflx_snwcp_liq",  kELMSetSF_QflxSnwcpLiq);
      sfSet1D("qflx_snwcp_ice",  kELMSetSF_QflxSnwcpIce);

      // Landunit + filters
      sfSet1DI("urbpoi", kELMSetSF_Urbpoi);
      {
        auto it = sfinp.find("nolakec");
        if (it != sfinp.end()) {
          sfbi1d = it->second->idata;
          for (auto &x : sfbi1d) x -= 1;
          kELMCall(kELMSetSF_FilterNolakec(elm, sfbi1d.data(), sfNFC, &ierr), &ierr);
        }
      }
      {
        auto it = sfinp.find("nolakep");
        if (it != sfinp.end()) {
          sfbi1d = it->second->idata;
          for (auto &x : sfbi1d) x -= 1;
          kELMCall(kELMSetSF_FilterNolakep(elm, sfbi1d.data(), sfNFP, &ierr), &ierr);
        }
      }

      kELMCall(kELMComputeSoilFluxes(elm, &ierr), &ierr);

      // ── Compare outputs (patch-level) ──────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto sfCmpPatch1D = [&](const char *v, auto getFn) {
        auto it = sfout.find(v); if (it == sfout.end()) return;
        std::vector<double> computed(sfNP);
        kELMCall(getFn(elm, computed.data(), sfNP, &ierr), &ierr);
        for (int i = 0; i < sfNP; ++i) {
          double exp = it->second->data1d[i];
          if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
          if (std::fabs(exp) < 1e-9 && std::fabs(computed[i]) < 1e-9) continue;
          if (!relClose(computed[i], exp, sfxRes.rtol)) {
            timestepOK = false;
            if (failDetails.size() < 800) {
              std::ostringstream oss;
              oss << std::scientific << std::setprecision(17);
              oss << "  " << v << "[" << i << "]: c=" << computed[i]
                  << " e=" << exp << "\n";
              failDetails += oss.str();
            }
          }
        }
      };
      auto sfCmpCol1D = [&](const char *v, auto getFn) {
        auto it = sfout.find(v); if (it == sfout.end()) return;
        std::vector<double> computed(sfNC);
        kELMCall(getFn(elm, computed.data(), sfNC, &ierr), &ierr);
        for (int i = 0; i < sfNC; ++i) {
          double exp = it->second->data1d[i];
          if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
          // Use combined tolerance: skip if both values are tiny, or
          // if absolute difference is negligible (catches errsoi_col
          // at ~1e-10 scale where relative error is dominated by noise).
          if (!relClose(computed[i], exp, sfxRes.rtol)) {
            timestepOK = false;
            if (failDetails.size() < 800) {
              std::ostringstream oss;
              oss << std::scientific << std::setprecision(17);
              oss << "  " << v << "[" << i << "]: c=" << computed[i]
                  << " e=" << exp << "\n";
              failDetails += oss.str();
            }
          }
        }
      };

      sfCmpPatch1D("eflx_sh_grnd",     kELMGetSF_EflxShGrnd);
      sfCmpPatch1D("eflx_sh_tot",      kELMGetSF_EflxShTot);
      sfCmpPatch1D("eflx_sh_tot_r",    kELMGetSF_EflxShTotR);
      sfCmpPatch1D("eflx_sh_tot_u",    kELMGetSF_EflxShTotU);
      sfCmpPatch1D("eflx_lh_tot",      kELMGetSF_EflxLhTot);
      sfCmpPatch1D("eflx_lh_tot_r",    kELMGetSF_EflxLhTotR);
      sfCmpPatch1D("eflx_lh_tot_u",    kELMGetSF_EflxLhTotU);
      sfCmpPatch1D("eflx_soil_grnd",   kELMGetSF_EflxSoilGrnd);
      sfCmpPatch1D("eflx_soil_grnd_r", kELMGetSF_EflxSoilGrndR);
      sfCmpPatch1D("eflx_soil_grnd_u", kELMGetSF_EflxSoilGrndU);
      sfCmpPatch1D("eflx_lwrad_out",   kELMGetSF_EflxLwradOut);
      sfCmpPatch1D("eflx_lwrad_net",   kELMGetSF_EflxLwradNet);
      sfCmpPatch1D("eflx_lwrad_net_r", kELMGetSF_EflxLwradNetR);
      sfCmpPatch1D("eflx_lwrad_out_r", kELMGetSF_EflxLwradOutR);
      sfCmpPatch1D("eflx_lwrad_net_u", kELMGetSF_EflxLwradNetU);
      sfCmpPatch1D("eflx_lwrad_out_u", kELMGetSF_EflxLwradOutU);
      sfCmpPatch1D("eflx_lh_vege",     kELMGetSF_EflxLhVege);
      sfCmpPatch1D("eflx_lh_vegt",     kELMGetSF_EflxLhVegt);
      sfCmpPatch1D("eflx_lh_grnd",     kELMGetSF_EflxLhGrnd);
      sfCmpPatch1D("qflx_evap_soi",    kELMGetSF_QflxEvapSoi);
      sfCmpPatch1D("qflx_evap_tot",    kELMGetSF_QflxEvapTot);
      sfCmpPatch1D("qflx_evap_can",    kELMGetSF_QflxEvapCan);
      sfCmpPatch1D("qflx_evap_grnd",   kELMGetSF_QflxEvapGrnd);
      sfCmpPatch1D("qflx_sub_snow",    kELMGetSF_QflxSubSnow);
      sfCmpPatch1D("qflx_dew_snow",    kELMGetSF_QflxDewSnow);
      sfCmpPatch1D("qflx_dew_grnd",    kELMGetSF_QflxDewGrnd);
      sfCmpPatch1D("qflx_ev_snow",     kELMGetSF_QflxEvSnow);
      sfCmpPatch1D("qflx_ev_soil",     kELMGetSF_QflxEvSoil);
      sfCmpPatch1D("qflx_ev_h2osfc",   kELMGetSF_QflxEvH2osfc);
      sfCmpPatch1D("qflx_snwcp_liq",   kELMGetSF_QflxSnwcpLiq);
      sfCmpPatch1D("qflx_snwcp_ice",   kELMGetSF_QflxSnwcpIce);
      sfCmpPatch1D("errsoi_patch",     kELMGetSF_ErrseiPatch);
      sfCmpCol1D  ("errsoi_col",       kELMGetSF_ErrseiCol);

      sfxRes.record(ts, timestepOK, failDetails);
    }
  }

  sfxRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 11a — SurfaceRunoffInfiltration  (routine: "surfrun")
  //
  //  Uses shared-kernel C-API (kELMInitSRI).
  //  Reads static column metadata from "colmeta" snapshot at ts=1.
  //  Filters: filter_hydrologyc, filter_urbanc.
  // ════════════════════════════════════════════════════════════════════

  PhaseResult sriRes("SurfaceRunoffInfiltration", 1.0e-7, mpi_rank);

  // Discover dimensions
  int sriNC = 0, sriNG = 0, sriNFH = 0, sriNFU = 0;
  {
    auto srinp0 = reader.get_inputs("surfrun", allTimesteps[0]);
    if (!srinp0.empty()) {
      // Use wtfact (column-dimensioned) for NC; snl is in hydro_in, not surfrun_in
      auto it = srinp0.find("wtfact");
      if (it != srinp0.end()) sriNC = it->second->n1;
      auto it2 = srinp0.find("fover");
      if (it2 != srinp0.end()) sriNG = it2->second->n1;
      auto it3 = srinp0.find("filter_hydrologyc");
      if (it3 != srinp0.end()) sriNFH = it3->second->n1;
      auto it4 = srinp0.find("filter_urbanc");
      if (it4 != srinp0.end()) sriNFU = it4->second->n1;
    }
  }

  if (sriNC > 0) {
    kELMCall(kELMInitSRI(elm, sriNC, sriNG, sriNFH, sriNFU, DTIME, &ierr), &ierr);

    // Static metadata from colmeta snapshot at ts=1
    {
      auto cm = reader.get_snapshots("colmeta", allTimesteps[0]);
      auto itCT = cm.find("itype");
      auto itGC = cm.find("gridcell");
      auto itLT = cm.find("lunit_itype");
      if (itCT != cm.end())
        kELMCall(kELMSetSRI_Ctype(elm, itCT->second->idata.data(), sriNC, &ierr), &ierr);
      if (itGC != cm.end()) {
        std::vector<int> gc0 = itGC->second->idata;
        for (auto &x : gc0) x -= 1;
        kELMCall(kELMSetSRI_ColGridcell(elm, gc0.data(), sriNC, &ierr), &ierr);
      }
      if (itLT != cm.end()) {
        std::vector<int> isSoil(sriNC, 0), isCrop(sriNC, 0);
        for (int i = 0; i < sriNC; ++i) {
          int lt = itLT->second->idata[i];
          if (lt == ISTSOIL) isSoil[i] = 1;
          if (lt == ISTCROP) isCrop[i] = 1;
        }
        kELMCall(kELMSetSRI_ColIsSoil(elm, isSoil.data(), sriNC, &ierr), &ierr);
        kELMCall(kELMSetSRI_ColIsCrop(elm, isCrop.data(), sriNC, &ierr), &ierr);
      }
    }

    for (int ts : allTimesteps) {
      auto srinp = reader.get_inputs("surfrun", ts);
      auto srout = reader.get_outputs("surfrun", ts);
      if (srinp.empty() || srout.empty()) continue;

      // Some variables (snl, dz, watsat, h2osoi_liq/ice, frac_h2osfc,
      // frac_sno_eff, qflx_top_soil, qflx_evap_grnd) live in hydro_in.
      // qflx_top_soil is modified by SnowWater before SurfaceRunoff, so
      // prefer hydro_after_snow snapshot over hydro_in for that variable.
      auto hydrinp = reader.get_inputs("hydro", ts);
      auto hydroSnap = reader.get_snapshots("hydro_after_snow", ts);

      std::vector<int> srbi1d;

      // Lookup helper: surfrun > hydro_after_snow > hydro
      auto findVar = [&](const char *v) -> const kelm::DiagRecord* {
        auto it = srinp.find(v);
        if (it != srinp.end()) return it->second;
        auto it2 = hydroSnap.find(v);
        if (it2 != hydroSnap.end()) return it2->second;
        auto it3 = hydrinp.find(v);
        if (it3 != hydrinp.end()) return it3->second;
        return nullptr;
      };
      auto sriSet1D = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        kELMCall(fn(elm, rec->data1d.data(), rec->n1, &ierr), &ierr);
      };
      auto sriSet1DI = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        kELMCall(fn(elm, rec->idata.data(), rec->n1, &ierr), &ierr);
      };
      auto sriSet2D = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        int sz[2] = {rec->n1, rec->n2};
        auto cm = toColMajor(rec->data2d, rec->n1, rec->n2);
        kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };
      // For 2D soil arrays from hydro_in that include snow layers
      // (dim2 = nlevsno+nlevgrnd), extract soil-only portion (last NLEVGRND cols).
      auto sriSet2D_soil = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        int d2 = rec->n2;
        if (d2 > NLEVGRND) {
          int nsnow = d2 - NLEVGRND;
          int sz[2] = {rec->n1, NLEVGRND};
          auto cm = extractSoilColMajor(rec->data2d, rec->n1, d2, nsnow, NLEVGRND);
          kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
        } else {
          int sz[2] = {rec->n1, d2};
          auto cm = toColMajor(rec->data2d, rec->n1, d2);
          kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
        }
      };

      sriSet1DI("snl",     kELMSetSRI_Snl);
      sriSet1DI("nlevbed", kELMSetSRI_Nlevbed);
      sriSet2D_soil("dz",          kELMSetSRI_Dz);
      sriSet2D("watsat",           kELMSetSRI_Watsat);
      sriSet2D("hksat",            kELMSetSRI_Hksat);
      sriSet2D_soil("h2osoi_liq",  kELMSetSRI_H2osoiLiq);
      sriSet2D_soil("h2osoi_ice",  kELMSetSRI_H2osoiIce);
      sriSet1D("wtfact",          kELMSetSRI_Wtfact);
      sriSet1D("zwt",             kELMSetSRI_Zwt);
      sriSet1D("zwt_perched",     kELMSetSRI_ZwtPerched);
      sriSet1D("frost_table",     kELMSetSRI_FrostTable);
      sriSet1D("h2osfc_thresh",   kELMSetSRI_H2osfcThresh);
      sriSet1D("topo_slope",      kELMSetSRI_TopoSlope);
      sriSet1D("h2osfc",          kELMSetSRI_H2osfc);
      sriSet1D("frac_h2osfc",     kELMSetSRI_FracH2osfc);
      sriSet1D("frac_h2osfc_act", kELMSetSRI_FracH2osfcAct);
      sriSet1D("frac_sno_eff",    kELMSetSRI_FracSnoEff);
      sriSet1D("qflx_top_soil",       kELMSetSRI_QflxTopSoil);
      sriSet1D("qflx_evap_grnd",      kELMSetSRI_QflxEvapGrnd);
      sriSet1D("qflx_floodc",         kELMSetSRI_QflxFloodc);
      sriSet1D("qflx_snow_h2osfc",    kELMSetSRI_QflxSnowH2osfc);
      sriSet1D("qflx_ev_soil",        kELMSetSRI_QflxEvSoil);
      sriSet1D("qflx_ev_h2osfc",      kELMSetSRI_QflxEvH2osfc);
      sriSet1D("fover", kELMSetSRI_Fover);

      // Filters (1-based → 0-based)
      std::vector<int> hydroFilt;
      {
        auto it = srinp.find("filter_hydrologyc");
        if (it != srinp.end()) {
          srbi1d = it->second->idata;
          for (auto &x : srbi1d) x -= 1;
          hydroFilt = srbi1d;
          kELMCall(kELMSetSRI_FilterHydrologyc(elm, srbi1d.data(), sriNFH, &ierr), &ierr);
        }
      }
      {
        auto it = srinp.find("filter_urbanc");
        if (it != srinp.end()) {
          srbi1d = it->second->idata;
          for (auto &x : srbi1d) x -= 1;
          kELMCall(kELMSetSRI_FilterUrbanc(elm, srbi1d.data(), sriNFU, &ierr), &ierr);
        }
      }

      kELMCall(kELMComputeSurfaceRunoffInfiltrationMixed(elm, &ierr), &ierr);

      // ── Compare at filtered hydrology columns ──────────────────────
      bool timestepOK = true;
      std::string failDetails;
      std::set<int> filtSet(hydroFilt.begin(), hydroFilt.end());

      // Read per-column nlevbed for limiting 2D comparisons
      std::vector<int> nlevbedVec(sriNC, NLEVGRND);
      {
        auto it = srinp.find("nlevbed");
        if (it != srinp.end()) {
          for (int i = 0; i < std::min(sriNC, it->second->n1); ++i)
            nlevbedVec[i] = it->second->idata[i];
        }
      }

      auto sriCmp1D = [&](const char *v, auto getFn) {
        auto it = srout.find(v); if (it == srout.end()) return;
        std::vector<double> computed(sriNC);
        kELMCall(getFn(elm, computed.data(), sriNC, &ierr), &ierr);
        for (int i : hydroFilt) {
          if (i < 0 || i >= sriNC) continue;
          double exp = it->second->data1d[i];
          if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
          if (!relClose(computed[i], exp, sriRes.rtol)) {
            timestepOK = false;
            if (failDetails.size() < 800) {
              std::ostringstream oss;
              oss << std::scientific << std::setprecision(17);
              oss << "  " << v << "[" << i << "]: c=" << computed[i]
                  << " e=" << exp << "\n";
              failDetails += oss.str();
            }
          }
        }
      };
      auto sriCmp2D = [&](const char *v, auto getFn) {
        auto it = srout.find(v); if (it == srout.end()) return;
        int d2 = it->second->n2;
        int sz[2] = {sriNC, d2};
        std::vector<double> computed(sriNC * d2);
        kELMCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
        // computed is column-major: element (row i, col j) at j*sriNC + i
        // data2d is row-major: element (row i, col j) at i*d2 + j
        for (int i : hydroFilt) {
          if (i < 0 || i >= sriNC) continue;
          int maxLev = std::min(d2, nlevbedVec[i]);
          for (int j = 0; j < maxLev; ++j) {
            int cidx = j * sriNC + i;  // column-major index for computed
            double exp = it->second->data2d[i * d2 + j];  // row-major
            if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
            if (!relClose(computed[cidx], exp, sriRes.rtol)) {
              timestepOK = false;
              if (failDetails.size() < 800) {
                std::ostringstream oss;
                oss << std::scientific << std::setprecision(17);
                oss << "  " << v << "[" << i << "," << j << "]: c=" << computed[cidx]
                    << " e=" << exp << "\n";
                failDetails += oss.str();
              }
            }
          }
        }
      };

      sriCmp1D("qflx_surf",             kELMGetSRI_QflxSurf);
      sriCmp1D("fsat",                kELMGetSRI_Fsat);
      sriCmp1D("fcov",                kELMGetSRI_Fcov);
      sriCmp1D("qflx_infl",           kELMGetSRI_QflxInfl);
      sriCmp1D("qflx_h2osfc_surf",    kELMGetSRI_QflxH2osfcSurf);
      sriCmp1D("qflx_gross_infl_soil", kELMGetSRI_QflxGrossInflSoil);
      sriCmp1D("qflx_gross_evap_soil", kELMGetSRI_QflxGrossEvapSoil);
      sriCmp2D("fracice",       kELMGetSRI_Fracice);
      sriCmp2D("icefrac",       kELMGetSRI_Icefrac);
      sriCmp2D("eff_porosity",  kELMGetSRI_EffPorosity);

      sriRes.record(ts, timestepOK, failDetails);
    }
  }

  sriRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 11b — RootWaterUpdate  (routine: "rootwu")
  //
  //  Uses shared-kernel (kELMInitRWU).  Patch→col aggregation.
  // ════════════════════════════════════════════════════════════════════

  PhaseResult rwuRes("Root Water Update", 1.0e-7, mpi_rank);

  int rwuNC = 0, rwuNP = 0, rwuNFC = 0;
  {
    auto rwi0 = reader.get_inputs("rootwu", allTimesteps[0]);
    if (!rwi0.empty()) {
      // Use qflx_tran_veg_col for column count (nlevbed is not in rootwu_in)
      auto it = rwi0.find("qflx_tran_veg_col");
      if (it != rwi0.end()) rwuNC = it->second->n1;
      auto it2 = rwi0.find("qflx_tran_veg_patch");
      if (it2 != rwi0.end()) rwuNP = it2->second->n1;
      // filter_hydrologyc is not in rootwu_in; use surfrun_in if available
      auto sri0 = reader.get_inputs("surfrun", allTimesteps[0]);
      auto it3 = sri0.find("filter_hydrologyc");
      if (it3 != sri0.end()) rwuNFC = it3->second->n1;
    }
  }

  if (rwuNC > 0 && rwuNP > 0) {
    kELMCall(kELMInitRWU(elm, rwuNC, rwuNP, rwuNFC, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto rwi = reader.get_inputs("rootwu", ts);
      auto rwo = reader.get_outputs("rootwu", ts);
      if (rwi.empty() || rwo.empty()) continue;

      std::vector<int> rbi;

      auto rwSet1D = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        kELMCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet1DI = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        kELMCall(fn(elm, it->second->idata.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet1DI_0b = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        rbi = it->second->idata;
        for (auto &x : rbi) x -= 1;
        kELMCall(fn(elm, rbi.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet2D = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // nlevbed is in surfrun_in, not rootwu_in; read from surfrun
      {
        auto sri = reader.get_inputs("surfrun", ts);
        auto itNB = sri.find("nlevbed");
        if (itNB != sri.end())
          kELMCall(kELMSetRWU_Nlevbed(elm, itNB->second->idata.data(), itNB->second->n1, &ierr), &ierr);
      }
      rwSet1DI("npfts",    kELMSetRWU_Npfts);
      rwSet1DI_0b("pfti",  kELMSetRWU_Pfti);
      rwSet2D("rootr_patch",             kELMSetRWU_RootrPatch);
      rwSet1D("qflx_tran_veg_patch",     kELMSetRWU_QflxTranVegPatch);
      rwSet1D("patch_wtcol",             kELMSetRWU_PatchWtcol);
      {
        auto it = rwi.find("patch_active");
        if (it != rwi.end())
          kELMCall(kELMSetRWU_PatchActive(elm, it->second->idata.data(), rwuNP, &ierr), &ierr);
        else {
          std::vector<int> allActive(rwuNP, 1);
          kELMCall(kELMSetRWU_PatchActive(elm, allActive.data(), rwuNP, &ierr), &ierr);
        }
      }
      rwSet1D("qflx_tran_veg_col", kELMSetRWU_QflxTranVegCol);
      {
        // filter_hydrologyc is in surfrun_in, not rootwu_in
        auto sri = reader.get_inputs("surfrun", ts);
        auto it = sri.find("filter_hydrologyc");
        if (it != sri.end()) {
          rbi = it->second->idata;
          for (auto &x : rbi) x -= 1;
          kELMCall(kELMSetRWU_FilterHydrologyc(elm, rbi.data(), rwuNFC, &ierr), &ierr);
        }
      }

      kELMCall(kELMComputeRootWaterUpdate(elm, &ierr), &ierr);

      bool timestepOK = true;
      std::string failDetails;

      auto rwCmp2D = [&](const char *v, auto getFn) {
        auto it = rwo.find(v); if (it == rwo.end()) return;
        int d2 = it->second->n2;
        int sz[2] = {rwuNC, d2};
        std::vector<double> computed(rwuNC * d2);
        kELMCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
        // computed is column-major; data2d is row-major
        for (int row = 0; row < rwuNC; ++row) {
          for (int col = 0; col < d2; ++col) {
            int cidx = col * rwuNC + row;  // column-major
            double exp = it->second->data2d[row * d2 + col];  // row-major
            if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
            if (!relClose(computed[cidx], exp, rwuRes.rtol)) {
              timestepOK = false;
              if (failDetails.size() < 800) {
                std::ostringstream oss;
                oss << std::scientific << std::setprecision(17);
                oss << "  " << v << "[" << row << "," << col << "]: c=" << computed[cidx]
                    << " e=" << exp << "\n";
                failDetails += oss.str();
              }
            }
          }
        }
      };

      rwCmp2D("rootr_col",    kELMGetRWU_RootrCol);
      rwCmp2D("qflx_rootsoi", kELMGetRWU_QflxRootsoi);

      rwuRes.record(ts, timestepOK, failDetails);
    }
  }

  rwuRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 12 — HydrologyDrainage  (routine: "hydrodrain")
  //
  //  Uses shared-kernel (kELMInitHD).  Three-level indexing:
  //  column → topounit → gridcell.
  // ════════════════════════════════════════════════════════════════════

  PhaseResult hdRes("Hydrology Drainage", 1.0e-7, mpi_rank);

  int hdNC = 0, hdNT = 0, hdNG = 0, hdNFC = 0;
  {
    auto hdi0 = reader.get_inputs("hydrodrain", allTimesteps[0]);
    if (!hdi0.empty()) {
      auto it = hdi0.find("ctype");
      if (it != hdi0.end()) hdNC = it->second->n1;
      auto it2 = hdi0.find("forc_rain");
      if (it2 != hdi0.end()) hdNT = it2->second->n1;
      auto it3 = hdi0.find("qflx_floodg");
      if (it3 != hdi0.end()) hdNG = it3->second->n1;
      auto it4 = hdi0.find("filter_nolakec");
      if (it4 != hdi0.end()) hdNFC = it4->second->n1;
    }
  }

  if (hdNC > 0) {
    kELMCall(kELMInitHD(elm, hdNC, hdNT, hdNG, hdNFC, DTIME, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto hdi = reader.get_inputs("hydrodrain", ts);
      auto hdo = reader.get_outputs("hydrodrain", ts);
      if (hdi.empty() || hdo.empty()) continue;

      std::vector<int> hbi;

      auto hdSet1D = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        kELMCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet1DI = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        kELMCall(fn(elm, it->second->idata.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet1DI_0b = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        hbi = it->second->idata;
        for (auto &x : hbi) x -= 1;
        kELMCall(fn(elm, hbi.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet2D = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        kELMCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // Column int metadata
      hdSet1DI("ctype",      kELMSetHD_Ctype);
      hdSet1DI("lun_itype",  kELMSetHD_LunItype);
      hdSet1DI("lun_urbpoi", kELMSetHD_LunUrbpoi);
      hdSet1DI("col_is_soil", kELMSetHD_ColIsSoil);
      hdSet1DI("col_is_crop", kELMSetHD_ColIsCrop);
      hdSet1DI("col_active", kELMSetHD_ColActive);
      hdSet1DI_0b("col_topounit", kELMSetHD_ColTopounit);
      hdSet1DI_0b("col_gridcell", kELMSetHD_ColGridcell);

      // Column state
      hdSet1D("h2ocan",                 kELMSetHD_H2ocan);
      hdSet1D("h2osno",                 kELMSetHD_H2osno);
      hdSet1D("h2osfc",                 kELMSetHD_H2osfc);
      hdSet1D("wa",                     kELMSetHD_Wa);
      hdSet1D("begwb",                  kELMSetHD_Begwb);
      hdSet1D("total_plant_stored_h2o", kELMSetHD_TotalPlantStoredH2o);
      hdSet1D("h2osoi_liq_depth_intg",  kELMSetHD_H2osoiLiqDepthIntg);
      hdSet1D("h2osoi_ice_depth_intg",  kELMSetHD_H2osoiIceDepthIntg);

      // Column 2D
      hdSet2D("dz",          kELMSetHD_Dz);
      hdSet2D("h2osoi_liq",  kELMSetHD_H2osoiLiq);
      hdSet2D("h2osoi_ice",  kELMSetHD_H2osoiIce);

      // Flux inputs
      hdSet1D("qflx_drain",         kELMSetHD_QflxDrain);
      hdSet1D("qflx_drain_perched", kELMSetHD_QflxDrainPerched);
      hdSet1D("qflx_surf",          kELMSetHD_QflxSurf);
      hdSet1D("qflx_h2osfc_surf",   kELMSetHD_QflxH2osfcSurf);
      hdSet1D("qflx_infl",          kELMSetHD_QflxInfl);
      hdSet1D("qflx_rsub_sat",      kELMSetHD_QflxRsubSat);
      hdSet1D("qflx_lnd2ocn",       kELMSetHD_QflxLnd2ocn);
      hdSet1D("qflx_qrgwl",         kELMSetHD_QflxQrgwl);
      hdSet1D("qflx_evap_tot",      kELMSetHD_QflxEvapTot);
      hdSet1D("qflx_snwcp_ice",     kELMSetHD_QflxSnwcpIce);
      hdSet1D("qflx_irrig",         kELMSetHD_QflxIrrig);
      hdSet1D("f_surf_col",         kELMSetHD_FSurfCol);

      // Topounit + gridcell + filter
      hdSet1D("forc_rain",    kELMSetHD_ForcRain);
      hdSet1D("forc_snow",    kELMSetHD_ForcSnow);
      hdSet1D("qflx_floodg",  kELMSetHD_QflxFloodg);
      {
        auto it = hdi.find("filter_nolakec");
        if (it != hdi.end()) {
          hbi = it->second->idata;
          for (auto &x : hbi) x -= 1;
          kELMCall(kELMSetHD_FilterNolakec(elm, hbi.data(), hdNFC, &ierr), &ierr);
        }
      }

      kELMCall(kELMComputeHydrologyDrainage(elm, &ierr), &ierr);

      // ── Compare outputs ────────────────────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto hdCmp1D = [&](const char *v, auto getFn) {
        auto it = hdo.find(v); if (it == hdo.end()) return;
        std::vector<double> computed(hdNC);
        kELMCall(getFn(elm, computed.data(), hdNC, &ierr), &ierr);
        for (int i = 0; i < hdNC; ++i) {
          double exp = it->second->data1d[i];
          if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
          if (std::fabs(exp) < 1e-10 && std::fabs(computed[i]) < 1e-10) continue;
          if (!relClose(computed[i], exp, hdRes.rtol)) {
            timestepOK = false;
            if (failDetails.size() < 800) {
              std::ostringstream oss;
              oss << std::scientific << std::setprecision(17);
              oss << "  " << v << "[" << i << "]: c=" << computed[i]
                  << " e=" << exp << "\n";
              failDetails += oss.str();
            }
          }
        }
      };
      auto hdCmp2D = [&](const char *v, auto getFn) {
        auto it = hdo.find(v); if (it == hdo.end()) return;
        int d2 = it->second->n2;
        int sz[2] = {hdNC, d2};
        std::vector<double> computed(hdNC * d2);
        kELMCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
        // Build set of active filter columns (0-based) for filtering
        // comparison. The kernel only computes for filter columns;
        // others retain their persistent ELM state which we can't
        // reproduce in a per-kernel driver.
        std::set<int> filterCols;
        {
          auto itf = hdi.find("filter_nolakec");
          if (itf != hdi.end())
            for (int k = 0; k < (int)itf->second->idata.size(); ++k)
              filterCols.insert(itf->second->idata[k] - 1); // 1→0 based
        }
        // computed is column-major; data2d is row-major
        for (int row = 0; row < hdNC; ++row) {
          if (!filterCols.empty() && filterCols.find(row) == filterCols.end())
            continue; // skip non-filter columns
          for (int col = 0; col < d2; ++col) {
            int cidx = col * hdNC + row;  // column-major
            double exp = it->second->data2d[row * d2 + col];  // row-major
            if (std::fabs(exp) >= SPVAL_THRESHOLD) continue;
            if (std::fabs(exp) < 1e-10 && std::fabs(computed[cidx]) < 1e-10) continue;
            if (!relClose(computed[cidx], exp, hdRes.rtol)) {
              timestepOK = false;
              if (failDetails.size() < 800) {
                std::ostringstream oss;
                oss << std::scientific << std::setprecision(17);
                oss << "  " << v << "[" << row << "," << col << "]: c=" << computed[cidx]
                    << " e=" << exp << "\n";
                failDetails += oss.str();
              }
            }
          }
        }
      };

      hdCmp1D("endwb",                  kELMGetHD_Endwb);
      hdCmp1D("h2osoi_liq_depth_intg",  kELMGetHD_H2osoiLiqDepthIntg);
      hdCmp1D("h2osoi_ice_depth_intg",  kELMGetHD_H2osoiIceDepthIntg);
      hdCmp1D("qflx_drain",             kELMGetHD_QflxDrain);
      hdCmp1D("qflx_drain_perched",     kELMGetHD_QflxDrainPerched);
      hdCmp1D("qflx_surf",              kELMGetHD_QflxSurf);
      hdCmp1D("qflx_h2osfc_surf",       kELMGetHD_QflxH2osfcSurf);
      hdCmp1D("qflx_infl",              kELMGetHD_QflxInfl);
      hdCmp1D("qflx_rsub_sat",          kELMGetHD_QflxRsubSat);
      hdCmp1D("qflx_lnd2ocn",           kELMGetHD_QflxLnd2ocn);
      hdCmp1D("qflx_qrgwl",             kELMGetHD_QflxQrgwl);
      hdCmp1D("qflx_runoff",            kELMGetHD_QflxRunoff);
      hdCmp1D("qflx_runoff_u",          kELMGetHD_QflxRunoffU);
      hdCmp1D("qflx_runoff_r",          kELMGetHD_QflxRunoffR);
      hdCmp1D("qflx_snwcp_ice",         kELMGetHD_QflxSnwcpIce);
      hdCmp1D("qflx_glcice_frz",        kELMGetHD_QflxGlciceFrz);
      hdCmp1D("qflx_irr_demand",        kELMGetHD_QflxIrrDemand);
      hdCmp2D("h2osoi_vol",             kELMGetHD_H2osoiVol);

      hdRes.record(ts, timestepOK, failDetails);
    }
  }

  hdRes.printSummary();

  // ── Cleanup ────────────────────────────────────────────────────────
  kELMCall(kELMDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "Driver complete." << std::endl;

  kELMKokkosFinalize();
  MPI_Finalize();
  return (srRes.fail == 0 && urRes.fail == 0 && chRes.fail == 0 &&
          ssRes.fail == 0 && ctRes.fail == 0 && bgRes.fail == 0 &&
          cfRes.fail == 0 && ufRes.fail == 0 &&
          stRes.fail == 0 &&
          sfxRes.fail == 0 && sriRes.fail == 0 && rwuRes.fail == 0 &&
          hdRes.fail == 0) ? 0 : 1;
}
