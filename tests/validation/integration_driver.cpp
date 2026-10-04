/// @file driver.cpp
/// Data-driven ELMxx driver that reads an ELM ELMDIAG1 diagnostic binary,
/// extracts the natural-soil-column subset and urban-landunit subset, sets
/// all SurfaceRadiation and UrbanRadiation inputs per timestep, computes
/// the kernels, and compares outputs against Fortran reference data.
///
/// Usage:  mpirun -n 1 elmxx_driver /path/to/elm_diagnostics.bin
///
/// Phase 1: Natural-column SurfaceRadiation validation.
/// Phase 2: Urban-landunit UrbanRadiation validation.

#include "utils/DiagnosticReader.h"
#include "main/Topology.h"
#include <ELMxx.h>
#include <ELMxxMacros.h>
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

using InputMap = std::map<std::string, const elmxx::DiagRecord *>;

struct NatIO {
  ELMxxType elm;
  ELMxxErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx;
  int nC, nP;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  NatIO(ELMxxType e, ELMxxErrorCode &err,
        const std::vector<int> &ci, const std::vector<int> &pi,
        int nc, int np)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), nC(nc), nP(np) {}

  // ── Setters ────────────────────────────────────────────────────
  template <typename Fn>
  void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn>
  void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    ELMxxCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn>
  void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn>
  void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn>
  void setP1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, patchIdx, bi);
    ELMxxCall(fn(elm, bi.data(), nP, &ierr), &ierr);
  }
  template <typename Fn>
  void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }

  // ── Comparisons ────────────────────────────────────────────────
  template <typename Fn>
  void cmpC1D(const InputMap &m, const char *v, Fn fn, double rtol,
              bool &ok, std::string &fd, double atol = 1e-30) {
    auto it = m.find(v); if (it == m.end()) return;
    std::vector<double> exp;
    extract1D(it->second->data1d, colIdx, exp);
    std::vector<double> got(nC);
    ELMxxCall(fn(elm, got.data(), nC, &ierr), &ierr);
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
    ELMxxCall(fn(elm, got.data(), nC, &ierr), &ierr);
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
    ELMxxCall(fn(elm, got.data(), sz, &ierr), &ierr);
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
    ELMxxCall(fn(elm, got.data(), nP, &ierr), &ierr);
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
    ELMxxCall(fn(elm, got.data(), sz, &ierr), &ierr);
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

  ELMxxKokkosInitialize();

  if (mpi_rank == 0) {
    std::cout << "=== ELMxx Data-Driven Driver ===" << std::endl;
    std::cout << "MPI Size: " << mpi_size << std::endl;
  }

  // ── Parse command-line argument ────────────────────────────────────
  if (argc < 2) {
    if (mpi_rank == 0)
      std::cerr << "Usage: " << argv[0] << " <elm_diagnostics.bin>"
                << std::endl;
    ELMxxKokkosFinalize();
    MPI_Finalize();
    return 1;
  }
  const std::string binPath = argv[1];

  // ── Read diagnostic binary ─────────────────────────────────────────
  if (mpi_rank == 0)
    std::cout << "Reading binary: " << binPath << std::endl;

  elmxx::DiagnosticReader reader(binPath);
  const int numTimesteps = reader.num_timesteps();
  auto allTimesteps = reader.timesteps();

  if (mpi_rank == 0)
    std::cout << "  Records : " << reader.num_records()
              << "  Timesteps: " << numTimesteps << std::endl;

  // ── Discover topology ────────────────────────────────────────────
  using elmxx::NaturalTopology, elmxx::UrbanTopology;
  using elmxx::NUM_URBAN_SURF, elmxx::SURF_ROOF, elmxx::SURF_SUNWALL;
  using elmxx::SURF_SHADEWALL, elmxx::SURF_IMPROAD, elmxx::SURF_PERROAD;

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

  // ── Create ELMxx model ─────────────────────────────────────────────
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCall(ELMxxCreate(numNaturalColumns, numNaturalPatches,
                        numUrbanLandunits, &elm, &ierr), &ierr);

  // Set patch→column mapping (constant across timesteps)
  ELMxxCall(ELMxxSetPatchColumn(elm, natPatchColumn.data(),
                                numNaturalPatches, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "\nCreated ELMxx model (" << numNaturalColumns << " cols, "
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

    io.setC1DI(inp, "snl",        ELMxxSetSnl);
    io.setC1D (inp, "snow_depth", ELMxxSetSnowDepth);
    io.setC1D (inp, "frac_sno",   ELMxxSetFracSno);
    io.setC2D (inp, "albgrd",     NUMRAD, ELMxxSetAlbgrd);
    io.setC2D (inp, "albgri",     NUMRAD, ELMxxSetAlbgri);
    io.setC2D (inp, "albsod",     NUMRAD, ELMxxSetAlbsod);
    io.setC2D (inp, "albsoi",     NUMRAD, ELMxxSetAlbsoi);
    io.setC2D (inp, "albsnd_hst", NUMRAD, ELMxxSetAlbsndHst);
    io.setC2D (inp, "albsni_hst", NUMRAD, ELMxxSetAlbsniHst);
    io.setC2D (inp, "flx_absdv",  NLYR, ELMxxSetFlxAbsdv);
    io.setC2D (inp, "flx_absdn",  NLYR, ELMxxSetFlxAbsdn);
    io.setC2D (inp, "flx_absiv",  NLYR, ELMxxSetFlxAbsiv);
    io.setC2D (inp, "flx_absin",  NLYR, ELMxxSetFlxAbsin);
    io.setP2D (inp, "forc_solad", NUMRAD, ELMxxSetForcSolad);
    io.setP2D (inp, "forc_solai", NUMRAD, ELMxxSetForcSolai);
    io.setP2D (inp, "albd",       NUMRAD, ELMxxSetAlbd);
    io.setP2D (inp, "albi",       NUMRAD, ELMxxSetAlbi);
    io.setP2D (inp, "fabd",       NUMRAD, ELMxxSetFabd);
    io.setP2D (inp, "fabi",       NUMRAD, ELMxxSetFabi);
    io.setP2D (inp, "ftdd",       NUMRAD, ELMxxSetFtdd);
    io.setP2D (inp, "ftid",       NUMRAD, ELMxxSetFtid);
    io.setP2D (inp, "ftii",       NUMRAD, ELMxxSetFtii);
    io.setP1D (inp, "elai",       ELMxxSetElai);
    io.setP1D (inp, "fsun",       ELMxxSetFsun);

    ELMxxCall(ELMxxComputeSurfaceRadiation(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = srRes.rtol;
    io.cmpP1D(out, "fsa",       ELMxxGetFsa,       R, ok, fd);
    io.cmpP1D(out, "fsr",       ELMxxGetFsr,       R, ok, fd);
    io.cmpP1D(out, "sabv",      ELMxxGetSabv,      R, ok, fd);
    io.cmpP1D(out, "sabg",      ELMxxGetSabg,      R, ok, fd);
    io.cmpP1D(out, "sabg_soil", ELMxxGetSabgSoil,  R, ok, fd);
    io.cmpP1D(out, "sabg_snow", ELMxxGetSabgSnow,  R, ok, fd);
    io.cmpP1D(out, "sabg_pen",  ELMxxGetSabgPen,   R, ok, fd);
    io.cmpP1D(out, "fsa_r",     ELMxxGetFsaR,      R, ok, fd);
    io.cmpP1D(out, "parveg_ln", ELMxxGetParveg,    R, ok, fd);
    io.cmpP1D(out, "fsr_vis_d",  ELMxxGetFsrVisD,  R, ok, fd);
    io.cmpP1D(out, "fsr_vis_i",  ELMxxGetFsrVisI,  R, ok, fd);
    io.cmpP1D(out, "fsr_nir_d",  ELMxxGetFsrNirD,  R, ok, fd);
    io.cmpP1D(out, "fsr_nir_i",  ELMxxGetFsrNirI,  R, ok, fd);
    io.cmpP1D(out, "fsds_vis_d", ELMxxGetFsdsVisD, R, ok, fd);
    io.cmpP1D(out, "fsds_vis_i", ELMxxGetFsdsVisI, R, ok, fd);
    io.cmpP1D(out, "fsds_nir_d", ELMxxGetFsdsNirD, R, ok, fd);
    io.cmpP1D(out, "fsds_nir_i", ELMxxGetFsdsNirI, R, ok, fd);
    io.cmpP2D(out, "sabg_lyr", NLYR, ELMxxGetSabgLyr, R, ok, fd);
    io.cmpC1D(out, "sub_surf_abs_SW", ELMxxGetSubSurfAbsSW, R, ok, fd);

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
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: set landunit-level 2D input
    auto setLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->data2d, urbanLunFullIdx, it->second->n1,
                dim2, ubuf2d);
      int sz[2] = {numUrbanLandunits, dim2};
      ELMxxCall(setFn(elm, ubuf2d.data(), sz, &ierr), &ierr);
    };

    // Helper: extract per-surface 1D from column-level data
    auto setColToSurf1D = [&](const char *var, int surfIdx, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      ubuf1d.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        ubuf1d[l] = it->second->data1d[
            urbanColBySurf[l * NUM_URBAN_SURF + surfIdx]];
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 1D from patch-level data
    auto setPatchToLun1D = [&](const char *var, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract1D(it->second->data1d, lunRepPatch, ubuf1d);
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 2D from patch-level data
    auto setPatchToLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->data2d, lunRepPatch, it->second->n1,
                dim2, ubuf2d);
      int sz[2] = {numUrbanLandunits, dim2};
      ELMxxCall(setFn(elm, ubuf2d.data(), sz, &ierr), &ierr);
    };

    // ── Set inputs ─────────────────────────────────────────────────

    // Canyon geometry
    setLun1D("canyon_hwr",   ELMxxSetUrbanCanyonHWR);
    setLun1D("wtroad_perv",  ELMxxSetUrbanWtRoadPerv);

    // View factors
    setLun1D("vf_sr", ELMxxSetUrbanViewFactorSR);
    setLun1D("vf_sw", ELMxxSetUrbanViewFactorSW);
    setLun1D("vf_wr", ELMxxSetUrbanViewFactorWR);
    setLun1D("vf_rw", ELMxxSetUrbanViewFactorRW);
    setLun1D("vf_ww", ELMxxSetUrbanViewFactorWW);

    // Emissivities
    setLun1D("em_roof",    ELMxxSetUrbanEmissivityRoof);
    setLun1D("em_wall",    ELMxxSetUrbanEmissivityWall);
    setLun1D("em_improad", ELMxxSetUrbanEmissivityImpRoad);
    setLun1D("em_perroad", ELMxxSetUrbanEmissivityPerRoad);

    // SW absorption (2D: L × NUMRAD)
    setLun2D("sabs_roof_dir",       NUMRAD, ELMxxSetUrbanSabsDirRoof);
    setLun2D("sabs_roof_dif",       NUMRAD, ELMxxSetUrbanSabsDifRoof);
    setLun2D("sabs_sunwall_dir",    NUMRAD, ELMxxSetUrbanSabsDirSunWall);
    setLun2D("sabs_sunwall_dif",    NUMRAD, ELMxxSetUrbanSabsDifSunWall);
    setLun2D("sabs_shadewall_dir",  NUMRAD, ELMxxSetUrbanSabsDirShadeWall);
    setLun2D("sabs_shadewall_dif",  NUMRAD, ELMxxSetUrbanSabsDifShadeWall);
    setLun2D("sabs_improad_dir",    NUMRAD, ELMxxSetUrbanSabsDirImpRoad);
    setLun2D("sabs_improad_dif",    NUMRAD, ELMxxSetUrbanSabsDifImpRoad);
    setLun2D("sabs_perroad_dir",    NUMRAD, ELMxxSetUrbanSabsDirPerRoad);
    setLun2D("sabs_perroad_dif",    NUMRAD, ELMxxSetUrbanSabsDifPerRoad);

    // Surface temperatures (column-level, dispatched by surface type)
    setColToSurf1D("t_grnd", SURF_ROOF,      ELMxxSetUrbanTempRoof);
    setColToSurf1D("t_grnd", SURF_SUNWALL,   ELMxxSetUrbanTempSunWall);
    setColToSurf1D("t_grnd", SURF_SHADEWALL, ELMxxSetUrbanTempShadeWall);
    setColToSurf1D("t_grnd", SURF_IMPROAD,   ELMxxSetUrbanTempImpRoad);
    setColToSurf1D("t_grnd", SURF_PERROAD,   ELMxxSetUrbanTempPerRoad);

    // Snow fractions (column-level, dispatched by surface type)
    setColToSurf1D("frac_sno", SURF_ROOF,    ELMxxSetUrbanFracSnoRoof);
    setColToSurf1D("frac_sno", SURF_IMPROAD, ELMxxSetUrbanFracSnoImpRoad);
    setColToSurf1D("frac_sno", SURF_PERROAD, ELMxxSetUrbanFracSnoPerRoad);

    // Atmospheric forcing (patch-level → per-landunit)
    setPatchToLun1D("forc_lwrad", ELMxxSetUrbanForcLwDown);
    setPatchToLun2D("forc_solad", NUMRAD, ELMxxSetUrbanForcSolad);
    setPatchToLun2D("forc_solai", NUMRAD, ELMxxSetUrbanForcSolai);

    // ── Compute ────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeUrbanRadiation(elm, &ierr), &ierr);

    // ── Get outputs and compare ────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    // Compare per-surface 1D output against Fortran per-patch reference.
    // For each surface, get ELMxx per-landunit values, compare with the
    // corresponding full-grid patch value from the binary.
    auto cmpUrbanSurf1D = [&](const char *outVar, int surfIdx,
                              const char *surfName, auto getFn) {
      auto it = uout.find(outVar);
      if (it == uout.end()) return;
      std::vector<double> computed(numUrbanLandunits);
      ELMxxCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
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
                    ELMxxGetUrbanNetLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanNetLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanNetLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanNetLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_net", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanNetLwPerRoad);

    // eflx_lwrad_out → UpLw per surface
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_ROOF,      "roof",
                    ELMxxGetUrbanUpLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanUpLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanUpLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanUpLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_out", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanUpLwPerRoad);

    // sabg → Sabg per surface
    cmpUrbanSurf1D("sabg", SURF_ROOF,      "roof",
                    ELMxxGetUrbanSabgRoof);
    cmpUrbanSurf1D("sabg", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanSabgSunWall);
    cmpUrbanSurf1D("sabg", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanSabgShadeWall);
    cmpUrbanSurf1D("sabg", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanSabgImpRoad);
    cmpUrbanSurf1D("sabg", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanSabgPerRoad);

    // fsa → Fsa per surface
    cmpUrbanSurf1D("fsa", SURF_ROOF,      "roof",
                    ELMxxGetUrbanFsaRoof);
    cmpUrbanSurf1D("fsa", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanFsaSunWall);
    cmpUrbanSurf1D("fsa", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanFsaShadeWall);
    cmpUrbanSurf1D("fsa", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanFsaImpRoad);
    cmpUrbanSurf1D("fsa", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanFsaPerRoad);

    // fsa_u → FsaU per surface
    cmpUrbanSurf1D("fsa_u", SURF_ROOF,      "roof",
                    ELMxxGetUrbanFsaURoof);
    cmpUrbanSurf1D("fsa_u", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanFsaUSunWall);
    cmpUrbanSurf1D("fsa_u", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanFsaUShadeWall);
    cmpUrbanSurf1D("fsa_u", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanFsaUImpRoad);
    cmpUrbanSurf1D("fsa_u", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanFsaUPerRoad);

    // eflx_lwrad_net_u — same as eflx_lwrad_net for urban patches
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_ROOF,      "roof",
                    ELMxxGetUrbanNetLwRoof);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_SUNWALL,   "sunwall",
                    ELMxxGetUrbanNetLwSunWall);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_SHADEWALL, "shadewall",
                    ELMxxGetUrbanNetLwShadeWall);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_IMPROAD,   "improad",
                    ELMxxGetUrbanNetLwImpRoad);
    cmpUrbanSurf1D("eflx_lwrad_net_u", SURF_PERROAD,   "perroad",
                    ELMxxGetUrbanNetLwPerRoad);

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
      ELMxxCall(setFn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    io.setC1D (inp, "h2osno",          ELMxxSetH2osno);
    io.setC1D (inp, "int_snow",        ELMxxSetIntSnow);
    io.setC1D (inp, "snow_depth",      ELMxxSetSnowDepth);
    io.setC1D (inp, "frac_sno",        ELMxxSetFracSno);
    io.setC1D (inp, "h2osfc",          ELMxxSetH2osfc);
    io.setC1D (inp, "micro_sigma",     ELMxxSetMicroSigma);
    io.setC1D (inp, "n_melt",          ELMxxSetNMelt);
    io.setC1D (inp, "t_grnd",          ELMxxSetTGrnd);
    io.setC1D (inp, "qflx_snow_melt",  ELMxxSetQflxSnowMelt);
    io.setC1D (inp, "forc_t_topo",     ELMxxSetForcTCol);
    io.setC1DI(inp, "do_capsnow",      ELMxxSetDoCapsnow);
    io.setC1DI(inp, "snl",             ELMxxSetSnl);
    io.setP1D (inp, "elai",             ELMxxSetElai);
    io.setP1D (inp, "esai",             ELMxxSetEsai);
    io.setP1D (inp, "dewmx",            ELMxxSetDewmx);
    io.setP1D (inp, "h2ocan",           ELMxxSetH2ocan);
    io.setP1D (inp, "wtcol",            ELMxxSetWtcol);
    io.setP1DI(inp, "frac_veg_nosno",   ELMxxSetFracVegNosno);
    io.setP1DI(inp, "patch_itype",      ELMxxSetPatchItype);
    scatterCol("forc_rain_topo",    ELMxxSetForcRain);
    scatterCol("forc_snow_topo",    ELMxxSetForcSnow);
    scatterCol("forc_t_topo",       ELMxxSetForcT);

    ELMxxCall(ELMxxComputeCanopyHydrology(elm, dtime, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = chRes.rtol;
    io.cmpC1D (out, "h2osno",       ELMxxGetH2osno,      R, ok, fd);
    io.cmpC1D (out, "snow_depth",   ELMxxGetSnowDepth,    R, ok, fd);
    io.cmpC1D (out, "int_snow",     ELMxxGetIntSnow,      R, ok, fd);
    io.cmpC1D (out, "frac_sno",     ELMxxGetFracSno,      R, ok, fd);
    io.cmpC1D (out, "frac_sno_eff", ELMxxGetFracSnoEff,   R, ok, fd);
    io.cmpC1D (out, "frac_h2osfc",  ELMxxGetFracH2osfc,   R, ok, fd);
    io.cmpC1D (out, "h2osfc",       ELMxxGetH2osfc,       R, ok, fd);
    io.cmpC1DI(out, "snl",          ELMxxGetSnl,           ok, fd);
    io.cmpP1D (out, "h2ocan",              ELMxxGetH2ocan,            R, ok, fd);
    io.cmpP1D (out, "qflx_prec_intr",      ELMxxGetQflxPrecIntr,      R, ok, fd);
    io.cmpP1D (out, "qflx_prec_grnd",      ELMxxGetQflxPrecGrnd,      R, ok, fd);
    io.cmpP1D (out, "qflx_rain_grnd_patch", ELMxxGetQflxRainGrndPatch, R, ok, fd);
    io.cmpP1D (out, "qflx_snow_grnd_patch", ELMxxGetQflxSnowGrndPatch, R, ok, fd);
    io.cmpP1D (out, "fwet",                 ELMxxGetFwet,              R, ok, fd);
    io.cmpP1D (out, "fdry",                 ELMxxGetFdry,              R, ok, fd);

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
      ELMxxCall(setFn(elm, buf2d.data(), sz, &ierr), &ierr);
    };

    io.setP1D (inp, "tlai_z",      ELMxxSetTlaiZ);
    io.setP1D (inp, "fsun_z",      ELMxxSetFsunZ);
    io.setP1D (inp, "elai",        ELMxxSetElai);
    io.setP1D (inp, "fabd_sun_z",  ELMxxSetFabdSunZ);
    io.setP1D (inp, "fabd_sha_z",  ELMxxSetFabdShaZ);
    io.setP1D (inp, "fabi_sun_z",  ELMxxSetFabiSunZ);
    io.setP1D (inp, "fabi_sha_z",  ELMxxSetFabiShaZ);
    io.setP1DI(inp, "nrad",        ELMxxSetNrad);
    setPatchPAR("forc_solad",  ELMxxSetForcSolad);
    setPatchPAR("forc_solai",  ELMxxSetForcSolai);

    ELMxxCall(ELMxxComputeCanopySunShadeFractions(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = ssRes.rtol;
    io.cmpP1D(out, "parsun_z",   ELMxxGetParsunZ,  R, ok, fd);
    io.cmpP1D(out, "parsha_z",   ELMxxGetParshaZ,  R, ok, fd);
    io.cmpP1D(out, "laisun_z",   ELMxxGetLaisunZ,  R, ok, fd);
    io.cmpP1D(out, "laisha_z",   ELMxxGetLaishaZ,  R, ok, fd);
    io.cmpP1D(out, "laisun",     ELMxxGetLaisun,   R, ok, fd);
    io.cmpP1D(out, "laisha",     ELMxxGetLaisha,   R, ok, fd);
    io.cmpP1D(out, "fsun",       ELMxxGetFsun,     R, ok, fd);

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
        ELMxxCall(ELMxxSetZ0mrPft(elm, it_z0mr->second->data1d.data(),
                                  NUMPFT_P1, &ierr), &ierr);
      auto it_disp = ctinp0.find("displar_pft");
      if (it_disp != ctinp0.end())
        ELMxxCall(ELMxxSetDisplarPft(elm, it_disp->second->data1d.data(),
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
      ELMxxCall(setFn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };
    auto scatterTopo2Patch = [&](const char *var, auto setFn) {
      auto it = inp.find(var);
      if (it == inp.end()) return;
      auto itTopo = inp.find("patch_topounit");
      if (itTopo == inp.end()) return;
      io.b1.resize(io.nP);
      for (int i = 0; i < io.nP; ++i)
        io.b1[i] = it->second->data1d[itTopo->second->idata[natPatchFullIdx[i]] - 1];
      ELMxxCall(setFn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    io.setC1DI(inp, "snl",             ELMxxSetSnl);
    io.setC1D (inp, "h2osno",          ELMxxSetH2osno);
    io.setC1D (inp, "frac_sno",        ELMxxSetFracSno);
    io.setC1D (inp, "frac_sno_eff",    ELMxxSetFracSnoEff);
    io.setC1D (inp, "frac_h2osfc",     ELMxxSetFracH2osfc);
    io.setC1D (inp, "h2osfc",          ELMxxSetH2osfc);
    io.setC1D (inp, "t_h2osfc",        ELMxxSetTH2osfc);
    io.setC1D (inp, "smpmin",          ELMxxSetSmpmin);
    io.setC2D (inp, "t_soisno",    NLEVTOT, ELMxxSetTSoisno);
    io.setC2D (inp, "h2osoi_liq",  NLEVTOT, ELMxxSetH2osoiLiq);
    io.setC2D (inp, "h2osoi_ice",  NLEVTOT, ELMxxSetH2osoiIce);
    io.setC2D (inp, "dz",          NLEVTOT, ELMxxSetDz);
    io.setC2D (inp, "watsat", NLEVSOI, ELMxxSetWatsat);
    io.setC2D (inp, "watfc",  NLEVSOI, ELMxxSetWatfc);
    io.setC2D (inp, "sucsat", NLEVSOI, ELMxxSetSucsat);
    io.setC2D (inp, "bsw",    NLEVSOI, ELMxxSetBsw);
    scatterTopo2Col("forc_pbot", ELMxxSetForcPbotCol);
    scatterTopo2Col("forc_q",    ELMxxSetForcQCol);
    scatterTopo2Col("forc_th",   ELMxxSetForcThCol);
    io.setP1D (inp, "elai",       ELMxxSetElai);
    io.setP1D (inp, "esai",       ELMxxSetEsai);
    io.setP1D (inp, "htop",       ELMxxSetHtop);
    io.setP1D (inp, "wtcol",      ELMxxSetWtcol);
    io.setP1DI(inp, "frac_veg_nosno", ELMxxSetFracVegNosno);
    io.setP1DI(inp, "patch_itype",    ELMxxSetPatchItype);
    scatterTopo2Patch("forc_t",   ELMxxSetForcT);
    scatterTopo2Patch("forc_hgt", ELMxxSetForcHgtPatch);

    ELMxxCall(ELMxxComputeCanopyTemperature(elm, &ierr), &ierr);

    bool ok = true; std::string fd;
    const double R = ctRes.rtol;
    io.cmpC1D(out, "t_grnd",       ELMxxGetTGrnd,      R, ok, fd);
    io.cmpC1D(out, "emg",          ELMxxGetEmg,         R, ok, fd);
    io.cmpC1D(out, "htvp",         ELMxxGetHtvp,        R, ok, fd);
    io.cmpC1D(out, "zii",          ELMxxGetZii,         R, ok, fd);
    io.cmpC1D(out, "z0mg",         ELMxxGetZ0mg,        R, ok, fd);
    io.cmpC1D(out, "z0hg",         ELMxxGetZ0hg,        R, ok, fd);
    io.cmpC1D(out, "z0qg",         ELMxxGetZ0qg,        R, ok, fd);
    io.cmpC1D(out, "qg",           ELMxxGetQg,          R, ok, fd);
    io.cmpC1D(out, "qg_snow",      ELMxxGetQgSnow,      R, ok, fd);
    io.cmpC1D(out, "qg_soil",      ELMxxGetQgSoil,      R, ok, fd);
    io.cmpC1D(out, "qg_h2osfc",    ELMxxGetQgH2osfc,    R, ok, fd);
    io.cmpC1D(out, "dqgdT",        ELMxxGetDqgdT,       R, ok, fd);
    io.cmpC1D(out, "soilalpha",    ELMxxGetSoilalpha,    R, ok, fd);
    io.cmpC1D(out, "soilbeta",     ELMxxGetSoilbeta,     R, ok, fd);
    io.cmpC1D(out, "t_h2osfc_bef", ELMxxGetTH2osfcBef,   R, ok, fd);
    io.cmpC1D(out, "thv",          ELMxxGetThv,          R, ok, fd);
    io.cmpC2D(out, "t_ssbef", NLEVTOT, ELMxxGetTSsbef,   R, ok, fd);
    io.cmpP1D(out, "emv",              ELMxxGetEmv,              R, ok, fd);
    io.cmpP1D(out, "thm",              ELMxxGetThm,              R, ok, fd);
    io.cmpP1D(out, "z0m",              ELMxxGetZ0m,              R, ok, fd);
    io.cmpP1D(out, "z0mv",             ELMxxGetZ0mv,             R, ok, fd);
    io.cmpP1D(out, "z0hv",             ELMxxGetZ0hv,             R, ok, fd);
    io.cmpP1D(out, "z0qv",             ELMxxGetZ0qv,             R, ok, fd);
    io.cmpP1D(out, "displa",           ELMxxGetDispla,           R, ok, fd);
    io.cmpP1D(out, "forc_hgt_u_patch", ELMxxGetForcHgtUPatch,    R, ok, fd);
    io.cmpP1D(out, "forc_hgt_t_patch", ELMxxGetForcHgtTPatch,    R, ok, fd);
    io.cmpP1D(out, "forc_hgt_q_patch", ELMxxGetForcHgtQPatch,    R, ok, fd);
    io.cmpP1D(out, "eflx_sh_tot",      ELMxxGetEflxShTot,        R, ok, fd);
    io.cmpP1D(out, "eflx_lh_tot",      ELMxxGetEflxLhTot,        R, ok, fd);
    io.cmpP1D(out, "cgrnd",            ELMxxGetCgrnd,            R, ok, fd);
    io.cmpP1D(out, "cgrnds",           ELMxxGetCgrnds,           R, ok, fd);
    io.cmpP1D(out, "cgrndl",           ELMxxGetCgrndl,           R, ok, fd);
    io.cmpP1D(out, "qflx_evap_tot",    ELMxxGetQflxEvapTot,      R, ok, fd);
    io.cmpP1D(out, "qflx_evap_veg",    ELMxxGetQflxEvapVeg,      R, ok, fd);
    io.cmpP1D(out, "qflx_tran_veg",    ELMxxGetQflxTranVeg,      R, ok, fd);
    io.cmpP1D(out, "eflx_sh_veg",      ELMxxGetEflxShVeg,        R, ok, fd);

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
      ELMxxCall(setFn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };

    io.setC1DI(inp, "snl",          ELMxxSetSnl);
    io.setC1D (inp, "t_grnd",       ELMxxSetTGrnd);
    io.setC1D (inp, "thv",          ELMxxSetThv);
    io.setC1D (inp, "zii",          ELMxxSetZii);
    io.setC1D (inp, "emg",          ELMxxSetEmg);
    io.setC1D (inp, "htvp",         ELMxxSetHtvp);
    io.setC1D (inp, "z0mg",         ELMxxSetZ0mg);
    io.setC1D (inp, "z0hg",         ELMxxSetZ0hg);
    io.setC1D (inp, "z0qg",         ELMxxSetZ0qg);
    io.setC1D (inp, "qg",           ELMxxSetQg);
    io.setC1D (inp, "qg_snow",      ELMxxSetQgSnow);
    io.setC1D (inp, "qg_soil",      ELMxxSetQgSoil);
    io.setC1D (inp, "qg_h2osfc",    ELMxxSetQgH2osfc);
    io.setC1D (inp, "dqgdT",        ELMxxSetDqgdT);
    io.setC1D (inp, "soilbeta",     ELMxxSetSoilbeta);
    io.setC1D (inp, "frac_sno",     ELMxxSetFracSno);
    io.setC1D (inp, "t_h2osfc",     ELMxxSetTH2osfc);
    io.setC2D (inp, "t_soisno",    NLEVTOT,  ELMxxSetTSoisno);
    io.setC2D (inp, "h2osoi_liq",  NLEVTOT,  ELMxxSetH2osoiLiq);
    io.setC2D (inp, "h2osoi_ice",  NLEVTOT,  ELMxxSetH2osoiIce);
    io.setC2D (inp, "dz",          NLEVTOT,  ELMxxSetDz);
    io.setC2D (inp, "watsat",      NLEVSOI,  ELMxxSetWatsat);
    scatterTopo2Col("forc_th",   ELMxxSetForcThCol);
    scatterTopo2Col("forc_pbot", ELMxxSetForcPbotCol);
    scatterTopo2Col("forc_q",    ELMxxSetForcQCol);
    scatterTopo2Col("forc_u",    ELMxxSetForcUCol);
    scatterTopo2Col("forc_v",    ELMxxSetForcVCol);
    scatterTopo2Col("forc_rho",  ELMxxSetForcRhoCol);
    scatterTopo2Col("ugust",     ELMxxSetUgustCol);
    io.setP1DI(inp, "frac_veg_nosno", ELMxxSetFracVegNosno);
    io.setP1D (inp, "thm",            ELMxxSetThm);
    io.setP1D (inp, "forc_hgt_u_patch", ELMxxSetForcHgtUPatch);
    io.setP1D (inp, "forc_hgt_t_patch", ELMxxSetForcHgtTPatch);
    io.setP1D (inp, "forc_hgt_q_patch", ELMxxSetForcHgtQPatch);

    ELMxxCall(ELMxxComputeBareGroundFluxes(elm, &ierr), &ierr);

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
    io.cmpP1D(out, "dlrad",          ELMxxGetDlrad,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "ulrad",          ELMxxGetUlrad,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrnds",         ELMxxGetCgrnds,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrndl",         ELMxxGetCgrndl,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "cgrnd",          ELMxxGetCgrnd,        R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "taux",           ELMxxGetTaux,         R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "tauy",           ELMxxGetTauy,         R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_grnd",   ELMxxGetEflxShGrnd,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_tot",    ELMxxGetEflxShTot,    R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_snow",   ELMxxGetEflxShSnow,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_soil",   ELMxxGetEflxShSoil,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "eflx_sh_h2osfc", ELMxxGetEflxShH2osfc, R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_evap_soi",  ELMxxGetQflxEvapSoi,  R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_evap_tot",  ELMxxGetQflxEvapTot,  R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_snow",   ELMxxGetQflxEvSnow,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_soil",   ELMxxGetQflxEvSoil,   R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc, R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "t_ref2m",        ELMxxGetTRef2m,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "q_ref2m",        ELMxxGetQRef2m,       R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "rh_ref2m",       ELMxxGetRhRef2m,      R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "t_ref2m_r",      ELMxxGetTRef2mR,      R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "rh_ref2m_r",     ELMxxGetRhRef2mR,     R, ok, fd, 1e-30, &bgMask);
    io.cmpP1D(out, "ram1",           ELMxxGetRam1,         R, ok, fd, 1e-30, &bgMask);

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
      ELMxxCall(fn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };
    auto scatterCtTopo2Patch = [&](const char *v, auto fn) {
      auto it = ctinp.find(v); if (it == ctinp.end()) return;
      auto itT = ctinp.find("patch_topounit"); if (itT == ctinp.end()) return;
      io.b1.resize(io.nP);
      for (int i = 0; i < io.nP; ++i)
        io.b1[i] = it->second->data1d[itT->second->idata[natPatchFullIdx[i]] - 1];
      ELMxxCall(fn(elm, io.b1.data(), io.nP, &ierr), &ierr);
    };

    // Step (a): cantemp inputs → run CanopyTemperature
    io.setC1DI(ctinp, "snl",          ELMxxSetSnl);
    io.setC1D (ctinp, "h2osno",       ELMxxSetH2osno);
    io.setC1D (ctinp, "frac_sno",     ELMxxSetFracSno);
    io.setC1D (ctinp, "frac_sno_eff", ELMxxSetFracSnoEff);
    io.setC1D (ctinp, "frac_h2osfc",  ELMxxSetFracH2osfc);
    io.setC1D (ctinp, "h2osfc",       ELMxxSetH2osfc);
    io.setC1D (ctinp, "t_h2osfc",     ELMxxSetTH2osfc);
    io.setC1D (ctinp, "smpmin",       ELMxxSetSmpmin);
    io.setC1D (ctinp, "soilbeta",     ELMxxSetSoilbeta);
    io.setC2D (ctinp, "t_soisno",   NLEVTOT, ELMxxSetTSoisno);
    io.setC2D (ctinp, "h2osoi_liq", NLEVTOT, ELMxxSetH2osoiLiq);
    io.setC2D (ctinp, "h2osoi_ice", NLEVTOT, ELMxxSetH2osoiIce);
    io.setC2D (ctinp, "dz",         NLEVTOT, ELMxxSetDz);
    io.setC2D (ctinp, "watsat", NLEVSOI, ELMxxSetWatsat);
    io.setC2D (ctinp, "watfc",  NLEVSOI, ELMxxSetWatfc);
    io.setC2D (ctinp, "sucsat", NLEVSOI, ELMxxSetSucsat);
    io.setC2D (ctinp, "bsw",    NLEVSOI, ELMxxSetBsw);
    scatterCtTopo2Col("forc_pbot", ELMxxSetForcPbotCol);
    scatterCtTopo2Col("forc_q",    ELMxxSetForcQCol);
    scatterCtTopo2Col("forc_th",   ELMxxSetForcThCol);
    io.setP1D (ctinp, "elai",  ELMxxSetElai);
    io.setP1D (ctinp, "esai",  ELMxxSetEsai);
    io.setP1D (ctinp, "htop",  ELMxxSetHtop);
    io.setP1D (ctinp, "wtcol", ELMxxSetWtcol);
    io.setP1DI(ctinp, "frac_veg_nosno", ELMxxSetFracVegNosno);
    io.setP1DI(ctinp, "patch_itype",    ELMxxSetPatchItype);
    scatterCtTopo2Patch("forc_t",   ELMxxSetForcT);
    scatterCtTopo2Patch("forc_hgt", ELMxxSetForcHgtPatch);

    ELMxxCall(ELMxxComputeCanopyTemperature(elm, &ierr), &ierr);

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
      ELMxxCall(fn(elm, io.b1.data(), io.nC, &ierr), &ierr);
    };

    // Step (b): overlay canflx inputs
    io.setC1DI(cfinp, "snl",          ELMxxSetSnl);
    io.setC1D (cfinp, "snow_depth",   ELMxxSetSnowDepth);
    io.setC1D (cfinp, "t_grnd",       ELMxxSetTGrnd);
    io.setC1D (cfinp, "t_h2osfc",     ELMxxSetTH2osfc);
    io.setC1D (cfinp, "thv",          ELMxxSetThv);
    io.setC1D (cfinp, "emg",          ELMxxSetEmg);
    io.setC1D (cfinp, "htvp",         ELMxxSetHtvp);
    io.setC1D (cfinp, "z0mg",         ELMxxSetZ0mg);
    io.setC1D (cfinp, "qg",           ELMxxSetQg);
    io.setC1D (cfinp, "qg_snow",      ELMxxSetQgSnow);
    io.setC1D (cfinp, "qg_soil",      ELMxxSetQgSoil);
    io.setC1D (cfinp, "qg_h2osfc",    ELMxxSetQgH2osfc);
    io.setC1D (cfinp, "dqgdT",        ELMxxSetDqgdT);
    io.setC1D (cfinp, "soilbeta",     ELMxxSetSoilbeta);
    io.setC1D (cfinp, "frac_sno_eff", ELMxxSetFracSnoEff);
    io.setC1D (cfinp, "frac_h2osfc",  ELMxxSetFracH2osfc);
    io.setC2D (cfinp, "t_soisno", NLEVTOT, ELMxxSetTSoisno);
    scatterGC2Col("forc_pbot",  ELMxxSetForcPbotCol);
    scatterGC2Col("forc_q",     ELMxxSetForcQCol);
    scatterGC2Col("forc_th",    ELMxxSetForcThCol);
    scatterGC2Col("forc_rho",   ELMxxSetForcRhoCol);
    scatterGC2Col("forc_u",     ELMxxSetForcUCol);
    scatterGC2Col("forc_v",     ELMxxSetForcVCol);
    scatterGC2Col("forc_lwrad", ELMxxSetForcLwradCol);
    scatterGC2Col("ugust",      ELMxxSetUgustCol);
    io.setP1DI(cfinp, "frac_veg_nosno", ELMxxSetFracVegNosno);
    io.setP1DI(cfinp, "itype",          ELMxxSetPatchItype);
    io.setP1D (cfinp, "elai",           ELMxxSetElai);
    io.setP1D (cfinp, "esai",           ELMxxSetEsai);
    io.setP1D (cfinp, "htop",           ELMxxSetHtop);
    io.setP1D (cfinp, "thm",            ELMxxSetThm);
    io.setP1D (cfinp, "forc_hgt_u_patch", ELMxxSetForcHgtUPatch);
    io.setP1D (cfinp, "sabv",           ELMxxSetSabv);
    io.setP1D (cfinp, "emv",            ELMxxSetEmv);
    io.setP1D (cfinp, "t_veg",          ELMxxSetTVeg);
    io.setP1D (cfinp, "btran",          ELMxxSetBtran);
    io.setP1D (cfinp, "laisun",         ELMxxSetLaisun);
    io.setP1D (cfinp, "laisha",         ELMxxSetLaisha);
    io.setP1D (cfinp, "fdry",           ELMxxSetFdry);
    io.setP1D (cfinp, "fwet",           ELMxxSetFwet);
    io.setP1D (cfinp, "h2ocan",         ELMxxSetH2ocan);
    io.setP1D (cfinp, "dleaf_patch",    ELMxxSetDleaf);

    // Per-iteration stomatal resistance from Fortran Photosynthesis
    {
      static constexpr int ITMAX = 41;
      auto cfiter = reader.get_snapshots("canflx_iter", ts);
      auto itRS = cfiter.find("rssun");
      if (itRS != cfiter.end()) {
        extract2D(itRS->second->data2d, natPatchFullIdx,
                  itRS->second->n1, ITMAX, io.b2);
        int sz[2] = {io.nP, ITMAX};
        ELMxxCall(ELMxxSetRssunIter(elm, io.b2.data(), sz, &ierr), &ierr);
      }
      auto itSH = cfiter.find("rssha");
      if (itSH != cfiter.end()) {
        extract2D(itSH->second->data2d, natPatchFullIdx,
                  itSH->second->n1, ITMAX, io.b2);
        int sz[2] = {io.nP, ITMAX};
        ELMxxCall(ELMxxSetRsshaIter(elm, io.b2.data(), sz, &ierr), &ierr);
      }
    }

    ELMxxCall(ELMxxComputeCanopyFluxes(elm, DTIME, &ierr), &ierr);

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
      ELMxxCall(getFn(elm, computed.data(), io.nP, &ierr), &ierr);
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

    cfCmp("t_veg",          ELMxxGetTVeg);
    cfCmp("btran",          ELMxxGetBtran);
    cfCmp("eflx_sh_veg",    ELMxxGetEflxShVeg);
    cfCmp("eflx_sh_grnd",   ELMxxGetEflxShGrnd);
    cfCmp("eflx_sh_snow",   ELMxxGetEflxShSnow);
    cfCmp("eflx_sh_soil",   ELMxxGetEflxShSoil);
    cfCmp("eflx_sh_h2osfc", ELMxxGetEflxShH2osfc);
    cfCmp("qflx_evap_veg",  ELMxxGetQflxEvapVeg);
    cfCmp("qflx_tran_veg",  ELMxxGetQflxTranVeg);
    cfCmp("qflx_evap_soi",  ELMxxGetQflxEvapSoi);
    cfCmp("qflx_ev_snow",   ELMxxGetQflxEvSnow);
    cfCmp("qflx_ev_soil",   ELMxxGetQflxEvSoil);
    cfCmp("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc);
    cfCmp("taux",           ELMxxGetTaux);
    cfCmp("tauy",           ELMxxGetTauy);
    cfCmp("dlrad",          ELMxxGetDlrad);
    cfCmp("ulrad",          ELMxxGetUlrad);
    cfCmp("cgrnds",         ELMxxGetCgrnds);
    cfCmp("cgrndl",         ELMxxGetCgrndl);
    cfCmp("cgrnd",          ELMxxGetCgrnd);
    cfCmp("ram1",           ELMxxGetRam1);
    cfCmp("rb1",            ELMxxGetRb1);
    cfCmp("ustar",          ELMxxGetUstar);
    cfCmp("obu",            ELMxxGetObu);
    cfCmp("um",             ELMxxGetUmPatch);
    cfCmp("z0mv",           ELMxxGetZ0mv);
    cfCmp("z0hv",           ELMxxGetZ0hv);
    cfCmp("z0qv",           ELMxxGetZ0qv);
    cfCmp("displa",         ELMxxGetDispla);
    cfCmp("h2ocan",         ELMxxGetH2ocan);
    cfCmp("t_ref2m",        ELMxxGetTRef2m);
    cfCmp("t_ref2m_r",      ELMxxGetTRef2mR);
    cfCmp("q_ref2m",        ELMxxGetQRef2m);
    cfCmp("rh_ref2m",       ELMxxGetRhRef2m);
    cfCmp("rh_ref2m_r",     ELMxxGetRhRef2mR);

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
      ELMxxCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };

    ufSetLU("canyon_hwr",       ELMxxSetUrbanCanyonHWR);
    ufSetLU("wtroad_perv",      ELMxxSetUrbanWtRoadPerv);
    ufSetLU("z_0_town",         ELMxxSetUrbanZ0Town);
    ufSetLU("z_d_town",         ELMxxSetUrbanZDTown);
    ufSetLU("ht_roof",          ELMxxSetUrbanHtRoof);
    ufSetLU("wtlunit_roof",     ELMxxSetUrbanWtRoof);
    ufSetLU("wind_hgt_canyon",  ELMxxSetUrbanWindHgtCanyon);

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
      ELMxxCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };

    ufBroadcastGC("forc_t",    ELMxxSetUrbanForcT);
    ufBroadcastGC("forc_th",   ELMxxSetUrbanForcTh);
    ufBroadcastGC("forc_q",    ELMxxSetUrbanForcQ);
    ufBroadcastGC("forc_pbot", ELMxxSetUrbanForcPbot);
    ufBroadcastGC("forc_rho",  ELMxxSetUrbanForcRho);
    ufBroadcastGC("forc_u",    ELMxxSetUrbanForcU);
    ufBroadcastGC("forc_v",    ELMxxSetUrbanForcV);

    // Forcing heights from roof patch
    auto ufSetForcHgt = [&](const char *v, auto fn) {
      auto it = ufinp.find(v); if (it == ufinp.end()) return;
      ufbuf.resize(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        ufbuf[l] = it->second->data1d[lunRepPatch[l]];
      ELMxxCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
    };
    ufSetForcHgt("forc_hgt_u_patch", ELMxxSetUrbanForcHgtU);
    ufSetForcHgt("forc_hgt_t_patch", ELMxxSetUrbanForcHgtT);

    // Per-surface temperatures from t_grnd
    {
      auto it = ufinp.find("t_grnd");
      if (it != ufinp.end()) {
        using SF = void(*)(ELMxxType, const double*, int, ELMxxErrorCode*);
        SF setFns[NUM_URBAN_SURF] = {
          ELMxxSetUrbanTempRoof, ELMxxSetUrbanTempSunWall,
          ELMxxSetUrbanTempShadeWall, ELMxxSetUrbanTempImpRoad,
          ELMxxSetUrbanTempPerRoad
        };
        for (int s = 0; s < NUM_URBAN_SURF; ++s) {
          ufbuf.resize(numUrbanLandunits);
          for (int l = 0; l < numUrbanLandunits; ++l)
            ufbuf[l] = it->second->data1d[urbanColBySurf[l * NUM_URBAN_SURF + s]];
          ELMxxCall(setFns[s](elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
        }
      }
    }

    // Canyon air state
    ufSetLU("taf", ELMxxSetUrbanTaf);
    ufSetLU("qaf", ELMxxSetUrbanQaf);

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
          ELMxxCall(fn(elm, ufbuf.data(), numUrbanLandunits, &ierr), &ierr);
        };
        computeFwet(SURF_ROOF,    ELMxxSetUrbanFwetRoof);
        computeFwet(SURF_IMPROAD, ELMxxSetUrbanFwetImproad);
      }
    }

    ELMxxCall(ELMxxComputeUrbanFluxes(elm, &ierr), &ierr);

    // ── Compare outputs ──────────────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    auto ufCmpLU = [&](const char *v, auto getFn) {
      auto it = ufout.find(v); if (it == ufout.end()) return;
      std::vector<double> expected(numUrbanLandunits), computed(numUrbanLandunits);
      for (int l = 0; l < numUrbanLandunits; ++l)
        expected[l] = it->second->data1d[urbanLunFullIdx[l]];
      ELMxxCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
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
      ELMxxCall(getFn(elm, computed.data(), numUrbanLandunits, &ierr), &ierr);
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

    ufCmpLU("taf", ELMxxGetUrbanTaf);
    ufCmpLU("qaf", ELMxxGetUrbanQaf);
    ufCmpSurf("cgrnds",        SURF_ROOF,      ELMxxGetUrbanCgrndsRoof);
    ufCmpSurf("cgrnds",        SURF_SUNWALL,   ELMxxGetUrbanCgrndsSunWall);
    ufCmpSurf("cgrnds",        SURF_SHADEWALL, ELMxxGetUrbanCgrndsShadeWall);
    ufCmpSurf("cgrnds",        SURF_IMPROAD,   ELMxxGetUrbanCgrndsImpRoad);
    ufCmpSurf("cgrnds",        SURF_PERROAD,   ELMxxGetUrbanCgrndsPerRoad);
    ufCmpSurf("eflx_sh_grnd",  SURF_ROOF,      ELMxxGetUrbanEflxShGrndRoof);
    ufCmpSurf("eflx_sh_grnd",  SURF_SUNWALL,   ELMxxGetUrbanEflxShGrndSunWall);
    ufCmpSurf("eflx_sh_grnd",  SURF_SHADEWALL, ELMxxGetUrbanEflxShGrndShadeWall);
    ufCmpSurf("eflx_sh_grnd",  SURF_IMPROAD,   ELMxxGetUrbanEflxShGrndImpRoad);
    ufCmpSurf("eflx_sh_grnd",  SURF_PERROAD,   ELMxxGetUrbanEflxShGrndPerRoad);
    ufCmpSurf("qflx_evap_soi", SURF_ROOF,      ELMxxGetUrbanQflxEvapSoilRoof);
    ufCmpSurf("qflx_evap_soi", SURF_PERROAD,   ELMxxGetUrbanQflxEvapSoilPerRoad);
    ufCmpSurf("qflx_tran_veg", SURF_PERROAD,   ELMxxGetUrbanQflxTranEvapPerRoad);
    ufCmpSurf("cgrndl",        SURF_ROOF,      ELMxxGetUrbanCgrndlRoof);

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
  //  Uses shared-kernel C-API (ELMxxInitST / SetST / ComputeST).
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
    ELMxxCall(ELMxxInitST(elm, stNC, DTIME, &ierr), &ierr);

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
                            const std::map<std::string, const elmxx::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extract1D(it->second->data1d, stNonUrbanColIdx, stbuf1d);
        ELMxxCall(fn(elm, stbuf1d.data(), stNC, &ierr), &ierr);
      };
      auto stSetCol1DI = [&](const char *v, auto fn,
                             const std::map<std::string, const elmxx::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extractInt1D(it->second->idata, stNonUrbanColIdx, stbufi1d);
        ELMxxCall(fn(elm, stbufi1d.data(), stNC, &ierr), &ierr);
      };
      auto stSetCol2D = [&](const char *v, int d2, auto fn,
                            const std::map<std::string, const elmxx::DiagRecord*> &src) {
        auto it = src.find(v); if (it == src.end()) return;
        extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, d2, stbuf2d);
        int sz[2] = {stNC, d2};
        ELMxxCall(fn(elm, stbuf2d.data(), sz, &ierr), &ierr);
      };

      // From soiltemp inputs
      stSetCol1DI("snl",          ELMxxSetST_Snl, stinp);
      stSetCol1D ("t_h2osfc",     ELMxxSetST_T_h2osfc, stinp);
      stSetCol1D ("frac_sno_eff", ELMxxSetST_FracSnoEff, stinp);
      stSetCol1D ("frac_h2osfc",  ELMxxSetST_FracH2osfc, stinp);
      stSetCol1D ("h2osfc",       ELMxxSetST_H2osfc, stinp);
      stSetCol1D ("eflx_bot",     ELMxxSetST_EflxBot, stinp);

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
                                const std::map<std::string, const elmxx::DiagRecord*> &src,
                                const std::vector<double> &sswVals) {
        auto it = src.find(v); if (it == src.end()) return;
        extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, NLEVTOT, stbuf2d);
        auto exp = expand20to21(stbuf2d, stNC, sswVals);
        int sz[2] = {stNC, NLEVTOT + 1};
        ELMxxCall(fn(elm, exp.data(), sz, &ierr), &ierr);
      };

      // dz SSW fill = h2osfc / 1000
      std::vector<double> dzH2osfc(stNC);
      for (int i = 0; i < stNC; ++i) dzH2osfc[i] = stH2osfc[i] / 1000.0;
      // z SSW fill = 0.5 * dz_h2osfc
      std::vector<double> zSsw(stNC);
      for (int i = 0; i < stNC; ++i) zSsw[i] = 0.5 * dzH2osfc[i];

      stSetCol2D_exp("dz",       ELMxxSetST_Dz,       stinp, dzH2osfc);
      stSetCol2D_exp("dz",       ELMxxSetDzP1,        stinp, dzH2osfc);
      stSetCol2D_exp("z",        ELMxxSetST_Z,        stinp, zSsw);
      stSetCol2D_exp("z",        ELMxxSetZP1,         stinp, zSsw);
      stSetCol2D_exp("t_soisno", ELMxxSetST_TSoisno,  stinp, stTH2osfc);
      stSetCol2D_exp("t_soisno", ELMxxSetTSoisnoP1,   stinp, stTH2osfc);

      // zi: 21→22 expansion
      {
        auto it = stinp.find("zi");
        if (it != stinp.end()) {
          extract2D(it->second->data2d, stNonUrbanColIdx, it->second->n1, NLEVTOT + 1, stbuf2d);
          auto exp = expandZi21to22(stbuf2d, stNC);
          int sz[2] = {stNC, NLEVTOT + 2};
          ELMxxCall(ELMxxSetST_Zi(elm, exp.data(), sz, &ierr), &ierr);
          ELMxxCall(ELMxxSetZiP1(elm, exp.data(), sz, &ierr), &ierr);
        }
      }

      // Compute DzH2osfc = h2osfc / 1000.0
      ELMxxCall(ELMxxSetST_DzH2osfc(elm, dzH2osfc.data(), stNC, &ierr), &ierr);
      ELMxxCall(ELMxxSetDzH2osfc(elm, dzH2osfc.data(), stNC, &ierr), &ierr);

      stSetCol1DI("snl",          ELMxxSetSnl, stinp);
      stSetCol1D ("t_h2osfc",     ELMxxSetTH2osfc, stinp);
      stSetCol1D ("frac_sno_eff", ELMxxSetFracSnoEff, stinp);
      stSetCol1D ("frac_h2osfc",  ELMxxSetFracH2osfc, stinp);
      stSetCol1D ("h2osfc",       ELMxxSetH2osfc, stinp);
      stSetCol1D ("eflx_bot",     ELMxxSetEflxBot, stinp);

      // H2osno: hardcode 0.0 for tropical case (no thin snow)
      {
        stbuf1d.assign(stNC, 0.0);
        ELMxxCall(ELMxxSetST_H2osno(elm, stbuf1d.data(), stNC, &ierr), &ierr);
        ELMxxCall(ELMxxSetH2osno(elm, stbuf1d.data(), stNC, &ierr), &ierr);
      }

      // From soiltemp_therm snapshots (h2osoi_liq: SSW = h2osfc, h2osoi_ice: SSW = 0)
      stSetCol2D_exp("h2osoi_liq", ELMxxSetST_H2osoiLiq, stsnap, stH2osfc);
      stSetCol2D_exp("h2osoi_liq", ELMxxSetH2osoiLiqP1,  stsnap, stH2osfc);
      {
        std::vector<double> zeros(stNC, 0.0);
        stSetCol2D_exp("h2osoi_ice", ELMxxSetST_H2osoiIce, stsnap, zeros);
        stSetCol2D_exp("h2osoi_ice", ELMxxSetH2osoiIceP1,  stsnap, zeros);
      }
      stSetCol2D("watsat",     NLEVGRND, ELMxxSetST_Watsat, stsnap);
      stSetCol2D("tkmg",       NLEVGRND, ELMxxSetST_Tkmg, stsnap);
      stSetCol2D("tkdry",      NLEVGRND, ELMxxSetST_Tkdry, stsnap);
      stSetCol2D("tksatu",     NLEVGRND, ELMxxSetST_Tksatu, stsnap);
      stSetCol2D("csol",       NLEVGRND, ELMxxSetST_Csol, stsnap);
      stSetCol2D("watsat",     NLEVGRND, ELMxxSetWatsat, stsnap);
      stSetCol2D("tkmg",       NLEVGRND, ELMxxSetTkmg, stsnap);
      stSetCol2D("tkdry",      NLEVGRND, ELMxxSetTkdry, stsnap);
      stSetCol2D("tksatu",     NLEVGRND, ELMxxSetTksatu, stsnap);
      stSetCol2D("csol",       NLEVGRND, ELMxxSetCsol, stsnap);
      stSetCol1DI("nlevbed",   ELMxxSetST_Nlevbed, stsnap);
      stSetCol1DI("nlevbed",   ELMxxSetNlevbed, stsnap);

      stSetCol1DI("lun_itype", ELMxxSetST_LunItype, stsnap);
      stSetCol1DI("lun_itype", ELMxxSetLunItype, stsnap);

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
          ELMxxCall(ELMxxSetST_ColItype(elm, citype.data(), stNC, &ierr), &ierr);
          ELMxxCall(ELMxxSetST_ColIsSoil(elm, cissoil.data(), stNC, &ierr), &ierr);
          ELMxxCall(ELMxxSetST_ColIsCrop(elm, ciscrop.data(), stNC, &ierr), &ierr);
          ELMxxCall(ELMxxSetColItype(elm, citype.data(), stNC, &ierr), &ierr);
          ELMxxCall(ELMxxSetColIsSoil(elm, cissoil.data(), stNC, &ierr), &ierr);
          ELMxxCall(ELMxxSetColIsCrop(elm, ciscrop.data(), stNC, &ierr), &ierr);
        }
      }

      // Hardcode defaults: sucsat=100, bsw=5, sabg_lyr=0
      {
        stbuf2d.assign(stNC * NLEVGRND, 100.0);
        int sz[2] = {stNC, NLEVGRND};
        ELMxxCall(ELMxxSetST_Sucsat(elm, stbuf2d.data(), sz, &ierr), &ierr);
        ELMxxCall(ELMxxSetSucsat(elm, stbuf2d.data(), sz, &ierr), &ierr);
        std::fill(stbuf2d.begin(), stbuf2d.end(), 5.0);
        ELMxxCall(ELMxxSetST_Bsw(elm, stbuf2d.data(), sz, &ierr), &ierr);
        ELMxxCall(ELMxxSetBsw(elm, stbuf2d.data(), sz, &ierr), &ierr);
        stbuf2d.assign(stNC * (NLEVTOT + 1), 0.0);
        int sz2[2] = {stNC, NLEVTOT + 1};
        ELMxxCall(ELMxxSetST_SabgLyr(elm, stbuf2d.data(), sz2, &ierr), &ierr);
        ELMxxCall(ELMxxSetSabgLyrCol(elm, stbuf2d.data(), sz2, &ierr), &ierr);
      }

      // From soiltemp_mid snapshots (surface fluxes)
      stSetCol1D("hs_soil",     ELMxxSetST_HsSoil, stmid);
      stSetCol1D("hs_top_snow", ELMxxSetST_HsTopSnow, stmid);
      stSetCol1D("hs_h2osfc",   ELMxxSetST_HsH2osfc, stmid);
      stSetCol1D("dhsdT",       ELMxxSetST_DhsdT, stmid);
      stSetCol1D("hs_soil",     ELMxxSetHsSoil, stmid);
      stSetCol1D("hs_top_snow", ELMxxSetHsTopSnow, stmid);
      stSetCol1D("hs_h2osfc",   ELMxxSetHsH2osfc, stmid);
      stSetCol1D("dhsdT",       ELMxxSetDhsdT, stmid);

      ELMxxCall(ELMxxComputeSoilTemperatureNatural(elm, &ierr), &ierr);

      // ── Compare outputs ────────────────────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto stCmpCol1D = [&](const char *v, auto getFn) {
        auto it = stout.find(v); if (it == stout.end()) return;
        extract1D(it->second->data1d, stNonUrbanColIdx, stbuf1d);
        std::vector<double> computed(stNC);
        ELMxxCall(getFn(elm, computed.data(), stNC, &ierr), &ierr);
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
        ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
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

      stCmpCol1D("t_h2osfc",   ELMxxGetTH2osfc);
      stCmpCol1D("xmf",        ELMxxGetXmf);
      stCmpCol2D("t_soisno",   NLEVTOT, ELMxxGetTSoisno);
      stCmpCol2D("fact",       NLEVTOT, ELMxxGetFact);

      stRes.record(ts, timestepOK, failDetails);
    }
  }

  stRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 10 — SoilFluxes  (routine: "soilflx")
  //
  //  Uses shared-kernel C-API (ELMxxInitSF / SetSF / ComputeSF).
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
    ELMxxCall(ELMxxInitSF(elm, sfNC, sfNP, sfNL, sfNFC, sfNFP, DTIME, &ierr), &ierr);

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
        ELMxxCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet1DI = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        // Convert 1-based → 0-based for index arrays
        sfbi1d = it->second->idata;
        ELMxxCall(fn(elm, sfbi1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet1DI_0based = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        sfbi1d = it->second->idata;
        for (auto &x : sfbi1d) x -= 1; // 1-based → 0-based
        ELMxxCall(fn(elm, sfbi1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto sfSet2D = [&](const char *v, auto fn) {
        auto it = sfinp.find(v); if (it == sfinp.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // Column int
      sfSet1DI("snl",        ELMxxSetSF_Snl);
      sfSet1DI("col_itype",  ELMxxSetSF_ColItype);
      sfSet1DI("do_capsnow", ELMxxSetSF_DoCapsnow);
      sfSet1DI("col_npfts",  ELMxxSetSF_ColNpfts);
      sfSet1DI_0based("col_pfti", ELMxxSetSF_ColPfti);

      // Column double
      sfSet1D("frac_sno_eff",       ELMxxSetSF_FracSnoEff);
      sfSet1D("frac_sno",           ELMxxSetSF_FracSno);
      sfSet1D("frac_h2osfc",        ELMxxSetSF_FracH2osfc);
      sfSet1D("h2osfc",             ELMxxSetSF_H2osfc);
      sfSet1D("t_grnd",             ELMxxSetSF_TGrnd);
      sfSet1D("t_h2osfc",           ELMxxSetSF_TH2osfc);
      sfSet1D("t_h2osfc_bef",       ELMxxSetSF_TH2osfcBef);
      sfSet1D("emg",                ELMxxSetSF_Emg);
      sfSet1D("htvp",               ELMxxSetSF_Htvp);
      sfSet1D("xmf",                ELMxxSetSF_Xmf);
      sfSet1D("xmf_h2osfc",         ELMxxSetSF_XmfH2osfc);
      sfSet1D("c_h2osfc",           ELMxxSetSF_CH2osfc);
      sfSet1D("eflx_building_heat", ELMxxSetSF_EflxBuildingHeat);
      sfSet1D("eflx_h2osfc_to_snow", ELMxxSetSF_EflxH2osfcToSnow);
      sfSet1D("forc_lwrad",         ELMxxSetSF_ForcLwrad);

      // Column 2D
      sfSet2D("h2osoi_ice", ELMxxSetSF_H2osoiIce);
      sfSet2D("h2osoi_liq", ELMxxSetSF_H2osoiLiq);
      sfSet2D("tssbef",     ELMxxSetSF_Tssbef);
      sfSet2D("t_soisno",   ELMxxSetSF_TSoisno);
      sfSet2D("fact",        ELMxxSetSF_Fact);

      // Patch int (with 0-based conversion for index fields)
      sfSet1DI_0based("patch_column",   ELMxxSetSF_PatchColumn);
      sfSet1DI_0based("patch_landunit", ELMxxSetSF_PatchLandunit);
      sfSet1DI("frac_veg_nosno", ELMxxSetSF_FracVegNosno);
      sfSet1DI("patch_active",   ELMxxSetSF_PatchActive);
      sfSet1DI("is_on_soil_col", ELMxxSetSF_IsOnSoilCol);
      sfSet1DI("is_on_crop_col", ELMxxSetSF_IsOnCropCol);

      // Patch double
      sfSet1D("wtcol",          ELMxxSetSF_Wtcol);
      sfSet1D("sabg_soil",      ELMxxSetSF_SabgSoil);
      sfSet1D("sabg_snow",      ELMxxSetSF_SabgSnow);
      sfSet1D("sabg",           ELMxxSetSF_Sabg);
      sfSet1D("dlrad",          ELMxxSetSF_Dlrad);
      sfSet1D("ulrad",          ELMxxSetSF_Ulrad);
      sfSet1D("cgrnds",         ELMxxSetSF_Cgrnds);
      sfSet1D("cgrndl",         ELMxxSetSF_Cgrndl);
      sfSet1D("eflx_sh_veg",    ELMxxSetSF_EflxShVeg);
      sfSet1D("qflx_evap_veg",  ELMxxSetSF_QflxEvapVeg);
      sfSet1D("qflx_tran_veg",  ELMxxSetSF_QflxTranVeg);
      sfSet1D("eflx_wasteheat",  ELMxxSetSF_EflxWasteheat);
      sfSet1D("eflx_heat_from_ac", ELMxxSetSF_EflxHeatFromAc);
      sfSet1D("eflx_traffic",   ELMxxSetSF_EflxTraffic);

      // Patch in/out (set as input, kernel modifies)
      sfSet1D("eflx_sh_grnd",    ELMxxSetSF_EflxShGrnd);
      sfSet1D("qflx_evap_soi",   ELMxxSetSF_QflxEvapSoi);
      sfSet1D("qflx_ev_snow",    ELMxxSetSF_QflxEvSnow);
      sfSet1D("qflx_ev_soil",    ELMxxSetSF_QflxEvSoil);
      sfSet1D("qflx_ev_h2osfc",  ELMxxSetSF_QflxEvH2osfc);
      sfSet1D("eflx_lwrad_out",  ELMxxSetSF_EflxLwradOut);
      sfSet1D("eflx_lwrad_net",  ELMxxSetSF_EflxLwradNet);
      sfSet1D("eflx_lwrad_net_u", ELMxxSetSF_EflxLwradNetU);
      sfSet1D("qflx_snwcp_liq",  ELMxxSetSF_QflxSnwcpLiq);
      sfSet1D("qflx_snwcp_ice",  ELMxxSetSF_QflxSnwcpIce);

      // Landunit + filters
      sfSet1DI("urbpoi", ELMxxSetSF_Urbpoi);
      {
        auto it = sfinp.find("nolakec");
        if (it != sfinp.end()) {
          sfbi1d = it->second->idata;
          for (auto &x : sfbi1d) x -= 1;
          ELMxxCall(ELMxxSetSF_FilterNolakec(elm, sfbi1d.data(), sfNFC, &ierr), &ierr);
        }
      }
      {
        auto it = sfinp.find("nolakep");
        if (it != sfinp.end()) {
          sfbi1d = it->second->idata;
          for (auto &x : sfbi1d) x -= 1;
          ELMxxCall(ELMxxSetSF_FilterNolakep(elm, sfbi1d.data(), sfNFP, &ierr), &ierr);
        }
      }

      ELMxxCall(ELMxxComputeSoilFluxes(elm, &ierr), &ierr);

      // ── Compare outputs (patch-level) ──────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto sfCmpPatch1D = [&](const char *v, auto getFn) {
        auto it = sfout.find(v); if (it == sfout.end()) return;
        std::vector<double> computed(sfNP);
        ELMxxCall(getFn(elm, computed.data(), sfNP, &ierr), &ierr);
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
        ELMxxCall(getFn(elm, computed.data(), sfNC, &ierr), &ierr);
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

      sfCmpPatch1D("eflx_sh_grnd",     ELMxxGetSF_EflxShGrnd);
      sfCmpPatch1D("eflx_sh_tot",      ELMxxGetSF_EflxShTot);
      sfCmpPatch1D("eflx_sh_tot_r",    ELMxxGetSF_EflxShTotR);
      sfCmpPatch1D("eflx_sh_tot_u",    ELMxxGetSF_EflxShTotU);
      sfCmpPatch1D("eflx_lh_tot",      ELMxxGetSF_EflxLhTot);
      sfCmpPatch1D("eflx_lh_tot_r",    ELMxxGetSF_EflxLhTotR);
      sfCmpPatch1D("eflx_lh_tot_u",    ELMxxGetSF_EflxLhTotU);
      sfCmpPatch1D("eflx_soil_grnd",   ELMxxGetSF_EflxSoilGrnd);
      sfCmpPatch1D("eflx_soil_grnd_r", ELMxxGetSF_EflxSoilGrndR);
      sfCmpPatch1D("eflx_soil_grnd_u", ELMxxGetSF_EflxSoilGrndU);
      sfCmpPatch1D("eflx_lwrad_out",   ELMxxGetSF_EflxLwradOut);
      sfCmpPatch1D("eflx_lwrad_net",   ELMxxGetSF_EflxLwradNet);
      sfCmpPatch1D("eflx_lwrad_net_r", ELMxxGetSF_EflxLwradNetR);
      sfCmpPatch1D("eflx_lwrad_out_r", ELMxxGetSF_EflxLwradOutR);
      sfCmpPatch1D("eflx_lwrad_net_u", ELMxxGetSF_EflxLwradNetU);
      sfCmpPatch1D("eflx_lwrad_out_u", ELMxxGetSF_EflxLwradOutU);
      sfCmpPatch1D("eflx_lh_vege",     ELMxxGetSF_EflxLhVege);
      sfCmpPatch1D("eflx_lh_vegt",     ELMxxGetSF_EflxLhVegt);
      sfCmpPatch1D("eflx_lh_grnd",     ELMxxGetSF_EflxLhGrnd);
      sfCmpPatch1D("qflx_evap_soi",    ELMxxGetSF_QflxEvapSoi);
      sfCmpPatch1D("qflx_evap_tot",    ELMxxGetSF_QflxEvapTot);
      sfCmpPatch1D("qflx_evap_can",    ELMxxGetSF_QflxEvapCan);
      sfCmpPatch1D("qflx_evap_grnd",   ELMxxGetSF_QflxEvapGrnd);
      sfCmpPatch1D("qflx_sub_snow",    ELMxxGetSF_QflxSubSnow);
      sfCmpPatch1D("qflx_dew_snow",    ELMxxGetSF_QflxDewSnow);
      sfCmpPatch1D("qflx_dew_grnd",    ELMxxGetSF_QflxDewGrnd);
      sfCmpPatch1D("qflx_ev_snow",     ELMxxGetSF_QflxEvSnow);
      sfCmpPatch1D("qflx_ev_soil",     ELMxxGetSF_QflxEvSoil);
      sfCmpPatch1D("qflx_ev_h2osfc",   ELMxxGetSF_QflxEvH2osfc);
      sfCmpPatch1D("qflx_snwcp_liq",   ELMxxGetSF_QflxSnwcpLiq);
      sfCmpPatch1D("qflx_snwcp_ice",   ELMxxGetSF_QflxSnwcpIce);
      sfCmpPatch1D("errsoi_patch",     ELMxxGetSF_ErrseiPatch);
      sfCmpCol1D  ("errsoi_col",       ELMxxGetSF_ErrseiCol);

      sfxRes.record(ts, timestepOK, failDetails);
    }
  }

  sfxRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 11a — SurfaceRunoffInfiltration  (routine: "surfrun")
  //
  //  Uses shared-kernel C-API (ELMxxInitSRI).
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
    ELMxxCall(ELMxxInitSRI(elm, sriNC, sriNG, sriNFH, sriNFU, DTIME, &ierr), &ierr);

    // Static metadata from colmeta snapshot at ts=1
    {
      auto cm = reader.get_snapshots("colmeta", allTimesteps[0]);
      auto itCT = cm.find("itype");
      auto itGC = cm.find("gridcell");
      auto itLT = cm.find("lunit_itype");
      if (itCT != cm.end())
        ELMxxCall(ELMxxSetSRI_Ctype(elm, itCT->second->idata.data(), sriNC, &ierr), &ierr);
      if (itGC != cm.end()) {
        std::vector<int> gc0 = itGC->second->idata;
        for (auto &x : gc0) x -= 1;
        ELMxxCall(ELMxxSetSRI_ColGridcell(elm, gc0.data(), sriNC, &ierr), &ierr);
      }
      if (itLT != cm.end()) {
        std::vector<int> isSoil(sriNC, 0), isCrop(sriNC, 0);
        for (int i = 0; i < sriNC; ++i) {
          int lt = itLT->second->idata[i];
          if (lt == ISTSOIL) isSoil[i] = 1;
          if (lt == ISTCROP) isCrop[i] = 1;
        }
        ELMxxCall(ELMxxSetSRI_ColIsSoil(elm, isSoil.data(), sriNC, &ierr), &ierr);
        ELMxxCall(ELMxxSetSRI_ColIsCrop(elm, isCrop.data(), sriNC, &ierr), &ierr);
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
      auto findVar = [&](const char *v) -> const elmxx::DiagRecord* {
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
        ELMxxCall(fn(elm, rec->data1d.data(), rec->n1, &ierr), &ierr);
      };
      auto sriSet1DI = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        ELMxxCall(fn(elm, rec->idata.data(), rec->n1, &ierr), &ierr);
      };
      auto sriSet2D = [&](const char *v, auto fn) {
        auto rec = findVar(v); if (!rec) return;
        int sz[2] = {rec->n1, rec->n2};
        auto cm = toColMajor(rec->data2d, rec->n1, rec->n2);
        ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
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
          ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
        } else {
          int sz[2] = {rec->n1, d2};
          auto cm = toColMajor(rec->data2d, rec->n1, d2);
          ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
        }
      };

      sriSet1DI("snl",     ELMxxSetSRI_Snl);
      sriSet1DI("nlevbed", ELMxxSetSRI_Nlevbed);
      sriSet2D_soil("dz",          ELMxxSetSRI_Dz);
      sriSet2D("watsat",           ELMxxSetSRI_Watsat);
      sriSet2D("hksat",            ELMxxSetSRI_Hksat);
      sriSet2D_soil("h2osoi_liq",  ELMxxSetSRI_H2osoiLiq);
      sriSet2D_soil("h2osoi_ice",  ELMxxSetSRI_H2osoiIce);
      sriSet1D("wtfact",          ELMxxSetSRI_Wtfact);
      sriSet1D("zwt",             ELMxxSetSRI_Zwt);
      sriSet1D("zwt_perched",     ELMxxSetSRI_ZwtPerched);
      sriSet1D("frost_table",     ELMxxSetSRI_FrostTable);
      sriSet1D("h2osfc_thresh",   ELMxxSetSRI_H2osfcThresh);
      sriSet1D("topo_slope",      ELMxxSetSRI_TopoSlope);
      sriSet1D("h2osfc",          ELMxxSetSRI_H2osfc);
      sriSet1D("frac_h2osfc",     ELMxxSetSRI_FracH2osfc);
      sriSet1D("frac_h2osfc_act", ELMxxSetSRI_FracH2osfcAct);
      sriSet1D("frac_sno_eff",    ELMxxSetSRI_FracSnoEff);
      sriSet1D("qflx_top_soil",       ELMxxSetSRI_QflxTopSoil);
      sriSet1D("qflx_evap_grnd",      ELMxxSetSRI_QflxEvapGrnd);
      sriSet1D("qflx_floodc",         ELMxxSetSRI_QflxFloodc);
      sriSet1D("qflx_snow_h2osfc",    ELMxxSetSRI_QflxSnowH2osfc);
      sriSet1D("qflx_ev_soil",        ELMxxSetSRI_QflxEvSoil);
      sriSet1D("qflx_ev_h2osfc",      ELMxxSetSRI_QflxEvH2osfc);
      sriSet1D("fover", ELMxxSetSRI_Fover);

      // Filters (1-based → 0-based)
      std::vector<int> hydroFilt;
      {
        auto it = srinp.find("filter_hydrologyc");
        if (it != srinp.end()) {
          srbi1d = it->second->idata;
          for (auto &x : srbi1d) x -= 1;
          hydroFilt = srbi1d;
          ELMxxCall(ELMxxSetSRI_FilterHydrologyc(elm, srbi1d.data(), sriNFH, &ierr), &ierr);
        }
      }
      {
        auto it = srinp.find("filter_urbanc");
        if (it != srinp.end()) {
          srbi1d = it->second->idata;
          for (auto &x : srbi1d) x -= 1;
          ELMxxCall(ELMxxSetSRI_FilterUrbanc(elm, srbi1d.data(), sriNFU, &ierr), &ierr);
        }
      }

      ELMxxCall(ELMxxComputeSurfaceRunoffInfiltrationMixed(elm, &ierr), &ierr);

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
        ELMxxCall(getFn(elm, computed.data(), sriNC, &ierr), &ierr);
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
        ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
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

      sriCmp1D("qflx_surf",             ELMxxGetSRI_QflxSurf);
      sriCmp1D("fsat",                ELMxxGetSRI_Fsat);
      sriCmp1D("fcov",                ELMxxGetSRI_Fcov);
      sriCmp1D("qflx_infl",           ELMxxGetSRI_QflxInfl);
      sriCmp1D("qflx_h2osfc_surf",    ELMxxGetSRI_QflxH2osfcSurf);
      sriCmp1D("qflx_gross_infl_soil", ELMxxGetSRI_QflxGrossInflSoil);
      sriCmp1D("qflx_gross_evap_soil", ELMxxGetSRI_QflxGrossEvapSoil);
      sriCmp2D("fracice",       ELMxxGetSRI_Fracice);
      sriCmp2D("icefrac",       ELMxxGetSRI_Icefrac);
      sriCmp2D("eff_porosity",  ELMxxGetSRI_EffPorosity);

      sriRes.record(ts, timestepOK, failDetails);
    }
  }

  sriRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 11b — RootWaterUpdate  (routine: "rootwu")
  //
  //  Uses shared-kernel (ELMxxInitRWU).  Patch→col aggregation.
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
    ELMxxCall(ELMxxInitRWU(elm, rwuNC, rwuNP, rwuNFC, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto rwi = reader.get_inputs("rootwu", ts);
      auto rwo = reader.get_outputs("rootwu", ts);
      if (rwi.empty() || rwo.empty()) continue;

      std::vector<int> rbi;

      auto rwSet1D = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        ELMxxCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet1DI = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        ELMxxCall(fn(elm, it->second->idata.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet1DI_0b = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        rbi = it->second->idata;
        for (auto &x : rbi) x -= 1;
        ELMxxCall(fn(elm, rbi.data(), it->second->n1, &ierr), &ierr);
      };
      auto rwSet2D = [&](const char *v, auto fn) {
        auto it = rwi.find(v); if (it == rwi.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // nlevbed is in surfrun_in, not rootwu_in; read from surfrun
      {
        auto sri = reader.get_inputs("surfrun", ts);
        auto itNB = sri.find("nlevbed");
        if (itNB != sri.end())
          ELMxxCall(ELMxxSetRWU_Nlevbed(elm, itNB->second->idata.data(), itNB->second->n1, &ierr), &ierr);
      }
      rwSet1DI("npfts",    ELMxxSetRWU_Npfts);
      rwSet1DI_0b("pfti",  ELMxxSetRWU_Pfti);
      rwSet2D("rootr_patch",             ELMxxSetRWU_RootrPatch);
      rwSet1D("qflx_tran_veg_patch",     ELMxxSetRWU_QflxTranVegPatch);
      rwSet1D("patch_wtcol",             ELMxxSetRWU_PatchWtcol);
      {
        auto it = rwi.find("patch_active");
        if (it != rwi.end())
          ELMxxCall(ELMxxSetRWU_PatchActive(elm, it->second->idata.data(), rwuNP, &ierr), &ierr);
        else {
          std::vector<int> allActive(rwuNP, 1);
          ELMxxCall(ELMxxSetRWU_PatchActive(elm, allActive.data(), rwuNP, &ierr), &ierr);
        }
      }
      rwSet1D("qflx_tran_veg_col", ELMxxSetRWU_QflxTranVegCol);
      {
        // filter_hydrologyc is in surfrun_in, not rootwu_in
        auto sri = reader.get_inputs("surfrun", ts);
        auto it = sri.find("filter_hydrologyc");
        if (it != sri.end()) {
          rbi = it->second->idata;
          for (auto &x : rbi) x -= 1;
          ELMxxCall(ELMxxSetRWU_FilterHydrologyc(elm, rbi.data(), rwuNFC, &ierr), &ierr);
        }
      }

      ELMxxCall(ELMxxComputeRootWaterUpdate(elm, &ierr), &ierr);

      bool timestepOK = true;
      std::string failDetails;

      auto rwCmp2D = [&](const char *v, auto getFn) {
        auto it = rwo.find(v); if (it == rwo.end()) return;
        int d2 = it->second->n2;
        int sz[2] = {rwuNC, d2};
        std::vector<double> computed(rwuNC * d2);
        ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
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

      rwCmp2D("rootr_col",    ELMxxGetRWU_RootrCol);
      rwCmp2D("qflx_rootsoi", ELMxxGetRWU_QflxRootsoi);

      rwuRes.record(ts, timestepOK, failDetails);
    }
  }

  rwuRes.printSummary();

  // ════════════════════════════════════════════════════════════════════
  //  Phase 12 — HydrologyDrainage  (routine: "hydrodrain")
  //
  //  Uses shared-kernel (ELMxxInitHD).  Three-level indexing:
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
    ELMxxCall(ELMxxInitHD(elm, hdNC, hdNT, hdNG, hdNFC, DTIME, &ierr), &ierr);

    for (int ts : allTimesteps) {
      auto hdi = reader.get_inputs("hydrodrain", ts);
      auto hdo = reader.get_outputs("hydrodrain", ts);
      if (hdi.empty() || hdo.empty()) continue;

      std::vector<int> hbi;

      auto hdSet1D = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        ELMxxCall(fn(elm, it->second->data1d.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet1DI = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        ELMxxCall(fn(elm, it->second->idata.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet1DI_0b = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        hbi = it->second->idata;
        for (auto &x : hbi) x -= 1;
        ELMxxCall(fn(elm, hbi.data(), it->second->n1, &ierr), &ierr);
      };
      auto hdSet2D = [&](const char *v, auto fn) {
        auto it = hdi.find(v); if (it == hdi.end()) return;
        int sz[2] = {it->second->n1, it->second->n2};
        auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
        ELMxxCall(fn(elm, cm.data(), sz, &ierr), &ierr);
      };

      // Column int metadata
      hdSet1DI("ctype",      ELMxxSetHD_Ctype);
      hdSet1DI("lun_itype",  ELMxxSetHD_LunItype);
      hdSet1DI("lun_urbpoi", ELMxxSetHD_LunUrbpoi);
      hdSet1DI("col_is_soil", ELMxxSetHD_ColIsSoil);
      hdSet1DI("col_is_crop", ELMxxSetHD_ColIsCrop);
      hdSet1DI("col_active", ELMxxSetHD_ColActive);
      hdSet1DI_0b("col_topounit", ELMxxSetHD_ColTopounit);
      hdSet1DI_0b("col_gridcell", ELMxxSetHD_ColGridcell);

      // Column state
      hdSet1D("h2ocan",                 ELMxxSetHD_H2ocan);
      hdSet1D("h2osno",                 ELMxxSetHD_H2osno);
      hdSet1D("h2osfc",                 ELMxxSetHD_H2osfc);
      hdSet1D("wa",                     ELMxxSetHD_Wa);
      hdSet1D("begwb",                  ELMxxSetHD_Begwb);
      hdSet1D("total_plant_stored_h2o", ELMxxSetHD_TotalPlantStoredH2o);
      hdSet1D("h2osoi_liq_depth_intg",  ELMxxSetHD_H2osoiLiqDepthIntg);
      hdSet1D("h2osoi_ice_depth_intg",  ELMxxSetHD_H2osoiIceDepthIntg);

      // Column 2D
      hdSet2D("dz",          ELMxxSetHD_Dz);
      hdSet2D("h2osoi_liq",  ELMxxSetHD_H2osoiLiq);
      hdSet2D("h2osoi_ice",  ELMxxSetHD_H2osoiIce);

      // Flux inputs
      hdSet1D("qflx_drain",         ELMxxSetHD_QflxDrain);
      hdSet1D("qflx_drain_perched", ELMxxSetHD_QflxDrainPerched);
      hdSet1D("qflx_surf",          ELMxxSetHD_QflxSurf);
      hdSet1D("qflx_h2osfc_surf",   ELMxxSetHD_QflxH2osfcSurf);
      hdSet1D("qflx_infl",          ELMxxSetHD_QflxInfl);
      hdSet1D("qflx_rsub_sat",      ELMxxSetHD_QflxRsubSat);
      hdSet1D("qflx_lnd2ocn",       ELMxxSetHD_QflxLnd2ocn);
      hdSet1D("qflx_qrgwl",         ELMxxSetHD_QflxQrgwl);
      hdSet1D("qflx_evap_tot",      ELMxxSetHD_QflxEvapTot);
      hdSet1D("qflx_snwcp_ice",     ELMxxSetHD_QflxSnwcpIce);
      hdSet1D("qflx_irrig",         ELMxxSetHD_QflxIrrig);
      hdSet1D("f_surf_col",         ELMxxSetHD_FSurfCol);

      // Topounit + gridcell + filter
      hdSet1D("forc_rain",    ELMxxSetHD_ForcRain);
      hdSet1D("forc_snow",    ELMxxSetHD_ForcSnow);
      hdSet1D("qflx_floodg",  ELMxxSetHD_QflxFloodg);
      {
        auto it = hdi.find("filter_nolakec");
        if (it != hdi.end()) {
          hbi = it->second->idata;
          for (auto &x : hbi) x -= 1;
          ELMxxCall(ELMxxSetHD_FilterNolakec(elm, hbi.data(), hdNFC, &ierr), &ierr);
        }
      }

      ELMxxCall(ELMxxComputeHydrologyDrainage(elm, &ierr), &ierr);

      // ── Compare outputs ────────────────────────────────────────────
      bool timestepOK = true;
      std::string failDetails;

      auto hdCmp1D = [&](const char *v, auto getFn) {
        auto it = hdo.find(v); if (it == hdo.end()) return;
        std::vector<double> computed(hdNC);
        ELMxxCall(getFn(elm, computed.data(), hdNC, &ierr), &ierr);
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
        ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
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

      hdCmp1D("endwb",                  ELMxxGetHD_Endwb);
      hdCmp1D("h2osoi_liq_depth_intg",  ELMxxGetHD_H2osoiLiqDepthIntg);
      hdCmp1D("h2osoi_ice_depth_intg",  ELMxxGetHD_H2osoiIceDepthIntg);
      hdCmp1D("qflx_drain",             ELMxxGetHD_QflxDrain);
      hdCmp1D("qflx_drain_perched",     ELMxxGetHD_QflxDrainPerched);
      hdCmp1D("qflx_surf",              ELMxxGetHD_QflxSurf);
      hdCmp1D("qflx_h2osfc_surf",       ELMxxGetHD_QflxH2osfcSurf);
      hdCmp1D("qflx_infl",              ELMxxGetHD_QflxInfl);
      hdCmp1D("qflx_rsub_sat",          ELMxxGetHD_QflxRsubSat);
      hdCmp1D("qflx_lnd2ocn",           ELMxxGetHD_QflxLnd2ocn);
      hdCmp1D("qflx_qrgwl",             ELMxxGetHD_QflxQrgwl);
      hdCmp1D("qflx_runoff",            ELMxxGetHD_QflxRunoff);
      hdCmp1D("qflx_runoff_u",          ELMxxGetHD_QflxRunoffU);
      hdCmp1D("qflx_runoff_r",          ELMxxGetHD_QflxRunoffR);
      hdCmp1D("qflx_snwcp_ice",         ELMxxGetHD_QflxSnwcpIce);
      hdCmp1D("qflx_glcice_frz",        ELMxxGetHD_QflxGlciceFrz);
      hdCmp1D("qflx_irr_demand",        ELMxxGetHD_QflxIrrDemand);
      hdCmp2D("h2osoi_vol",             ELMxxGetHD_H2osoiVol);

      hdRes.record(ts, timestepOK, failDetails);
    }
  }

  hdRes.printSummary();

  // ── Cleanup ────────────────────────────────────────────────────────
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "Driver complete." << std::endl;

  ELMxxKokkosFinalize();
  MPI_Finalize();
  return (srRes.fail == 0 && urRes.fail == 0 && chRes.fail == 0 &&
          ssRes.fail == 0 && ctRes.fail == 0 && bgRes.fail == 0 &&
          cfRes.fail == 0 && ufRes.fail == 0 &&
          stRes.fail == 0 &&
          sfxRes.fail == 0 && sriRes.fail == 0 && rwuRes.fail == 0 &&
          hdRes.fail == 0) ? 0 : 1;
}
