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

#include "DiagnosticReader.h"
#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <mpi.h>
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
///   Source: column-major (fullDim1, dim2) — element (i,j) at j*fullDim1+i
///   Output: column-major (n, dim2)        — element (i,j) at j*n+i
///   where n = fullIdx.size() and fullDim1 = source first dimension.
static void extract2D(const std::vector<double> &src,
                      const std::vector<int> &fullIdx, int fullDim1, int dim2,
                      std::vector<double> &out) {
  const int n = static_cast<int>(fullIdx.size());
  out.resize(n * dim2);
  for (int j = 0; j < dim2; ++j)
    for (int i = 0; i < n; ++i)
      out[j * n + i] = src[j * fullDim1 + fullIdx[i]];
}

/// Relative-error comparison (with absolute fallback for values near zero).
static bool relClose(double computed, double expected, double rtol,
                     double atol = 1.0e-30) {
  double diff = std::fabs(computed - expected);
  double denom = std::max(std::fabs(expected), atol);
  return diff <= rtol * denom;
}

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

  ELMXX::DiagnosticReader reader(binPath);
  const int numTimesteps = reader.numTimesteps();
  auto allTimesteps = reader.timesteps();

  if (mpi_rank == 0)
    std::cout << "  Records : " << reader.numRecords()
              << "  Timesteps: " << numTimesteps << std::endl;

  // ── Discover natural-column / non-urban-patch topology ─────────────
  //
  // From any timestep (use first), read:
  //   surfrad_in:filter_nourbanp  — 1-based indices of active non-urban patches
  //   surfrad_in:patch_column     — 1-based patch→column mapping (full grid)
  //   surfrad_in:snl              — just to discover number of total columns
  //
  // Natural columns = unique columns referenced by filter_nourbanp patches.
  // We build dense 0-based remapping tables.

  auto inp0 = reader.getInputs(allTimesteps[0], "surfrad");

  // filter_nourbanp: 1-based Fortran indices of active non-urban patches
  const auto *filterRec = inp0.at("filter_nourbanp");
  const int numNaturalPatches = filterRec->dim1;
  // Convert to 0-based
  std::vector<int> natPatchFullIdx(numNaturalPatches);
  for (int i = 0; i < numNaturalPatches; ++i)
    natPatchFullIdx[i] = filterRec->int1d[i] - 1; // 1-based → 0-based

  // patch_column: 1-based full-grid mapping (nPatches_total,)
  const auto *pcRec = inp0.at("patch_column");
  const int nPatchesFull = pcRec->dim1;

  // Determine unique natural columns (0-based) referenced by natural patches
  std::vector<int> natColFullIdx;
  {
    std::vector<int> colSet;
    for (int i = 0; i < numNaturalPatches; ++i) {
      int fullCol0 = pcRec->int1d[natPatchFullIdx[i]] - 1; // 1-based → 0-based
      colSet.push_back(fullCol0);
    }
    std::sort(colSet.begin(), colSet.end());
    colSet.erase(std::unique(colSet.begin(), colSet.end()), colSet.end());
    natColFullIdx = colSet;
  }
  const int numNaturalColumns = static_cast<int>(natColFullIdx.size());

  // Build reverse map: full 0-based column index → dense natural column index
  std::vector<int> fullColToNat(pcRec->dim1, -1); // -1 = not natural
  // Use maximum of nPatchesFull and total columns
  {
    int maxFullCol = 0;
    for (int c : natColFullIdx)
      maxFullCol = std::max(maxFullCol, c);
    fullColToNat.resize(maxFullCol + 1, -1);
  }
  for (int i = 0; i < numNaturalColumns; ++i)
    fullColToNat[natColFullIdx[i]] = i;

  // Build natural patch→column mapping (0-based → 0-based, dense)
  std::vector<int> natPatchColumn(numNaturalPatches);
  for (int i = 0; i < numNaturalPatches; ++i) {
    int fullCol0 = pcRec->int1d[natPatchFullIdx[i]] - 1;
    natPatchColumn[i] = fullColToNat[fullCol0];
  }

  if (mpi_rank == 0) {
    std::cout << "  Natural columns: " << numNaturalColumns
              << "  Natural patches: " << numNaturalPatches << std::endl;
    std::cout << "  Column full indices (0-based):";
    for (int c : natColFullIdx) std::cout << " " << c;
    std::cout << std::endl;
    std::cout << "  Patch  full indices (0-based):";
    for (int p : natPatchFullIdx) std::cout << " " << p;
    std::cout << std::endl;
    std::cout << "  Patch→Column (dense 0-based):";
    for (int pc : natPatchColumn) std::cout << " " << pc;
    std::cout << std::endl;
  }

  // ── Discover urban-landunit topology ─────────────────────────────
  //
  // From the first timestep, read urbanrad inputs:
  //   filter_urbanl  — 1-based indices of active urban landunits
  //   ctype          — column type for all columns
  //   lun_coli/colf  — first/last column per landunit (1-based)
  //   patch_column   — 1-based patch→column mapping (full grid)
  //
  // Each urban landunit has 5 surfaces: roof (ctype 71), sunwall (72),
  // shadewall (73), improad (74), perroad (75).  Each surface has one
  // column and one patch (1:1 mapping in urban).

  auto urbanInp0 = reader.getInputs(allTimesteps[0], "urbanrad");

  const auto *filterUrbanLRec = urbanInp0.at("filter_urbanl");
  const int numUrbanLandunits = filterUrbanLRec->dim1;
  std::vector<int> urbanLunFullIdx(numUrbanLandunits);
  for (int i = 0; i < numUrbanLandunits; ++i)
    urbanLunFullIdx[i] = filterUrbanLRec->int1d[i] - 1; // 1-based → 0-based

  // Column types and landunit→column bounds
  const auto *ctypeRec   = urbanInp0.at("ctype");
  const auto *lunColIRec = urbanInp0.at("lun_coli");
  const auto *lunColFRec = urbanInp0.at("lun_colf");

  // Patch→column mapping (for building column→patch reverse lookup)
  const auto *pc2Rec          = urbanInp0.at("patch_column");
  const int   nPatchesFullAll = pc2Rec->dim1;
  const int   nColsFullAll    = ctypeRec->dim1;

  // Build column→patch reverse map (1:1 for urban)
  std::vector<int> colToPatch(nColsFullAll, -1);
  for (int p = 0; p < nPatchesFullAll; ++p) {
    int c0 = pc2Rec->int1d[p] - 1;
    if (c0 >= 0 && c0 < nColsFullAll)
      colToPatch[c0] = p; // 0-based patch index
  }

  // Surface type constants
  static constexpr int NUM_URBAN_SURF  = 5;
  static constexpr int SURF_ROOF       = 0;
  static constexpr int SURF_SUNWALL    = 1;
  static constexpr int SURF_SHADEWALL  = 2;
  static constexpr int SURF_IMPROAD    = 3;
  static constexpr int SURF_PERROAD    = 4;
  static constexpr int CTYPE_ROOF      = 71;
  static constexpr int CTYPE_SUNWALL   = 72;
  static constexpr int CTYPE_SHADEWALL = 73;
  static constexpr int CTYPE_IMPROAD   = 74;
  static constexpr int CTYPE_PERROAD   = 75;

  // Per-landunit, per-surface: full-grid column and patch indices
  // Stored flat: index = l * NUM_URBAN_SURF + s
  std::vector<int> urbanColBySurf(numUrbanLandunits * NUM_URBAN_SURF, -1);
  std::vector<int> urbanPatchBySurf(numUrbanLandunits * NUM_URBAN_SURF, -1);

  for (int l = 0; l < numUrbanLandunits; ++l) {
    int fullLun  = urbanLunFullIdx[l];
    int firstCol = lunColIRec->int1d[fullLun] - 1; // 0-based
    int lastCol  = lunColFRec->int1d[fullLun] - 1;
    for (int c = firstCol; c <= lastCol; ++c) {
      int ct = ctypeRec->int1d[c];
      int s  = -1;
      switch (ct) {
        case CTYPE_ROOF:      s = SURF_ROOF;      break;
        case CTYPE_SUNWALL:   s = SURF_SUNWALL;    break;
        case CTYPE_SHADEWALL: s = SURF_SHADEWALL;  break;
        case CTYPE_IMPROAD:   s = SURF_IMPROAD;    break;
        case CTYPE_PERROAD:   s = SURF_PERROAD;    break;
        default: break;
      }
      if (s >= 0) {
        urbanColBySurf  [l * NUM_URBAN_SURF + s] = c;
        urbanPatchBySurf[l * NUM_URBAN_SURF + s] = colToPatch[c];
      }
    }
  }

  // Representative patch per landunit (roof patch) for extracting forcing
  std::vector<int> lunRepPatch(numUrbanLandunits);
  for (int l = 0; l < numUrbanLandunits; ++l)
    lunRepPatch[l] = urbanPatchBySurf[l * NUM_URBAN_SURF + SURF_ROOF];

  if (mpi_rank == 0) {
    std::cout << "  Urban landunits: " << numUrbanLandunits << std::endl;
    std::cout << "  Landunit full indices (0-based):";
    for (int lu : urbanLunFullIdx) std::cout << " " << lu;
    std::cout << std::endl;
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

  // ── Timestep loop ──────────────────────────────────────────────────
  const double rtol = 1.0e-12;
  int numPass = 0, numFail = 0;
  int firstFailTimestep = -1;

  for (int ts : allTimesteps) {
    auto inputs  = reader.getInputs(ts, "surfrad");
    auto outputs = reader.getOutputs(ts, "surfrad");

    if (inputs.empty() || outputs.empty())
      continue; // skip timesteps without surfrad data

    // ── Temporary buffers ───────────────────────────────────────────
    std::vector<double> buf1d;
    std::vector<int>    bufi1d;
    std::vector<double> buf2d;

    // Helper lambdas for setting column-level 1D, 2D and patch-level inputs
    auto setCol1D_double = [&](const char *varname, auto setFn) {
      auto it = inputs.find(varname);
      if (it == inputs.end()) return;
      extract1D(it->second->real1d, natColFullIdx, buf1d);
      ELMxxCall(setFn(elm, buf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto setCol1D_int = [&](const char *varname, auto setFn) {
      auto it = inputs.find(varname);
      if (it == inputs.end()) return;
      extractInt1D(it->second->int1d, natColFullIdx, bufi1d);
      ELMxxCall(setFn(elm, bufi1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto setCol2D = [&](const char *varname, int dim2, auto setFn) {
      auto it = inputs.find(varname);
      if (it == inputs.end()) return;
      extract2D(it->second->real2d, natColFullIdx, it->second->dim1, dim2,
                buf2d);
      int sz[2] = {numNaturalColumns, dim2};
      ELMxxCall(setFn(elm, buf2d.data(), sz, &ierr), &ierr);
    };

    auto setPatch1D = [&](const char *varname, auto setFn) {
      auto it = inputs.find(varname);
      if (it == inputs.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, buf1d);
      ELMxxCall(setFn(elm, buf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    auto setPatch2D = [&](const char *varname, int dim2, auto setFn) {
      auto it = inputs.find(varname);
      if (it == inputs.end()) return;
      extract2D(it->second->real2d, natPatchFullIdx, it->second->dim1, dim2,
                buf2d);
      int sz[2] = {numNaturalPatches, dim2};
      ELMxxCall(setFn(elm, buf2d.data(), sz, &ierr), &ierr);
    };

    // ── Set column-level inputs ─────────────────────────────────────
    setCol1D_int("snl",        ELMxxSetSnl);
    setCol1D_double("snow_depth", ELMxxSetSnowDepth);
    setCol1D_double("frac_sno",   ELMxxSetFracSno);

    setCol2D("albgrd",     NUMRAD, ELMxxSetAlbgrd);
    setCol2D("albgri",     NUMRAD, ELMxxSetAlbgri);
    setCol2D("albsod",     NUMRAD, ELMxxSetAlbsod);
    setCol2D("albsoi",     NUMRAD, ELMxxSetAlbsoi);
    setCol2D("albsnd_hst", NUMRAD, ELMxxSetAlbsndHst);
    setCol2D("albsni_hst", NUMRAD, ELMxxSetAlbsniHst);

    setCol2D("flx_absdv",  NLYR, ELMxxSetFlxAbsdv);
    setCol2D("flx_absdn",  NLYR, ELMxxSetFlxAbsdn);
    setCol2D("flx_absiv",  NLYR, ELMxxSetFlxAbsiv);
    setCol2D("flx_absin",  NLYR, ELMxxSetFlxAbsin);

    // ── Set patch-level inputs ──────────────────────────────────────
    setPatch2D("forc_solad", NUMRAD, ELMxxSetForcSolad);
    setPatch2D("forc_solai", NUMRAD, ELMxxSetForcSolai);
    setPatch2D("albd",       NUMRAD, ELMxxSetAlbd);
    setPatch2D("albi",       NUMRAD, ELMxxSetAlbi);
    setPatch2D("fabd",       NUMRAD, ELMxxSetFabd);
    setPatch2D("fabi",       NUMRAD, ELMxxSetFabi);
    setPatch2D("ftdd",       NUMRAD, ELMxxSetFtdd);
    setPatch2D("ftid",       NUMRAD, ELMxxSetFtid);
    setPatch2D("ftii",       NUMRAD, ELMxxSetFtii);
    setPatch1D("elai",       ELMxxSetElai);
    setPatch1D("fsun",       ELMxxSetFsun);

    // ── Compute ─────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeSurfaceRadiation(elm, &ierr), &ierr);

    // ── Get outputs and compare ─────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    // Compare a patch-level 1D output
    auto cmpPatch1D = [&](const char *varname, auto getFn) {
      auto it = outputs.find(varname);
      if (it == outputs.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natPatchFullIdx, expected);
      std::vector<double> computed(numNaturalPatches);
      ELMxxCall(getFn(elm, computed.data(), numNaturalPatches, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue; // skip spval
        if (!relClose(computed[i], expected[i], rtol)) {
          timestepOK = false;
          if (failDetails.size() < 500) {
            failDetails += "  " + std::string(varname) +
              "[" + std::to_string(i) + "]: computed=" +
              std::to_string(computed[i]) + " expected=" +
              std::to_string(expected[i]) + " rdiff=" +
              std::to_string(std::fabs(computed[i] - expected[i]) /
                std::max(std::fabs(expected[i]), 1e-30)) + "\n";
          }
        }
      }
    };

    // Compare a patch-level 2D output
    auto cmpPatch2D = [&](const char *varname, int dim2, auto getFn) {
      auto it = outputs.find(varname);
      if (it == outputs.end()) return;
      std::vector<double> expected;
      extract2D(it->second->real2d, natPatchFullIdx, it->second->dim1, dim2,
                expected);
      std::vector<double> computed(numNaturalPatches * dim2);
      int sz[2] = {numNaturalPatches, dim2};
      ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches * dim2; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue; // skip spval
        if (!relClose(computed[i], expected[i], rtol)) {
          timestepOK = false;
          if (failDetails.size() < 500) {
            int pi = i / dim2, ji = i % dim2;
            failDetails += "  " + std::string(varname) +
              "[" + std::to_string(pi) + "," + std::to_string(ji) +
              "]: computed=" + std::to_string(computed[i]) +
              " expected=" + std::to_string(expected[i]) + "\n";
          }
        }
      }
    };

    // Compare a column-level 1D output
    auto cmpCol1D = [&](const char *varname, auto getFn) {
      auto it = outputs.find(varname);
      if (it == outputs.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natColFullIdx, expected);
      std::vector<double> computed(numNaturalColumns);
      ELMxxCall(getFn(elm, computed.data(), numNaturalColumns, &ierr), &ierr);
      for (int i = 0; i < numNaturalColumns; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue; // skip spval
        if (!relClose(computed[i], expected[i], rtol)) {
          timestepOK = false;
          if (failDetails.size() < 500) {
            failDetails += "  " + std::string(varname) +
              "[" + std::to_string(i) + "]: computed=" +
              std::to_string(computed[i]) + " expected=" +
              std::to_string(expected[i]) + "\n";
          }
        }
      }
    };

    // Patch-level 1D outputs
    cmpPatch1D("fsa",       ELMxxGetFsa);
    cmpPatch1D("fsr",       ELMxxGetFsr);
    cmpPatch1D("sabv",      ELMxxGetSabv);
    cmpPatch1D("sabg",      ELMxxGetSabg);
    cmpPatch1D("sabg_soil", ELMxxGetSabgSoil);
    cmpPatch1D("sabg_snow", ELMxxGetSabgSnow);
    cmpPatch1D("sabg_pen",  ELMxxGetSabgPen);
    cmpPatch1D("fsa_r",     ELMxxGetFsaR);
    // Note: fsun comparison skipped — Fortran recomputes fsun in the
    // sun/shade sub-routine (using fsun_z, tlai_z from SurfaceAlbedo)
    // which is not yet ported.  Our kernel passes fsun through unchanged.
    cmpPatch1D("parveg_ln", ELMxxGetParveg);

    cmpPatch1D("fsr_vis_d",  ELMxxGetFsrVisD);
    cmpPatch1D("fsr_vis_i",  ELMxxGetFsrVisI);
    cmpPatch1D("fsr_nir_d",  ELMxxGetFsrNirD);
    cmpPatch1D("fsr_nir_i",  ELMxxGetFsrNirI);
    cmpPatch1D("fsds_vis_d", ELMxxGetFsdsVisD);
    cmpPatch1D("fsds_vis_i", ELMxxGetFsdsVisI);
    cmpPatch1D("fsds_nir_d", ELMxxGetFsdsNirD);
    cmpPatch1D("fsds_nir_i", ELMxxGetFsdsNirI);

    // Patch-level 2D output
    cmpPatch2D("sabg_lyr", NLYR, ELMxxGetSabgLyr);

    // Column-level 1D output
    cmpCol1D("sub_surf_abs_SW", ELMxxGetSubSurfAbsSW);

    if (timestepOK) {
      ++numPass;
    } else {
      ++numFail;
      if (firstFailTimestep < 0)
        firstFailTimestep = ts;
      if (numFail <= 3 && mpi_rank == 0) {
        std::cerr << "FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── Surface Radiation Summary ────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Surface Radiation" << std::endl;
    std::cout << "  Timesteps tested: " << (numPass + numFail) << std::endl;
    std::cout << "  PASS: " << numPass << "  FAIL: " << numFail << std::endl;
    std::cout << "  Tolerance (rtol): " << rtol << std::endl;
    if (numFail > 0)
      std::cout << "  First failure at timestep: " << firstFailTimestep
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (numFail == 0)
      std::cout << "\n** PASS: All timesteps match Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << numFail << " timestep(s) differ **\n"
                << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 2: Urban UrbanRadiation validation
  //
  //  Use a slightly looser tolerance for urban because the iterative LW
  //  canyon solver accumulates small floating-point differences across
  //  iterations compared to the Fortran reference.
  // ════════════════════════════════════════════════════════════════════
  const double urbanRtol = 1.0e-11;
  int urbanPass = 0, urbanFail = 0;
  int urbanFirstFail = -1;

  for (int ts : allTimesteps) {
    auto uinp = reader.getInputs(ts, "urbanrad");
    auto uout = reader.getOutputs(ts, "urbanrad");
    if (uinp.empty() || uout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> ubuf1d;
    std::vector<double> ubuf2d;

    // Helper: set landunit-level 1D input
    auto setLun1D = [&](const char *var, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract1D(it->second->real1d, urbanLunFullIdx, ubuf1d);
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: set landunit-level 2D input
    auto setLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->real2d, urbanLunFullIdx, it->second->dim1,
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
        ubuf1d[l] = it->second->real1d[
            urbanColBySurf[l * NUM_URBAN_SURF + surfIdx]];
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 1D from patch-level data
    auto setPatchToLun1D = [&](const char *var, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract1D(it->second->real1d, lunRepPatch, ubuf1d);
      ELMxxCall(setFn(elm, ubuf1d.data(), numUrbanLandunits, &ierr), &ierr);
    };

    // Helper: extract per-landunit 2D from patch-level data
    auto setPatchToLun2D = [&](const char *var, int dim2, auto setFn) {
      auto it = uinp.find(var);
      if (it == uinp.end()) return;
      extract2D(it->second->real2d, lunRepPatch, it->second->dim1,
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
        double expected = it->second->real1d[fp];
        if (std::fabs(expected) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[l], expected, urbanRtol)) {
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

    if (timestepOK) {
      ++urbanPass;
    } else {
      ++urbanFail;
      if (urbanFirstFail < 0) urbanFirstFail = ts;
      if (urbanFail <= 3 && mpi_rank == 0) {
        std::cerr << "URBAN FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── Urban Radiation Summary ────────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Urban Radiation" << std::endl;
    std::cout << "  Timesteps tested: " << (urbanPass + urbanFail) << std::endl;
    std::cout << "  PASS: " << urbanPass << "  FAIL: " << urbanFail
              << std::endl;
    std::cout << "  Tolerance (rtol): " << urbanRtol << std::endl;
    if (urbanFail > 0)
      std::cout << "  First failure at timestep: " << urbanFirstFail
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (urbanFail == 0)
      std::cout << "\n** PASS: Urban radiation matches Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << urbanFail
                << " urban timestep(s) differ **\n" << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 3: CanopyHydrology validation (natural columns/patches)
  //
  //  Sets column- and patch-level inputs from the "canhydro" routine in
  //  the diagnostic binary, runs ELMxxComputeCanopyHydrology, then
  //  compares outputs against Fortran reference data.
  //
  //  The canhydro routine operates on nolakec/nolakep which includes
  //  urban columns.  We compare only the natural-column subset
  //  (natColFullIdx, natPatchFullIdx from surfrad topology above).
  //
  //  Column-level forcing (forc_rain_topo, forc_snow_topo, forc_t_topo)
  //  is scattered to patches since ELMxx stores forcing per-patch.
  // ════════════════════════════════════════════════════════════════════

  const double canhydRtol = 5.0e-12;
  int canhydPass = 0, canhydFail = 0;
  int canhydFirstFail = -1;

  // Standard ELM timestep for the 2x1 Brazil configuration [s].
  const double dtime = 1800.0;

  for (int ts : allTimesteps) {
    auto chinp = reader.getInputs(ts, "canhydro");
    auto chout = reader.getOutputs(ts, "canhydro");
    if (chinp.empty() || chout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> chbuf1d;
    std::vector<int>    chbufi1d;

    // Helper: set column 1D real
    auto chSetCol1D = [&](const char *var, auto setFn) {
      auto it = chinp.find(var);
      if (it == chinp.end()) return;
      extract1D(it->second->real1d, natColFullIdx, chbuf1d);
      ELMxxCall(setFn(elm, chbuf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    // Helper: set column 1D int
    auto chSetCol1DI = [&](const char *var, auto setFn) {
      auto it = chinp.find(var);
      if (it == chinp.end()) return;
      extractInt1D(it->second->int1d, natColFullIdx, chbufi1d);
      ELMxxCall(setFn(elm, chbufi1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    // Helper: set patch 1D real
    auto chSetPatch1D = [&](const char *var, auto setFn) {
      auto it = chinp.find(var);
      if (it == chinp.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, chbuf1d);
      ELMxxCall(setFn(elm, chbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Helper: set patch 1D int
    auto chSetPatch1DI = [&](const char *var, auto setFn) {
      auto it = chinp.find(var);
      if (it == chinp.end()) return;
      extractInt1D(it->second->int1d, natPatchFullIdx, chbufi1d);
      ELMxxCall(setFn(elm, chbufi1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Helper: scatter column-level data to natural patches
    auto chScatterCol = [&](const char *var, auto setFn) {
      auto it = chinp.find(var);
      if (it == chinp.end()) return;
      chbuf1d.resize(numNaturalPatches);
      for (int i = 0; i < numNaturalPatches; ++i) {
        int fullCol = pcRec->int1d[natPatchFullIdx[i]] - 1; // 0-based
        chbuf1d[i] = it->second->real1d[fullCol];
      }
      ELMxxCall(setFn(elm, chbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // ── Set column-level inputs ─────────────────────────────────────
    chSetCol1D ("h2osno",          ELMxxSetH2osno);
    chSetCol1D ("int_snow",        ELMxxSetIntSnow);
    chSetCol1D ("snow_depth",      ELMxxSetSnowDepth);
    chSetCol1D ("frac_sno",        ELMxxSetFracSno);
    chSetCol1D ("h2osfc",          ELMxxSetH2osfc);
    chSetCol1D ("micro_sigma",     ELMxxSetMicroSigma);
    chSetCol1D ("n_melt",          ELMxxSetNMelt);
    chSetCol1D ("t_grnd",          ELMxxSetTGrnd);
    chSetCol1D ("qflx_snow_melt",  ELMxxSetQflxSnowMelt);
    chSetCol1D ("forc_t_topo",     ELMxxSetForcTCol);
    chSetCol1DI("do_capsnow",      ELMxxSetDoCapsnow);
    chSetCol1DI("snl",             ELMxxSetSnl);

    // ── Set patch-level inputs ──────────────────────────────────────
    chSetPatch1D ("elai",             ELMxxSetElai);
    chSetPatch1D ("esai",             ELMxxSetEsai);
    chSetPatch1D ("dewmx",            ELMxxSetDewmx);
    chSetPatch1D ("h2ocan",           ELMxxSetH2ocan);
    chSetPatch1D ("wtcol",            ELMxxSetWtcol);
    chSetPatch1DI("frac_veg_nosno",   ELMxxSetFracVegNosno);
    chSetPatch1DI("patch_itype",      ELMxxSetPatchItype);

    // Scatter column-level forcing to patches
    chScatterCol("forc_rain_topo",    ELMxxSetForcRain);
    chScatterCol("forc_snow_topo",    ELMxxSetForcSnow);
    chScatterCol("forc_t_topo",       ELMxxSetForcT);

    // ── Compute ─────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeCanopyHydrology(elm, dtime, &ierr), &ierr);

    // ── Get outputs and compare ─────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    auto chCmpCol1D = [&](const char *var, auto getFn) {
      auto it = chout.find(var);
      if (it == chout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natColFullIdx, expected);
      std::vector<double> computed(numNaturalColumns);
      ELMxxCall(getFn(elm, computed.data(), numNaturalColumns, &ierr), &ierr);
      for (int i = 0; i < numNaturalColumns; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], canhydRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    auto chCmpCol1DI = [&](const char *var, auto getFn) {
      auto it = chout.find(var);
      if (it == chout.end()) return;
      std::vector<int> expected;
      extractInt1D(it->second->int1d, natColFullIdx, expected);
      std::vector<int> computed(numNaturalColumns);
      ELMxxCall(getFn(elm, computed.data(), numNaturalColumns, &ierr), &ierr);
      for (int i = 0; i < numNaturalColumns; ++i) {
        if (computed[i] != expected[i]) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            failDetails += "  " + std::string(var) +
                "[" + std::to_string(i) + "]: computed=" +
                std::to_string(computed[i]) + " expected=" +
                std::to_string(expected[i]) + "\n";
          }
        }
      }
    };

    auto chCmpPatch1D = [&](const char *var, auto getFn) {
      auto it = chout.find(var);
      if (it == chout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natPatchFullIdx, expected);
      std::vector<double> computed(numNaturalPatches);
      ELMxxCall(getFn(elm, computed.data(), numNaturalPatches, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], canhydRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    // Column-level outputs
    chCmpCol1D ("h2osno",          ELMxxGetH2osno);
    chCmpCol1D ("snow_depth",      ELMxxGetSnowDepth);
    chCmpCol1D ("int_snow",        ELMxxGetIntSnow);
    chCmpCol1D ("frac_sno",        ELMxxGetFracSno);
    chCmpCol1D ("frac_sno_eff",    ELMxxGetFracSnoEff);
    chCmpCol1D ("frac_h2osfc",     ELMxxGetFracH2osfc);
    chCmpCol1D ("h2osfc",          ELMxxGetH2osfc);
    // NOTE: qflx_rain_grnd and qflx_snow_grnd at column level are NOT
    // compared because their p2c aggregation in Fortran happens outside
    // the CanopyHydrology routine boundary, so the binary output contains
    // stale (previous-timestep) values.
    // chCmpCol1D ("qflx_rain_grnd",  ELMxxGetQflxRainGrnd);
    // chCmpCol1D ("qflx_snow_grnd",  ELMxxGetQflxSnowGrnd);
    chCmpCol1DI("snl",             ELMxxGetSnl);

    // Patch-level outputs
    chCmpPatch1D("h2ocan",              ELMxxGetH2ocan);
    chCmpPatch1D("qflx_prec_intr",      ELMxxGetQflxPrecIntr);
    chCmpPatch1D("qflx_prec_grnd",      ELMxxGetQflxPrecGrnd);
    chCmpPatch1D("qflx_rain_grnd_patch", ELMxxGetQflxRainGrndPatch);
    chCmpPatch1D("qflx_snow_grnd_patch", ELMxxGetQflxSnowGrndPatch);
    chCmpPatch1D("fwet",                 ELMxxGetFwet);
    chCmpPatch1D("fdry",                 ELMxxGetFdry);

    if (timestepOK) {
      ++canhydPass;
    } else {
      ++canhydFail;
      if (canhydFirstFail < 0) canhydFirstFail = ts;
      if (canhydFail <= 3 && mpi_rank == 0) {
        std::cerr << "CANHYDRO FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── CanopyHydrology Summary ────────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Canopy Hydrology" << std::endl;
    std::cout << "  Timesteps tested: " << (canhydPass + canhydFail)
              << std::endl;
    std::cout << "  PASS: " << canhydPass << "  FAIL: " << canhydFail
              << std::endl;
    std::cout << "  Tolerance (rtol): " << canhydRtol << std::endl;
    if (canhydFail > 0)
      std::cout << "  First failure at timestep: " << canhydFirstFail
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (canhydFail == 0)
      std::cout << "\n** PASS: Canopy hydrology matches Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << canhydFail
                << " canopy hydrology timestep(s) differ **\n" << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 4: CanopySunShadeFractions validation (natural patches)
  //
  //  Sets patch-level inputs from the "sunshade" routine in the diagnostic
  //  binary, runs ELMxxComputeCanopySunShadeFractions, then compares 7
  //  output fields against Fortran reference data.
  //
  //  Key note: The binary stores forc_solad/forc_solai as 1D (PAR band
  //  only). We scatter these into band 0 of the existing 2D views.
  // ════════════════════════════════════════════════════════════════════

  const double sunshadeRtol = 1.0e-12;
  int sunshadePass = 0, sunshadeFail = 0;
  int sunshadeFirstFail = -1;

  for (int ts : allTimesteps) {
    auto ssinp = reader.getInputs(ts, "sunshade");
    auto ssout = reader.getOutputs(ts, "sunshade");
    if (ssinp.empty() || ssout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> ssbuf1d;
    std::vector<int>    ssbufi1d;

    // Helper: set patch 1D real
    auto ssSetPatch1D = [&](const char *var, auto setFn) {
      auto it = ssinp.find(var);
      if (it == ssinp.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, ssbuf1d);
      ELMxxCall(setFn(elm, ssbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Helper: set patch 1D int
    auto ssSetPatch1DI = [&](const char *var, auto setFn) {
      auto it = ssinp.find(var);
      if (it == ssinp.end()) return;
      extractInt1D(it->second->int1d, natPatchFullIdx, ssbufi1d);
      ELMxxCall(setFn(elm, ssbufi1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Helper: set patch 1D PAR-only forcing into band 0 of existing 2D view.
    // Binary has 1D (npatches), ELMxx stores 2D (natPatches, 2).
    // We create a 2D buffer with band0=value, band1=0.
    auto ssSetPatchPAR = [&](const char *var, auto setFn) {
      auto it = ssinp.find(var);
      if (it == ssinp.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, ssbuf1d);
      // Build 2D LayoutLeft buffer: (natPatches, 2)
      std::vector<double> buf2d(numNaturalPatches * 2, 0.0);
      for (int i = 0; i < numNaturalPatches; ++i)
        buf2d[i] = ssbuf1d[i];  // band 0 at offset i, band 1 at offset NP+i
      int size2d[2] = {numNaturalPatches, 2};
      ELMxxCall(setFn(elm, buf2d.data(), size2d, &ierr), &ierr);
    };

    // ── Set patch-level inputs ──────────────────────────────────────
    ssSetPatch1D ("tlai_z",      ELMxxSetTlaiZ);
    ssSetPatch1D ("fsun_z",      ELMxxSetFsunZ);
    ssSetPatch1D ("elai",        ELMxxSetElai);
    ssSetPatch1D ("fabd_sun_z",  ELMxxSetFabdSunZ);
    ssSetPatch1D ("fabd_sha_z",  ELMxxSetFabdShaZ);
    ssSetPatch1D ("fabi_sun_z",  ELMxxSetFabiSunZ);
    ssSetPatch1D ("fabi_sha_z",  ELMxxSetFabiShaZ);
    ssSetPatch1DI("nrad",        ELMxxSetNrad);

    // PAR-only forcing: scatter 1D binary data into band 0 of 2D views
    ssSetPatchPAR("forc_solad",  ELMxxSetForcSolad);
    ssSetPatchPAR("forc_solai",  ELMxxSetForcSolai);

    // ── Compute ─────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeCanopySunShadeFractions(elm, &ierr), &ierr);

    // ── Get outputs and compare ─────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    auto ssCmpPatch1D = [&](const char *var, auto getFn) {
      auto it = ssout.find(var);
      if (it == ssout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natPatchFullIdx, expected);
      std::vector<double> computed(numNaturalPatches);
      ELMxxCall(getFn(elm, computed.data(), numNaturalPatches, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], sunshadeRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    // Patch-level outputs (7 fields)
    ssCmpPatch1D("parsun_z",   ELMxxGetParsunZ);
    ssCmpPatch1D("parsha_z",   ELMxxGetParshaZ);
    ssCmpPatch1D("laisun_z",   ELMxxGetLaisunZ);
    ssCmpPatch1D("laisha_z",   ELMxxGetLaishaZ);
    ssCmpPatch1D("laisun",     ELMxxGetLaisun);
    ssCmpPatch1D("laisha",     ELMxxGetLaisha);
    ssCmpPatch1D("fsun",       ELMxxGetFsun);

    if (timestepOK) {
      ++sunshadePass;
    } else {
      ++sunshadeFail;
      if (sunshadeFirstFail < 0) sunshadeFirstFail = ts;
      if (sunshadeFail <= 3 && mpi_rank == 0) {
        std::cerr << "SUNSHADE FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── CanopySunShadeFractions Summary ────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Canopy Sun/Shade Fractions" << std::endl;
    std::cout << "  Timesteps tested: " << (sunshadePass + sunshadeFail)
              << std::endl;
    std::cout << "  PASS: " << sunshadePass << "  FAIL: " << sunshadeFail
              << std::endl;
    std::cout << "  Tolerance (rtol): " << sunshadeRtol << std::endl;
    if (sunshadeFail > 0)
      std::cout << "  First failure at timestep: " << sunshadeFirstFail
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (sunshadeFail == 0)
      std::cout << "\n** PASS: Sun/shade fractions match Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << sunshadeFail
                << " sun/shade timestep(s) differ **\n" << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 5: CanopyTemperature validation (natural columns/patches)
  //
  //  Sets column-, patch-, and PFT-parameter inputs from the "cantemp"
  //  routine in the diagnostic binary, runs ELMxxComputeCanopyTemperature,
  //  then compares column-level and patch-level outputs against Fortran
  //  reference data.
  //
  //  Atmospheric forcing lives at the *topounit* level in the binary;
  //  we scatter to per-column (forc_pbot, forc_q, forc_th) and per-patch
  //  (forc_t, forc_hgt) using col_topounit / patch_topounit indices.
  //
  //  Soil-property 2D arrays in the binary have nlevgrnd = 15 columns;
  //  we extract only the first NLEVSOI = 10 levels since the kernel
  //  only uses hydrologically active soil layers.
  // ════════════════════════════════════════════════════════════════════

  static constexpr int NLEVTOT  = NLEVSNO + 15; // 5 + 15 = 20
  static constexpr int NLEVSOI  = 10;
  static constexpr int NLEVGRND = 15;
  static constexpr int NUMPFT_P1 = 17; // PFT types 0..16

  const double cantempRtol = 1.0e-12;
  int cantempPass = 0, cantempFail = 0;
  int cantempFirstFail = -1;

  // PFT parameters — constant across timesteps, set once from first timestep.
  {
    auto ctinp0 = reader.getInputs(allTimesteps[0], "cantemp");
    if (!ctinp0.empty()) {
      auto it_z0mr = ctinp0.find("z0mr_pft");
      if (it_z0mr != ctinp0.end())
        ELMxxCall(ELMxxSetZ0mrPft(elm, it_z0mr->second->real1d.data(),
                                  NUMPFT_P1, &ierr), &ierr);
      auto it_disp = ctinp0.find("displar_pft");
      if (it_disp != ctinp0.end())
        ELMxxCall(ELMxxSetDisplarPft(elm, it_disp->second->real1d.data(),
                                     NUMPFT_P1, &ierr), &ierr);
    }
  }

  for (int ts : allTimesteps) {
    auto ctinp = reader.getInputs(ts, "cantemp");
    auto ctout = reader.getOutputs(ts, "cantemp");
    if (ctinp.empty() || ctout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> ctbuf1d;
    std::vector<int>    ctbufi1d;
    std::vector<double> ctbuf2d;

    // ── Helper lambdas ─────────────────────────────────────────────
    auto ctSetCol1D = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      extract1D(it->second->real1d, natColFullIdx, ctbuf1d);
      ELMxxCall(setFn(elm, ctbuf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto ctSetCol1DI = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      extractInt1D(it->second->int1d, natColFullIdx, ctbufi1d);
      ELMxxCall(setFn(elm, ctbufi1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto ctSetCol2D = [&](const char *var, int dim2, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      extract2D(it->second->real2d, natColFullIdx, it->second->dim1, dim2,
                ctbuf2d);
      int sz[2] = {numNaturalColumns, dim2};
      ELMxxCall(setFn(elm, ctbuf2d.data(), sz, &ierr), &ierr);
    };

    auto ctSetPatch1D = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, ctbuf1d);
      ELMxxCall(setFn(elm, ctbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    auto ctSetPatch1DI = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      extractInt1D(it->second->int1d, natPatchFullIdx, ctbufi1d);
      ELMxxCall(setFn(elm, ctbufi1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Scatter topounit-level data → per-column using col_topounit.
    // col_topounit is 1-based in the binary.
    auto ctScatterTopo2Col = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      auto itTopo = ctinp.find("col_topounit");
      if (itTopo == ctinp.end()) return;
      ctbuf1d.resize(numNaturalColumns);
      for (int i = 0; i < numNaturalColumns; ++i) {
        int fullCol = natColFullIdx[i];
        int topo0 = itTopo->second->int1d[fullCol] - 1; // 1-based → 0-based
        ctbuf1d[i] = it->second->real1d[topo0];
      }
      ELMxxCall(setFn(elm, ctbuf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    // Scatter topounit-level data → per-patch using patch_topounit.
    auto ctScatterTopo2Patch = [&](const char *var, auto setFn) {
      auto it = ctinp.find(var);
      if (it == ctinp.end()) return;
      auto itTopo = ctinp.find("patch_topounit");
      if (itTopo == ctinp.end()) return;
      ctbuf1d.resize(numNaturalPatches);
      for (int i = 0; i < numNaturalPatches; ++i) {
        int fullPatch = natPatchFullIdx[i];
        int topo0 = itTopo->second->int1d[fullPatch] - 1; // 1-based → 0-based
        ctbuf1d[i] = it->second->real1d[topo0];
      }
      ELMxxCall(setFn(elm, ctbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // ── Set column-level inputs ─────────────────────────────────────
    ctSetCol1DI("snl",             ELMxxSetSnl);
    ctSetCol1D ("h2osno",          ELMxxSetH2osno);
    ctSetCol1D ("frac_sno",        ELMxxSetFracSno);
    ctSetCol1D ("frac_sno_eff",    ELMxxSetFracSnoEff);
    ctSetCol1D ("frac_h2osfc",     ELMxxSetFracH2osfc);
    ctSetCol1D ("h2osfc",          ELMxxSetH2osfc);
    ctSetCol1D ("t_h2osfc",        ELMxxSetTH2osfc);
    ctSetCol1D ("smpmin",          ELMxxSetSmpmin);

    // 2D snow+soil arrays (nc × NLEVTOT = 20)
    ctSetCol2D("t_soisno",    NLEVTOT, ELMxxSetTSoisno);
    ctSetCol2D("h2osoi_liq",  NLEVTOT, ELMxxSetH2osoiLiq);
    ctSetCol2D("h2osoi_ice",  NLEVTOT, ELMxxSetH2osoiIce);
    ctSetCol2D("dz",          NLEVTOT, ELMxxSetDz);

    // 2D soil-only properties (nc × NLEVSOI = 10, from binary nc × NLEVGRND = 15)
    ctSetCol2D("watsat", NLEVSOI, ELMxxSetWatsat);
    ctSetCol2D("watfc",  NLEVSOI, ELMxxSetWatfc);
    ctSetCol2D("sucsat", NLEVSOI, ELMxxSetSucsat);
    ctSetCol2D("bsw",    NLEVSOI, ELMxxSetBsw);

    // Topounit → column forcing
    ctScatterTopo2Col("forc_pbot", ELMxxSetForcPbotCol);
    ctScatterTopo2Col("forc_q",    ELMxxSetForcQCol);
    ctScatterTopo2Col("forc_th",   ELMxxSetForcThCol);

    // ── Set patch-level inputs ──────────────────────────────────────
    ctSetPatch1D ("elai",       ELMxxSetElai);
    ctSetPatch1D ("esai",       ELMxxSetEsai);
    ctSetPatch1D ("htop",       ELMxxSetHtop);
    ctSetPatch1D ("wtcol",      ELMxxSetWtcol);
    ctSetPatch1DI("frac_veg_nosno", ELMxxSetFracVegNosno);
    ctSetPatch1DI("patch_itype",    ELMxxSetPatchItype);

    // Topounit → patch forcing
    ctScatterTopo2Patch("forc_t",   ELMxxSetForcT);
    ctScatterTopo2Patch("forc_hgt", ELMxxSetForcHgtPatch);

    // ── Compute ─────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeCanopyTemperature(elm, &ierr), &ierr);

    // ── Get outputs and compare ─────────────────────────────────────
    bool timestepOK = true;
    std::string failDetails;

    auto ctCmpCol1D = [&](const char *var, auto getFn) {
      auto it = ctout.find(var);
      if (it == ctout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natColFullIdx, expected);
      std::vector<double> computed(numNaturalColumns);
      ELMxxCall(getFn(elm, computed.data(), numNaturalColumns, &ierr), &ierr);
      for (int i = 0; i < numNaturalColumns; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], cantempRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    auto ctCmpCol2D = [&](const char *var, int dim2, auto getFn) {
      auto it = ctout.find(var);
      if (it == ctout.end()) return;
      std::vector<double> expected;
      extract2D(it->second->real2d, natColFullIdx, it->second->dim1, dim2,
                expected);
      std::vector<double> computed(numNaturalColumns * dim2);
      int sz[2] = {numNaturalColumns, dim2};
      ELMxxCall(getFn(elm, computed.data(), sz, &ierr), &ierr);
      for (int i = 0; i < numNaturalColumns * dim2; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], cantempRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            int ci = i / dim2, ji = i % dim2;
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << ci << "," << ji
                << "]: computed=" << computed[i]
                << " expected=" << expected[i] << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    auto ctCmpPatch1D = [&](const char *var, auto getFn) {
      auto it = ctout.find(var);
      if (it == ctout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natPatchFullIdx, expected);
      std::vector<double> computed(numNaturalPatches);
      ELMxxCall(getFn(elm, computed.data(), numNaturalPatches, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches; ++i) {
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], cantempRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    // Column-level outputs (17 fields)
    ctCmpCol1D("t_grnd",       ELMxxGetTGrnd);
    ctCmpCol1D("emg",          ELMxxGetEmg);
    ctCmpCol1D("htvp",         ELMxxGetHtvp);
    ctCmpCol1D("zii",          ELMxxGetZii);
    ctCmpCol1D("z0mg",         ELMxxGetZ0mg);
    ctCmpCol1D("z0hg",         ELMxxGetZ0hg);
    ctCmpCol1D("z0qg",         ELMxxGetZ0qg);
    ctCmpCol1D("qg",           ELMxxGetQg);
    ctCmpCol1D("qg_snow",      ELMxxGetQgSnow);
    ctCmpCol1D("qg_soil",      ELMxxGetQgSoil);
    ctCmpCol1D("qg_h2osfc",    ELMxxGetQgH2osfc);
    ctCmpCol1D("dqgdT",        ELMxxGetDqgdT);
    ctCmpCol1D("soilalpha",    ELMxxGetSoilalpha);
    ctCmpCol1D("soilbeta",     ELMxxGetSoilbeta);
    ctCmpCol1D("t_h2osfc_bef", ELMxxGetTH2osfcBef);
    ctCmpCol1D("thv",          ELMxxGetThv);
    // NOTE: soilalpha_u and rootr_road_perv are urban-only; skipped.

    // Column-level 2D output
    ctCmpCol2D("t_ssbef", NLEVTOT, ELMxxGetTSsbef);

    // Patch-level outputs (19 fields)
    ctCmpPatch1D("emv",              ELMxxGetEmv);
    ctCmpPatch1D("thm",             ELMxxGetThm);
    ctCmpPatch1D("z0m",             ELMxxGetZ0m);
    ctCmpPatch1D("z0mv",            ELMxxGetZ0mv);
    ctCmpPatch1D("z0hv",            ELMxxGetZ0hv);
    ctCmpPatch1D("z0qv",            ELMxxGetZ0qv);
    ctCmpPatch1D("displa",          ELMxxGetDispla);
    ctCmpPatch1D("forc_hgt_u_patch", ELMxxGetForcHgtUPatch);
    ctCmpPatch1D("forc_hgt_t_patch", ELMxxGetForcHgtTPatch);
    ctCmpPatch1D("forc_hgt_q_patch", ELMxxGetForcHgtQPatch);
    ctCmpPatch1D("eflx_sh_tot",     ELMxxGetEflxShTot);
    ctCmpPatch1D("eflx_lh_tot",     ELMxxGetEflxLhTot);
    ctCmpPatch1D("cgrnd",           ELMxxGetCgrnd);
    ctCmpPatch1D("cgrnds",          ELMxxGetCgrnds);
    ctCmpPatch1D("cgrndl",          ELMxxGetCgrndl);
    ctCmpPatch1D("qflx_evap_tot",   ELMxxGetQflxEvapTot);
    ctCmpPatch1D("qflx_evap_veg",   ELMxxGetQflxEvapVeg);
    ctCmpPatch1D("qflx_tran_veg",   ELMxxGetQflxTranVeg);
    ctCmpPatch1D("eflx_sh_veg",     ELMxxGetEflxShVeg);

    if (timestepOK) {
      ++cantempPass;
    } else {
      ++cantempFail;
      if (cantempFirstFail < 0) cantempFirstFail = ts;
      if (cantempFail <= 3 && mpi_rank == 0) {
        std::cerr << "CANTEMP FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── CanopyTemperature Summary ──────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Canopy Temperature" << std::endl;
    std::cout << "  Timesteps tested: " << (cantempPass + cantempFail)
              << std::endl;
    std::cout << "  PASS: " << cantempPass << "  FAIL: " << cantempFail
              << std::endl;
    std::cout << "  Tolerance (rtol): " << cantempRtol << std::endl;
    if (cantempFail > 0)
      std::cout << "  First failure at timestep: " << cantempFirstFail
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (cantempFail == 0)
      std::cout << "\n** PASS: Canopy temperature matches Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << cantempFail
                << " canopy temperature timestep(s) differ **\n" << std::endl;
  }

  // ════════════════════════════════════════════════════════════════════
  //  Phase 6 — BareGroundFluxes  (routine name: "bgflux")
  //
  //  Sets column-, patch-, and topounit-scattered inputs from the
  //  "bgflux" routine in the diagnostic binary in two stages:
  //    (a) CanopyTemperature-level inputs (needed to populate state)
  //    (b) BareGroundFluxes-specific forcing (forc_u, forc_v, forc_rho, ugust)
  //
  //  Then runs both CanopyTemperature and BareGroundFluxes, and compares
  //  the 23 patch-level outputs against Fortran reference data.
  //
  //  Note: Many bgflux inputs are *outputs* of CanopyTemperature
  //  (t_grnd, z0mg, qg, soilbeta, thv, etc.).  The diagnostic binary
  //  provides these independently, so we set all inputs explicitly and
  //  run only BareGroundFluxes without prior CanopyTemperature.
  //
  //  However, the kernel reads CanopyTemperature outputs from the model
  //  state, so we set them as bgflux column/patch inputs directly.
  // ════════════════════════════════════════════════════════════════════

  const double bgfluxRtol = 1.0e-12;
  int bgfluxPass = 0, bgfluxFail = 0;
  int bgfluxFirstFail = -1;

  for (int ts : allTimesteps) {
    auto bginp = reader.getInputs(ts, "bgflux");
    auto bgout = reader.getOutputs(ts, "bgflux");
    if (bginp.empty() || bgout.empty())
      continue;

    // ── Temporary buffers ──────────────────────────────────────────
    std::vector<double> bgbuf1d;
    std::vector<int>    bgbufi1d;
    std::vector<double> bgbuf2d;

    // ── Helper lambdas ─────────────────────────────────────────────
    auto bgSetCol1D = [&](const char *var, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      extract1D(it->second->real1d, natColFullIdx, bgbuf1d);
      ELMxxCall(setFn(elm, bgbuf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto bgSetCol1DI = [&](const char *var, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      extractInt1D(it->second->int1d, natColFullIdx, bgbufi1d);
      ELMxxCall(setFn(elm, bgbufi1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    auto bgSetCol2D = [&](const char *var, int dim2, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      extract2D(it->second->real2d, natColFullIdx, it->second->dim1, dim2,
                bgbuf2d);
      int sz[2] = {numNaturalColumns, dim2};
      ELMxxCall(setFn(elm, bgbuf2d.data(), sz, &ierr), &ierr);
    };

    auto bgSetPatch1D = [&](const char *var, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      extract1D(it->second->real1d, natPatchFullIdx, bgbuf1d);
      ELMxxCall(setFn(elm, bgbuf1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    auto bgSetPatch1DI = [&](const char *var, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      extractInt1D(it->second->int1d, natPatchFullIdx, bgbufi1d);
      ELMxxCall(setFn(elm, bgbufi1d.data(), numNaturalPatches, &ierr), &ierr);
    };

    // Scatter topounit-level → per-column
    // bgflux has no col_topounit, so derive it from patch_topounit + patch_column
    std::vector<int> bgColTopounit(numNaturalColumns, -1);
    {
      auto itPC = bginp.find("patch_column");
      auto itPT = bginp.find("patch_topounit");
      if (itPC != bginp.end() && itPT != bginp.end()) {
        for (int i = 0; i < numNaturalPatches; ++i) {
          int fullPatch = natPatchFullIdx[i];
          int fullCol0 = itPC->second->int1d[fullPatch] - 1;
          int natCol = fullColToNat[fullCol0];
          if (natCol >= 0 && bgColTopounit[natCol] < 0)
            bgColTopounit[natCol] = itPT->second->int1d[fullPatch] - 1;
        }
      }
    }

    auto bgScatterTopo2Col = [&](const char *var, auto setFn) {
      auto it = bginp.find(var);
      if (it == bginp.end()) return;
      bgbuf1d.resize(numNaturalColumns);
      for (int i = 0; i < numNaturalColumns; ++i) {
        int topo0 = bgColTopounit[i];
        bgbuf1d[i] = (topo0 >= 0) ? it->second->real1d[topo0] : 0.0;
      }
      ELMxxCall(setFn(elm, bgbuf1d.data(), numNaturalColumns, &ierr), &ierr);
    };

    // ── Set column-level inputs (CanopyTemperature state) ───────────
    bgSetCol1DI("snl",          ELMxxSetSnl);
    bgSetCol1D ("t_grnd",       ELMxxSetTGrnd);
    bgSetCol1D ("thv",          ELMxxSetThv);
    bgSetCol1D ("zii",          ELMxxSetZii);
    bgSetCol1D ("emg",          ELMxxSetEmg);
    bgSetCol1D ("htvp",         ELMxxSetHtvp);
    bgSetCol1D ("z0mg",         ELMxxSetZ0mg);
    bgSetCol1D ("z0hg",         ELMxxSetZ0hg);
    bgSetCol1D ("z0qg",         ELMxxSetZ0qg);
    bgSetCol1D ("qg",           ELMxxSetQg);
    bgSetCol1D ("qg_snow",      ELMxxSetQgSnow);
    bgSetCol1D ("qg_soil",      ELMxxSetQgSoil);
    bgSetCol1D ("qg_h2osfc",    ELMxxSetQgH2osfc);
    bgSetCol1D ("dqgdT",        ELMxxSetDqgdT);
    bgSetCol1D ("soilbeta",     ELMxxSetSoilbeta);
    bgSetCol1D ("frac_sno",     ELMxxSetFracSno);
    bgSetCol1D ("t_h2osfc",     ELMxxSetTH2osfc);

    // 2D arrays (same layout as cantemp)
    bgSetCol2D("t_soisno",    NLEVTOT,  ELMxxSetTSoisno);
    bgSetCol2D("h2osoi_liq",  NLEVTOT,  ELMxxSetH2osoiLiq);
    bgSetCol2D("h2osoi_ice",  NLEVTOT,  ELMxxSetH2osoiIce);
    bgSetCol2D("dz",          NLEVTOT,  ELMxxSetDz);
    bgSetCol2D("watsat",      NLEVSOI,  ELMxxSetWatsat);

    // Topounit → column forcing
    bgScatterTopo2Col("forc_th",   ELMxxSetForcThCol);
    bgScatterTopo2Col("forc_pbot", ELMxxSetForcPbotCol);
    bgScatterTopo2Col("forc_q",    ELMxxSetForcQCol);
    bgScatterTopo2Col("forc_u",    ELMxxSetForcUCol);
    bgScatterTopo2Col("forc_v",    ELMxxSetForcVCol);
    bgScatterTopo2Col("forc_rho",  ELMxxSetForcRhoCol);
    bgScatterTopo2Col("ugust",     ELMxxSetUgustCol);

    // ── Set patch-level inputs ──────────────────────────────────────
    bgSetPatch1DI("frac_veg_nosno", ELMxxSetFracVegNosno);
    bgSetPatch1D ("thm",            ELMxxSetThm);
    bgSetPatch1D ("forc_hgt_u_patch", ELMxxSetForcHgtUPatch);
    bgSetPatch1D ("forc_hgt_t_patch", ELMxxSetForcHgtTPatch);
    bgSetPatch1D ("forc_hgt_q_patch", ELMxxSetForcHgtQPatch);

    // ── Compute ─────────────────────────────────────────────────────
    ELMxxCall(ELMxxComputeBareGroundFluxes(elm, &ierr), &ierr);

    // ── Read frac_veg_nosno for comparison filtering ────────────────
    // BareGroundFluxes only executes for bare-ground patches
    // (frac_veg_nosno==0).  Vegetated patch outputs are set by the
    // not-yet-implemented CanopyFluxes, so we must skip them here.
    std::vector<int> bgFracVegNosno(numNaturalPatches, 1);
    {
      auto it = bginp.find("frac_veg_nosno");
      if (it != bginp.end())
        extractInt1D(it->second->int1d, natPatchFullIdx, bgFracVegNosno);
    }

    // ── Get outputs and compare (bare-ground patches only) ──────────
    bool timestepOK = true;
    std::string failDetails;

    auto bgCmpPatch1D = [&](const char *var, auto getFn) {
      auto it = bgout.find(var);
      if (it == bgout.end()) return;
      std::vector<double> expected;
      extract1D(it->second->real1d, natPatchFullIdx, expected);
      std::vector<double> computed(numNaturalPatches);
      ELMxxCall(getFn(elm, computed.data(), numNaturalPatches, &ierr), &ierr);
      for (int i = 0; i < numNaturalPatches; ++i) {
        if (bgFracVegNosno[i] != 0) continue; // skip vegetated patches
        if (std::fabs(expected[i]) >= SPVAL_THRESHOLD) continue;
        if (!relClose(computed[i], expected[i], bgfluxRtol)) {
          timestepOK = false;
          if (failDetails.size() < 800) {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(17);
            oss << "  " << var << "[" << i << "]: computed=" << computed[i]
                << " expected=" << expected[i]
                << " rdiff=" << (std::fabs(computed[i] - expected[i]) /
                     std::max(std::fabs(expected[i]), 1e-30)) << "\n";
            failDetails += oss.str();
          }
        }
      }
    };

    // 23 patch-level outputs
    bgCmpPatch1D("dlrad",          ELMxxGetDlrad);
    bgCmpPatch1D("ulrad",          ELMxxGetUlrad);
    bgCmpPatch1D("cgrnds",         ELMxxGetCgrnds);
    bgCmpPatch1D("cgrndl",         ELMxxGetCgrndl);
    bgCmpPatch1D("cgrnd",          ELMxxGetCgrnd);
    bgCmpPatch1D("taux",           ELMxxGetTaux);
    bgCmpPatch1D("tauy",           ELMxxGetTauy);
    bgCmpPatch1D("eflx_sh_grnd",   ELMxxGetEflxShGrnd);
    bgCmpPatch1D("eflx_sh_tot",    ELMxxGetEflxShTot);
    bgCmpPatch1D("eflx_sh_snow",   ELMxxGetEflxShSnow);
    bgCmpPatch1D("eflx_sh_soil",   ELMxxGetEflxShSoil);
    bgCmpPatch1D("eflx_sh_h2osfc", ELMxxGetEflxShH2osfc);
    bgCmpPatch1D("qflx_evap_soi",  ELMxxGetQflxEvapSoi);
    bgCmpPatch1D("qflx_evap_tot",  ELMxxGetQflxEvapTot);
    bgCmpPatch1D("qflx_ev_snow",   ELMxxGetQflxEvSnow);
    bgCmpPatch1D("qflx_ev_soil",   ELMxxGetQflxEvSoil);
    bgCmpPatch1D("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc);
    bgCmpPatch1D("t_ref2m",        ELMxxGetTRef2m);
    bgCmpPatch1D("q_ref2m",        ELMxxGetQRef2m);
    bgCmpPatch1D("rh_ref2m",       ELMxxGetRhRef2m);
    bgCmpPatch1D("t_ref2m_r",      ELMxxGetTRef2mR);
    bgCmpPatch1D("rh_ref2m_r",     ELMxxGetRhRef2mR);
    bgCmpPatch1D("ram1",           ELMxxGetRam1);

    if (timestepOK) {
      ++bgfluxPass;
    } else {
      ++bgfluxFail;
      if (bgfluxFirstFail < 0) bgfluxFirstFail = ts;
      if (bgfluxFail <= 3 && mpi_rank == 0) {
        std::cerr << "BGFLUX FAIL timestep " << ts << ":\n" << failDetails;
      }
    }
  }

  // ── BareGroundFluxes Summary ───────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
    std::cout << "  Bare Ground Fluxes" << std::endl;
    std::cout << "  Timesteps tested: " << (bgfluxPass + bgfluxFail)
              << std::endl;
    std::cout << "  PASS: " << bgfluxPass << "  FAIL: " << bgfluxFail
              << std::endl;
    std::cout << "  Tolerance (rtol): " << bgfluxRtol << std::endl;
    if (bgfluxFail > 0)
      std::cout << "  First failure at timestep: " << bgfluxFirstFail
                << std::endl;
    std::cout << "════════════════════════════════════════════" << std::endl;

    if (bgfluxFail == 0)
      std::cout << "\n** PASS: Bare ground fluxes matches Fortran reference **\n"
                << std::endl;
    else
      std::cout << "\n** FAIL: " << bgfluxFail
                << " bare ground flux timestep(s) differ **\n" << std::endl;
  }

  // ── Cleanup ────────────────────────────────────────────────────────
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "Driver complete." << std::endl;

  ELMxxKokkosFinalize();
  MPI_Finalize();
  return (numFail == 0 && urbanFail == 0 && canhydFail == 0 && sunshadeFail == 0 && cantempFail == 0 && bgfluxFail == 0) ? 0 : 1;
}
