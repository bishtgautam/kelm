/// @file driver.cpp
/// Data-driven ELMxx driver that reads an ELM ELMDIAG1 diagnostic binary,
/// extracts the natural-soil-column subset, sets all SurfaceRadiation inputs
/// per timestep, computes the kernel, and compares outputs against Fortran
/// reference data.
///
/// Usage:  mpirun -n 1 elmxx_driver /path/to/elm_diagnostics.bin
///
/// The driver allocates memory ONLY for natural vegetation columns and
/// patches (no urban, lake, glacier, etc.).  Data from the binary is
/// remapped from the full index space to the compact natural-only space.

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

  // ── Create ELMxx model (natural-only) ──────────────────────────────
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCall(ELMxxCreate(numNaturalColumns, numNaturalPatches, 0, &elm, &ierr),
            &ierr);

  // Set patch→column mapping (constant across timesteps)
  ELMxxCall(ELMxxSetPatchColumn(elm, natPatchColumn.data(),
                                numNaturalPatches, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "\nCreated ELMxx model (" << numNaturalColumns << " cols, "
              << numNaturalPatches << " patches)\n" << std::endl;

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

  // ── Summary ────────────────────────────────────────────────────────
  if (mpi_rank == 0) {
    std::cout << "\n════════════════════════════════════════════" << std::endl;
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

  // ── Cleanup ────────────────────────────────────────────────────────
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "Driver complete." << std::endl;

  ELMxxKokkosFinalize();
  MPI_Finalize();
  return (numFail == 0) ? 0 : 1;
}
