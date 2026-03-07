#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <cmath>
#include <iostream>
#include <mpi.h>

static constexpr int NUMRAD   = 2;
static constexpr int NLEVSNO  = 5;
static constexpr int NLYR     = NLEVSNO + 1;

int main(int argc, char **argv) {
  // Initialize MPI
  MPI_Init(&argc, &argv);

  int mpi_rank, mpi_size;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

  // Initialize Kokkos
  ELMxxKokkosInitialize();

  if (mpi_rank == 0) {
    std::cout << "=== ELMxx C++ Driver ===" << std::endl;
    std::cout << "MPI Size: " << mpi_size << std::endl;
    ELMxxKokkosPrintConfiguration();
  }

  // Create ELMxx model — 1 column, 1 patch (bare ground, no snow)
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  const int nCols    = 1;
  const int nPatches = 1;

  ELMxxCall(ELMxxCreate(nCols, nPatches, &elm, &ierr), &ierr);

  if (mpi_rank == 0) {
    std::cout << "Created ELMxx model (" << nCols << " cols, "
              << nPatches << " patches)" << std::endl;
  }

  // ── Set SurfaceRadiation inputs (bare-ground tropical scenario) ────
  int snl = 0;
  double snow_depth = 0.0, frac_sno = 0.0;
  ELMxxCall(ELMxxSetSnl(elm, &snl, 1, &ierr), &ierr);
  ELMxxCall(ELMxxSetSnowDepth(elm, &snow_depth, 1, &ierr), &ierr);
  ELMxxCall(ELMxxSetFracSno(elm, &frac_sno, 1, &ierr), &ierr);

  int sz2[2] = {1, NUMRAD};
  double albgrd[2] = {0.10, 0.20};
  double albgri[2] = {0.10, 0.20};
  ELMxxCall(ELMxxSetAlbgrd(elm, albgrd, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetAlbgri(elm, albgri, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetAlbsod(elm, albgrd, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetAlbsoi(elm, albgri, sz2, &ierr), &ierr);

  double albsnd[2] = {0.80, 0.40}, albsni[2] = {0.80, 0.40};
  ELMxxCall(ELMxxSetAlbsndHst(elm, albsnd, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetAlbsniHst(elm, albsni, sz2, &ierr), &ierr);

  int szS[2] = {1, NLYR};
  double flx_zero[NLYR] = {0};
  ELMxxCall(ELMxxSetFlxAbsdv(elm, flx_zero, szS, &ierr), &ierr);
  ELMxxCall(ELMxxSetFlxAbsdn(elm, flx_zero, szS, &ierr), &ierr);
  ELMxxCall(ELMxxSetFlxAbsiv(elm, flx_zero, szS, &ierr), &ierr);
  ELMxxCall(ELMxxSetFlxAbsin(elm, flx_zero, szS, &ierr), &ierr);

  int pc = 0;
  ELMxxCall(ELMxxSetPatchColumn(elm, &pc, 1, &ierr), &ierr);

  double solad[2] = {200.0, 300.0}, solai[2] = {50.0, 100.0};
  ELMxxCall(ELMxxSetForcSolad(elm, solad, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetForcSolai(elm, solai, sz2, &ierr), &ierr);

  double albd_p[2] = {0.10, 0.20}, albi_p[2] = {0.10, 0.20};
  ELMxxCall(ELMxxSetAlbd(elm, albd_p, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetAlbi(elm, albi_p, sz2, &ierr), &ierr);

  double fabd_p[2] = {0.0, 0.0}, fabi_p[2] = {0.0, 0.0};
  ELMxxCall(ELMxxSetFabd(elm, fabd_p, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetFabi(elm, fabi_p, sz2, &ierr), &ierr);

  double ftdd_p[2] = {1.0, 1.0}, ftid_p[2] = {0.0, 0.0}, ftii_p[2] = {1.0, 1.0};
  ELMxxCall(ELMxxSetFtdd(elm, ftdd_p, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetFtid(elm, ftid_p, sz2, &ierr), &ierr);
  ELMxxCall(ELMxxSetFtii(elm, ftii_p, sz2, &ierr), &ierr);

  double elai = 0.0, fsun = 0.0;
  ELMxxCall(ELMxxSetElai(elm, &elai, 1, &ierr), &ierr);
  ELMxxCall(ELMxxSetFsun(elm, &fsun, 1, &ierr), &ierr);

  // ── Compute SurfaceRadiation ──────────────────────────────────────
  ELMxxCall(ELMxxComputeSurfaceRadiation(elm, &ierr), &ierr);

  // ── Get and print outputs ─────────────────────────────────────────
  double fsa, fsr, sabv, sabg, sabg_soil, sabg_snow, parveg;
  ELMxxCall(ELMxxGetFsa(elm, &fsa, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetFsr(elm, &fsr, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetSabv(elm, &sabv, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetSabg(elm, &sabg, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetSabgSoil(elm, &sabg_soil, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetSabgSnow(elm, &sabg_snow, 1, &ierr), &ierr);
  ELMxxCall(ELMxxGetParveg(elm, &parveg, 1, &ierr), &ierr);

  if (mpi_rank == 0) {
    std::cout << "\n--- SurfaceRadiation outputs ---" << std::endl;
    std::cout << "  fsa       = " << fsa   << " W/m²  (expected 545)" << std::endl;
    std::cout << "  fsr       = " << fsr   << " W/m²  (expected 105)" << std::endl;
    std::cout << "  sabv      = " << sabv  << " W/m²  (expected 0)"   << std::endl;
    std::cout << "  sabg      = " << sabg  << " W/m²  (expected 545)" << std::endl;
    std::cout << "  sabg_soil = " << sabg_soil << " W/m²" << std::endl;
    std::cout << "  sabg_snow = " << sabg_snow << " W/m²" << std::endl;
    std::cout << "  parveg    = " << parveg << " W/m²"    << std::endl;

    // Quick sanity check
    if (std::fabs(fsa - 545.0) < 1.0e-10 && std::fabs(fsr - 105.0) < 1.0e-10) {
      std::cout << "\n** PASS: SurfaceRadiation outputs match expected values **"
                << std::endl;
    } else {
      std::cout << "\n** FAIL: unexpected output values **" << std::endl;
    }
  }

  // Destroy
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0)
    std::cout << "\nDriver complete." << std::endl;

  ELMxxKokkosFinalize();
  MPI_Finalize();
  return 0;
}
