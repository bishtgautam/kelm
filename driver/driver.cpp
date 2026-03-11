/// @file driver.cpp
/// Minimal ELMxx production driver.
///
/// Reads an ELM ELMDIAG1 diagnostic binary, discovers topology, sets initial
/// state + forcing per timestep, runs the full physics sequence, and reports
/// summary statistics.
///
/// Usage:  mpirun -n 1 elmxx_driver /path/to/elm_diagnostics.bin

#include "private/DiagnosticReader.h"
#include "private/Topology.h"
#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <iostream>
#include <mpi.h>
#include <string>
#include <vector>

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  int mpi_rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  ELMxxKokkosInitialize();

  if (argc < 2) {
    if (mpi_rank == 0)
      std::cerr << "Usage: " << argv[0] << " <elm_diagnostics.bin>\n";
    ELMxxKokkosFinalize();
    MPI_Finalize();
    return 1;
  }

  // ── Read binary + discover topology ──
  elmxx::DiagnosticReader reader(argv[1]);
  auto ts_all = reader.timesteps();

  using elmxx::NaturalTopology, elmxx::UrbanTopology;
  auto nat = NaturalTopology::discover(reader, ts_all[0]);
  auto urb = UrbanTopology::discover(reader, ts_all[0]);

  if (mpi_rank == 0) {
    std::cout << "ELMxx driver: " << nat.numColumns << " natural cols, "
              << nat.numPatches << " patches, "
              << urb.numLandunits << " urban LUs, "
              << reader.num_timesteps() << " timesteps\n";
  }

  // ── Create model ──
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCall(ELMxxCreate(nat.numColumns, nat.numPatches,
                        urb.numLandunits, &elm, &ierr), &ierr);
  ELMxxCall(ELMxxSetPatchColumn(elm, nat.patchColumn.data(),
                                nat.numPatches, &ierr), &ierr);

  // ── Timestep loop ──
  const double dtime = 1800.0; // 30 minutes
  for (int ts : ts_all) {
    // TODO: set forcing and initial state from external data source
    //   ELMxxSetForcSolad(elm, ..., &ierr);
    //   ELMxxSetForcSolai(elm, ..., &ierr);
    //   ELMxxSetForcT(elm, ..., &ierr);
    //   ELMxxSetForcRain(elm, ..., &ierr);
    //   ELMxxSetForcSnow(elm, ..., &ierr);
    //   ELMxxSetForcLwradCol(elm, ..., &ierr);

    // ── Physics sequence ──
    ELMxxCall(ELMxxComputeSurfaceRadiation(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeUrbanRadiation(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeCanopyHydrology(elm, dtime, &ierr), &ierr);
    ELMxxCall(ELMxxComputeCanopySunShadeFractions(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeCanopyTemperature(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeBareGroundFluxes(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeCanopyFluxes(elm, dtime, &ierr), &ierr);
    ELMxxCall(ELMxxComputeUrbanFluxes(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeSoilTemperature(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeSoilFluxes(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeSurfRunInfil(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeRootWaterUpdate(elm, &ierr), &ierr);
    ELMxxCall(ELMxxComputeHydrologyDrainage(elm, &ierr), &ierr);

    if (mpi_rank == 0 && (ts == ts_all.front() || ts == ts_all.back()))
      std::cout << "  Timestep " << ts << " complete\n";
  }

  // ── Cleanup ──
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);
  ELMxxKokkosFinalize();
  MPI_Finalize();

  if (mpi_rank == 0)
    std::cout << "Done (" << ts_all.size() << " timesteps)\n";
  return 0;
}
