#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <iostream>
#include <mpi.h>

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

  // Create ELMxx state
  ELMxxState state = nullptr;
  ELMxxErrorCode ierr;
  const int numNaturalColumns = 10;
  const int numNaturalPatches = 10;

  ELMxxCall(ELMxxCreate(numNaturalColumns, numNaturalPatches, &state, &ierr),
            &ierr);

  if (mpi_rank == 0) {
    std::cout << "Created ELMxx state with " << numNaturalColumns
              << " natural columns, " << numNaturalPatches
              << " natural patches" << std::endl;
  }

  // Phase 1+: set data, compute physics, etc.

  // Destroy ELMxx state
  ELMxxCall(ELMxxDestroy(&state, &ierr), &ierr);

  if (mpi_rank == 0) {
    std::cout << "Destroyed ELMxx state" << std::endl;
  }

  // Finalize Kokkos and MPI
  ELMxxKokkosFinalize();
  MPI_Finalize();

  return 0;
}
