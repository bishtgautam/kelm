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

  // Create ELMxx model
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  const int numNaturalColumns = 10;
  const int numNaturalPatches = 10;

  ELMxxCall(ELMxxCreate(numNaturalColumns, numNaturalPatches, &elm, &ierr),
            &ierr);

  if (mpi_rank == 0) {
    std::cout << "Created ELMxx model with " << numNaturalColumns
              << " natural columns, " << numNaturalPatches
              << " natural patches" << std::endl;
  }

  // Phase 1+: set data, compute physics, etc.

  // Destroy ELMxx model
  ELMxxCall(ELMxxDestroy(&elm, &ierr), &ierr);

  if (mpi_rank == 0) {
    std::cout << "Destroyed ELMxx model" << std::endl;
  }

  // Finalize Kokkos and MPI
  ELMxxKokkosFinalize();
  MPI_Finalize();

  return 0;
}
