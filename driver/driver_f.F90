program elmxx_driver_f
#include "ELMxxFortranMacros.h"
  use iso_c_binding
  use mpi
  use elmxx_mod
  use elmxx_kokkos_interface
  implicit none

  integer :: ierr, mpi_rank, mpi_size
  type(ELMxxStateType) :: state
  integer(c_int) :: numNaturalColumns, numNaturalPatches, status

  ! Initialize MPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, ierr)

  ! Initialize Kokkos (via C++ wrapper)
  call ELMxxKokkosInitialize()

  if (mpi_rank == 0) then
    write(*,*) '=== ELMxx Fortran Driver ==='
    write(*,*) 'MPI Size: ', mpi_size
    call ELMxxKokkosPrintConfiguration()
  end if

  ! Create ELMxx state object
  numNaturalColumns = 10
  numNaturalPatches = 10
  ELMxxCallA(ELMxxCreate(numNaturalColumns, numNaturalPatches, state, status))

  if (mpi_rank == 0) then
    write(*,*) 'Created ELMxx state with ', numNaturalColumns, &
               ' natural columns, ', numNaturalPatches, ' natural patches'
  end if

  ! Phase 1+: set data, compute physics, etc.

  ! Destroy ELMxx state
  ELMxxCallA(ELMxxDestroy(state, status))

  if (mpi_rank == 0) then
    write(*,*) 'Destroyed ELMxx state'
  end if

  ! Finalize Kokkos and MPI
  call ELMxxKokkosFinalize()
  call MPI_Finalize(ierr)

contains

  subroutine ELMxxError(mpi_rank, line, status)
    integer, intent(in) :: mpi_rank, line
    integer(c_int), intent(in) :: status
    write(*,*) 'ELMxx error on rank ', mpi_rank, ' at line ', line, &
               ' status = ', status
    call MPI_Abort(MPI_COMM_WORLD, int(status), ierr)
  end subroutine ELMxxError

end program elmxx_driver_f
