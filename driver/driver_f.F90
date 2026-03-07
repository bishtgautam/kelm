program elmxx_driver_f
#include "ELMxxFortranMacros.h"
  use iso_c_binding
  use mpi
  use elmxx_mod
  use elmxx_kokkos_interface
  implicit none

  integer :: ierr, mpi_rank, mpi_size
  type(ELMxxType) :: elm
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

  ! -----------------------------------------------------------
  !  Bare-ground scenario: 1 column, 1 patch, no snow, no veg
  !  Incoming: VIS_d=200, VIS_i=50, NIR_d=300, NIR_i=100
  !  Ground albedo (direct/diffuse): VIS 0.10, NIR 0.20
  !  Expected: sabg = fsa = 545,  fsr = 105
  ! -----------------------------------------------------------
  numNaturalColumns = 1
  numNaturalPatches = 1
  ELMxxCallA(ELMxxCreate(numNaturalColumns, numNaturalPatches, 0, elm, status))

  if (mpi_rank == 0) then
    write(*,*) 'Created ELMxx model (1 column, 1 patch)'
  end if

  ! ---- Column-level setters ----
  block
    integer(c_int) :: snl_v(1)
    real(c_double) :: snow_depth_v(1), frac_sno_v(1)
    real(c_double) :: albgrd_v(2), albgri_v(2)
    real(c_double) :: albsod_v(2), albsoi_v(2)
    real(c_double) :: albsnd_v(2), albsni_v(2)
    real(c_double) :: flx_absdv_v(6), flx_absdn_v(6)
    real(c_double) :: flx_absiv_v(6), flx_absin_v(6)
    integer(c_int) :: sz1d(2), sz2d(2)

    ! Patch mapping + 1-D fields
    integer(c_int) :: p_col(1)
    real(c_double) :: forc_solad_v(2), forc_solai_v(2)
    real(c_double) :: albd_v(2), albi_v(2)
    real(c_double) :: fabd_v(2), fabi_v(2)
    real(c_double) :: ftdd_v(2), ftid_v(2), ftii_v(2)
    real(c_double) :: elai_v(1), fsun_v(1)
    integer(c_int) :: szp(2)

    ! Getters
    real(c_double) :: fsa(1), fsr(1), sabv(1), sabg(1), parveg(1)
    real(c_double) :: tol

    ! snl = 0 (no snow layers)
    snl_v(1) = 0
    ELMxxCallA(ELMxxSetSnl(elm, snl_v, 1, status))

    snow_depth_v(1) = 0.0d0
    ELMxxCallA(ELMxxSetSnowDepth(elm, snow_depth_v, 1, status))

    frac_sno_v(1) = 0.0d0
    ELMxxCallA(ELMxxSetFracSno(elm, frac_sno_v, 1, status))

    ! Ground albedo: VIS=0.10, NIR=0.20 (direct)
    sz1d = [1, 2]
    albgrd_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbgrd(elm, albgrd_v, sz1d, status))

    ! Ground albedo diffuse: same
    albgri_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbgri(elm, albgri_v, sz1d, status))

    ! Soil albedos (same as ground for no-snow)
    albsod_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbsod(elm, albsod_v, sz1d, status))

    albsoi_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbsoi(elm, albsoi_v, sz1d, status))

    ! Snow albedos (match C++ driver)
    albsnd_v = [0.80d0, 0.40d0]
    ELMxxCallA(ELMxxSetAlbsndHst(elm, albsnd_v, sz1d, status))

    albsni_v = [0.80d0, 0.40d0]
    ELMxxCallA(ELMxxSetAlbsniHst(elm, albsni_v, sz1d, status))

    ! SNICAR flux arrays (nLevSno+1 = 6 per column)
    sz2d = [1, 6]
    flx_absdv_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFlxAbsdv(elm, flx_absdv_v, sz2d, status))

    flx_absdn_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFlxAbsdn(elm, flx_absdn_v, sz2d, status))

    flx_absiv_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFlxAbsiv(elm, flx_absiv_v, sz2d, status))

    flx_absin_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFlxAbsin(elm, flx_absin_v, sz2d, status))

    ! ---- Patch-level setters ----

    p_col(1) = 0   ! patch 0 -> column 0
    ELMxxCallA(ELMxxSetPatchColumn(elm, p_col, 1, status))

    ! Incoming SW: VIS_d=200, VIS_i=50, NIR_d=300, NIR_i=100
    szp = [1, 2]
    forc_solad_v = [200.0d0, 300.0d0]
    ELMxxCallA(ELMxxSetForcSolad(elm, forc_solad_v, szp, status))

    forc_solai_v = [50.0d0, 100.0d0]
    ELMxxCallA(ELMxxSetForcSolai(elm, forc_solai_v, szp, status))

    ! Surface albedos (bare ground → same as ground albedo)
    albd_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbd(elm, albd_v, szp, status))

    albi_v = [0.10d0, 0.20d0]
    ELMxxCallA(ELMxxSetAlbi(elm, albi_v, szp, status))

    ! No canopy absorption (bare ground)
    fabd_v = [0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFabd(elm, fabd_v, szp, status))

    fabi_v = [0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFabi(elm, fabi_v, szp, status))

    ! Full transmission (bare ground)
    ftdd_v = [1.0d0, 1.0d0]
    ELMxxCallA(ELMxxSetFtdd(elm, ftdd_v, szp, status))

    ftid_v = [0.0d0, 0.0d0]
    ELMxxCallA(ELMxxSetFtid(elm, ftid_v, szp, status))

    ftii_v = [1.0d0, 1.0d0]
    ELMxxCallA(ELMxxSetFtii(elm, ftii_v, szp, status))

    elai_v(1) = 0.0d0
    ELMxxCallA(ELMxxSetElai(elm, elai_v, 1, status))

    fsun_v(1) = 0.0d0
    ELMxxCallA(ELMxxSetFsun(elm, fsun_v, 1, status))

    ! ---- Compute surface radiation ----
    ELMxxCallA(ELMxxComputeSurfaceRadiation(elm, status))

    ! ---- Get results ----
    ELMxxCallA(ELMxxGetFsa(elm, fsa, 1, status))
    ELMxxCallA(ELMxxGetFsr(elm, fsr, 1, status))
    ELMxxCallA(ELMxxGetSabv(elm, sabv, 1, status))
    ELMxxCallA(ELMxxGetSabg(elm, sabg, 1, status))
    ELMxxCallA(ELMxxGetParveg(elm, parveg, 1, status))

    if (mpi_rank == 0) then
      tol = 1.0d-6
      write(*,*) ''
      write(*,*) '--- SurfaceRadiation results (bare ground) ---'
      write(*,'(A,F12.4,A,F12.4)') '  fsa    = ', fsa(1),    '  expected = ', 545.0d0
      write(*,'(A,F12.4,A,F12.4)') '  fsr    = ', fsr(1),    '  expected = ', 105.0d0
      write(*,'(A,F12.4,A,F12.4)') '  sabv   = ', sabv(1),   '  expected = ',   0.0d0
      write(*,'(A,F12.4,A,F12.4)') '  sabg   = ', sabg(1),   '  expected = ', 545.0d0
      write(*,'(A,F12.4,A,F12.4)') '  parveg = ', parveg(1), '  expected = ',   0.0d0

      if (abs(fsa(1) - 545.0d0) > tol .or. &
          abs(fsr(1) - 105.0d0) > tol .or. &
          abs(sabg(1) - 545.0d0) > tol) then
        write(*,*) 'FAIL: values do not match expected!'
      else
        write(*,*) 'PASS: all values match expected.'
      end if
    end if
  end block

  ! Destroy ELMxx model
  ELMxxCallA(ELMxxDestroy(elm, status))

  if (mpi_rank == 0) then
    write(*,*) 'Destroyed ELMxx model'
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
