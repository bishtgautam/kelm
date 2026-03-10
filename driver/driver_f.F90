program elmxx_driver_f
#include "ELMxxFortranMacros.h"
  use iso_c_binding
  use mpi
  use elmxx_mod
  use elmxx_kokkos_interface
  implicit none

  ! ── C-binding interface for DiagReaderC ─────────────────────────────────────
  interface
    subroutine ELMxxDiagCreate(path, dr, status_out) &
        bind(c, name='ELMxxDiagCreate')
      import :: c_char, c_ptr, c_int
      character(kind=c_char), dimension(*), intent(in) :: path
      type(c_ptr),  intent(out) :: dr
      integer(c_int), intent(out) :: status_out
    end subroutine

    subroutine ELMxxDiagDestroy(dr) &
        bind(c, name='ELMxxDiagDestroy')
      import :: c_ptr
      type(c_ptr), value :: dr
    end subroutine

    function ELMxxDiagNumTimesteps(dr) result(n) &
        bind(c, name='ELMxxDiagNumTimesteps')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine ELMxxDiagGetTimesteps(dr, buf, n) &
        bind(c, name='ELMxxDiagGetTimesteps')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function ELMxxDiagNumNatCols(dr) result(n) &
        bind(c, name='ELMxxDiagNumNatCols')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function ELMxxDiagNumNatPatches(dr) result(n) &
        bind(c, name='ELMxxDiagNumNatPatches')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine ELMxxDiagGetPatchColumn(dr, buf, n) &
        bind(c, name='ELMxxDiagGetPatchColumn')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function ELMxxDiagGetCol1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetCol1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetCol2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetCol2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetPatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetPatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetPatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetPatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function
  end interface

  ! ── Shared variables ──────────────────────────────────────────────────────
  integer :: ierr, mpi_rank, mpi_size
  type(ELMxxType) :: elm
  integer(c_int) :: numNaturalColumns, numNaturalPatches, status

  ! ── Phase 1 variable declarations ─────────────────────────────────────────
  ! (unused when no binary path is supplied; allocated on demand)
  type(c_ptr) :: diagReader
  integer(c_int) :: numTs, numNatCols, numNatPatches
  integer(c_int), allocatable :: tsArr(:), patchCol(:)
  ! generic input buffers
  integer(c_int), allocatable :: ibuf_nc(:)                ! int   col-1D
  real(c_double), allocatable :: dbuf_nc(:)                ! real  col-1D
  real(c_double), allocatable :: dbuf_nc_nr(:)             ! real  col-2D (NUMRAD)
  real(c_double), allocatable :: dbuf_nc_nl(:)             ! real  col-2D (NLYR)
  real(c_double), allocatable :: dbuf_np(:)                ! real  patch-1D
  real(c_double), allocatable :: dbuf_np_nr(:)             ! real  patch-2D (NUMRAD)
  real(c_double), allocatable :: dbuf_np_nl(:)             ! real  patch-2D (NLYR)
  ! output comparison buffers
  real(c_double), allocatable :: got_p1d(:), exp_p1d(:)
  real(c_double), allocatable :: got_p2d(:), exp_p2d(:)
  real(c_double), allocatable :: got_c1d(:), exp_c1d(:)
  ! size descriptors for 2D ELMxx setters
  integer(c_int) :: sz_nc_nr(2), sz_nc_nl(2), sz_np_nr(2), sz_np_nl(2)
  ! loop / counter variables
  integer :: ts_i, ts_val, numPassTs, numFailTs, firstFailTs, rc
  logical :: tsOK
  character(len=512) :: binPath
  ! constants
  integer, parameter :: NUMRAD = 2
  integer, parameter :: NLEVSNO = 5
  integer, parameter :: NLYR = NLEVSNO + 1
  real(c_double), parameter :: RTOL  = 1.0d-12
  real(c_double), parameter :: SPVAL = 1.0d35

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

  ! Destroy Phase 0 ELMxx model
  ELMxxCallA(ELMxxDestroy(elm, status))

  if (mpi_rank == 0) then
    write(*,*) 'Destroyed Phase 0 ELMxx model'
  end if

  ! ───────────────────────────────────────────────────────────────────────────
  !  Phase 1: Data-driven SurfaceRadiation validation
  !
  !  Activated when a binary diagnostic file path is supplied as
  !  the first command-line argument:
  !      mpirun -n 1 ./elmxx_driver_f /path/to/elm_diagnostics.bin
  !
  !  Reads the topology and per-timestep inputs/outputs directly from the
  !  ELM ELMDIAG1 binary (written by the Fortran reference implementation),
  !  runs ELMxxComputeSurfaceRadiation for every recorded timestep, and
  !  compares the C++ outputs against the Fortran reference.
  ! ───────────────────────────────────────────────────────────────────────────
  if (command_argument_count() >= 1) then
    call get_command_argument(1, binPath)

    if (mpi_rank == 0) then
      write(*,*) ''
      write(*,*) '=== Phase 1: Data-driven SurfaceRadiation validation ==='
      write(*,*) 'Reading: ', trim(binPath)
    end if

    ! ── Open reader and discover topology ──────────────────────────────────
    call ELMxxDiagCreate(trim(binPath)//c_null_char, diagReader, rc)
    if (rc /= 0) then
      if (mpi_rank == 0) write(*,*) 'ERROR: Failed to open: ', trim(binPath)
      go to 999
    end if

    numTs         = ELMxxDiagNumTimesteps(diagReader)
    numNatCols    = ELMxxDiagNumNatCols(diagReader)
    numNatPatches = ELMxxDiagNumNatPatches(diagReader)

    if (mpi_rank == 0) then
      write(*,'(A,I0,A,I0,A,I0)') '  Timesteps: ', numTs, &
        '  Natural cols: ', numNatCols, '  Natural patches: ', numNatPatches
    end if

    allocate(tsArr(numTs), patchCol(numNatPatches))
    call ELMxxDiagGetTimesteps(diagReader, tsArr, numTs)
    call ELMxxDiagGetPatchColumn(diagReader, patchCol, numNatPatches)

    ! ── Create ELMxx model ─────────────────────────────────────────────────
    ELMxxCallA(ELMxxCreate(numNatCols, numNatPatches, 0_c_int, elm, status))
    ELMxxCallA(ELMxxSetPatchColumn(elm, patchCol, numNatPatches, status))

    ! ── Allocate input buffers ─────────────────────────────────────────────
    allocate(ibuf_nc(numNatCols))
    allocate(dbuf_nc(numNatCols))
    allocate(dbuf_nc_nr(numNatCols * NUMRAD))
    allocate(dbuf_nc_nl(numNatCols * NLYR))
    allocate(dbuf_np(numNatPatches))
    allocate(dbuf_np_nr(numNatPatches * NUMRAD))
    allocate(dbuf_np_nl(numNatPatches * NLYR))

    ! ── Allocate output comparison buffers ────────────────────────────────
    allocate(got_p1d(numNatPatches), exp_p1d(numNatPatches))
    allocate(got_p2d(numNatPatches * NLYR), exp_p2d(numNatPatches * NLYR))
    allocate(got_c1d(numNatCols),    exp_c1d(numNatCols))

    ! 2D size descriptors for ELMxx setters ([dim1, dim2])
    sz_nc_nr = [numNatCols,    NUMRAD]
    sz_nc_nl = [numNatCols,    NLYR]
    sz_np_nr = [numNatPatches, NUMRAD]
    sz_np_nl = [numNatPatches, NLYR]

    ! ── Timestep loop ──────────────────────────────────────────────────────
    numPassTs = 0;  numFailTs = 0;  firstFailTs = -1

    do ts_i = 1, numTs
      ts_val = tsArr(ts_i)
      tsOK   = .true.

      ! ── Column-level inputs ─────────────────────────────────────────────
      if (ELMxxDiagGetCol1DInt(diagReader, ts_val, &
          'surfrad'//c_null_char, 'snl'//c_null_char, &
          0_c_int, ibuf_nc, numNatCols) == 0) &
        ELMxxCallA(ELMxxSetSnl(elm, ibuf_nc, numNatCols, status))

      if (ELMxxDiagGetCol1D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'snow_depth'//c_null_char, &
          0_c_int, dbuf_nc, numNatCols) == 0) &
        ELMxxCallA(ELMxxSetSnowDepth(elm, dbuf_nc, numNatCols, status))

      if (ELMxxDiagGetCol1D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'frac_sno'//c_null_char, &
          0_c_int, dbuf_nc, numNatCols) == 0) &
        ELMxxCallA(ELMxxSetFracSno(elm, dbuf_nc, numNatCols, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albgrd'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbgrd(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albgri'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbgri(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albsod'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbsod(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albsoi'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbsoi(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albsnd_hst'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbsndHst(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albsni_hst'//c_null_char, &
          0_c_int, dbuf_nc_nr, numNatCols, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbsniHst(elm, dbuf_nc_nr, sz_nc_nr, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'flx_absdv'//c_null_char, &
          0_c_int, dbuf_nc_nl, numNatCols, NLYR) == 0) &
        ELMxxCallA(ELMxxSetFlxAbsdv(elm, dbuf_nc_nl, sz_nc_nl, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'flx_absdn'//c_null_char, &
          0_c_int, dbuf_nc_nl, numNatCols, NLYR) == 0) &
        ELMxxCallA(ELMxxSetFlxAbsdn(elm, dbuf_nc_nl, sz_nc_nl, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'flx_absiv'//c_null_char, &
          0_c_int, dbuf_nc_nl, numNatCols, NLYR) == 0) &
        ELMxxCallA(ELMxxSetFlxAbsiv(elm, dbuf_nc_nl, sz_nc_nl, status))

      if (ELMxxDiagGetCol2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'flx_absin'//c_null_char, &
          0_c_int, dbuf_nc_nl, numNatCols, NLYR) == 0) &
        ELMxxCallA(ELMxxSetFlxAbsin(elm, dbuf_nc_nl, sz_nc_nl, status))

      ! ── Patch-level inputs ───────────────────────────────────────────────
      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'forc_solad'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetForcSolad(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'forc_solai'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetForcSolai(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albd'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbd(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'albi'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetAlbi(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'fabd'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetFabd(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'fabi'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetFabi(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'ftdd'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetFtdd(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'ftid'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetFtid(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch2D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'ftii'//c_null_char, &
          0_c_int, dbuf_np_nr, numNatPatches, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetFtii(elm, dbuf_np_nr, sz_np_nr, status))

      if (ELMxxDiagGetPatch1D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'elai'//c_null_char, &
          0_c_int, dbuf_np, numNatPatches) == 0) &
        ELMxxCallA(ELMxxSetElai(elm, dbuf_np, numNatPatches, status))

      if (ELMxxDiagGetPatch1D(diagReader, ts_val, &
          'surfrad'//c_null_char, 'fsun'//c_null_char, &
          0_c_int, dbuf_np, numNatPatches) == 0) &
        ELMxxCallA(ELMxxSetFsun(elm, dbuf_np, numNatPatches, status))

      ! ── Compute ───────────────────────────────────────────────────────────
      ELMxxCallA(ELMxxComputeSurfaceRadiation(elm, status))

      ! ── Compare patch-level 1D outputs ───────────────────────────────────
      ELMxxCallA(ELMxxGetFsa(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsa'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsa', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsr(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsr', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabv(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabv'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('sabv', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabg(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabg'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('sabg', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabgSoil(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabg_soil'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('sabg_soil', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabgSnow(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabg_snow'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('sabg_snow', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabgPen(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabg_pen'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('sabg_pen', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsaR(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsa_r'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsa_r', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetParveg(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'parveg_ln'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('parveg_ln', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsrVisD(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr_vis_d'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsr_vis_d', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsrVisI(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr_vis_i'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsr_vis_i', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsrNirD(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr_nir_d'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsr_nir_d', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsrNirI(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr_nir_i'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsr_nir_i', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsdsVisD(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsds_vis_d'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsds_vis_d', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsdsVisI(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsds_vis_i'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsds_vis_i', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsdsNirD(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsds_nir_d'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsds_nir_d', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsdsNirI(elm, got_p1d, numNatPatches, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsds_nir_i'//c_null_char, 1_c_int, exp_p1d, numNatPatches)
      if (rc == 0) call cmp1d('fsds_nir_i', got_p1d, exp_p1d, &
                               int(numNatPatches), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ! ── Compare patch-level 2D output: sabg_lyr (dim2=NLYR) ──────────────
      ELMxxCallA(ELMxxGetSabgLyr(elm, got_p2d, sz_np_nl, status))
      if (ELMxxDiagGetPatch2D(diagReader, ts_val, 'surfrad'//c_null_char, &
          'sabg_lyr'//c_null_char, 1_c_int, exp_p2d, numNatPatches, NLYR) == 0) &
        call cmp1d('sabg_lyr', got_p2d, exp_p2d, int(numNatPatches) * NLYR, &
                   RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ! ── Compare column-level 1D output: sub_surf_abs_SW ──────────────────
      ELMxxCallA(ELMxxGetSubSurfAbsSW(elm, got_c1d, numNatCols, status))
      if (ELMxxDiagGetCol1D(diagReader, ts_val, 'surfrad'//c_null_char, &
          'sub_surf_abs_SW'//c_null_char, 1_c_int, exp_c1d, numNatCols) == 0) &
        call cmp1d('sub_surf_abs_SW', got_c1d, exp_c1d, int(numNatCols), &
                   RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ! ── Tally timestep pass/fail ───────────────────────────────────────
      if (tsOK) then
        numPassTs = numPassTs + 1
      else
        numFailTs = numFailTs + 1
        if (firstFailTs < 0) firstFailTs = ts_val
      end if
    end do  ! ts_i

    ! ── Phase 1 summary ───────────────────────────────────────────────────
    if (mpi_rank == 0) then
      write(*,*)
      write(*,'(A)') '  ════════════════════════════════════════════'
      write(*,'(A)') '  Surface Radiation (data-driven)'
      write(*,'(A,I0)') '  Timesteps tested : ', numPassTs + numFailTs
      write(*,'(A,I0,A,I0)') '  PASS: ', numPassTs, '  FAIL: ', numFailTs
      write(*,'(A,ES9.2)') '  Tolerance (rtol) : ', RTOL
      if (numFailTs > 0) &
        write(*,'(A,I0)') '  First failure at timestep: ', firstFailTs
      write(*,'(A)') '  ════════════════════════════════════════════'
      if (numFailTs == 0) then
        write(*,*) '** PASS: All timesteps match Fortran reference **'
      else
        write(*,'(A,I0,A)') '** FAIL: ', numFailTs, ' timestep(s) differ **'
      end if
    end if

    ! ── Cleanup Phase 1 ───────────────────────────────────────────────────
    ELMxxCallA(ELMxxDestroy(elm, status))
    call ELMxxDiagDestroy(diagReader)
    deallocate(tsArr, patchCol)
    deallocate(ibuf_nc, dbuf_nc, dbuf_nc_nr, dbuf_nc_nl)
    deallocate(dbuf_np, dbuf_np_nr, dbuf_np_nl)
    deallocate(got_p1d, exp_p1d, got_p2d, exp_p2d, got_c1d, exp_c1d)
  end if  ! command_argument_count() >= 1

999 continue

  ! ── Finalize ──────────────────────────────────────────────────────────────
  call ELMxxKokkosFinalize()
  call MPI_Finalize(ierr)

contains

  ! ── Element-wise relative-error comparison ────────────────────────────────
  !
  ! Compares two flat arrays element by element (handles 1D and flattened 2D).
  ! Elements with |exp| >= spval are treated as missing and skipped.
  ! On mismatch: sets tsOK=.false. and prints details on rank 0.

  subroutine cmp1d(varname, got, exp, n, rtol, spval, ts, rank, tsOK)
    character(len=*), intent(in)    :: varname
    real(c_double),   intent(in)    :: got(*), exp(*)
    integer,          intent(in)    :: n, ts, rank
    real(c_double),   intent(in)    :: rtol, spval
    logical,          intent(inout) :: tsOK
    integer      :: i
    real(c_double) :: rdiff
    do i = 1, n
      if (abs(exp(i)) >= spval) cycle
      rdiff = abs(got(i) - exp(i)) / max(abs(exp(i)), 1.0d-30)
      if (rdiff > rtol) then
        tsOK = .false.
        if (rank == 0) &
          write(*,'(2X,A,A,A,I0,A,ES15.8,A,ES15.8,A,ES10.3)') &
            'FAIL ', trim(varname), '[', i-1, ']: got=', got(i), &
            ' exp=', exp(i), ' rdiff=', rdiff
      end if
    end do
  end subroutine cmp1d

  ! ── ELMxx error handler (used by ELMxxCallA macro) ────────────────────────
  subroutine ELMxxError(mpi_rank, line, status)
    integer,        intent(in) :: mpi_rank, line
    integer(c_int), intent(in) :: status
    write(*,*) 'ELMxx error on rank ', mpi_rank, ' at line ', line, &
               ' status = ', status
    call MPI_Abort(MPI_COMM_WORLD, int(status), ierr)
  end subroutine ELMxxError

end program elmxx_driver_f
