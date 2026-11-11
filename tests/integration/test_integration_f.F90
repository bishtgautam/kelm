program test_integration_f
#include "kELMFortranMacros.h"
  use iso_c_binding
  use mpi
  use kelm_mod
  use kelm_kokkos_interface
  implicit none

  ! ── C-binding interface for DiagReaderC ─────────────────────────────────────
  interface
    subroutine kELMDiagCreate(path, dr, status_out) &
        bind(c, name='kELMDiagCreate')
      import :: c_char, c_ptr, c_int
      character(kind=c_char), dimension(*), intent(in) :: path
      type(c_ptr),  intent(out) :: dr
      integer(c_int), intent(out) :: status_out
    end subroutine

    subroutine kELMDiagDestroy(dr) &
        bind(c, name='kELMDiagDestroy')
      import :: c_ptr
      type(c_ptr), value :: dr
    end subroutine

    function kELMDiagNumTimesteps(dr) result(n) &
        bind(c, name='kELMDiagNumTimesteps')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine kELMDiagGetTimesteps(dr, buf, n) &
        bind(c, name='kELMDiagGetTimesteps')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function kELMDiagNumNatCols(dr) result(n) &
        bind(c, name='kELMDiagNumNatCols')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function kELMDiagNumNatPatches(dr) result(n) &
        bind(c, name='kELMDiagNumNatPatches')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine kELMDiagGetPatchColumn(dr, buf, n) &
        bind(c, name='kELMDiagGetPatchColumn')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function kELMDiagGetCol1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetCol1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetCol2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetCol2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetPatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetPatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetPatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetPatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetPatch1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetPatch1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Scatter-mapping queries ─────────────────────────────────────────────
    subroutine kELMDiagGetColTopounit(dr, buf, n) &
        bind(c, name='kELMDiagGetColTopounit')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetPatchTopounit(dr, buf, n) &
        bind(c, name='kELMDiagGetPatchTopounit')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetColGridcell(dr, buf, n) &
        bind(c, name='kELMDiagGetColGridcell')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function kELMDiagGetTopo1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetTopo1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetTopoP1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetTopoP1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetGC1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetGC1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetPatchFromCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetPatchFromCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Urban topology ──────────────────────────────────────────────────────
    function kELMDiagNumUrbanLuns(dr) result(n) &
        bind(c, name='kELMDiagNumUrbanLuns')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine kELMDiagGetUrbanLunGC(dr, buf, n) &
        bind(c, name='kELMDiagGetUrbanLunGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetUrbanLunRepPatch(dr, buf, n) &
        bind(c, name='kELMDiagGetUrbanLunRepPatch')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetUrbanColBySurf(dr, buf, n) &
        bind(c, name='kELMDiagGetUrbanColBySurf')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function kELMDiagGetLun1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLun1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLun2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetLun2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetGCUrban1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetGCUrban1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetRepPatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetRepPatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetRepPatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetRepPatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetColSurf1D(dr, ts, routine, varname, dir, surf, buf, n) &
        result(rc) bind(c, name='kELMDiagGetColSurf1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, surf, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Lake topology ───────────────────────────────────────────────────────
    function kELMDiagNumLakeCols(dr) result(n) &
        bind(c, name='kELMDiagNumLakeCols')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function kELMDiagNumLakePatches(dr) result(n) &
        bind(c, name='kELMDiagNumLakePatches')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function kELMDiagNumLakeTopo(dr) result(n) &
        bind(c, name='kELMDiagNumLakeTopo')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function kELMDiagNumLakeGC(dr) result(n) &
        bind(c, name='kELMDiagNumLakeGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine kELMDiagGetLakePatchColumn(dr, buf, n) &
        bind(c, name='kELMDiagGetLakePatchColumn')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetLakePatchTopo(dr, buf, n) &
        bind(c, name='kELMDiagGetLakePatchTopo')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine kELMDiagGetLakeColGC(dr, buf, n) &
        bind(c, name='kELMDiagGetLakeColGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function kELMDiagGetLakeCol1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLakeCol1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakeCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLakeCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakeCol2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetLakeCol2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakeCol2DAsInt(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetLakeCol2DAsInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakePatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLakePatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakePatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetLakePatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakeTopo1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLakeTopo1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetLakeGC1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetLakeGC1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Full-domain getters ─────────────────────────────────────────────────
    function kELMDiagGetFullDim1(dr, ts, routine, varname, dir) &
        result(n) bind(c, name='kELMDiagGetFullDim1')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int) :: n
    end function

    function kELMDiagGetFull1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetFull1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetFull1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='kELMDiagGetFull1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetFull2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetFull2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetFull2DSkip(dr, ts, routine, varname, dir, nskip, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetFull2DSkip')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nskip, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Snapshot getters ────────────────────────────────────────────────────
    function kELMDiagGetSnapFull1DInt(dr, ts, routine, varname, buf, n) &
        result(rc) bind(c, name='kELMDiagGetSnapFull1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetSnapFull1D(dr, ts, routine, varname, buf, n) &
        result(rc) bind(c, name='kELMDiagGetSnapFull1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function kELMDiagGetSnapPatch2D(dr, ts, routine, varname, buf, nrows, ncols) &
        result(rc) bind(c, name='kELMDiagGetSnapPatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function
  end interface

  ! ── Shared variables ──────────────────────────────────────────────────────
  integer :: ierr, mpi_rank, mpi_size
  type(kELMType) :: elm
  integer(c_int) :: numNaturalColumns, numNaturalPatches, status

  ! ── Phase 2 variable declarations ─────────────────────────────────────────
  ! (unused when no binary path is supplied; allocated on demand)
  type(c_ptr) :: diagReader
  integer(c_int) :: numTs
  integer(c_int) :: nC    ! natural col count
  integer(c_int) :: nP    ! natural patch count
  integer(c_int) :: nUL   ! urban landunit count
  ! lake topology
  integer(c_int) :: lakeNC, lakeNP, lakeNT, lakeNG
  ! shared-kernel dimension counts
  integer(c_int) :: stNC                          ! SoilTemperature non-urban cols
  integer(c_int) :: sfNC, sfNP, sfNL, sfNFC, sfNFP  ! SoilFluxes
  integer(c_int) :: sriNC, sriNG, sriNFH, sriNFU    ! SurfaceRunoffInfiltration
  integer(c_int) :: rwuNC, rwuNP, rwuNFC             ! RootWaterUpdate
  integer(c_int) :: hdNC, hdNT, hdNG, hdNFC          ! HydrologyDrainage
  ! timestep list
  integer(c_int), allocatable :: tsArr(:)
  ! natural patch→column mapping
  integer(c_int), allocatable :: patchCol(:)
  ! scatter maps
  integer(c_int), allocatable :: colTopo(:)        ! col → topounit (0-based)
  integer(c_int), allocatable :: patchTopoArr(:)   ! patch → topounit
  integer(c_int), allocatable :: colGCArr(:)       ! col → gridcell
  integer(c_int), allocatable :: lunGCArr(:)       ! urban lun → gridcell
  integer(c_int), allocatable :: urbColBySurf(:)   ! urban lun*5 → col
  ! lake dense-index mappings
  integer(c_int), allocatable :: lakePatchCol(:)   ! lake patch → lake col
  integer(c_int), allocatable :: lakePatchTopoArr(:)  ! lake patch → lake topo
  integer(c_int), allocatable :: lakeColGCArr(:)   ! lake col → lake GC
  ! lake flowing state: LakeFluxes → LakeTemperature
  real(c_double), allocatable :: lf_ks(:), lf_ws(:), lf_lake_raw(:), lf_t_grnd(:)
  real(c_double), allocatable :: lf_eflx_gnet(:), lf_eflx_sh_tot(:)
  real(c_double), allocatable :: lf_eflx_sh_grnd(:), lf_eflx_soil_grnd(:)
  real(c_double), allocatable :: lf_qflx_evap_soi(:), lf_qflx_evap_tot(:)
  ! lake flowing state: LakeTemperature → LakeHydrology
  real(c_double), allocatable :: lt_h2osno(:), lt_snow_depth(:)
  real(c_double), allocatable :: lt_qflx_snomelt(:), lt_qflx_snow_melt(:)
  real(c_double), allocatable :: lt_eflx_snomelt(:)
  real(c_double), allocatable :: lt_eflx_sh_tot(:), lt_eflx_sh_grnd(:)
  real(c_double), allocatable :: lt_eflx_soil_grnd(:), lt_eflx_gnet(:)
  real(c_double), allocatable :: lt_t_lake(:), lt_lake_icefrac(:)
  real(c_double), allocatable :: lt_t_soisno(:), lt_h2osoi_liq(:)
  real(c_double), allocatable :: lt_h2osoi_ice(:), lt_frac_iceold(:)
  ! generic reusable input/output buffers (natural col/patch domain)
  integer(c_int), allocatable :: ibufC(:)          ! int   col-1D  (nC)
  real(c_double), allocatable :: bufC(:)           ! real  col-1D  (nC)
  real(c_double), allocatable :: buf2dC(:)         ! real  col-2D  (nC * dim2)
  integer(c_int), allocatable :: ibufP(:)          ! int   patch-1D (nP)
  real(c_double), allocatable :: bufP(:)           ! real  patch-1D (nP)
  real(c_double), allocatable :: buf2dP(:)         ! real  patch-2D (nP * dim2)
  ! generic reusable buffers for urban and lake domains
  real(c_double), allocatable :: bufUL(:)          ! real  urban-lun-1D (nUL)
  real(c_double), allocatable :: buf2dUL(:)        ! real  urban-lun-2D
  real(c_double), allocatable :: bufLC(:)          ! real  lake-col-1D  (lakeNC)
  real(c_double), allocatable :: buf2dLC(:)        ! real  lake-col-2D
  integer(c_int), allocatable :: ibufLC(:)         ! int   lake-col-1D
  integer(c_int), allocatable :: ibuf2dLC(:)       ! int   lake-col-2D (for imelt)
  real(c_double), allocatable :: bufLP(:)          ! real  lake-patch-1D (lakeNP)
  real(c_double), allocatable :: buf2dLP(:)        ! real  lake-patch-2D
  real(c_double), allocatable :: bufLT(:)          ! real  lake-topo-1D (lakeNT)
  real(c_double), allocatable :: bufLG(:)          ! real  lake-GC-1D   (lakeNG)
  ! full-domain buffers (no subsetting; for shared kernels)
  integer(c_int), allocatable :: ibufF(:)          ! int   full-dom-1D
  real(c_double), allocatable :: bufF(:)           ! real  full-dom-1D
  real(c_double), allocatable :: buf2dF(:)         ! real  full-dom-2D
  ! output comparison buffers (Phase 2 validation)
  real(c_double), allocatable :: got_p1d(:), exp_p1d(:)
  real(c_double), allocatable :: got_p2d(:), exp_p2d(:)
  real(c_double), allocatable :: got_c1d(:), exp_c1d(:)
  ! 2D size descriptor arrays used by kELM setters
  integer(c_int) :: sz2(2)
  ! loop / counter variables
  integer :: ts_i, ts_val, rc
  character(len=512) :: binPath
  ! constants
  integer, parameter :: NUMRAD   = 2
  integer, parameter :: NLEVSNO  = 5
  integer, parameter :: NLYR     = NLEVSNO + 1
  integer, parameter :: NLEVGRND = 15
  integer, parameter :: NLEVSOI  = 10
  integer, parameter :: NLEVTOT  = NLEVSNO + NLEVGRND   ! 20
  integer, parameter :: NLEVLAK  = 10
  integer, parameter :: ITMAX    = 41
  integer, parameter :: ISTSOIL  = 1
  integer, parameter :: ISTCROP  = 2
  integer, parameter :: ISTWET   = 6
  integer, parameter :: SURF_ROOF      = 0
  integer, parameter :: SURF_SUNWALL   = 1
  integer, parameter :: SURF_SHADEWALL = 2
  integer, parameter :: SURF_IMPROAD   = 3
  integer, parameter :: SURF_PERROAD   = 4
  real(c_double), parameter :: DTIME  = 1800.0d0
  real(c_double), parameter :: PONDMX_URBAN = 1.0d0
  ! Phase 1 constants (backward-compat)
  integer, parameter :: NLYR_OLD = NLYR
  real(c_double), parameter :: RTOL  = 1.0d-12
  real(c_double), parameter :: SPVAL = 1.0d35

  ! Phase 2 scan/compare counters (used only with binary file argument)
  integer :: numPassTs, numFailTs, firstFailTs
  logical :: tsOK

  ! Initialize MPI
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
  call MPI_Comm_size(MPI_COMM_WORLD, mpi_size, ierr)

  ! Initialize Kokkos (via C++ wrapper)
  call kELMKokkosInitialize()

  if (mpi_rank == 0) then
    write(*,*) '=== kELM Fortran Integration Test ==='
    write(*,*) 'MPI Size: ', mpi_size
    call kELMKokkosPrintConfiguration()
  end if

  ! -----------------------------------------------------------
  !  Bare-ground scenario: 1 column, 1 patch, no snow, no veg
  !  Incoming: VIS_d=200, VIS_i=50, NIR_d=300, NIR_i=100
  !  Ground albedo (direct/diffuse): VIS 0.10, NIR 0.20
  !  Expected: sabg = fsa = 545,  fsr = 105
  ! -----------------------------------------------------------
  numNaturalColumns = 1
  numNaturalPatches = 1
  kELMCallA(kELMCreate(numNaturalColumns, numNaturalPatches, 0, elm, status))

  if (mpi_rank == 0) then
    write(*,*) 'Created kELM model (1 column, 1 patch)'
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
    kELMCallA(kELMSetSnl(elm, snl_v, 1, status))

    snow_depth_v(1) = 0.0d0
    kELMCallA(kELMSetSnowDepth(elm, snow_depth_v, 1, status))

    frac_sno_v(1) = 0.0d0
    kELMCallA(kELMSetFracSno(elm, frac_sno_v, 1, status))

    ! Ground albedo: VIS=0.10, NIR=0.20 (direct)
    sz1d = [1, 2]
    albgrd_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbgrd(elm, albgrd_v, sz1d, status))

    ! Ground albedo diffuse: same
    albgri_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbgri(elm, albgri_v, sz1d, status))

    ! Soil albedos (same as ground for no-snow)
    albsod_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbsod(elm, albsod_v, sz1d, status))

    albsoi_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbsoi(elm, albsoi_v, sz1d, status))

    ! Snow albedos (match C++ driver)
    albsnd_v = [0.80d0, 0.40d0]
    kELMCallA(kELMSetAlbsndHst(elm, albsnd_v, sz1d, status))

    albsni_v = [0.80d0, 0.40d0]
    kELMCallA(kELMSetAlbsniHst(elm, albsni_v, sz1d, status))

    ! SNICAR flux arrays (nLevSno+1 = 6 per column)
    sz2d = [1, 6]
    flx_absdv_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    kELMCallA(kELMSetFlxAbsdv(elm, flx_absdv_v, sz2d, status))

    flx_absdn_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    kELMCallA(kELMSetFlxAbsdn(elm, flx_absdn_v, sz2d, status))

    flx_absiv_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    kELMCallA(kELMSetFlxAbsiv(elm, flx_absiv_v, sz2d, status))

    flx_absin_v = [0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    kELMCallA(kELMSetFlxAbsin(elm, flx_absin_v, sz2d, status))

    ! ---- Patch-level setters ----

    p_col(1) = 0   ! patch 0 -> column 0
    kELMCallA(kELMSetPatchColumn(elm, p_col, 1, status))

    ! Incoming SW: VIS_d=200, VIS_i=50, NIR_d=300, NIR_i=100
    szp = [1, 2]
    forc_solad_v = [200.0d0, 300.0d0]
    kELMCallA(kELMSetForcSolad(elm, forc_solad_v, szp, status))

    forc_solai_v = [50.0d0, 100.0d0]
    kELMCallA(kELMSetForcSolai(elm, forc_solai_v, szp, status))

    ! Surface albedos (bare ground → same as ground albedo)
    albd_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbd(elm, albd_v, szp, status))

    albi_v = [0.10d0, 0.20d0]
    kELMCallA(kELMSetAlbi(elm, albi_v, szp, status))

    ! No canopy absorption (bare ground)
    fabd_v = [0.0d0, 0.0d0]
    kELMCallA(kELMSetFabd(elm, fabd_v, szp, status))

    fabi_v = [0.0d0, 0.0d0]
    kELMCallA(kELMSetFabi(elm, fabi_v, szp, status))

    ! Full transmission (bare ground)
    ftdd_v = [1.0d0, 1.0d0]
    kELMCallA(kELMSetFtdd(elm, ftdd_v, szp, status))

    ftid_v = [0.0d0, 0.0d0]
    kELMCallA(kELMSetFtid(elm, ftid_v, szp, status))

    ftii_v = [1.0d0, 1.0d0]
    kELMCallA(kELMSetFtii(elm, ftii_v, szp, status))

    elai_v(1) = 0.0d0
    kELMCallA(kELMSetElai(elm, elai_v, 1, status))

    fsun_v(1) = 0.0d0
    kELMCallA(kELMSetFsun(elm, fsun_v, 1, status))

    ! ---- Compute surface radiation ----
    kELMCallA(kELMComputeSurfaceRadiation(elm, status))

    ! ---- Get results ----
    kELMCallA(kELMGetFsa(elm, fsa, 1, status))
    kELMCallA(kELMGetFsr(elm, fsr, 1, status))
    kELMCallA(kELMGetSabv(elm, sabv, 1, status))
    kELMCallA(kELMGetSabg(elm, sabg, 1, status))
    kELMCallA(kELMGetParveg(elm, parveg, 1, status))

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

  ! Destroy Phase 0 kELM model
  kELMCallA(kELMDestroy(elm, status))

  if (mpi_rank == 0) then
    write(*,*) 'Destroyed Phase 0 kELM model'
  end if

  ! ───────────────────────────────────────────────────────────────────────────
  !  Phase 2: Full-physics data-driven integration
  !
  !  Activated when a binary diagnostic file path is supplied as the first
  !  command-line argument.
  !
  !  Reads topology and per-timestep inputs from an ELM ELMDIAG1 binary,
  !  runs the complete 16-phase physics sequence (matching driver.cpp) for
  !  every recorded timestep, and compares the SurfaceRadiation outputs
  !  against the Fortran reference.
  ! ───────────────────────────────────────────────────────────────────────────
  if (command_argument_count() < 1) then
    if (mpi_rank == 0) write(*,*) 'Usage: test_integration_f <elm_diagnostics.bin>'
    call kELMKokkosFinalize()
    call MPI_Finalize(ierr)
    stop 1
  end if
  call get_command_argument(1, binPath)

  if (mpi_rank == 0) then
    write(*,*) ''
    write(*,*) '=== Phase 2: Full-physics data-driven integration ==='
    write(*,*) 'Reading: ', trim(binPath)
  end if

    ! ── Open reader and discover topology ────────────────────────────────
    call kELMDiagCreate(trim(binPath)//c_null_char, diagReader, rc)
    if (rc /= 0) then
      if (mpi_rank == 0) write(*,*) 'ERROR: Failed to open: ', trim(binPath)
      go to 999
    end if

    numTs = kELMDiagNumTimesteps(diagReader)
    nC    = kELMDiagNumNatCols(diagReader)
    nP    = kELMDiagNumNatPatches(diagReader)
    nUL   = kELMDiagNumUrbanLuns(diagReader)
    lakeNC = kELMDiagNumLakeCols(diagReader)
    lakeNP = kELMDiagNumLakePatches(diagReader)
    lakeNT = kELMDiagNumLakeTopo(diagReader)
    lakeNG = kELMDiagNumLakeGC(diagReader)

    if (mpi_rank == 0) then
      write(*,'(A,I0,A,I0,A,I0,A,I0)') &
        '  Timesteps: ', numTs, '  NatCols: ', nC, &
        '  NatPatches: ', nP, '  UrbanLuns: ', nUL
      write(*,'(A,I0,A,I0,A,I0,A,I0)') &
        '  LakeCols: ', lakeNC, '  LakePatches: ', lakeNP, &
        '  LakeTopo: ', lakeNT, '  LakeGC: ', lakeNG
    end if

    ! ── Allocate timestep list and topology arrays ────────────────────────
    allocate(tsArr(numTs))
    call kELMDiagGetTimesteps(diagReader, tsArr, numTs)

    allocate(patchCol(nP))
    call kELMDiagGetPatchColumn(diagReader, patchCol, nP)

    allocate(colTopo(nC));       call kELMDiagGetColTopounit(diagReader, colTopo, nC)
    allocate(patchTopoArr(nP));  call kELMDiagGetPatchTopounit(diagReader, patchTopoArr, nP)
    allocate(colGCArr(nC));      call kELMDiagGetColGridcell(diagReader, colGCArr, nC)

    if (nUL > 0) then
      allocate(lunGCArr(nUL))
      call kELMDiagGetUrbanLunGC(diagReader, lunGCArr, nUL)
      allocate(urbColBySurf(nUL * 5))
      call kELMDiagGetUrbanColBySurf(diagReader, urbColBySurf, nUL)
    end if

    if (lakeNC > 0) then
      allocate(lakePatchCol(lakeNP))
      call kELMDiagGetLakePatchColumn(diagReader, lakePatchCol, lakeNP)
      allocate(lakePatchTopoArr(lakeNP))
      call kELMDiagGetLakePatchTopo(diagReader, lakePatchTopoArr, lakeNP)
      allocate(lakeColGCArr(lakeNC))
      call kELMDiagGetLakeColGC(diagReader, lakeColGCArr, lakeNC)
    end if

    ! ── Allocate generic reusable buffers ─────────────────────────────────
    allocate(ibufC(nC),         bufC(nC))
    allocate(buf2dC(nC * max(NLEVTOT + 1, NUMRAD)))
    allocate(ibufP(nP),         bufP(nP))
    allocate(buf2dP(nP * max(NLYR, NUMRAD, ITMAX)))

    if (nUL > 0) then
      allocate(bufUL(nUL), buf2dUL(nUL * max(NUMRAD, 1)))
    end if

    if (lakeNC > 0) then
      allocate(bufLC(lakeNC), ibufLC(lakeNC))
      allocate(buf2dLC(lakeNC * max(NLEVTOT + 1, NLEVLAK)))
      allocate(ibuf2dLC(lakeNC * NLEVTOT))
      allocate(bufLP(lakeNP), buf2dLP(lakeNP * max(NLYR, NUMRAD)))
      allocate(bufLT(max(lakeNT, 1)),  bufLG(max(lakeNG, 1)))
    end if

    allocate(ibufF(max(nC, nP, nUL, 1)), bufF(max(nC, nP, nUL, 1)))
    allocate(buf2dF(max(nC, nP, 1) * max(NLEVTOT, NLEVSOI, 1)))

    ! ── Allocate comparison buffers ───────────────────────────────────────
    allocate(got_p1d(nP), exp_p1d(nP))
    allocate(got_p2d(nP * NLYR), exp_p2d(nP * NLYR))
    allocate(got_c1d(nC), exp_c1d(nC))

    ! ── Create kELM model and set patch→column mapping ───────────────────
    kELMCallA(kELMCreate(nC, nP, nUL, elm, status))
    kELMCallA(kELMSetPatchColumn(elm, patchCol, nP, status))

    ! ── One-time setup: initial state, shared kernels, lake kernels ────────
    call setup_initial_state(tsArr(1))
    call init_shared_kernels(tsArr(1))
    if (lakeNC > 0) call init_lake_kernels()

    if (mpi_rank == 0) then
      write(*,'(A,I0,A,I0)') &
        '  Shared-kernel dims: stNC=', stNC, '  sfNC=', sfNC
    end if

    ! ── Timestep loop ──────────────────────────────────────────────────────
    numPassTs = 0;  numFailTs = 0;  firstFailTs = -1

    do ts_i = 1, numTs
      ts_val = tsArr(ts_i)
      tsOK   = .true.

      ! ── Atmospheric forcing (all persistent + shared kernels) ────────────
      call set_atmospheric_forcing(ts_val)

      ! ── Persistent phases ────────────────────────────────────────────────
      kELMCallA(kELMComputeSurfaceRadiation(elm, status))
      kELMCallA(kELMComputeUrbanRadiation(elm, status))
      kELMCallA(kELMComputeCanopyHydrology(elm, DTIME, status))
      kELMCallA(kELMComputeCanopySunShadeFractions(elm, status))
      kELMCallA(kELMComputeCanopyTemperature(elm, status))
      kELMCallA(kELMComputeBareGroundFluxes(elm, status))
      kELMCallA(kELMComputeCanopyFluxes(elm, DTIME, status))
      kELMCallA(kELMComputeUrbanFluxes(elm, status))

      ! ── Lake phases ───────────────────────────────────────────────────────
      if (lakeNC > 0) then
        call set_lake_flux_inputs(ts_val)
        kELMCallA(kELMComputeLakeFluxes(elm, status))
        call capture_lake_flux_outputs()

        call set_lake_temp_inputs(ts_val)
        kELMCallA(kELMComputeLakeTemperature(elm, status))
        call capture_lake_temp_outputs()
      end if

      ! ── Shared-kernel phases ──────────────────────────────────────────────
      kELMCallA(kELMComputeSoilTemperatureNatural(elm, status))
      kELMCallA(kELMComputeSoilFluxesNatural(elm, status))
      kELMCallA(kELMComputeSurfaceRunoffInfiltration(elm, status))
      kELMCallA(kELMComputeRootWaterUpdateNatural(elm, status))
      kELMCallA(kELMComputeHydrologyDrainageNatural(elm, status))

      ! ── Lake hydrology ────────────────────────────────────────────────────
      if (lakeNC > 0) then
        call set_lake_hydro_inputs(ts_val)
        kELMCallA(kELMComputeLakeHydrology(elm, status))
      end if

      ! ── Compare SurfaceRadiation outputs against Fortran reference ────────
      kELMCallA(kELMGetFsa(elm, got_p1d, nP, status))
      rc = kELMDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsa'//c_null_char, 1_c_int, exp_p1d, nP)
      if (rc == 0) call cmp1d('fsa', got_p1d, exp_p1d, int(nP), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      kELMCallA(kELMGetFsr(elm, got_p1d, nP, status))
      rc = kELMDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr'//c_null_char, 1_c_int, exp_p1d, nP)
      if (rc == 0) call cmp1d('fsr', got_p1d, exp_p1d, int(nP), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      kELMCallA(kELMGetSabg(elm, got_p1d, nP, status))
      rc = kELMDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'sabg'//c_null_char, 1_c_int, exp_p1d, nP)
      if (rc == 0) call cmp1d('sabg', got_p1d, exp_p1d, int(nP), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ! ── Tally timestep pass/fail ──────────────────────────────────────────
      if (tsOK) then
        numPassTs = numPassTs + 1
      else
        numFailTs = numFailTs + 1
        if (firstFailTs < 0) firstFailTs = ts_val
      end if

      if (mpi_rank == 0 .and. &
          (ts_i == 1 .or. ts_i == numTs)) &
        write(*,'(A,I0,A)') '  Timestep ', ts_val, ' complete'
    end do  ! ts_i

    ! ── Phase 2 summary ───────────────────────────────────────────────────
    if (mpi_rank == 0) then
      write(*,*)
      write(*,'(A)') '  ════════════════════════════════════════════'
      write(*,'(A)') '  Full-physics integration (Phase 2)'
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

    ! ── Cleanup Phase 2 ──────────────────────────────────────────────────
    kELMCallA(kELMDestroy(elm, status))
    call kELMDiagDestroy(diagReader)

    deallocate(tsArr, patchCol, colTopo, patchTopoArr, colGCArr)
    deallocate(ibufC, bufC, buf2dC, ibufP, bufP, buf2dP)
    deallocate(ibufF, bufF, buf2dF)
    deallocate(got_p1d, exp_p1d, got_p2d, exp_p2d, got_c1d, exp_c1d)
    if (allocated(lunGCArr))      deallocate(lunGCArr)
    if (allocated(urbColBySurf))  deallocate(urbColBySurf)
    if (allocated(bufUL))         deallocate(bufUL, buf2dUL)
    if (allocated(lakePatchCol))  deallocate(lakePatchCol, lakePatchTopoArr, lakeColGCArr)
    if (allocated(bufLC))         deallocate(bufLC, ibufLC, buf2dLC, ibuf2dLC)
    if (allocated(bufLP))         deallocate(bufLP, buf2dLP)
    if (allocated(bufLT))         deallocate(bufLT, bufLG)
    if (allocated(lf_ks))         deallocate(lf_ks, lf_ws, lf_lake_raw, lf_t_grnd)
    if (allocated(lf_eflx_gnet))  deallocate(lf_eflx_gnet, lf_eflx_sh_tot, &
      lf_eflx_sh_grnd, lf_eflx_soil_grnd, lf_qflx_evap_soi, lf_qflx_evap_tot)
    if (allocated(lt_h2osno))     deallocate(lt_h2osno, lt_snow_depth, &
      lt_qflx_snomelt, lt_qflx_snow_melt, lt_eflx_snomelt, &
      lt_eflx_sh_tot, lt_eflx_sh_grnd, lt_eflx_soil_grnd, lt_eflx_gnet, &
      lt_t_lake, lt_lake_icefrac, lt_t_soisno, lt_h2osoi_liq, lt_h2osoi_ice, lt_frac_iceold)
999 continue

  ! ── Finalize ──────────────────────────────────────────────────────────────
  call kELMKokkosFinalize()
  call MPI_Finalize(ierr)
  if (numFailTs > 0) stop 1

contains

  ! ==========================================================================
  !  setup_initial_state(ts0)
  !
  !  One-time setup at ts0: read static soil/vegetation/snow/urban state from
  !  the binary and feed it to the kELM model.  Mirrors setupInitialState()
  !  in driver.cpp.
  ! ==========================================================================
  subroutine setup_initial_state(ts0)
    integer(c_int), intent(in) :: ts0

    ! -- PFT parameters --
    block
      integer :: nPft
      nPft = kELMDiagGetFullDim1(diagReader, ts0, 'cantemp'//c_null_char, &
                                   'z0mr'//c_null_char, 0_c_int)
      if (nPft > 0) then
        if (size(bufF) < nPft) then
          if (allocated(bufF)) deallocate(bufF)
          allocate(bufF(nPft))
        end if
        if (kELMDiagGetFull1D(diagReader, ts0, 'cantemp'//c_null_char, &
            'z0mr'//c_null_char, 0_c_int, bufF, nPft) == 0) &
          kELMCallA(kELMSetZ0mrPft(elm, bufF, nPft, status))
        if (kELMDiagGetFull1D(diagReader, ts0, 'cantemp'//c_null_char, &
            'displar'//c_null_char, 0_c_int, bufF, nPft) == 0) &
          kELMCallA(kELMSetDisplarPft(elm, bufF, nPft, status))
      end if
    end block

    ! -- Soil properties --
    sz2 = [nC, 1]
    if (kELMDiagGetCol1D(diagReader, ts0, 'cantemp'//c_null_char, &
        'smpmin'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetSmpmin(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'micro_sigma'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetMicroSigma(elm, bufC, nC, status))

    sz2 = [nC, NLEVGRND]
    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      kELMCallA(kELMSetWatsat(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'watfc'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      kELMCallA(kELMSetWatfc(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'sucsat'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      kELMCallA(kELMSetSucsat(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'bsw'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      kELMCallA(kELMSetBsw(elm, buf2dC, sz2, status))

    sz2 = [nC, NLEVTOT]
    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      kELMCallA(kELMSetDz(elm, buf2dC, sz2, status))

    ! -- Vegetation properties --
    if (kELMDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'dewmx'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetDewmx(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'wtcol'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetWtcol(elm, bufP, nP, status))

    if (kELMDiagGetPatch1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'patch_itype'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      kELMCallA(kELMSetPatchItype(elm, ibufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'cantemp'//c_null_char, &
        'htop'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetHtop(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        'dleaf_patch'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetDleaf(elm, bufP, nP, status))

    ! -- Initial snow/water state --
    if (kELMDiagGetCol1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      kELMCallA(kELMSetSnl(elm, ibufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetSnowDepth(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'frac_sno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetFracSno(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2osno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetH2osno(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'int_snow'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetIntSnow(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2osfc'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetH2osfc(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetTGrnd(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'cantemp'//c_null_char, &
        't_h2osfc'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetTH2osfc(elm, bufC, nC, status))

    sz2 = [nC, NLEVTOT]
    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      kELMCallA(kELMSetTSoisno(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      kELMCallA(kELMSetH2osoiLiq(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      kELMCallA(kELMSetH2osoiIce(elm, buf2dC, sz2, status))

    ! -- Initial vegetation state --
    if (kELMDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2ocan'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetH2ocan(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        't_veg'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetTVeg(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        'btran'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetBtran(elm, bufP, nP, status))

    ! -- Canopy state from unported phases (Phenology, SnowMelt) --
    if (kELMDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'elai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetElai(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'esai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetEsai(elm, bufP, nP, status))

    if (kELMDiagGetPatch1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'frac_veg_nosno'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      kELMCallA(kELMSetFracVegNosno(elm, ibufP, nP, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'n_melt'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetNMelt(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'qflx_snow_melt'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetQflxSnowMelt(elm, bufC, nC, status))

    if (kELMDiagGetCol1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'do_capsnow'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      kELMCallA(kELMSetDoCapsnow(elm, ibufC, nC, status))

    ! -- Radiation state from unported phases (SNICAR, SurfaceAlbedo) --
    sz2 = [nC, NUMRAD]
    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albgrd'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbgrd(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albgri'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbgri(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsod'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsod(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsoi'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsoi(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsnd_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsndHst(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsni_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsniHst(elm, buf2dC, sz2, status))

    sz2 = [nC, NLYR]
    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absdv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsdv(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absdn'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsdn(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absiv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsiv(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absin'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsin(elm, buf2dC, sz2, status))

    sz2 = [nP, NUMRAD]
    rc = kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD)
    if (rc == 0) kELMCallA(kELMSetAlbd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbi(elm, buf2dP, sz2, status))

    rc = kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fabd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD)
    if (rc == 0) kELMCallA(kELMSetFabd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fabi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFabi(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftdd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtdd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftid'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtid(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftii'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtii(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fsun'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFsun(elm, bufP, nP, status))

    ! -- Sun/shade fractions from unported SurfaceAlbedo --
    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'tlai_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetTlaiZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1DInt(diagReader, ts0, 'sunshade'//c_null_char, &
        'nrad'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      kELMCallA(kELMSetNrad(elm, ibufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fsun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFsunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabd_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabdSunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabd_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabdShaZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabi_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabiSunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabi_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabiShaZ(elm, bufP, nP, status))

    ! -- Stomatal resistance from unported Photosynthesis --
    sz2 = [nP, ITMAX]
    if (kELMDiagGetSnapPatch2D(diagReader, ts0, 'canflx_iter'//c_null_char, &
        'rssun'//c_null_char, buf2dP, nP, ITMAX) == 0) &
      kELMCallA(kELMSetRssunIter(elm, buf2dP, sz2, status))

    if (kELMDiagGetSnapPatch2D(diagReader, ts0, 'canflx_iter'//c_null_char, &
        'rssha'//c_null_char, buf2dP, nP, ITMAX) == 0) &
      kELMCallA(kELMSetRsshaIter(elm, buf2dP, sz2, status))

    ! -- Urban geometry + initial state --
    if (nUL > 0) then
      ! UrbanRadiation geometry (lun-indexed)
      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'canyon_hwr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanCanyonHWR(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'wtroad_perv'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanWtRoadPerv(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_sr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanViewFactorSR(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_sw'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanViewFactorSW(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_wr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanViewFactorWR(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_rw'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanViewFactorRW(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_ww'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanViewFactorWW(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanEmissivityRoof(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_wall'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanEmissivityWall(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_improad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanEmissivityImpRoad(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_perroad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanEmissivityPerRoad(elm, bufUL, nUL, status))

      ! UrbanFluxes geometry
      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'z_0_town'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanZ0Town(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'z_d_town'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanZDTown(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'ht_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanHtRoof(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'wtlunit_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanWtRoof(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'wind_hgt_canyon'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanWindHgtCanyon(elm, bufUL, nUL, status))

      ! Initial canyon air state
      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'taf'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTaf(elm, bufUL, nUL, status))

      if (kELMDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'qaf'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanQaf(elm, bufUL, nUL, status))

      ! Per-surface ground temperature
      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_ROOF, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTempRoof(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_SUNWALL, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTempSunWall(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_SHADEWALL, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTempShadeWall(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_IMPROAD, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTempImpRoad(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_PERROAD, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanTempPerRoad(elm, bufUL, nUL, status))

      ! Per-surface snow fraction
      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_ROOF, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanFracSnoRoof(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_IMPROAD, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanFracSnoImpRoad(elm, bufUL, nUL, status))

      if (kELMDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_PERROAD, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanFracSnoPerRoad(elm, bufUL, nUL, status))

      ! Absorbed solar from unported UrbanAlbedo
      sz2 = [nUL, NUMRAD]
      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_roof_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDirRoof(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_roof_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDifRoof(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_sunwall_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDirSunWall(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_sunwall_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDifSunWall(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_shadewall_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDirShadeWall(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_shadewall_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDifShadeWall(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_improad_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDirImpRoad(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_improad_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDifImpRoad(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_perroad_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDirPerRoad(elm, buf2dUL, sz2, status))

      if (kELMDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_perroad_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanSabsDifPerRoad(elm, buf2dUL, sz2, status))

      ! Wet fractions: fwet = f(snow_depth, h2osoi_liq1, h2osoi_ice1)
      !   (mirrors the lambda 'fwet' in driver.cpp setupInitialState)
      block
        real(c_double), allocatable :: sd(:), liq(:), ice(:)
        real(c_double) :: h2o, sd_val
        integer :: li
        allocate(sd(nUL), liq(nUL), ice(nUL))
        rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
               'snow_depth'//c_null_char, 0_c_int, SURF_ROOF, sd, nUL)
        if (rc == 0) then
          rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_liq1'//c_null_char, 0_c_int, SURF_ROOF, liq, nUL)
          rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_ice1'//c_null_char, 0_c_int, SURF_ROOF, ice, nUL)
          do li = 1, nUL
            sd_val = sd(li); h2o = liq(li) + ice(li)
            if (sd_val > 0.0d0) then
              bufUL(li) = min(sd_val / 0.05d0, 1.0d0)
            else
              bufUL(li) = min((max(0.0d0, h2o))**(2.0d0/3.0d0) / &
                             PONDMX_URBAN**(2.0d0/3.0d0), 1.0d0)
            end if
          end do
          kELMCallA(kELMSetUrbanFwetRoof(elm, bufUL, nUL, status))
          ! ImpRoad
          rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'snow_depth'//c_null_char, 0_c_int, SURF_IMPROAD, sd, nUL)
          rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_liq1'//c_null_char, 0_c_int, SURF_IMPROAD, liq, nUL)
          rc = kELMDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_ice1'//c_null_char, 0_c_int, SURF_IMPROAD, ice, nUL)
          do li = 1, nUL
            sd_val = sd(li); h2o = liq(li) + ice(li)
            if (sd_val > 0.0d0) then
              bufUL(li) = min(sd_val / 0.05d0, 1.0d0)
            else
              bufUL(li) = min((max(0.0d0, h2o))**(2.0d0/3.0d0) / &
                             PONDMX_URBAN**(2.0d0/3.0d0), 1.0d0)
            end if
          end do
          kELMCallA(kELMSetUrbanFwetImproad(elm, bufUL, nUL, status))
        end if
        deallocate(sd, liq, ice)
      end block
    end if  ! nUL > 0
  end subroutine setup_initial_state

  ! ==========================================================================
  !  init_shared_kernels(ts0)
  !
  !  One-time initialization of the shared physics kernels (SoilTemperature,
  !  SoilFluxes, SurfaceRunoffInfiltration, RootWaterUpdate, HydrologyDrainage).
  !  Discovers dimensions from the binary, allocates the kernels, and sets
  !  static column metadata.  Mirrors initSharedKernels() in driver.cpp.
  ! ==========================================================================
  subroutine init_shared_kernels(ts0)
    integer(c_int), intent(in) :: ts0
    integer(c_int), allocatable :: ivals(:), bi(:)
    integer :: i, nFull, numTopos, numGrid, numNLC, numNLP, numHC

    ! ── SoilTemperature: count non-urban cols from soiltemp_therm snapshot ──
    nFull = kELMDiagGetFullDim1(diagReader, ts0, &
              'soiltemp_therm'//c_null_char, 'lun_itype'//c_null_char, 2_c_int)
    stNC = 0
    if (nFull > 0) then
      allocate(ivals(nFull))
      rc = kELMDiagGetSnapFull1DInt(diagReader, ts0, &
             'soiltemp_therm'//c_null_char, 'lun_itype'//c_null_char, ivals, nFull)
      if (rc == 0) then
        do i = 1, nFull
          if (ivals(i) == ISTSOIL .or. ivals(i) == ISTCROP .or. &
              ivals(i) == ISTWET) stNC = stNC + 1
        end do
      end if
      deallocate(ivals)
    end if

    ! ── SoilFluxes dimensions ────────────────────────────────────────────
    sfNC  = kELMDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'snl'//c_null_char, 0_c_int)
    sfNP  = kELMDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'sabg'//c_null_char, 0_c_int)
    sfNL  = kELMDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'urbpoi'//c_null_char, 0_c_int)
    sfNFC = kELMDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'nolakec'//c_null_char, 0_c_int)
    sfNFP = kELMDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'nolakep'//c_null_char, 0_c_int)
    if (sfNC  < 0) sfNC  = 0
    if (sfNP  < 0) sfNP  = 0
    if (sfNL  < 0) sfNL  = 0
    if (sfNFC < 0) sfNFC = 0
    if (sfNFP < 0) sfNFP = 0

    ! ── SurfaceRunoffInfiltration dimensions ──────────────────────────────────────────
    sriNC  = kELMDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'wtfact'//c_null_char, 0_c_int)
    sriNG  = kELMDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'fover'//c_null_char, 0_c_int)
    sriNFH = kELMDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'filter_hydrologyc'//c_null_char, 0_c_int)
    sriNFU = kELMDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'filter_urbanc'//c_null_char, 0_c_int)
    if (sriNC  < 0) sriNC  = 0
    if (sriNG  < 0) sriNG  = 0
    if (sriNFH < 0) sriNFH = 0
    if (sriNFU < 0) sriNFU = 0

    ! ── RootWaterUpdate dimensions ───────────────────────────────────────
    rwuNC  = kELMDiagGetFullDim1(diagReader, ts0, 'rootwu'//c_null_char, &
               'qflx_tran_veg_col'//c_null_char, 0_c_int)
    rwuNP  = kELMDiagGetFullDim1(diagReader, ts0, 'rootwu'//c_null_char, &
               'qflx_tran_veg_patch'//c_null_char, 0_c_int)
    rwuNFC = sriNFH   ! same filter as surfrun hydrology
    if (rwuNC  < 0) rwuNC  = 0
    if (rwuNP  < 0) rwuNP  = 0

    ! ── HydrologyDrainage dimensions ─────────────────────────────────────
    hdNC  = kELMDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'ctype'//c_null_char, 0_c_int)
    hdNT  = kELMDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'forc_rain'//c_null_char, 0_c_int)
    hdNG  = kELMDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'qflx_floodg'//c_null_char, 0_c_int)
    hdNFC = kELMDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'filter_nolakec'//c_null_char, 0_c_int)
    if (hdNC  < 0) hdNC  = 0
    if (hdNT  < 0) hdNT  = 0
    if (hdNG  < 0) hdNG  = 0
    if (hdNFC < 0) hdNFC = 0

    ! ── Allocate shared metadata ──────────────────────────────────────────
    numTopos = hdNT
    numGrid  = max(sriNG, hdNG)
    numNLC   = max(sfNFC, hdNFC)
    numNLP   = sfNFP
    numHC    = max(sriNFH, rwuNFC)
    call kELMInitSharedMetadata(elm, numTopos, numGrid, numNLC, numNLP, &
                                 numHC, DTIME, status)
    if (status /= KELM_SUCCESS) call kELMError(mpi_rank, __LINE__, status)

    ! ── Initialize shared kernel objects ──────────────────────────────────
    if (stNC > 0) &
      kELMCallA(kELMInitST(elm, stNC, DTIME, status))

    if (sfNC > 0) &
      kELMCallA(kELMInitSF(elm, sfNC, sfNP, sfNL, sfNFC, sfNFP, DTIME, status))

    if (sriNC > 0) &
      kELMCallA(kELMInitSRI(elm, sriNC, sriNG, sriNFH, sriNFU, DTIME, status))

    if (rwuNC > 0) &
      kELMCallA(kELMInitRWU(elm, rwuNC, rwuNP, rwuNFC, status))

    if (hdNC > 0) &
      kELMCallA(kELMInitHD(elm, hdNC, hdNT, hdNG, hdNFC, DTIME, status))

    ! ── Static column metadata from SRI colmeta snapshot ─────────────────
    if (sriNC > 0) then
      nFull = sriNC
      if (allocated(ibufF)) then
        if (size(ibufF) < nFull) then
          deallocate(ibufF)
          allocate(ibufF(nFull))
        end if
      else
        allocate(ibufF(nFull))
      end if

      rc = kELMDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'itype'//c_null_char, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetColItype(elm, ibufF, nFull, status))

      ! col_gridcell: 1-based → 0-based
      rc = kELMDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'gridcell'//c_null_char, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        kELMCallA(kELMSetColGridcell(elm, ibufF, nFull, status))
      end if

      ! isSoil / isCrop from lunit_itype snapshot
      rc = kELMDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'lunit_itype'//c_null_char, ibufF, nFull)
      if (rc == 0) then
        allocate(bi(nFull))
        bi = 0
        do i = 1, nFull
          if (ibufF(i) == ISTSOIL) bi(i) = 1
        end do
        kELMCallA(kELMSetColIsSoil(elm, bi, nFull, status))
        bi = 0
        do i = 1, nFull
          if (ibufF(i) == ISTCROP) bi(i) = 1
        end do
        kELMCallA(kELMSetColIsCrop(elm, bi, nFull, status))
        deallocate(bi)
      end if
    end if

    ! ── Static metadata from HydrologyDrainage inputs ─────────────────────
    if (hdNC > 0) then
      nFull = hdNC
      if (allocated(ibufF)) then
        if (size(ibufF) < nFull) then
          deallocate(ibufF)
          allocate(ibufF(nFull))
        end if
      else
        allocate(ibufF(nFull))
      end if

      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'ctype'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetColItype(elm, ibufF, nFull, status))

      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'lun_itype'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetLunItype(elm, ibufF, nFull, status))

      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_is_soil'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetColIsSoil(elm, ibufF, nFull, status))

      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_is_crop'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetColIsCrop(elm, ibufF, nFull, status))

      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_active'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        kELMCallA(kELMSetColActive(elm, ibufF, nFull, status))

      ! col_topounit: 1-based → 0-based
      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_topounit'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        kELMCallA(kELMSetColTopounit(elm, ibufF, nFull, status))
      end if

      ! col_gridcell: 1-based → 0-based
      rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_gridcell'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        kELMCallA(kELMSetColGridcell(elm, ibufF, nFull, status))
      end if

      ! dz_soi: 2D, soil layers only (skip snow prefix via Full2DSkip)
      block
        integer :: nFull2D, nSkip
        nFull2D = kELMDiagGetFullDim1(diagReader, ts0, &
                    'hydrodrain'//c_null_char, 'dz'//c_null_char, 0_c_int)
        if (nFull2D > 0) then
          nSkip = nFull2D - NLEVGRND
          if (allocated(buf2dF)) then
            if (size(buf2dF) < nFull2D * NLEVGRND) then
              deallocate(buf2dF)
              allocate(buf2dF(nFull2D * NLEVGRND))
            end if
          else
            allocate(buf2dF(nFull2D * NLEVGRND))
          end if
          rc = kELMDiagGetFull2DSkip(diagReader, ts0, 'hydrodrain'//c_null_char, &
                 'dz'//c_null_char, 0_c_int, nSkip, buf2dF, nFull2D, NLEVGRND)
          if (rc == 0) then
            sz2 = [nFull2D, NLEVGRND]
            kELMCallA(kELMSetDzSoi(elm, buf2dF, sz2, status))
          end if
        end if
      end block

      ! Static filter: filter_nolakec (1-based → 0-based)
      if (hdNFC > 0) then
        if (allocated(ibufF)) then
          if (size(ibufF) < hdNFC) then
            deallocate(ibufF)
            allocate(ibufF(hdNFC))
          end if
        else
          allocate(ibufF(hdNFC))
        end if
        rc = kELMDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
               'filter_nolakec'//c_null_char, 0_c_int, ibufF, hdNFC)
        if (rc == 0) then
          ibufF(1:hdNFC) = ibufF(1:hdNFC) - 1
          kELMCallA(kELMSetSharedFilterNolakec(elm, ibufF, hdNFC, status))
        end if
      end if
    end if  ! hdNC > 0
  end subroutine init_shared_kernels

  ! ==========================================================================
  !  init_lake_kernels()
  !
  !  One-time initialization of the lake physics kernels (LakeFluxes,
  !  LakeTemperature, LakeHydrology).  Mirrors initLakeKernels() in driver.cpp.
  ! ==========================================================================
  subroutine init_lake_kernels()
    kELMCallA(kELMInitLF(elm, lakeNC, lakeNP, lakeNT, lakeNG, status))
    kELMCallA(kELMInitLT(elm, lakeNC, lakeNP, DTIME, status))
    kELMCallA(kELMInitLH(elm, lakeNC, lakeNP, lakeNT, lakeNG, DTIME, status))

    ! Dense mappings: lake-subset → lake-dense index
    kELMCallA(kELMSetLF_PatchColumn(elm, lakePatchCol, lakeNP, status))
    kELMCallA(kELMSetLF_PatchTopounit(elm, lakePatchTopoArr, lakeNP, status))
    kELMCallA(kELMSetLF_ColGridcell(elm, lakeColGCArr, lakeNC, status))
    kELMCallA(kELMSetLT_PatchColumn(elm, lakePatchCol, lakeNP, status))
    kELMCallA(kELMSetLH_PatchColumn(elm, lakePatchCol, lakeNP, status))
    kELMCallA(kELMSetLH_PatchTopounit(elm, lakePatchTopoArr, lakeNP, status))
    kELMCallA(kELMSetLH_ColTopounit(elm, lakeColGCArr, lakeNC, status))
    kELMCallA(kELMSetLH_ColGridcell(elm, lakeColGCArr, lakeNC, status))

    ! Allocate flowing-state arrays
    allocate(lf_ks(lakeNC),  lf_ws(lakeNC), lf_lake_raw(lakeNC), lf_t_grnd(lakeNC))
    allocate(lf_eflx_gnet(lakeNP), lf_eflx_sh_tot(lakeNP), lf_eflx_sh_grnd(lakeNP))
    allocate(lf_eflx_soil_grnd(lakeNP), lf_qflx_evap_soi(lakeNP), lf_qflx_evap_tot(lakeNP))
    allocate(lt_h2osno(lakeNC),   lt_snow_depth(lakeNC))
    allocate(lt_qflx_snomelt(lakeNC), lt_qflx_snow_melt(lakeNC), lt_eflx_snomelt(lakeNC))
    allocate(lt_eflx_sh_tot(lakeNP), lt_eflx_sh_grnd(lakeNP))
    allocate(lt_eflx_soil_grnd(lakeNP), lt_eflx_gnet(lakeNP))
    allocate(lt_t_lake(lakeNC * NLEVLAK),      lt_lake_icefrac(lakeNC * NLEVLAK))
    allocate(lt_t_soisno(lakeNC * NLEVTOT),    lt_h2osoi_liq(lakeNC * NLEVTOT))
    allocate(lt_h2osoi_ice(lakeNC * NLEVTOT),  lt_frac_iceold(lakeNC * NLEVTOT))
  end subroutine init_lake_kernels

  ! ==========================================================================
  !  set_atmospheric_forcing(ts)
  !
  !  Sets per-timestep atmospheric forcing for all phases (natural and urban).
  !  Mirrors setAtmosphericForcing() in driver.cpp.
  ! ==========================================================================
  subroutine set_atmospheric_forcing(ts)
    integer(c_int), intent(in) :: ts

    ! -- Solar radiation (patch-level, 2 bands) --
    sz2 = [nP, NUMRAD]
    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'forc_solad'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetForcSolad(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'forc_solai'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetForcSolai(elm, buf2dP, sz2, status))

    ! -- Radiation state from unported SurfaceAlbedo + SNICAR (per-timestep) --
    ! These are outputs of SurfaceAlbedo/SNICAR recorded in surfrad_in each step.
    sz2 = [nC, NUMRAD]
    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albgrd'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbgrd(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albgri'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbgri(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsod'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsod(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsoi'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsoi(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsnd_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsndHst(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsni_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbsniHst(elm, buf2dC, sz2, status))

    sz2 = [nC, NLYR]
    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absdv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsdv(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absdn'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsdn(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absiv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsiv(elm, buf2dC, sz2, status))

    if (kELMDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absin'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      kELMCallA(kELMSetFlxAbsin(elm, buf2dC, sz2, status))

    sz2 = [nP, NUMRAD]
    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetAlbi(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'fabd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFabd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'fabi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFabi(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftdd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtdd(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftid'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtid(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftii'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      kELMCallA(kELMSetFtii(elm, buf2dP, sz2, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'surfrad'//c_null_char, &
        'fsun'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFsun(elm, bufP, nP, status))

    ! -- Snow state (col-level, changes each step) --
    if (kELMDiagGetCol1DInt(diagReader, ts, 'surfrad'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      kELMCallA(kELMSetSnl(elm, ibufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts, 'surfrad'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetSnowDepth(elm, bufC, nC, status))

    if (kELMDiagGetCol1D(diagReader, ts, 'surfrad'//c_null_char, &
        'frac_sno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetFracSno(elm, bufC, nC, status))

    ! -- Canopy state from unported Phenology (per-timestep, e.g. seasonal LAI) --
    if (kELMDiagGetPatch1D(diagReader, ts, 'surfrad'//c_null_char, &
        'elai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetElai(elm, bufP, nP, status))

    ! -- Sun/shade fractions from unported SurfaceAlbedo (per-timestep) --
    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'tlai_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetTlaiZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1DInt(diagReader, ts, 'sunshade'//c_null_char, &
        'nrad'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      kELMCallA(kELMSetNrad(elm, ibufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fsun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFsunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabd_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabdSunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabd_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabdShaZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabi_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabiSunZ(elm, bufP, nP, status))

    if (kELMDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabi_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetFabiShaZ(elm, bufP, nP, status))

    ! -- Temperature + precipitation (column -> topo-adjusted) --
    if (kELMDiagGetCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_t_topo'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcTCol(elm, bufC, nC, status))

    ! forc_rain / forc_snow: scatter col→patch via patchCol
    if (kELMDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_rain_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetForcRain(elm, bufP, nP, status))

    if (kELMDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_snow_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetForcSnow(elm, bufP, nP, status))

    if (kELMDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_t_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetForcT(elm, bufP, nP, status))

    ! -- Pressure, humidity, potential temperature (topounit → col) --
    if (kELMDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_pbot'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcPbotCol(elm, bufC, nC, status))

    if (kELMDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_q'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcQCol(elm, bufC, nC, status))

    if (kELMDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_th'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcThCol(elm, bufC, nC, status))

    ! Forcing height (topounit → patch)
    if (kELMDiagGetTopoP1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_hgt'//c_null_char, 0_c_int, bufP, nP) == 0) &
      kELMCallA(kELMSetForcHgtPatch(elm, bufP, nP, status))

    ! -- Wind, air density, gustiness (topounit → col) --
    if (kELMDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_u'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcUCol(elm, bufC, nC, status))

    if (kELMDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_v'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcVCol(elm, bufC, nC, status))

    if (kELMDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_rho'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcRhoCol(elm, bufC, nC, status))

    if (kELMDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'ugust'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetUgustCol(elm, bufC, nC, status))

    ! -- Longwave radiation (gridcell → col) --
    if (kELMDiagGetGC1D(diagReader, ts, 'canflx'//c_null_char, &
        'forc_lwrad'//c_null_char, 0_c_int, bufC, nC) == 0) &
      kELMCallA(kELMSetForcLwradCol(elm, bufC, nC, status))

    ! -- Urban atmospheric forcing --
    if (nUL > 0) then
      ! Atmosphere state (gridcell → lun broadcast)
      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_t'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcT(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_th'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcTh(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_q'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcQ(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_pbot'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcPbot(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_rho'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcRho(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_u'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcU(elm, bufUL, nUL, status))

      if (kELMDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_v'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcV(elm, bufUL, nUL, status))

      ! Forcing heights (from roof representative patch)
      if (kELMDiagGetRepPatch1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_hgt_u_patch'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcHgtU(elm, bufUL, nUL, status))

      if (kELMDiagGetRepPatch1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_hgt_t_patch'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcHgtT(elm, bufUL, nUL, status))

      ! Solar + longwave from urbanrad (via roof representative patch)
      if (kELMDiagGetRepPatch1D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_lwrad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        kELMCallA(kELMSetUrbanForcLwDown(elm, bufUL, nUL, status))

      sz2 = [nUL, NUMRAD]
      if (kELMDiagGetRepPatch2D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_solad'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanForcSolad(elm, buf2dUL, sz2, status))

      if (kELMDiagGetRepPatch2D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_solai'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        kELMCallA(kELMSetUrbanForcSolai(elm, buf2dUL, sz2, status))
    end if  ! nUL > 0
  end subroutine set_atmospheric_forcing

  ! ==========================================================================
  !  set_lake_flux_inputs(ts)
  !
  !  Per-timestep inputs for LakeFluxes.  Mirrors setLakeFluxInputs().
  ! ==========================================================================
  subroutine set_lake_flux_inputs(ts)
    integer(c_int), intent(in) :: ts

    ! Column 1D integer
    if (kELMDiagGetLakeCol1DInt(diagReader, ts, 'lakeflux'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_Snl(elm, ibufLC, lakeNC, status))

    ! Column 1D double
    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_TGrndIn(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lakedepth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_Lakedepth(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lakefetch'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_Lakefetch(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'savedtke1'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_Savedtke1(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'ust_lake'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_UstLakeIn(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'z0mg_col'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLF_Z0mgColIn(elm, bufLC, lakeNC, status))

    ! Column 2D
    sz2 = [lakeNC, NLEVTOT]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLF_Dz(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLF_TSoisno(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLF_H2osoiLiq(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLF_H2osoiIce(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVLAK]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLF_DzLake(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLF_TLake(elm, buf2dLC, sz2, status))

    ! Patch 1D
    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'sabg'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_Sabg(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_u_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_ForcHgtUPatch(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_t_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_ForcHgtTPatch(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_q_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_ForcHgtQPatch(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsds_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_FsdsNirD(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsds_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_FsdsNirI(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsr_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_FsrNirD(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsr_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLF_FsrNirI(elm, bufLP, lakeNP, status))

    ! Patch 2D: sabg_lyr
    sz2 = [lakeNP, NLYR]
    if (kELMDiagGetLakePatch2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'sabg_lyr'//c_null_char, 0_c_int, buf2dLP, lakeNP, NLYR) == 0) &
      kELMCallA(kELMSetLF_SabgLyr(elm, buf2dLP, sz2, status))

    ! Topounit forcing
    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_t'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcT(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_th'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcTh(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_q'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcQ(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_pbot'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcPbot(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_rho'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcRho(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_u'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcU(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_v'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcV(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_lwrad'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcLwrad(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_rain'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcRain(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_snow'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLF_ForcSnow(elm, bufLT, lakeNT, status))

    ! Gridcell
    if (kELMDiagGetLakeGC1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lat'//c_null_char, 0_c_int, bufLG, lakeNG) == 0) &
      kELMCallA(kELMSetLF_Lat(elm, bufLG, lakeNG, status))
  end subroutine set_lake_flux_inputs

  ! ==========================================================================
  !  capture_lake_flux_outputs()
  !
  !  Capture LakeFluxes output state for flowing into LakeTemperature.
  ! ==========================================================================
  subroutine capture_lake_flux_outputs()
    kELMCallA(kELMGetLF_Ks(elm, lf_ks, lakeNC, status))
    kELMCallA(kELMGetLF_Ws(elm, lf_ws, lakeNC, status))
    kELMCallA(kELMGetLF_LakeRaw(elm, lf_lake_raw, lakeNC, status))
    kELMCallA(kELMGetLF_TGrndOut(elm, lf_t_grnd, lakeNC, status))
    kELMCallA(kELMGetLF_EflxGnet(elm, lf_eflx_gnet, lakeNP, status))
    kELMCallA(kELMGetLF_EflxShTot(elm, lf_eflx_sh_tot, lakeNP, status))
    kELMCallA(kELMGetLF_EflxShGrnd(elm, lf_eflx_sh_grnd, lakeNP, status))
    kELMCallA(kELMGetLF_EflxSoilGrnd(elm, lf_eflx_soil_grnd, lakeNP, status))
    kELMCallA(kELMGetLF_QflxEvapSoi(elm, lf_qflx_evap_soi, lakeNP, status))
    kELMCallA(kELMGetLF_QflxEvapTot(elm, lf_qflx_evap_tot, lakeNP, status))
  end subroutine capture_lake_flux_outputs

  ! ==========================================================================
  !  set_lake_temp_inputs(ts)
  !
  !  Per-timestep inputs for LakeTemperature, including flowing state from
  !  LakeFluxes.  Mirrors setLakeTempInputs() in driver.cpp.
  ! ==========================================================================
  subroutine set_lake_temp_inputs(ts)
    integer(c_int), intent(in) :: ts

    ! Column 1D int
    if (kELMDiagGetLakeCol1DInt(diagReader, ts, 'laketemp'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLT_Snl(elm, ibufLC, lakeNC, status))

    ! Column 1D double
    if (kELMDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'lakedepth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLT_Lakedepth(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'etal'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLT_Etal(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osno'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLT_H2osnoIn(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLT_SnowDepthIn(elm, bufLC, lakeNC, status))

    ! Flowing col 1D from LakeFluxes
    kELMCallA(kELMSetLT_Ks(elm, lf_ks, lakeNC, status))
    kELMCallA(kELMSetLT_Ws(elm, lf_ws, lakeNC, status))
    kELMCallA(kELMSetLT_LakeRaw(elm, lf_lake_raw, lakeNC, status))
    kELMCallA(kELMSetLT_TGrnd(elm, lf_t_grnd, lakeNC, status))

    ! Column 2D
    sz2 = [lakeNC, NLEVLAK]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLT_DzLake(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'z_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLT_ZLake(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        't_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLT_TLakeIn(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'lake_icefrac'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLT_LakeIcefracIn(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVTOT]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_Dz(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'z'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_Z(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'zi'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_Zi(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_TSoisnoIn(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_H2osoiLiqIn(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLT_H2osoiIceIn(elm, buf2dLC, sz2, status))

    ! Soil properties
    sz2 = [lakeNC, NLEVGRND]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLT_Watsat(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tksatu'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLT_Tksatu(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tkmg'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLT_Tkmg(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tkdry'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLT_Tkdry(elm, buf2dLC, sz2, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'csol'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLT_Csol(elm, buf2dLC, sz2, status))

    ! Patch 1D
    if (kELMDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'sabg'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLT_Sabg(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsds_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLT_FsdsNirD(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsds_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLT_FsdsNirI(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsr_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLT_FsrNirD(elm, bufLP, lakeNP, status))

    if (kELMDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsr_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      kELMCallA(kELMSetLT_FsrNirI(elm, bufLP, lakeNP, status))

    ! Flowing patch 1D from LakeFluxes
    kELMCallA(kELMSetLT_EflxGnetIn(elm, lf_eflx_gnet, lakeNP, status))
    kELMCallA(kELMSetLT_EflxShTotIn(elm, lf_eflx_sh_tot, lakeNP, status))
    kELMCallA(kELMSetLT_EflxShGrndIn(elm, lf_eflx_sh_grnd, lakeNP, status))
    kELMCallA(kELMSetLT_EflxSoilGrndIn(elm, lf_eflx_soil_grnd, lakeNP, status))

    ! Patch 2D
    sz2 = [lakeNP, NLYR]
    if (kELMDiagGetLakePatch2D(diagReader, ts, 'laketemp'//c_null_char, &
        'sabg_lyr'//c_null_char, 0_c_int, buf2dLP, lakeNP, NLYR) == 0) &
      kELMCallA(kELMSetLT_SabgLyr(elm, buf2dLP, sz2, status))
  end subroutine set_lake_temp_inputs

  ! ==========================================================================
  !  capture_lake_temp_outputs()
  !
  !  Capture LakeTemperature outputs for flowing into LakeHydrology.
  ! ==========================================================================
  subroutine capture_lake_temp_outputs()
    integer(c_int) :: sz_lak(2), sz_tot(2)
    sz_lak = [lakeNC, NLEVLAK]
    sz_tot = [lakeNC, NLEVTOT]

    kELMCallA(kELMGetLT_H2osnoOut(elm, lt_h2osno, lakeNC, status))
    kELMCallA(kELMGetLT_SnowDepthOut(elm, lt_snow_depth, lakeNC, status))
    kELMCallA(kELMGetLT_QflxSnomelt(elm, lt_qflx_snomelt, lakeNC, status))
    kELMCallA(kELMGetLT_QflxSnowMelt(elm, lt_qflx_snow_melt, lakeNC, status))
    kELMCallA(kELMGetLT_EflxSnomelt(elm, lt_eflx_snomelt, lakeNC, status))
    kELMCallA(kELMGetLT_EflxShTotOut(elm, lt_eflx_sh_tot, lakeNP, status))
    kELMCallA(kELMGetLT_EflxShGrndOut(elm, lt_eflx_sh_grnd, lakeNP, status))
    kELMCallA(kELMGetLT_EflxSoilGrndOut(elm, lt_eflx_soil_grnd, lakeNP, status))
    kELMCallA(kELMGetLT_EflxGnetOut(elm, lt_eflx_gnet, lakeNP, status))
    kELMCallA(kELMGetLT_TLakeOut(elm, lt_t_lake, sz_lak, status))
    kELMCallA(kELMGetLT_LakeIcefracOut(elm, lt_lake_icefrac, sz_lak, status))
    kELMCallA(kELMGetLT_TSoisnoOut(elm, lt_t_soisno, sz_tot, status))
    kELMCallA(kELMGetLT_H2osoiLiqOut(elm, lt_h2osoi_liq, sz_tot, status))
    kELMCallA(kELMGetLT_H2osoiIceOut(elm, lt_h2osoi_ice, sz_tot, status))
    kELMCallA(kELMGetLT_FracIceold(elm, lt_frac_iceold, sz_tot, status))
  end subroutine capture_lake_temp_outputs

  ! ==========================================================================
  !  set_lake_hydro_inputs(ts)
  !
  !  Per-timestep inputs for LakeHydrology, including flowing state from
  !  LakeFluxes and LakeTemperature.  Mirrors setLakeHydroInputs() in driver.cpp.
  ! ==========================================================================
  subroutine set_lake_hydro_inputs(ts)
    integer(c_int), intent(in) :: ts
    integer(c_int) :: sz_tot(2), sz_lak(2)
    sz_tot = [lakeNC, NLEVTOT]
    sz_lak = [lakeNC, NLEVLAK]

    ! Topounit forcing
    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_rain'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLH_ForcRain(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_snow'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLH_ForcSnow(elm, bufLT, lakeNT, status))

    if (kELMDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_t'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      kELMCallA(kELMSetLH_ForcT(elm, bufLT, lakeNT, status))

    ! Gridcell
    if (kELMDiagGetLakeGC1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'qflx_floodg'//c_null_char, 0_c_int, bufLG, lakeNG) == 0) &
      kELMCallA(kELMSetLH_QflxFloodg(elm, bufLG, lakeNG, status))

    ! Column 1D int
    if (kELMDiagGetLakeCol1DInt(diagReader, ts, 'lakehydro'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_Snl(elm, ibufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1DInt(diagReader, ts, 'lakehydro'//c_null_char, &
        'do_capsnow'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_DoCapsnow(elm, ibufLC, lakeNC, status))

    ! Flowing column 1D from LakeTemperature
    kELMCallA(kELMSetLH_H2osno(elm, lt_h2osno, lakeNC, status))
    kELMCallA(kELMSetLH_SnowDepth(elm, lt_snow_depth, lakeNC, status))
    kELMCallA(kELMSetLH_QflxSnomelt(elm, lt_qflx_snomelt, lakeNC, status))
    kELMCallA(kELMSetLH_QflxSnowMelt(elm, lt_qflx_snow_melt, lakeNC, status))
    kELMCallA(kELMSetLH_EflxSnomelt(elm, lt_eflx_snomelt, lakeNC, status))

    ! Column 1D from binary (non-flowing)
    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_TGrnd(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'begwb'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_Begwb(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'h2osoi_liq_depth_intg'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_H2osoiLiqDepthIntg(elm, bufLC, lakeNC, status))

    if (kELMDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'h2osoi_ice_depth_intg'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      kELMCallA(kELMSetLH_H2osoiIceDepthIntg(elm, bufLC, lakeNC, status))

    ! Column 2D from binary
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLH_Dz(elm, buf2dLC, sz_tot, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'z'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      kELMCallA(kELMSetLH_Z(elm, buf2dLC, sz_tot, status))

    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'zi'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT + 1) == 0) then
      sz2 = [lakeNC, NLEVTOT + 1]
      kELMCallA(kELMSetLH_Zi(elm, buf2dLC, sz2, status))
    end if

    ! Flowing 2D from LakeTemperature
    kELMCallA(kELMSetLH_H2osoiLiq(elm, lt_h2osoi_liq, sz_tot, status))
    kELMCallA(kELMSetLH_H2osoiIce(elm, lt_h2osoi_ice, sz_tot, status))
    kELMCallA(kELMSetLH_TSoisno(elm, lt_t_soisno, sz_tot, status))
    kELMCallA(kELMSetLH_FracIceold(elm, lt_frac_iceold, sz_tot, status))
    kELMCallA(kELMSetLH_TLake(elm, lt_t_lake, sz_lak, status))
    kELMCallA(kELMSetLH_LakeIcefrac(elm, lt_lake_icefrac, sz_lak, status))

    ! Column 2D from binary (non-flowing)
    sz2 = [lakeNC, NLEVSNO]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'snw_rds'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVSNO) == 0) &
      kELMCallA(kELMSetLH_SnwRds(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVGRND]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      kELMCallA(kELMSetLH_Watsat(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVLAK]
    if (kELMDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      kELMCallA(kELMSetLH_DzLake(elm, buf2dLC, sz2, status))

    ! imelt: 2D int via 2DAsInt conversion
    rc = kELMDiagGetLakeCol2DAsInt(diagReader, ts, 'lakehydro'//c_null_char, &
           'imelt'//c_null_char, 0_c_int, ibuf2dLC, lakeNC, NLEVTOT)
    if (rc == 0) &
      kELMCallA(kELMSetLH_Imelt(elm, ibuf2dLC, sz_tot, status))

    ! Flowing patch 1D from LakeFluxes + LakeTemperature
    kELMCallA(kELMSetLH_QflxEvapSoi(elm, lf_qflx_evap_soi, lakeNP, status))
    kELMCallA(kELMSetLH_QflxEvapTot(elm, lf_qflx_evap_tot, lakeNP, status))
    kELMCallA(kELMSetLH_EflxShTot(elm, lt_eflx_sh_tot, lakeNP, status))
    kELMCallA(kELMSetLH_EflxShGrnd(elm, lt_eflx_sh_grnd, lakeNP, status))
    kELMCallA(kELMSetLH_EflxSoilGrnd(elm, lt_eflx_soil_grnd, lakeNP, status))
    kELMCallA(kELMSetLH_EflxGnet(elm, lt_eflx_gnet, lakeNP, status))
  end subroutine set_lake_hydro_inputs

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

  ! ── kELM error handler (used by kELMCallA macro) ────────────────────────
  subroutine kELMError(mpi_rank, line, status)
    integer,        intent(in) :: mpi_rank, line
    integer(c_int), intent(in) :: status
    write(*,*) 'kELM error on rank ', mpi_rank, ' at line ', line, &
               ' status = ', status
    call MPI_Abort(MPI_COMM_WORLD, int(status), ierr)
  end subroutine kELMError

end program test_integration_f
