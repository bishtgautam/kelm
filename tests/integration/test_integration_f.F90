program test_integration_f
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

    function ELMxxDiagGetPatch1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetPatch1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Scatter-mapping queries ─────────────────────────────────────────────
    subroutine ELMxxDiagGetColTopounit(dr, buf, n) &
        bind(c, name='ELMxxDiagGetColTopounit')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetPatchTopounit(dr, buf, n) &
        bind(c, name='ELMxxDiagGetPatchTopounit')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetColGridcell(dr, buf, n) &
        bind(c, name='ELMxxDiagGetColGridcell')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function ELMxxDiagGetTopo1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetTopo1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetTopoP1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetTopoP1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetGC1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetGC1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetPatchFromCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetPatchFromCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Urban topology ──────────────────────────────────────────────────────
    function ELMxxDiagNumUrbanLuns(dr) result(n) &
        bind(c, name='ELMxxDiagNumUrbanLuns')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine ELMxxDiagGetUrbanLunGC(dr, buf, n) &
        bind(c, name='ELMxxDiagGetUrbanLunGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetUrbanLunRepPatch(dr, buf, n) &
        bind(c, name='ELMxxDiagGetUrbanLunRepPatch')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetUrbanColBySurf(dr, buf, n) &
        bind(c, name='ELMxxDiagGetUrbanColBySurf')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function ELMxxDiagGetLun1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLun1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLun2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetLun2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetGCUrban1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetGCUrban1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetRepPatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetRepPatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetRepPatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetRepPatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetColSurf1D(dr, ts, routine, varname, dir, surf, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetColSurf1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, surf, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Lake topology ───────────────────────────────────────────────────────
    function ELMxxDiagNumLakeCols(dr) result(n) &
        bind(c, name='ELMxxDiagNumLakeCols')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function ELMxxDiagNumLakePatches(dr) result(n) &
        bind(c, name='ELMxxDiagNumLakePatches')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function ELMxxDiagNumLakeTopo(dr) result(n) &
        bind(c, name='ELMxxDiagNumLakeTopo')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    function ELMxxDiagNumLakeGC(dr) result(n) &
        bind(c, name='ELMxxDiagNumLakeGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int) :: n
    end function

    subroutine ELMxxDiagGetLakePatchColumn(dr, buf, n) &
        bind(c, name='ELMxxDiagGetLakePatchColumn')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetLakePatchTopo(dr, buf, n) &
        bind(c, name='ELMxxDiagGetLakePatchTopo')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    subroutine ELMxxDiagGetLakeColGC(dr, buf, n) &
        bind(c, name='ELMxxDiagGetLakeColGC')
      import :: c_ptr, c_int
      type(c_ptr), value :: dr
      integer(c_int), intent(out) :: buf(*)
      integer(c_int), value :: n
    end subroutine

    function ELMxxDiagGetLakeCol1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLakeCol1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakeCol1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLakeCol1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakeCol2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetLakeCol2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakeCol2DAsInt(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetLakeCol2DAsInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakePatch1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLakePatch1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakePatch2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetLakePatch2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakeTopo1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLakeTopo1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetLakeGC1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetLakeGC1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Full-domain getters ─────────────────────────────────────────────────
    function ELMxxDiagGetFullDim1(dr, ts, routine, varname, dir) &
        result(n) bind(c, name='ELMxxDiagGetFullDim1')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int) :: n
    end function

    function ELMxxDiagGetFull1DInt(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetFull1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetFull1D(dr, ts, routine, varname, dir, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetFull1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetFull2D(dr, ts, routine, varname, dir, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetFull2D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetFull2DSkip(dr, ts, routine, varname, dir, nskip, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetFull2DSkip')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, dir, nskip, nrows, ncols
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    ! ── Snapshot getters ────────────────────────────────────────────────────
    function ELMxxDiagGetSnapFull1DInt(dr, ts, routine, varname, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetSnapFull1DInt')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      integer(c_int), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetSnapFull1D(dr, ts, routine, varname, buf, n) &
        result(rc) bind(c, name='ELMxxDiagGetSnapFull1D')
      import :: c_ptr, c_int, c_char, c_double
      type(c_ptr), value :: dr
      integer(c_int), value :: ts, n
      character(kind=c_char), dimension(*), intent(in) :: routine, varname
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: rc
    end function

    function ELMxxDiagGetSnapPatch2D(dr, ts, routine, varname, buf, nrows, ncols) &
        result(rc) bind(c, name='ELMxxDiagGetSnapPatch2D')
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
  type(ELMxxType) :: elm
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
  ! 2D size descriptor arrays used by ELMxx setters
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
  call ELMxxKokkosInitialize()

  if (mpi_rank == 0) then
    write(*,*) '=== ELMxx Fortran Integration Test ==='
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
    call ELMxxKokkosFinalize()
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
    call ELMxxDiagCreate(trim(binPath)//c_null_char, diagReader, rc)
    if (rc /= 0) then
      if (mpi_rank == 0) write(*,*) 'ERROR: Failed to open: ', trim(binPath)
      go to 999
    end if

    numTs = ELMxxDiagNumTimesteps(diagReader)
    nC    = ELMxxDiagNumNatCols(diagReader)
    nP    = ELMxxDiagNumNatPatches(diagReader)
    nUL   = ELMxxDiagNumUrbanLuns(diagReader)
    lakeNC = ELMxxDiagNumLakeCols(diagReader)
    lakeNP = ELMxxDiagNumLakePatches(diagReader)
    lakeNT = ELMxxDiagNumLakeTopo(diagReader)
    lakeNG = ELMxxDiagNumLakeGC(diagReader)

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
    call ELMxxDiagGetTimesteps(diagReader, tsArr, numTs)

    allocate(patchCol(nP))
    call ELMxxDiagGetPatchColumn(diagReader, patchCol, nP)

    allocate(colTopo(nC));       call ELMxxDiagGetColTopounit(diagReader, colTopo, nC)
    allocate(patchTopoArr(nP));  call ELMxxDiagGetPatchTopounit(diagReader, patchTopoArr, nP)
    allocate(colGCArr(nC));      call ELMxxDiagGetColGridcell(diagReader, colGCArr, nC)

    if (nUL > 0) then
      allocate(lunGCArr(nUL))
      call ELMxxDiagGetUrbanLunGC(diagReader, lunGCArr, nUL)
      allocate(urbColBySurf(nUL * 5))
      call ELMxxDiagGetUrbanColBySurf(diagReader, urbColBySurf, nUL)
    end if

    if (lakeNC > 0) then
      allocate(lakePatchCol(lakeNP))
      call ELMxxDiagGetLakePatchColumn(diagReader, lakePatchCol, lakeNP)
      allocate(lakePatchTopoArr(lakeNP))
      call ELMxxDiagGetLakePatchTopo(diagReader, lakePatchTopoArr, lakeNP)
      allocate(lakeColGCArr(lakeNC))
      call ELMxxDiagGetLakeColGC(diagReader, lakeColGCArr, lakeNC)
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

    ! ── Create ELMxx model and set patch→column mapping ───────────────────
    ELMxxCallA(ELMxxCreate(nC, nP, nUL, elm, status))
    ELMxxCallA(ELMxxSetPatchColumn(elm, patchCol, nP, status))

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
      ELMxxCallA(ELMxxComputeSurfaceRadiation(elm, status))
      ELMxxCallA(ELMxxComputeUrbanRadiation(elm, status))
      ELMxxCallA(ELMxxComputeCanopyHydrology(elm, DTIME, status))
      ELMxxCallA(ELMxxComputeCanopySunShadeFractions(elm, status))
      ELMxxCallA(ELMxxComputeCanopyTemperature(elm, status))
      ELMxxCallA(ELMxxComputeBareGroundFluxes(elm, status))
      ELMxxCallA(ELMxxComputeCanopyFluxes(elm, DTIME, status))
      ELMxxCallA(ELMxxComputeUrbanFluxes(elm, status))

      ! ── Lake phases ───────────────────────────────────────────────────────
      if (lakeNC > 0) then
        call set_lake_flux_inputs(ts_val)
        ELMxxCallA(ELMxxComputeLakeFluxes(elm, status))
        call capture_lake_flux_outputs()

        call set_lake_temp_inputs(ts_val)
        ELMxxCallA(ELMxxComputeLakeTemperature(elm, status))
        call capture_lake_temp_outputs()
      end if

      ! ── Shared-kernel phases ──────────────────────────────────────────────
      ELMxxCallA(ELMxxComputeSoilTemperatureNatural(elm, status))
      ELMxxCallA(ELMxxComputeSoilFluxesNatural(elm, status))
      ELMxxCallA(ELMxxComputeSurfaceRunoffInfiltration(elm, status))
      ELMxxCallA(ELMxxComputeRootWaterUpdateNatural(elm, status))
      ELMxxCallA(ELMxxComputeHydrologyDrainageNatural(elm, status))

      ! ── Lake hydrology ────────────────────────────────────────────────────
      if (lakeNC > 0) then
        call set_lake_hydro_inputs(ts_val)
        ELMxxCallA(ELMxxComputeLakeHydrology(elm, status))
      end if

      ! ── Compare SurfaceRadiation outputs against Fortran reference ────────
      ELMxxCallA(ELMxxGetFsa(elm, got_p1d, nP, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsa'//c_null_char, 1_c_int, exp_p1d, nP)
      if (rc == 0) call cmp1d('fsa', got_p1d, exp_p1d, int(nP), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetFsr(elm, got_p1d, nP, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
           'fsr'//c_null_char, 1_c_int, exp_p1d, nP)
      if (rc == 0) call cmp1d('fsr', got_p1d, exp_p1d, int(nP), RTOL, SPVAL, ts_val, mpi_rank, tsOK)

      ELMxxCallA(ELMxxGetSabg(elm, got_p1d, nP, status))
      rc = ELMxxDiagGetPatch1D(diagReader, ts_val, 'surfrad'//c_null_char, &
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
    ELMxxCallA(ELMxxDestroy(elm, status))
    call ELMxxDiagDestroy(diagReader)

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
  call ELMxxKokkosFinalize()
  call MPI_Finalize(ierr)
  if (numFailTs > 0) stop 1

contains

  ! ==========================================================================
  !  setup_initial_state(ts0)
  !
  !  One-time setup at ts0: read static soil/vegetation/snow/urban state from
  !  the binary and feed it to the ELMxx model.  Mirrors setupInitialState()
  !  in driver.cpp.
  ! ==========================================================================
  subroutine setup_initial_state(ts0)
    integer(c_int), intent(in) :: ts0

    ! -- PFT parameters --
    block
      integer :: nPft
      nPft = ELMxxDiagGetFullDim1(diagReader, ts0, 'cantemp'//c_null_char, &
                                   'z0mr'//c_null_char, 0_c_int)
      if (nPft > 0) then
        if (size(bufF) < nPft) then
          if (allocated(bufF)) deallocate(bufF)
          allocate(bufF(nPft))
        end if
        if (ELMxxDiagGetFull1D(diagReader, ts0, 'cantemp'//c_null_char, &
            'z0mr'//c_null_char, 0_c_int, bufF, nPft) == 0) &
          ELMxxCallA(ELMxxSetZ0mrPft(elm, bufF, nPft, status))
        if (ELMxxDiagGetFull1D(diagReader, ts0, 'cantemp'//c_null_char, &
            'displar'//c_null_char, 0_c_int, bufF, nPft) == 0) &
          ELMxxCallA(ELMxxSetDisplarPft(elm, bufF, nPft, status))
      end if
    end block

    ! -- Soil properties --
    sz2 = [nC, 1]
    if (ELMxxDiagGetCol1D(diagReader, ts0, 'cantemp'//c_null_char, &
        'smpmin'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetSmpmin(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'micro_sigma'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetMicroSigma(elm, bufC, nC, status))

    sz2 = [nC, NLEVGRND]
    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetWatsat(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'watfc'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetWatfc(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'sucsat'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetSucsat(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'bsw'//c_null_char, 0_c_int, buf2dC, nC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetBsw(elm, buf2dC, sz2, status))

    sz2 = [nC, NLEVTOT]
    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetDz(elm, buf2dC, sz2, status))

    ! -- Vegetation properties --
    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'dewmx'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetDewmx(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'wtcol'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetWtcol(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'patch_itype'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      ELMxxCallA(ELMxxSetPatchItype(elm, ibufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'cantemp'//c_null_char, &
        'htop'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetHtop(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        'dleaf_patch'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetDleaf(elm, bufP, nP, status))

    ! -- Initial snow/water state --
    if (ELMxxDiagGetCol1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      ELMxxCallA(ELMxxSetSnl(elm, ibufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetSnowDepth(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'frac_sno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetFracSno(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2osno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetH2osno(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'int_snow'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetIntSnow(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2osfc'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetH2osfc(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetTGrnd(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'cantemp'//c_null_char, &
        't_h2osfc'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetTH2osfc(elm, bufC, nC, status))

    sz2 = [nC, NLEVTOT]
    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetTSoisno(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetH2osoiLiq(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'cantemp'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dC, nC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetH2osoiIce(elm, buf2dC, sz2, status))

    ! -- Initial vegetation state --
    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'h2ocan'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetH2ocan(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        't_veg'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetTVeg(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canflx'//c_null_char, &
        'btran'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetBtran(elm, bufP, nP, status))

    ! -- Canopy state from unported phases (Phenology, SnowMelt) --
    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'elai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetElai(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'esai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetEsai(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'frac_veg_nosno'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFracVegNosno(elm, ibufP, nP, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'n_melt'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetNMelt(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts0, 'canhydro'//c_null_char, &
        'qflx_snow_melt'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetQflxSnowMelt(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1DInt(diagReader, ts0, 'canhydro'//c_null_char, &
        'do_capsnow'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      ELMxxCallA(ELMxxSetDoCapsnow(elm, ibufC, nC, status))

    ! -- Radiation state from unported phases (SNICAR, SurfaceAlbedo) --
    sz2 = [nC, NUMRAD]
    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albgrd'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbgrd(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albgri'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbgri(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsod'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsod(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsoi'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsoi(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsnd_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsndHst(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albsni_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsniHst(elm, buf2dC, sz2, status))

    sz2 = [nC, NLYR]
    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absdv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsdv(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absdn'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsdn(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absiv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsiv(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'flx_absin'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsin(elm, buf2dC, sz2, status))

    sz2 = [nP, NUMRAD]
    rc = ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD)
    if (rc == 0) ELMxxCallA(ELMxxSetAlbd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'albi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbi(elm, buf2dP, sz2, status))

    rc = ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fabd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD)
    if (rc == 0) ELMxxCallA(ELMxxSetFabd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fabi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFabi(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftdd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtdd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftid'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtid(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts0, 'surfrad'//c_null_char, &
        'ftii'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtii(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'surfrad'//c_null_char, &
        'fsun'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFsun(elm, bufP, nP, status))

    ! -- Sun/shade fractions from unported SurfaceAlbedo --
    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'tlai_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetTlaiZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1DInt(diagReader, ts0, 'sunshade'//c_null_char, &
        'nrad'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      ELMxxCallA(ELMxxSetNrad(elm, ibufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fsun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFsunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabd_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabdSunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabd_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabdShaZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabi_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabiSunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts0, 'sunshade'//c_null_char, &
        'fabi_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabiShaZ(elm, bufP, nP, status))

    ! -- Stomatal resistance from unported Photosynthesis --
    sz2 = [nP, ITMAX]
    if (ELMxxDiagGetSnapPatch2D(diagReader, ts0, 'canflx_iter'//c_null_char, &
        'rssun'//c_null_char, buf2dP, nP, ITMAX) == 0) &
      ELMxxCallA(ELMxxSetRssunIter(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetSnapPatch2D(diagReader, ts0, 'canflx_iter'//c_null_char, &
        'rssha'//c_null_char, buf2dP, nP, ITMAX) == 0) &
      ELMxxCallA(ELMxxSetRsshaIter(elm, buf2dP, sz2, status))

    ! -- Urban geometry + initial state --
    if (nUL > 0) then
      ! UrbanRadiation geometry (lun-indexed)
      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'canyon_hwr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanCanyonHWR(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'wtroad_perv'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanWtRoadPerv(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_sr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanViewFactorSR(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_sw'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanViewFactorSW(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_wr'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanViewFactorWR(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_rw'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanViewFactorRW(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'vf_ww'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanViewFactorWW(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanEmissivityRoof(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_wall'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanEmissivityWall(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_improad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanEmissivityImpRoad(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'em_perroad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanEmissivityPerRoad(elm, bufUL, nUL, status))

      ! UrbanFluxes geometry
      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'z_0_town'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanZ0Town(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'z_d_town'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanZDTown(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'ht_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanHtRoof(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'wtlunit_roof'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanWtRoof(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'wind_hgt_canyon'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanWindHgtCanyon(elm, bufUL, nUL, status))

      ! Initial canyon air state
      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'taf'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTaf(elm, bufUL, nUL, status))

      if (ELMxxDiagGetLun1D(diagReader, ts0, 'urbanflux'//c_null_char, &
          'qaf'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanQaf(elm, bufUL, nUL, status))

      ! Per-surface ground temperature
      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_ROOF, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTempRoof(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_SUNWALL, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTempSunWall(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_SHADEWALL, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTempShadeWall(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_IMPROAD, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTempImpRoad(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          't_grnd'//c_null_char, 0_c_int, SURF_PERROAD, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanTempPerRoad(elm, bufUL, nUL, status))

      ! Per-surface snow fraction
      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_ROOF, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanFracSnoRoof(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_IMPROAD, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanFracSnoImpRoad(elm, bufUL, nUL, status))

      if (ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'frac_sno'//c_null_char, 0_c_int, SURF_PERROAD, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanFracSnoPerRoad(elm, bufUL, nUL, status))

      ! Absorbed solar from unported UrbanAlbedo
      sz2 = [nUL, NUMRAD]
      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_roof_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDirRoof(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_roof_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDifRoof(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_sunwall_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDirSunWall(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_sunwall_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDifSunWall(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_shadewall_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDirShadeWall(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_shadewall_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDifShadeWall(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_improad_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDirImpRoad(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_improad_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDifImpRoad(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_perroad_dir'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDirPerRoad(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetLun2D(diagReader, ts0, 'urbanrad'//c_null_char, &
          'sabs_perroad_dif'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanSabsDifPerRoad(elm, buf2dUL, sz2, status))

      ! Wet fractions: fwet = f(snow_depth, h2osoi_liq1, h2osoi_ice1)
      !   (mirrors the lambda 'fwet' in driver.cpp setupInitialState)
      block
        real(c_double), allocatable :: sd(:), liq(:), ice(:)
        real(c_double) :: h2o, sd_val
        integer :: li
        allocate(sd(nUL), liq(nUL), ice(nUL))
        rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
               'snow_depth'//c_null_char, 0_c_int, SURF_ROOF, sd, nUL)
        if (rc == 0) then
          rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_liq1'//c_null_char, 0_c_int, SURF_ROOF, liq, nUL)
          rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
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
          ELMxxCallA(ELMxxSetUrbanFwetRoof(elm, bufUL, nUL, status))
          ! ImpRoad
          rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'snow_depth'//c_null_char, 0_c_int, SURF_IMPROAD, sd, nUL)
          rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
                 'h2osoi_liq1'//c_null_char, 0_c_int, SURF_IMPROAD, liq, nUL)
          rc = ELMxxDiagGetColSurf1D(diagReader, ts0, 'urbanflux'//c_null_char, &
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
          ELMxxCallA(ELMxxSetUrbanFwetImproad(elm, bufUL, nUL, status))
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
    integer :: i, nFull, numTopos, numGrid, numNLC, numNLP, numHC, numUC

    ! ── SoilTemperature: count non-urban cols from soiltemp_therm snapshot ──
    nFull = ELMxxDiagGetFullDim1(diagReader, ts0, &
              'soiltemp_therm'//c_null_char, 'lun_itype'//c_null_char, 2_c_int)
    stNC = 0
    if (nFull > 0) then
      allocate(ivals(nFull))
      rc = ELMxxDiagGetSnapFull1DInt(diagReader, ts0, &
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
    sfNC  = ELMxxDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'snl'//c_null_char, 0_c_int)
    sfNP  = ELMxxDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'sabg'//c_null_char, 0_c_int)
    sfNL  = ELMxxDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'urbpoi'//c_null_char, 0_c_int)
    sfNFC = ELMxxDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'nolakec'//c_null_char, 0_c_int)
    sfNFP = ELMxxDiagGetFullDim1(diagReader, ts0, 'soilflx'//c_null_char, &
              'nolakep'//c_null_char, 0_c_int)
    if (sfNC  < 0) sfNC  = 0
    if (sfNP  < 0) sfNP  = 0
    if (sfNL  < 0) sfNL  = 0
    if (sfNFC < 0) sfNFC = 0
    if (sfNFP < 0) sfNFP = 0

    ! ── SurfaceRunoffInfiltration dimensions ──────────────────────────────────────────
    sriNC  = ELMxxDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'wtfact'//c_null_char, 0_c_int)
    sriNG  = ELMxxDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'fover'//c_null_char, 0_c_int)
    sriNFH = ELMxxDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'filter_hydrologyc'//c_null_char, 0_c_int)
    sriNFU = ELMxxDiagGetFullDim1(diagReader, ts0, 'surfrun'//c_null_char, &
               'filter_urbanc'//c_null_char, 0_c_int)
    if (sriNC  < 0) sriNC  = 0
    if (sriNG  < 0) sriNG  = 0
    if (sriNFH < 0) sriNFH = 0
    if (sriNFU < 0) sriNFU = 0

    ! ── RootWaterUpdate dimensions ───────────────────────────────────────
    rwuNC  = ELMxxDiagGetFullDim1(diagReader, ts0, 'rootwu'//c_null_char, &
               'qflx_tran_veg_col'//c_null_char, 0_c_int)
    rwuNP  = ELMxxDiagGetFullDim1(diagReader, ts0, 'rootwu'//c_null_char, &
               'qflx_tran_veg_patch'//c_null_char, 0_c_int)
    rwuNFC = sriNFH   ! same filter as surfrun hydrology
    if (rwuNC  < 0) rwuNC  = 0
    if (rwuNP  < 0) rwuNP  = 0

    ! ── HydrologyDrainage dimensions ─────────────────────────────────────
    hdNC  = ELMxxDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'ctype'//c_null_char, 0_c_int)
    hdNT  = ELMxxDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'forc_rain'//c_null_char, 0_c_int)
    hdNG  = ELMxxDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
              'qflx_floodg'//c_null_char, 0_c_int)
    hdNFC = ELMxxDiagGetFullDim1(diagReader, ts0, 'hydrodrain'//c_null_char, &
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
    numUC    = sriNFU
    call ELMxxInitSharedMetadata(elm, numTopos, numGrid, numNLC, numNLP, &
                                 numHC, numUC, DTIME, status)
    if (status /= ELMXX_SUCCESS) call ELMxxError(mpi_rank, __LINE__, status)

    ! ── Initialize shared kernel objects ──────────────────────────────────
    if (stNC > 0) &
      ELMxxCallA(ELMxxInitST(elm, stNC, DTIME, status))

    if (sfNC > 0) &
      ELMxxCallA(ELMxxInitSF(elm, sfNC, sfNP, sfNL, sfNFC, sfNFP, DTIME, status))

    if (sriNC > 0) &
      ELMxxCallA(ELMxxInitSRI(elm, sriNC, sriNG, sriNFH, sriNFU, DTIME, status))

    if (rwuNC > 0) &
      ELMxxCallA(ELMxxInitRWU(elm, rwuNC, rwuNP, rwuNFC, status))

    if (hdNC > 0) &
      ELMxxCallA(ELMxxInitHD(elm, hdNC, hdNT, hdNG, hdNFC, DTIME, status))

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

      rc = ELMxxDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'itype'//c_null_char, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetColItype(elm, ibufF, nFull, status))

      ! col_gridcell: 1-based → 0-based
      rc = ELMxxDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'gridcell'//c_null_char, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        ELMxxCallA(ELMxxSetColGridcell(elm, ibufF, nFull, status))
      end if

      ! isSoil / isCrop from lunit_itype snapshot
      rc = ELMxxDiagGetSnapFull1DInt(diagReader, ts0, 'colmeta'//c_null_char, &
             'lunit_itype'//c_null_char, ibufF, nFull)
      if (rc == 0) then
        allocate(bi(nFull))
        bi = 0
        do i = 1, nFull
          if (ibufF(i) == ISTSOIL) bi(i) = 1
        end do
        ELMxxCallA(ELMxxSetColIsSoil(elm, bi, nFull, status))
        bi = 0
        do i = 1, nFull
          if (ibufF(i) == ISTCROP) bi(i) = 1
        end do
        ELMxxCallA(ELMxxSetColIsCrop(elm, bi, nFull, status))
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

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'ctype'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetColItype(elm, ibufF, nFull, status))

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'lun_itype'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetLunItype(elm, ibufF, nFull, status))

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'lun_urbpoi'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetLunUrbpoi(elm, ibufF, nFull, status))

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_is_soil'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetColIsSoil(elm, ibufF, nFull, status))

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_is_crop'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetColIsCrop(elm, ibufF, nFull, status))

      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_active'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) &
        ELMxxCallA(ELMxxSetColActive(elm, ibufF, nFull, status))

      ! col_topounit: 1-based → 0-based
      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_topounit'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        ELMxxCallA(ELMxxSetColTopounit(elm, ibufF, nFull, status))
      end if

      ! col_gridcell: 1-based → 0-based
      rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
             'col_gridcell'//c_null_char, 0_c_int, ibufF, nFull)
      if (rc == 0) then
        ibufF(1:nFull) = ibufF(1:nFull) - 1
        ELMxxCallA(ELMxxSetColGridcell(elm, ibufF, nFull, status))
      end if

      ! dz_soi: 2D, soil layers only (skip snow prefix via Full2DSkip)
      block
        integer :: nFull2D, nSkip
        nFull2D = ELMxxDiagGetFullDim1(diagReader, ts0, &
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
          rc = ELMxxDiagGetFull2DSkip(diagReader, ts0, 'hydrodrain'//c_null_char, &
                 'dz'//c_null_char, 0_c_int, nSkip, buf2dF, nFull2D, NLEVGRND)
          if (rc == 0) then
            sz2 = [nFull2D, NLEVGRND]
            ELMxxCallA(ELMxxSetDzSoi(elm, buf2dF, sz2, status))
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
        rc = ELMxxDiagGetFull1DInt(diagReader, ts0, 'hydrodrain'//c_null_char, &
               'filter_nolakec'//c_null_char, 0_c_int, ibufF, hdNFC)
        if (rc == 0) then
          ibufF(1:hdNFC) = ibufF(1:hdNFC) - 1
          ELMxxCallA(ELMxxSetSharedFilterNolakec(elm, ibufF, hdNFC, status))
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
    ELMxxCallA(ELMxxInitLF(elm, lakeNC, lakeNP, lakeNT, lakeNG, status))
    ELMxxCallA(ELMxxInitLT(elm, lakeNC, lakeNP, DTIME, status))
    ELMxxCallA(ELMxxInitLH(elm, lakeNC, lakeNP, lakeNT, lakeNG, DTIME, status))

    ! Dense mappings: lake-subset → lake-dense index
    ELMxxCallA(ELMxxSetLF_PatchColumn(elm, lakePatchCol, lakeNP, status))
    ELMxxCallA(ELMxxSetLF_PatchTopounit(elm, lakePatchTopoArr, lakeNP, status))
    ELMxxCallA(ELMxxSetLF_ColGridcell(elm, lakeColGCArr, lakeNC, status))
    ELMxxCallA(ELMxxSetLT_PatchColumn(elm, lakePatchCol, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_PatchColumn(elm, lakePatchCol, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_PatchTopounit(elm, lakePatchTopoArr, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_ColTopounit(elm, lakeColGCArr, lakeNC, status))
    ELMxxCallA(ELMxxSetLH_ColGridcell(elm, lakeColGCArr, lakeNC, status))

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
    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'forc_solad'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetForcSolad(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'forc_solai'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetForcSolai(elm, buf2dP, sz2, status))

    ! -- Radiation state from unported SurfaceAlbedo + SNICAR (per-timestep) --
    ! These are outputs of SurfaceAlbedo/SNICAR recorded in surfrad_in each step.
    sz2 = [nC, NUMRAD]
    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albgrd'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbgrd(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albgri'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbgri(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsod'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsod(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsoi'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsoi(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsnd_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsndHst(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albsni_hst'//c_null_char, 0_c_int, buf2dC, nC, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbsniHst(elm, buf2dC, sz2, status))

    sz2 = [nC, NLYR]
    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absdv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsdv(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absdn'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsdn(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absiv'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsiv(elm, buf2dC, sz2, status))

    if (ELMxxDiagGetCol2D(diagReader, ts, 'surfrad'//c_null_char, &
        'flx_absin'//c_null_char, 0_c_int, buf2dC, nC, NLYR) == 0) &
      ELMxxCallA(ELMxxSetFlxAbsin(elm, buf2dC, sz2, status))

    sz2 = [nP, NUMRAD]
    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'albi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetAlbi(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'fabd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFabd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'fabi'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFabi(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftdd'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtdd(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftid'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtid(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch2D(diagReader, ts, 'surfrad'//c_null_char, &
        'ftii'//c_null_char, 0_c_int, buf2dP, nP, NUMRAD) == 0) &
      ELMxxCallA(ELMxxSetFtii(elm, buf2dP, sz2, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'surfrad'//c_null_char, &
        'fsun'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFsun(elm, bufP, nP, status))

    ! -- Snow state (col-level, changes each step) --
    if (ELMxxDiagGetCol1DInt(diagReader, ts, 'surfrad'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufC, nC) == 0) &
      ELMxxCallA(ELMxxSetSnl(elm, ibufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts, 'surfrad'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetSnowDepth(elm, bufC, nC, status))

    if (ELMxxDiagGetCol1D(diagReader, ts, 'surfrad'//c_null_char, &
        'frac_sno'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetFracSno(elm, bufC, nC, status))

    ! -- Canopy state from unported Phenology (per-timestep, e.g. seasonal LAI) --
    if (ELMxxDiagGetPatch1D(diagReader, ts, 'surfrad'//c_null_char, &
        'elai'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetElai(elm, bufP, nP, status))

    ! -- Sun/shade fractions from unported SurfaceAlbedo (per-timestep) --
    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'tlai_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetTlaiZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1DInt(diagReader, ts, 'sunshade'//c_null_char, &
        'nrad'//c_null_char, 0_c_int, ibufP, nP) == 0) &
      ELMxxCallA(ELMxxSetNrad(elm, ibufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fsun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFsunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabd_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabdSunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabd_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabdShaZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabi_sun_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabiSunZ(elm, bufP, nP, status))

    if (ELMxxDiagGetPatch1D(diagReader, ts, 'sunshade'//c_null_char, &
        'fabi_sha_z'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetFabiShaZ(elm, bufP, nP, status))

    ! -- Temperature + precipitation (column -> topo-adjusted) --
    if (ELMxxDiagGetCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_t_topo'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcTCol(elm, bufC, nC, status))

    ! forc_rain / forc_snow: scatter col→patch via patchCol
    if (ELMxxDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_rain_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetForcRain(elm, bufP, nP, status))

    if (ELMxxDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_snow_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetForcSnow(elm, bufP, nP, status))

    if (ELMxxDiagGetPatchFromCol1D(diagReader, ts, 'canhydro'//c_null_char, &
        'forc_t_topo'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetForcT(elm, bufP, nP, status))

    ! -- Pressure, humidity, potential temperature (topounit → col) --
    if (ELMxxDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_pbot'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcPbotCol(elm, bufC, nC, status))

    if (ELMxxDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_q'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcQCol(elm, bufC, nC, status))

    if (ELMxxDiagGetTopo1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_th'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcThCol(elm, bufC, nC, status))

    ! Forcing height (topounit → patch)
    if (ELMxxDiagGetTopoP1D(diagReader, ts, 'cantemp'//c_null_char, &
        'forc_hgt'//c_null_char, 0_c_int, bufP, nP) == 0) &
      ELMxxCallA(ELMxxSetForcHgtPatch(elm, bufP, nP, status))

    ! -- Wind, air density, gustiness (topounit → col) --
    if (ELMxxDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_u'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcUCol(elm, bufC, nC, status))

    if (ELMxxDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_v'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcVCol(elm, bufC, nC, status))

    if (ELMxxDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'forc_rho'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcRhoCol(elm, bufC, nC, status))

    if (ELMxxDiagGetTopo1D(diagReader, ts, 'bgflux'//c_null_char, &
        'ugust'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetUgustCol(elm, bufC, nC, status))

    ! -- Longwave radiation (gridcell → col) --
    if (ELMxxDiagGetGC1D(diagReader, ts, 'canflx'//c_null_char, &
        'forc_lwrad'//c_null_char, 0_c_int, bufC, nC) == 0) &
      ELMxxCallA(ELMxxSetForcLwradCol(elm, bufC, nC, status))

    ! -- Urban atmospheric forcing --
    if (nUL > 0) then
      ! Atmosphere state (gridcell → lun broadcast)
      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_t'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcT(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_th'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcTh(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_q'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcQ(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_pbot'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcPbot(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_rho'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcRho(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_u'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcU(elm, bufUL, nUL, status))

      if (ELMxxDiagGetGCUrban1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_v'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcV(elm, bufUL, nUL, status))

      ! Forcing heights (from roof representative patch)
      if (ELMxxDiagGetRepPatch1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_hgt_u_patch'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcHgtU(elm, bufUL, nUL, status))

      if (ELMxxDiagGetRepPatch1D(diagReader, ts, 'urbanflux'//c_null_char, &
          'forc_hgt_t_patch'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcHgtT(elm, bufUL, nUL, status))

      ! Solar + longwave from urbanrad (via roof representative patch)
      if (ELMxxDiagGetRepPatch1D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_lwrad'//c_null_char, 0_c_int, bufUL, nUL) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcLwDown(elm, bufUL, nUL, status))

      sz2 = [nUL, NUMRAD]
      if (ELMxxDiagGetRepPatch2D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_solad'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcSolad(elm, buf2dUL, sz2, status))

      if (ELMxxDiagGetRepPatch2D(diagReader, ts, 'urbanrad'//c_null_char, &
          'forc_solai'//c_null_char, 0_c_int, buf2dUL, nUL, NUMRAD) == 0) &
        ELMxxCallA(ELMxxSetUrbanForcSolai(elm, buf2dUL, sz2, status))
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
    if (ELMxxDiagGetLakeCol1DInt(diagReader, ts, 'lakeflux'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_Snl(elm, ibufLC, lakeNC, status))

    ! Column 1D double
    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_TGrndIn(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lakedepth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_Lakedepth(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lakefetch'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_Lakefetch(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'savedtke1'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_Savedtke1(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'ust_lake'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_UstLakeIn(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'z0mg_col'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLF_Z0mgColIn(elm, bufLC, lakeNC, status))

    ! Column 2D
    sz2 = [lakeNC, NLEVTOT]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLF_Dz(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLF_TSoisno(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLF_H2osoiLiq(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLF_H2osoiIce(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVLAK]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLF_DzLake(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakeflux'//c_null_char, &
        't_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLF_TLake(elm, buf2dLC, sz2, status))

    ! Patch 1D
    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'sabg'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_Sabg(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_u_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcHgtUPatch(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_t_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcHgtTPatch(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_hgt_q_patch'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcHgtQPatch(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsds_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_FsdsNirD(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsds_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_FsdsNirI(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsr_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_FsrNirD(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'fsr_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLF_FsrNirI(elm, bufLP, lakeNP, status))

    ! Patch 2D: sabg_lyr
    sz2 = [lakeNP, NLYR]
    if (ELMxxDiagGetLakePatch2D(diagReader, ts, 'lakeflux'//c_null_char, &
        'sabg_lyr'//c_null_char, 0_c_int, buf2dLP, lakeNP, NLYR) == 0) &
      ELMxxCallA(ELMxxSetLF_SabgLyr(elm, buf2dLP, sz2, status))

    ! Topounit forcing
    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_t'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcT(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_th'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcTh(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_q'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcQ(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_pbot'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcPbot(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_rho'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcRho(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_u'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcU(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_v'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcV(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_lwrad'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcLwrad(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_rain'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcRain(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'forc_snow'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLF_ForcSnow(elm, bufLT, lakeNT, status))

    ! Gridcell
    if (ELMxxDiagGetLakeGC1D(diagReader, ts, 'lakeflux'//c_null_char, &
        'lat'//c_null_char, 0_c_int, bufLG, lakeNG) == 0) &
      ELMxxCallA(ELMxxSetLF_Lat(elm, bufLG, lakeNG, status))
  end subroutine set_lake_flux_inputs

  ! ==========================================================================
  !  capture_lake_flux_outputs()
  !
  !  Capture LakeFluxes output state for flowing into LakeTemperature.
  ! ==========================================================================
  subroutine capture_lake_flux_outputs()
    ELMxxCallA(ELMxxGetLF_Ks(elm, lf_ks, lakeNC, status))
    ELMxxCallA(ELMxxGetLF_Ws(elm, lf_ws, lakeNC, status))
    ELMxxCallA(ELMxxGetLF_LakeRaw(elm, lf_lake_raw, lakeNC, status))
    ELMxxCallA(ELMxxGetLF_TGrndOut(elm, lf_t_grnd, lakeNC, status))
    ELMxxCallA(ELMxxGetLF_EflxGnet(elm, lf_eflx_gnet, lakeNP, status))
    ELMxxCallA(ELMxxGetLF_EflxShTot(elm, lf_eflx_sh_tot, lakeNP, status))
    ELMxxCallA(ELMxxGetLF_EflxShGrnd(elm, lf_eflx_sh_grnd, lakeNP, status))
    ELMxxCallA(ELMxxGetLF_EflxSoilGrnd(elm, lf_eflx_soil_grnd, lakeNP, status))
    ELMxxCallA(ELMxxGetLF_QflxEvapSoi(elm, lf_qflx_evap_soi, lakeNP, status))
    ELMxxCallA(ELMxxGetLF_QflxEvapTot(elm, lf_qflx_evap_tot, lakeNP, status))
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
    if (ELMxxDiagGetLakeCol1DInt(diagReader, ts, 'laketemp'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLT_Snl(elm, ibufLC, lakeNC, status))

    ! Column 1D double
    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'lakedepth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLT_Lakedepth(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'etal'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLT_Etal(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osno'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLT_H2osnoIn(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'laketemp'//c_null_char, &
        'snow_depth'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLT_SnowDepthIn(elm, bufLC, lakeNC, status))

    ! Flowing col 1D from LakeFluxes
    ELMxxCallA(ELMxxSetLT_Ks(elm, lf_ks, lakeNC, status))
    ELMxxCallA(ELMxxSetLT_Ws(elm, lf_ws, lakeNC, status))
    ELMxxCallA(ELMxxSetLT_LakeRaw(elm, lf_lake_raw, lakeNC, status))
    ELMxxCallA(ELMxxSetLT_TGrnd(elm, lf_t_grnd, lakeNC, status))

    ! Column 2D
    sz2 = [lakeNC, NLEVLAK]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLT_DzLake(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'z_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLT_ZLake(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        't_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLT_TLakeIn(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'lake_icefrac'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLT_LakeIcefracIn(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVTOT]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_Dz(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'z'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_Z(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'zi'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_Zi(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        't_soisno'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_TSoisnoIn(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osoi_liq'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_H2osoiLiqIn(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'h2osoi_ice'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLT_H2osoiIceIn(elm, buf2dLC, sz2, status))

    ! Soil properties
    sz2 = [lakeNC, NLEVGRND]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLT_Watsat(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tksatu'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLT_Tksatu(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tkmg'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLT_Tkmg(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'tkdry'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLT_Tkdry(elm, buf2dLC, sz2, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'laketemp'//c_null_char, &
        'csol'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLT_Csol(elm, buf2dLC, sz2, status))

    ! Patch 1D
    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'sabg'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLT_Sabg(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsds_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLT_FsdsNirD(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsds_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLT_FsdsNirI(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsr_nir_d'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLT_FsrNirD(elm, bufLP, lakeNP, status))

    if (ELMxxDiagGetLakePatch1D(diagReader, ts, 'laketemp'//c_null_char, &
        'fsr_nir_i'//c_null_char, 0_c_int, bufLP, lakeNP) == 0) &
      ELMxxCallA(ELMxxSetLT_FsrNirI(elm, bufLP, lakeNP, status))

    ! Flowing patch 1D from LakeFluxes
    ELMxxCallA(ELMxxSetLT_EflxGnetIn(elm, lf_eflx_gnet, lakeNP, status))
    ELMxxCallA(ELMxxSetLT_EflxShTotIn(elm, lf_eflx_sh_tot, lakeNP, status))
    ELMxxCallA(ELMxxSetLT_EflxShGrndIn(elm, lf_eflx_sh_grnd, lakeNP, status))
    ELMxxCallA(ELMxxSetLT_EflxSoilGrndIn(elm, lf_eflx_soil_grnd, lakeNP, status))

    ! Patch 2D
    sz2 = [lakeNP, NLYR]
    if (ELMxxDiagGetLakePatch2D(diagReader, ts, 'laketemp'//c_null_char, &
        'sabg_lyr'//c_null_char, 0_c_int, buf2dLP, lakeNP, NLYR) == 0) &
      ELMxxCallA(ELMxxSetLT_SabgLyr(elm, buf2dLP, sz2, status))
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

    ELMxxCallA(ELMxxGetLT_H2osnoOut(elm, lt_h2osno, lakeNC, status))
    ELMxxCallA(ELMxxGetLT_SnowDepthOut(elm, lt_snow_depth, lakeNC, status))
    ELMxxCallA(ELMxxGetLT_QflxSnomelt(elm, lt_qflx_snomelt, lakeNC, status))
    ELMxxCallA(ELMxxGetLT_QflxSnowMelt(elm, lt_qflx_snow_melt, lakeNC, status))
    ELMxxCallA(ELMxxGetLT_EflxSnomelt(elm, lt_eflx_snomelt, lakeNC, status))
    ELMxxCallA(ELMxxGetLT_EflxShTotOut(elm, lt_eflx_sh_tot, lakeNP, status))
    ELMxxCallA(ELMxxGetLT_EflxShGrndOut(elm, lt_eflx_sh_grnd, lakeNP, status))
    ELMxxCallA(ELMxxGetLT_EflxSoilGrndOut(elm, lt_eflx_soil_grnd, lakeNP, status))
    ELMxxCallA(ELMxxGetLT_EflxGnetOut(elm, lt_eflx_gnet, lakeNP, status))
    ELMxxCallA(ELMxxGetLT_TLakeOut(elm, lt_t_lake, sz_lak, status))
    ELMxxCallA(ELMxxGetLT_LakeIcefracOut(elm, lt_lake_icefrac, sz_lak, status))
    ELMxxCallA(ELMxxGetLT_TSoisnoOut(elm, lt_t_soisno, sz_tot, status))
    ELMxxCallA(ELMxxGetLT_H2osoiLiqOut(elm, lt_h2osoi_liq, sz_tot, status))
    ELMxxCallA(ELMxxGetLT_H2osoiIceOut(elm, lt_h2osoi_ice, sz_tot, status))
    ELMxxCallA(ELMxxGetLT_FracIceold(elm, lt_frac_iceold, sz_tot, status))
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
    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_rain'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLH_ForcRain(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_snow'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLH_ForcSnow(elm, bufLT, lakeNT, status))

    if (ELMxxDiagGetLakeTopo1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'forc_t'//c_null_char, 0_c_int, bufLT, lakeNT) == 0) &
      ELMxxCallA(ELMxxSetLH_ForcT(elm, bufLT, lakeNT, status))

    ! Gridcell
    if (ELMxxDiagGetLakeGC1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'qflx_floodg'//c_null_char, 0_c_int, bufLG, lakeNG) == 0) &
      ELMxxCallA(ELMxxSetLH_QflxFloodg(elm, bufLG, lakeNG, status))

    ! Column 1D int
    if (ELMxxDiagGetLakeCol1DInt(diagReader, ts, 'lakehydro'//c_null_char, &
        'snl'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_Snl(elm, ibufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1DInt(diagReader, ts, 'lakehydro'//c_null_char, &
        'do_capsnow'//c_null_char, 0_c_int, ibufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_DoCapsnow(elm, ibufLC, lakeNC, status))

    ! Flowing column 1D from LakeTemperature
    ELMxxCallA(ELMxxSetLH_H2osno(elm, lt_h2osno, lakeNC, status))
    ELMxxCallA(ELMxxSetLH_SnowDepth(elm, lt_snow_depth, lakeNC, status))
    ELMxxCallA(ELMxxSetLH_QflxSnomelt(elm, lt_qflx_snomelt, lakeNC, status))
    ELMxxCallA(ELMxxSetLH_QflxSnowMelt(elm, lt_qflx_snow_melt, lakeNC, status))
    ELMxxCallA(ELMxxSetLH_EflxSnomelt(elm, lt_eflx_snomelt, lakeNC, status))

    ! Column 1D from binary (non-flowing)
    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        't_grnd'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_TGrnd(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'begwb'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_Begwb(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'h2osoi_liq_depth_intg'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_H2osoiLiqDepthIntg(elm, bufLC, lakeNC, status))

    if (ELMxxDiagGetLakeCol1D(diagReader, ts, 'lakehydro'//c_null_char, &
        'h2osoi_ice_depth_intg'//c_null_char, 0_c_int, bufLC, lakeNC) == 0) &
      ELMxxCallA(ELMxxSetLH_H2osoiIceDepthIntg(elm, bufLC, lakeNC, status))

    ! Column 2D from binary
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'dz'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLH_Dz(elm, buf2dLC, sz_tot, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'z'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT) == 0) &
      ELMxxCallA(ELMxxSetLH_Z(elm, buf2dLC, sz_tot, status))

    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'zi'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVTOT + 1) == 0) then
      sz2 = [lakeNC, NLEVTOT + 1]
      ELMxxCallA(ELMxxSetLH_Zi(elm, buf2dLC, sz2, status))
    end if

    ! Flowing 2D from LakeTemperature
    ELMxxCallA(ELMxxSetLH_H2osoiLiq(elm, lt_h2osoi_liq, sz_tot, status))
    ELMxxCallA(ELMxxSetLH_H2osoiIce(elm, lt_h2osoi_ice, sz_tot, status))
    ELMxxCallA(ELMxxSetLH_TSoisno(elm, lt_t_soisno, sz_tot, status))
    ELMxxCallA(ELMxxSetLH_FracIceold(elm, lt_frac_iceold, sz_tot, status))
    ELMxxCallA(ELMxxSetLH_TLake(elm, lt_t_lake, sz_lak, status))
    ELMxxCallA(ELMxxSetLH_LakeIcefrac(elm, lt_lake_icefrac, sz_lak, status))

    ! Column 2D from binary (non-flowing)
    sz2 = [lakeNC, NLEVSNO]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'snw_rds'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVSNO) == 0) &
      ELMxxCallA(ELMxxSetLH_SnwRds(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVGRND]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'watsat'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVGRND) == 0) &
      ELMxxCallA(ELMxxSetLH_Watsat(elm, buf2dLC, sz2, status))

    sz2 = [lakeNC, NLEVLAK]
    if (ELMxxDiagGetLakeCol2D(diagReader, ts, 'lakehydro'//c_null_char, &
        'dz_lake'//c_null_char, 0_c_int, buf2dLC, lakeNC, NLEVLAK) == 0) &
      ELMxxCallA(ELMxxSetLH_DzLake(elm, buf2dLC, sz2, status))

    ! imelt: 2D int via 2DAsInt conversion
    rc = ELMxxDiagGetLakeCol2DAsInt(diagReader, ts, 'lakehydro'//c_null_char, &
           'imelt'//c_null_char, 0_c_int, ibuf2dLC, lakeNC, NLEVTOT)
    if (rc == 0) &
      ELMxxCallA(ELMxxSetLH_Imelt(elm, ibuf2dLC, sz_tot, status))

    ! Flowing patch 1D from LakeFluxes + LakeTemperature
    ELMxxCallA(ELMxxSetLH_QflxEvapSoi(elm, lf_qflx_evap_soi, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_QflxEvapTot(elm, lf_qflx_evap_tot, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_EflxShTot(elm, lt_eflx_sh_tot, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_EflxShGrnd(elm, lt_eflx_sh_grnd, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_EflxSoilGrnd(elm, lt_eflx_soil_grnd, lakeNP, status))
    ELMxxCallA(ELMxxSetLH_EflxGnet(elm, lt_eflx_gnet, lakeNP, status))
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

  ! ── ELMxx error handler (used by ELMxxCallA macro) ────────────────────────
  subroutine ELMxxError(mpi_rank, line, status)
    integer,        intent(in) :: mpi_rank, line
    integer(c_int), intent(in) :: status
    write(*,*) 'ELMxx error on rank ', mpi_rank, ' at line ', line, &
               ' status = ', status
    call MPI_Abort(MPI_COMM_WORLD, int(status), ierr)
  end subroutine ELMxxError

end program test_integration_f
