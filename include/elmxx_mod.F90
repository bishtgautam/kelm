! Fortran module interface for ELMxx library
module elmxx_mod
  use iso_c_binding
  implicit none

  ! Opaque handle type — represents the whole ELM model
  type, bind(C) :: ELMxxType
    type(c_ptr) :: ptr = c_null_ptr
  end type ELMxxType

  ! Error codes (must match ELMxxErrorCode enum in ELMxx.h)
  integer(c_int), parameter :: ELMXX_SUCCESS              = 0
  integer(c_int), parameter :: ELMXX_ERR_INVALID_ARGUMENT = 1
  integer(c_int), parameter :: ELMXX_ERR_NOT_INITIALIZED  = 2
  integer(c_int), parameter :: ELMXX_ERR_INTERNAL         = 3
  integer(c_int), parameter :: ELMXX_ERR_SIZE_MISMATCH    = 4

  ! ----------------------------------------------------------------
  ! Low-level C interface declarations (private)
  ! ----------------------------------------------------------------
  interface

    ! --- Lifecycle ---

    subroutine ELMxxCreate_C(numNaturalColumns, numNaturalPatches, &
                              numUrbanLandunits, state, status) &
        bind(C, name="ELMxxCreate")
      import :: c_ptr, c_int
      integer(c_int), value :: numNaturalColumns
      integer(c_int), value :: numNaturalPatches
      integer(c_int), value :: numUrbanLandunits
      type(c_ptr)           :: state
      integer(c_int)        :: status
    end subroutine ELMxxCreate_C

    subroutine ELMxxDestroy_C(state, status) &
        bind(C, name="ELMxxDestroy")
      import :: c_ptr, c_int
      type(c_ptr)    :: state
      integer(c_int) :: status
    end subroutine ELMxxDestroy_C

    ! --- Column-level setters (1-D integer) ---

    subroutine ELMxxSetSnl_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSnl_C

    ! --- Column-level setters (1-D real) ---

    subroutine ELMxxSetSnowDepth_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSnowDepth")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSnowDepth_C

    subroutine ELMxxSetFracSno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracSno_C

    ! --- Column-level setters (2-D real) ---

    subroutine ELMxxSetAlbgrd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbgrd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbgrd_C

    subroutine ELMxxSetAlbgri_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbgri")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbgri_C

    subroutine ELMxxSetAlbsod_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsod")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsod_C

    subroutine ELMxxSetAlbsoi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsoi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsoi_C

    subroutine ELMxxSetAlbsndHst_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsndHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsndHst_C

    subroutine ELMxxSetAlbsniHst_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbsniHst")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbsniHst_C

    subroutine ELMxxSetFlxAbsdv_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsdv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsdv_C

    subroutine ELMxxSetFlxAbsdn_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsdn")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsdn_C

    subroutine ELMxxSetFlxAbsiv_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsiv")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsiv_C

    subroutine ELMxxSetFlxAbsin_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFlxAbsin")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFlxAbsin_C

    ! --- Patch-level setters (1-D integer) ---

    subroutine ELMxxSetPatchColumn_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchColumn")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchColumn_C

    ! --- Patch-level setters (2-D real) ---

    subroutine ELMxxSetForcSolad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetForcSolad_C

    subroutine ELMxxSetForcSolai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetForcSolai_C

    subroutine ELMxxSetAlbd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbd_C

    subroutine ELMxxSetAlbi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetAlbi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetAlbi_C

    subroutine ELMxxSetFabd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFabd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFabd_C

    subroutine ELMxxSetFabi_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFabi")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFabi_C

    subroutine ELMxxSetFtdd_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtdd")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtdd_C

    subroutine ELMxxSetFtid_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtid")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtid_C

    subroutine ELMxxSetFtii_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetFtii")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetFtii_C

    ! --- Patch-level setters (1-D real) ---

    subroutine ELMxxSetElai_C(elm, values, length, status) &
        bind(C, name="ELMxxSetElai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetElai_C

    subroutine ELMxxSetFsun_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFsun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFsun_C

    ! --- Physics ---

    subroutine ELMxxComputeSurfaceRadiation_C(elm, status) &
        bind(C, name="ELMxxComputeSurfaceRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeSurfaceRadiation_C

    ! --- Getters (1-D real) ---

    subroutine ELMxxGetFsa_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsa")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsa_C

    subroutine ELMxxGetFsr_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFsr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFsr_C

    subroutine ELMxxGetSabv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabv_C

    subroutine ELMxxGetSabg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSabg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSabg_C

    subroutine ELMxxGetParveg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParveg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParveg_C

    ! --- Urban landunit setters (1-D real) ---

    subroutine ELMxxSetUrbanCanyonHWR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanCanyonHWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanCanyonHWR_C

    subroutine ELMxxSetUrbanWtRoadPerv_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanWtRoadPerv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanWtRoadPerv_C

    subroutine ELMxxSetUrbanViewFactorSR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorSR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorSR_C

    subroutine ELMxxSetUrbanViewFactorSW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorSW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorSW_C

    subroutine ELMxxSetUrbanViewFactorWR_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorWR")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorWR_C

    subroutine ELMxxSetUrbanViewFactorRW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorRW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorRW_C

    subroutine ELMxxSetUrbanViewFactorWW_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanViewFactorWW")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanViewFactorWW_C

    subroutine ELMxxSetUrbanEmissivityRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityRoof_C

    subroutine ELMxxSetUrbanEmissivityWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityWall_C

    subroutine ELMxxSetUrbanEmissivityImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityImpRoad_C

    subroutine ELMxxSetUrbanEmissivityPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanEmissivityPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanEmissivityPerRoad_C

    subroutine ELMxxSetUrbanTempRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempRoof_C

    subroutine ELMxxSetUrbanTempSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempSunWall_C

    subroutine ELMxxSetUrbanTempShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempShadeWall_C

    subroutine ELMxxSetUrbanTempImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempImpRoad_C

    subroutine ELMxxSetUrbanTempPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanTempPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanTempPerRoad_C

    subroutine ELMxxSetUrbanForcLwDown_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanForcLwDown")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanForcLwDown_C

    subroutine ELMxxSetUrbanFracSnoRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoRoof_C

    subroutine ELMxxSetUrbanFracSnoImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoImpRoad_C

    subroutine ELMxxSetUrbanFracSnoPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetUrbanFracSnoPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetUrbanFracSnoPerRoad_C

    ! --- Urban landunit setters (2-D real) ---

    subroutine ELMxxSetUrbanForcSolad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanForcSolad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanForcSolad_C

    subroutine ELMxxSetUrbanForcSolai_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanForcSolai")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanForcSolai_C

    subroutine ELMxxSetUrbanSabsDirRoof_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirRoof_C

    subroutine ELMxxSetUrbanSabsDifRoof_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifRoof")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifRoof_C

    subroutine ELMxxSetUrbanSabsDirSunWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirSunWall_C

    subroutine ELMxxSetUrbanSabsDifSunWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifSunWall_C

    subroutine ELMxxSetUrbanSabsDirShadeWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirShadeWall_C

    subroutine ELMxxSetUrbanSabsDifShadeWall_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifShadeWall_C

    subroutine ELMxxSetUrbanSabsDirImpRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirImpRoad_C

    subroutine ELMxxSetUrbanSabsDifImpRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifImpRoad_C

    subroutine ELMxxSetUrbanSabsDirPerRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDirPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDirPerRoad_C

    subroutine ELMxxSetUrbanSabsDifPerRoad_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetUrbanSabsDifPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetUrbanSabsDifPerRoad_C

    ! --- Urban landunit getters (1-D real) ---

    subroutine ELMxxGetUrbanNetLwRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwRoof_C

    subroutine ELMxxGetUrbanNetLwSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwSunWall_C

    subroutine ELMxxGetUrbanNetLwShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwShadeWall_C

    subroutine ELMxxGetUrbanNetLwImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwImpRoad_C

    subroutine ELMxxGetUrbanNetLwPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanNetLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanNetLwPerRoad_C

    subroutine ELMxxGetUrbanUpLwRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwRoof_C

    subroutine ELMxxGetUrbanUpLwSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwSunWall_C

    subroutine ELMxxGetUrbanUpLwShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwShadeWall_C

    subroutine ELMxxGetUrbanUpLwImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwImpRoad_C

    subroutine ELMxxGetUrbanUpLwPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanUpLwPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanUpLwPerRoad_C

    subroutine ELMxxGetUrbanSabgRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgRoof_C

    subroutine ELMxxGetUrbanSabgSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgSunWall_C

    subroutine ELMxxGetUrbanSabgShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgShadeWall_C

    subroutine ELMxxGetUrbanSabgImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgImpRoad_C

    subroutine ELMxxGetUrbanSabgPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanSabgPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanSabgPerRoad_C

    subroutine ELMxxGetUrbanFsaRoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaRoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaRoof_C

    subroutine ELMxxGetUrbanFsaSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaSunWall_C

    subroutine ELMxxGetUrbanFsaShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaShadeWall_C

    subroutine ELMxxGetUrbanFsaImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaImpRoad_C

    subroutine ELMxxGetUrbanFsaPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaPerRoad_C

    subroutine ELMxxGetUrbanFsaURoof_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaURoof")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaURoof_C

    subroutine ELMxxGetUrbanFsaUSunWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUSunWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUSunWall_C

    subroutine ELMxxGetUrbanFsaUShadeWall_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUShadeWall")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUShadeWall_C

    subroutine ELMxxGetUrbanFsaUImpRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUImpRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUImpRoad_C

    subroutine ELMxxGetUrbanFsaUPerRoad_C(elm, values, length, status) &
        bind(C, name="ELMxxGetUrbanFsaUPerRoad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetUrbanFsaUPerRoad_C

    ! --- Urban Physics ---

    subroutine ELMxxComputeUrbanRadiation_C(elm, status) &
        bind(C, name="ELMxxComputeUrbanRadiation")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      integer(c_int)     :: status
    end subroutine ELMxxComputeUrbanRadiation_C

  end interface

  ! ----------------------------------------------------------------
  ! Public high-level wrappers
  ! ----------------------------------------------------------------
contains

  !> Create an ELMxx model object.
  subroutine ELMxxCreate(numNaturalColumns, numNaturalPatches, &
                         numUrbanLandunits, elm, status)
    integer(c_int), intent(in)  :: numNaturalColumns
    integer(c_int), intent(in)  :: numNaturalPatches
    integer(c_int), intent(in)  :: numUrbanLandunits
    type(ELMxxType), intent(out) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxCreate_C(numNaturalColumns, numNaturalPatches, &
                       numUrbanLandunits, elm%ptr, status)
  end subroutine ELMxxCreate

  !> Destroy an ELMxx model object.
  subroutine ELMxxDestroy(elm, status)
    type(ELMxxType), intent(inout) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxDestroy_C(elm%ptr, status)
  end subroutine ELMxxDestroy

  ! --- Column-level setters ---

  subroutine ELMxxSetSnl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSnl

  subroutine ELMxxSetSnowDepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSnowDepth

  subroutine ELMxxSetFracSno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracSno

  subroutine ELMxxSetAlbgrd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbgrd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbgrd

  subroutine ELMxxSetAlbgri(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbgri_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbgri

  subroutine ELMxxSetAlbsod(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsod_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsod

  subroutine ELMxxSetAlbsoi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsoi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsoi

  subroutine ELMxxSetAlbsndHst(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsndHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsndHst

  subroutine ELMxxSetAlbsniHst(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbsniHst_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbsniHst

  subroutine ELMxxSetFlxAbsdv(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsdv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsdv

  subroutine ELMxxSetFlxAbsdn(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsdn_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsdn

  subroutine ELMxxSetFlxAbsiv(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsiv_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsiv

  subroutine ELMxxSetFlxAbsin(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFlxAbsin_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFlxAbsin

  ! --- Patch-level setters ---

  subroutine ELMxxSetPatchColumn(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchColumn_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchColumn

  subroutine ELMxxSetForcSolad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetForcSolad

  subroutine ELMxxSetForcSolai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetForcSolai

  subroutine ELMxxSetAlbd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbd

  subroutine ELMxxSetAlbi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetAlbi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetAlbi

  subroutine ELMxxSetFabd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFabd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFabd

  subroutine ELMxxSetFabi(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFabi_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFabi

  subroutine ELMxxSetFtdd(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtdd_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtdd

  subroutine ELMxxSetFtid(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtid_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtid

  subroutine ELMxxSetFtii(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetFtii_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetFtii

  subroutine ELMxxSetElai(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetElai_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetElai

  subroutine ELMxxSetFsun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFsun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFsun

  ! --- Physics ---

  subroutine ELMxxComputeSurfaceRadiation(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeSurfaceRadiation_C(elm%ptr, status)
  end subroutine ELMxxComputeSurfaceRadiation

  ! --- Getters ---

  subroutine ELMxxGetFsa(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsa_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsa

  subroutine ELMxxGetFsr(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFsr_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFsr

  subroutine ELMxxGetSabv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabv

  subroutine ELMxxGetSabg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSabg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSabg

  subroutine ELMxxGetParveg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParveg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParveg

  ! --- Urban landunit setters (1-D real) ---

  subroutine ELMxxSetUrbanCanyonHWR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanCanyonHWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanCanyonHWR

  subroutine ELMxxSetUrbanWtRoadPerv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanWtRoadPerv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanWtRoadPerv

  subroutine ELMxxSetUrbanViewFactorSR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorSR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorSR

  subroutine ELMxxSetUrbanViewFactorSW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorSW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorSW

  subroutine ELMxxSetUrbanViewFactorWR(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorWR_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorWR

  subroutine ELMxxSetUrbanViewFactorRW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorRW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorRW

  subroutine ELMxxSetUrbanViewFactorWW(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanViewFactorWW_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanViewFactorWW

  subroutine ELMxxSetUrbanEmissivityRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanEmissivityRoof

  subroutine ELMxxSetUrbanEmissivityWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanEmissivityWall

  subroutine ELMxxSetUrbanEmissivityImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityImpRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine ELMxxSetUrbanEmissivityImpRoad

  subroutine ELMxxSetUrbanEmissivityPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanEmissivityPerRoad_C(elm%ptr, c_loc(values), length, &
                                          status)
  end subroutine ELMxxSetUrbanEmissivityPerRoad

  subroutine ELMxxSetUrbanTempRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempRoof

  subroutine ELMxxSetUrbanTempSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempSunWall

  subroutine ELMxxSetUrbanTempShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempShadeWall

  subroutine ELMxxSetUrbanTempImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempImpRoad

  subroutine ELMxxSetUrbanTempPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanTempPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanTempPerRoad

  subroutine ELMxxSetUrbanForcLwDown(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcLwDown_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanForcLwDown

  subroutine ELMxxSetUrbanFracSnoRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoRoof

  subroutine ELMxxSetUrbanFracSnoImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoImpRoad

  subroutine ELMxxSetUrbanFracSnoPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanFracSnoPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetUrbanFracSnoPerRoad

  ! --- Urban landunit setters (2-D real) ---

  subroutine ELMxxSetUrbanForcSolad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcSolad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanForcSolad

  subroutine ELMxxSetUrbanForcSolai(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanForcSolai_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanForcSolai

  subroutine ELMxxSetUrbanSabsDirRoof(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirRoof

  subroutine ELMxxSetUrbanSabsDifRoof(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifRoof_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifRoof

  subroutine ELMxxSetUrbanSabsDirSunWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirSunWall

  subroutine ELMxxSetUrbanSabsDifSunWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifSunWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifSunWall

  subroutine ELMxxSetUrbanSabsDirShadeWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirShadeWall

  subroutine ELMxxSetUrbanSabsDifShadeWall(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifShadeWall_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifShadeWall

  subroutine ELMxxSetUrbanSabsDirImpRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirImpRoad

  subroutine ELMxxSetUrbanSabsDifImpRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifImpRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifImpRoad

  subroutine ELMxxSetUrbanSabsDirPerRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDirPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDirPerRoad

  subroutine ELMxxSetUrbanSabsDifPerRoad(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetUrbanSabsDifPerRoad_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetUrbanSabsDifPerRoad

  ! --- Urban landunit getters (1-D real) ---

  subroutine ELMxxGetUrbanNetLwRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwRoof

  subroutine ELMxxGetUrbanNetLwSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwSunWall

  subroutine ELMxxGetUrbanNetLwShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwShadeWall

  subroutine ELMxxGetUrbanNetLwImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwImpRoad

  subroutine ELMxxGetUrbanNetLwPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanNetLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanNetLwPerRoad

  subroutine ELMxxGetUrbanUpLwRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwRoof

  subroutine ELMxxGetUrbanUpLwSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwSunWall

  subroutine ELMxxGetUrbanUpLwShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwShadeWall

  subroutine ELMxxGetUrbanUpLwImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwImpRoad

  subroutine ELMxxGetUrbanUpLwPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanUpLwPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanUpLwPerRoad

  subroutine ELMxxGetUrbanSabgRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgRoof

  subroutine ELMxxGetUrbanSabgSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgSunWall

  subroutine ELMxxGetUrbanSabgShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgShadeWall

  subroutine ELMxxGetUrbanSabgImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgImpRoad

  subroutine ELMxxGetUrbanSabgPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanSabgPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanSabgPerRoad

  subroutine ELMxxGetUrbanFsaRoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaRoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaRoof

  subroutine ELMxxGetUrbanFsaSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaSunWall

  subroutine ELMxxGetUrbanFsaShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaShadeWall

  subroutine ELMxxGetUrbanFsaImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaImpRoad

  subroutine ELMxxGetUrbanFsaPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaPerRoad

  subroutine ELMxxGetUrbanFsaURoof(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaURoof_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaURoof

  subroutine ELMxxGetUrbanFsaUSunWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUSunWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUSunWall

  subroutine ELMxxGetUrbanFsaUShadeWall(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUShadeWall_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUShadeWall

  subroutine ELMxxGetUrbanFsaUImpRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUImpRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUImpRoad

  subroutine ELMxxGetUrbanFsaUPerRoad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetUrbanFsaUPerRoad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetUrbanFsaUPerRoad

  ! --- Urban Physics ---

  subroutine ELMxxComputeUrbanRadiation(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeUrbanRadiation_C(elm%ptr, status)
  end subroutine ELMxxComputeUrbanRadiation

end module elmxx_mod
