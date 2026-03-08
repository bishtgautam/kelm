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

    ! ==================================================================
    !  CanopyHydrology — column-level setters (1-D real)
    ! ==================================================================

    subroutine ELMxxSetH2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2osno_C

    subroutine ELMxxSetIntSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetIntSnow_C

    subroutine ELMxxSetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracSnoEff_C

    subroutine ELMxxSetH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2osfc_C

    subroutine ELMxxSetMicroSigma_C(elm, values, length, status) &
        bind(C, name="ELMxxSetMicroSigma")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetMicroSigma_C

    subroutine ELMxxSetNMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetNMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetNMelt_C

    subroutine ELMxxSetTGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTGrnd_C

    subroutine ELMxxSetQflxSnowMelt_C(elm, values, length, status) &
        bind(C, name="ELMxxSetQflxSnowMelt")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetQflxSnowMelt_C

    subroutine ELMxxSetForcTCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcTCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcTCol_C

    ! CanopyHydrology — column-level setters (1-D integer)

    subroutine ELMxxSetDoCapsnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDoCapsnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDoCapsnow_C

    ! CanopyHydrology — patch-level setters (1-D real)

    subroutine ELMxxSetEsai_C(elm, values, length, status) &
        bind(C, name="ELMxxSetEsai")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetEsai_C

    subroutine ELMxxSetDewmx_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDewmx")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDewmx_C

    subroutine ELMxxSetH2ocan_C(elm, values, length, status) &
        bind(C, name="ELMxxSetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetH2ocan_C

    subroutine ELMxxSetForcRain_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcRain")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcRain_C

    subroutine ELMxxSetForcSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcSnow_C

    subroutine ELMxxSetForcT_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcT_C

    subroutine ELMxxSetWtcol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetWtcol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetWtcol_C

    ! CanopyHydrology — patch-level setters (1-D integer)

    subroutine ELMxxSetFracVegNosno_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFracVegNosno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFracVegNosno_C

    subroutine ELMxxSetPatchItype_C(elm, values, length, status) &
        bind(C, name="ELMxxSetPatchItype")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetPatchItype_C

    ! ==================================================================
    !  CanopyHydrology — column-level getters (1-D real)
    ! ==================================================================

    subroutine ELMxxGetH2osno_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2osno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2osno_C

    subroutine ELMxxGetSnowDepth_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSnowDepth")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSnowDepth_C

    subroutine ELMxxGetIntSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetIntSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetIntSnow_C

    subroutine ELMxxGetFracSno_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracSno")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracSno_C

    subroutine ELMxxGetFracSnoEff_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracSnoEff")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracSnoEff_C

    subroutine ELMxxGetFracH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFracH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFracH2osfc_C

    subroutine ELMxxGetH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2osfc_C

    subroutine ELMxxGetQflxRainGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxRainGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxRainGrnd_C

    subroutine ELMxxGetQflxSnowGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSnowGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSnowGrnd_C

    ! CanopyHydrology — column-level getters (1-D integer)

    subroutine ELMxxGetSnl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSnl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSnl_C

    ! ==================================================================
    !  CanopyHydrology — patch-level getters (1-D real)
    ! ==================================================================

    subroutine ELMxxGetH2ocan_C(elm, values, length, status) &
        bind(C, name="ELMxxGetH2ocan")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetH2ocan_C

    subroutine ELMxxGetQflxPrecIntr_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxPrecIntr")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxPrecIntr_C

    subroutine ELMxxGetQflxPrecGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxPrecGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxPrecGrnd_C

    subroutine ELMxxGetQflxRainGrndPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxRainGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxRainGrndPatch_C

    subroutine ELMxxGetQflxSnowGrndPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxSnowGrndPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxSnowGrndPatch_C

    subroutine ELMxxGetFwet_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFwet")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFwet_C

    subroutine ELMxxGetFdry_C(elm, values, length, status) &
        bind(C, name="ELMxxGetFdry")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetFdry_C

    ! ==================================================================
    !  CanopyHydrology — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopyHydrology_C(elm, dtime, status) &
        bind(C, name="ELMxxComputeCanopyHydrology")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value    :: elm
      real(c_double), value :: dtime
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopyHydrology_C

    ! ==================================================================
    !  CanopySunShadeFractions — Setters (patch-level inputs)
    ! ==================================================================

    subroutine ELMxxSetTlaiZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTlaiZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTlaiZ_C

    subroutine ELMxxSetFsunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFsunZ_C

    subroutine ELMxxSetFabdSunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabdSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabdSunZ_C

    subroutine ELMxxSetFabdShaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabdShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabdShaZ_C

    subroutine ELMxxSetFabiSunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabiSunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabiSunZ_C

    subroutine ELMxxSetFabiShaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxSetFabiShaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetFabiShaZ_C

    subroutine ELMxxSetNrad_C(elm, values, length, status) &
        bind(C, name="ELMxxSetNrad")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetNrad_C

    ! ==================================================================
    !  CanopySunShadeFractions — Getters (patch-level outputs)
    ! ==================================================================

    subroutine ELMxxGetParsunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParsunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParsunZ_C

    subroutine ELMxxGetParshaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetParshaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetParshaZ_C

    subroutine ELMxxGetLaisunZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisunZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisunZ_C

    subroutine ELMxxGetLaishaZ_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaishaZ")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaishaZ_C

    subroutine ELMxxGetLaisun_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisun")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisun_C

    subroutine ELMxxGetLaisha_C(elm, values, length, status) &
        bind(C, name="ELMxxGetLaisha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetLaisha_C

    ! ==================================================================
    !  CanopySunShadeFractions — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopySunShadeFractions_C(elm, status) &
        bind(C, name="ELMxxComputeCanopySunShadeFractions")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopySunShadeFractions_C

    ! ==================================================================
    !  CanopyTemperature — Column-level setters
    ! ==================================================================

    subroutine ELMxxSetTH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxSetTH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetTH2osfc_C

    subroutine ELMxxSetTSoisno_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetTSoisno")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetTSoisno_C

    subroutine ELMxxSetH2osoiLiq_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiLiq")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiLiq_C

    subroutine ELMxxSetH2osoiIce_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetH2osoiIce")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetH2osoiIce_C

    subroutine ELMxxSetDz_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetDz")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetDz_C

    subroutine ELMxxSetWatsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetWatsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetWatsat_C

    subroutine ELMxxSetWatfc_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetWatfc")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetWatfc_C

    subroutine ELMxxSetSucsat_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetSucsat")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetSucsat_C

    subroutine ELMxxSetBsw_C(elm, values, sz, status) &
        bind(C, name="ELMxxSetBsw")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxSetBsw_C

    subroutine ELMxxSetSmpmin_C(elm, values, length, status) &
        bind(C, name="ELMxxSetSmpmin")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetSmpmin_C

    subroutine ELMxxSetForcPbotCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcPbotCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcPbotCol_C

    subroutine ELMxxSetForcQCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcQCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcQCol_C

    subroutine ELMxxSetForcThCol_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcThCol")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcThCol_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level setters
    ! ==================================================================

    subroutine ELMxxSetHtop_C(elm, values, length, status) &
        bind(C, name="ELMxxSetHtop")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetHtop_C

    subroutine ELMxxSetForcHgtPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxSetForcHgtPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetForcHgtPatch_C

    ! ==================================================================
    !  CanopyTemperature — PFT parameter setters
    ! ==================================================================

    subroutine ELMxxSetZ0mrPft_C(elm, values, length, status) &
        bind(C, name="ELMxxSetZ0mrPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetZ0mrPft_C

    subroutine ELMxxSetDisplarPft_C(elm, values, length, status) &
        bind(C, name="ELMxxSetDisplarPft")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxSetDisplarPft_C

    ! ==================================================================
    !  CanopyTemperature — Column-level getters
    ! ==================================================================

    subroutine ELMxxGetTGrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTGrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTGrnd_C

    subroutine ELMxxGetEmg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEmg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEmg_C

    subroutine ELMxxGetHtvp_C(elm, values, length, status) &
        bind(C, name="ELMxxGetHtvp")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetHtvp_C

    subroutine ELMxxGetZii_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZii")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZii_C

    subroutine ELMxxGetZ0mg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0mg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0mg_C

    subroutine ELMxxGetZ0hg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0hg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0hg_C

    subroutine ELMxxGetZ0qg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0qg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0qg_C

    subroutine ELMxxGetQg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQg_C

    subroutine ELMxxGetQgSnow_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgSnow")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgSnow_C

    subroutine ELMxxGetQgSoil_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgSoil")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgSoil_C

    subroutine ELMxxGetQgH2osfc_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQgH2osfc")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQgH2osfc_C

    subroutine ELMxxGetDqgdT_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDqgdT")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDqgdT_C

    subroutine ELMxxGetSoilalpha_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSoilalpha")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSoilalpha_C

    subroutine ELMxxGetSoilbeta_C(elm, values, length, status) &
        bind(C, name="ELMxxGetSoilbeta")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetSoilbeta_C

    subroutine ELMxxGetTSsbef_C(elm, values, sz, status) &
        bind(C, name="ELMxxGetTSsbef")
      import :: c_ptr, c_int
      type(c_ptr), value :: elm
      type(c_ptr), value :: values
      integer(c_int)     :: sz(2)
      integer(c_int)     :: status
    end subroutine ELMxxGetTSsbef_C

    subroutine ELMxxGetTH2osfcBef_C(elm, values, length, status) &
        bind(C, name="ELMxxGetTH2osfcBef")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetTH2osfcBef_C

    subroutine ELMxxGetThv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetThv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetThv_C

    ! ==================================================================
    !  CanopyTemperature — Patch-level getters
    ! ==================================================================

    subroutine ELMxxGetEmv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEmv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEmv_C

    subroutine ELMxxGetThm_C(elm, values, length, status) &
        bind(C, name="ELMxxGetThm")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetThm_C

    subroutine ELMxxGetZ0m_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0m")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0m_C

    subroutine ELMxxGetZ0mv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0mv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0mv_C

    subroutine ELMxxGetZ0hv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0hv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0hv_C

    subroutine ELMxxGetZ0qv_C(elm, values, length, status) &
        bind(C, name="ELMxxGetZ0qv")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetZ0qv_C

    subroutine ELMxxGetDispla_C(elm, values, length, status) &
        bind(C, name="ELMxxGetDispla")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetDispla_C

    subroutine ELMxxGetForcHgtUPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtUPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtUPatch_C

    subroutine ELMxxGetForcHgtTPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtTPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtTPatch_C

    subroutine ELMxxGetForcHgtQPatch_C(elm, values, length, status) &
        bind(C, name="ELMxxGetForcHgtQPatch")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetForcHgtQPatch_C

    subroutine ELMxxGetEflxShTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShTot_C

    subroutine ELMxxGetEflxLhTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxLhTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxLhTot_C

    subroutine ELMxxGetCgrnd_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrnd")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrnd_C

    subroutine ELMxxGetCgrnds_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrnds")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrnds_C

    subroutine ELMxxGetCgrndl_C(elm, values, length, status) &
        bind(C, name="ELMxxGetCgrndl")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetCgrndl_C

    subroutine ELMxxGetQflxEvapTot_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapTot")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapTot_C

    subroutine ELMxxGetQflxEvapVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxEvapVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxEvapVeg_C

    subroutine ELMxxGetQflxTranVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetQflxTranVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetQflxTranVeg_C

    subroutine ELMxxGetEflxShVeg_C(elm, values, length, status) &
        bind(C, name="ELMxxGetEflxShVeg")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      type(c_ptr), value    :: values
      integer(c_int), value :: length
      integer(c_int)        :: status
    end subroutine ELMxxGetEflxShVeg_C

    ! ==================================================================
    !  CanopyTemperature — Physics
    ! ==================================================================

    subroutine ELMxxComputeCanopyTemperature_C(elm, status) &
        bind(C, name="ELMxxComputeCanopyTemperature")
      import :: c_ptr, c_int
      type(c_ptr), value    :: elm
      integer(c_int)        :: status
    end subroutine ELMxxComputeCanopyTemperature_C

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

  ! ==================================================================
  !  CanopyHydrology — column-level setters
  ! ==================================================================

  subroutine ELMxxSetH2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2osno

  subroutine ELMxxSetIntSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetIntSnow

  subroutine ELMxxSetFracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracSnoEff

  subroutine ELMxxSetH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2osfc

  subroutine ELMxxSetMicroSigma(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetMicroSigma_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetMicroSigma

  subroutine ELMxxSetNMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetNMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetNMelt

  subroutine ELMxxSetTGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTGrnd

  subroutine ELMxxSetDoCapsnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDoCapsnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDoCapsnow

  subroutine ELMxxSetQflxSnowMelt(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetQflxSnowMelt_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetQflxSnowMelt

  subroutine ELMxxSetForcTCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcTCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcTCol

  ! CanopyHydrology — patch-level setters

  subroutine ELMxxSetEsai(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetEsai_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetEsai

  subroutine ELMxxSetDewmx(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDewmx_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDewmx

  subroutine ELMxxSetFracVegNosno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFracVegNosno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFracVegNosno

  subroutine ELMxxSetH2ocan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetH2ocan

  subroutine ELMxxSetForcRain(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcRain_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcRain

  subroutine ELMxxSetForcSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcSnow

  subroutine ELMxxSetForcT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcT

  subroutine ELMxxSetWtcol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetWtcol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetWtcol

  subroutine ELMxxSetPatchItype(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetPatchItype_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetPatchItype

  ! ==================================================================
  !  CanopyHydrology — column-level getters
  ! ==================================================================

  subroutine ELMxxGetH2osno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2osno

  subroutine ELMxxGetSnowDepth(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSnowDepth_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSnowDepth

  subroutine ELMxxGetIntSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetIntSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetIntSnow

  subroutine ELMxxGetFracSno(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracSno_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracSno

  subroutine ELMxxGetFracSnoEff(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracSnoEff_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracSnoEff

  subroutine ELMxxGetFracH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFracH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFracH2osfc

  subroutine ELMxxGetH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2osfc

  subroutine ELMxxGetQflxRainGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxRainGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxRainGrnd

  subroutine ELMxxGetQflxSnowGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSnowGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSnowGrnd

  subroutine ELMxxGetSnl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSnl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSnl

  ! CanopyHydrology — patch-level getters

  subroutine ELMxxGetH2ocan(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetH2ocan_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetH2ocan

  subroutine ELMxxGetQflxPrecIntr(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxPrecIntr_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxPrecIntr

  subroutine ELMxxGetQflxPrecGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxPrecGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxPrecGrnd

  subroutine ELMxxGetQflxRainGrndPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxRainGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxRainGrndPatch

  subroutine ELMxxGetQflxSnowGrndPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxSnowGrndPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxSnowGrndPatch

  subroutine ELMxxGetFwet(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFwet_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFwet

  subroutine ELMxxGetFdry(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetFdry_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetFdry

  ! ==================================================================
  !  CanopyHydrology — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopyHydrology(elm, dtime, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), intent(in) :: dtime
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyHydrology_C(elm%ptr, dtime, status)
  end subroutine ELMxxComputeCanopyHydrology

  ! ==================================================================
  !  CanopySunShadeFractions — Setters
  ! ==================================================================

  subroutine ELMxxSetTlaiZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTlaiZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTlaiZ

  subroutine ELMxxSetFsunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFsunZ

  subroutine ELMxxSetFabdSunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabdSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabdSunZ

  subroutine ELMxxSetFabdShaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabdShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabdShaZ

  subroutine ELMxxSetFabiSunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabiSunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabiSunZ

  subroutine ELMxxSetFabiShaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetFabiShaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetFabiShaZ

  subroutine ELMxxSetNrad(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetNrad_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetNrad

  ! ==================================================================
  !  CanopySunShadeFractions — Getters
  ! ==================================================================

  subroutine ELMxxGetParsunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParsunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParsunZ

  subroutine ELMxxGetParshaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetParshaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetParshaZ

  subroutine ELMxxGetLaisunZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisunZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisunZ

  subroutine ELMxxGetLaishaZ(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaishaZ_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaishaZ

  subroutine ELMxxGetLaisun(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisun_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisun

  subroutine ELMxxGetLaisha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetLaisha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetLaisha

  ! ==================================================================
  !  CanopySunShadeFractions — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopySunShadeFractions(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopySunShadeFractions_C(elm%ptr, status)
  end subroutine ELMxxComputeCanopySunShadeFractions

  ! ==================================================================
  !  CanopyTemperature — Column-level setters
  ! ==================================================================

  subroutine ELMxxSetTH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetTH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetTH2osfc

  subroutine ELMxxSetTSoisno(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetTSoisno_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetTSoisno

  subroutine ELMxxSetH2osoiLiq(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiLiq_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiLiq

  subroutine ELMxxSetH2osoiIce(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetH2osoiIce_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetH2osoiIce

  subroutine ELMxxSetDz(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetDz_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetDz

  subroutine ELMxxSetWatsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetWatsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetWatsat

  subroutine ELMxxSetWatfc(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetWatfc_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetWatfc

  subroutine ELMxxSetSucsat(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetSucsat_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetSucsat

  subroutine ELMxxSetBsw(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxSetBsw_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxSetBsw

  subroutine ELMxxSetSmpmin(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetSmpmin_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetSmpmin

  subroutine ELMxxSetForcPbotCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcPbotCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcPbotCol

  subroutine ELMxxSetForcQCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcQCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcQCol

  subroutine ELMxxSetForcThCol(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcThCol_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcThCol

  ! ==================================================================
  !  CanopyTemperature — Patch-level setters
  ! ==================================================================

  subroutine ELMxxSetHtop(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetHtop_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetHtop

  subroutine ELMxxSetForcHgtPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetForcHgtPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetForcHgtPatch

  ! ==================================================================
  !  CanopyTemperature — PFT parameter setters
  ! ==================================================================

  subroutine ELMxxSetZ0mrPft(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetZ0mrPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetZ0mrPft

  subroutine ELMxxSetDisplarPft(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(in) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxSetDisplarPft_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxSetDisplarPft

  ! ==================================================================
  !  CanopyTemperature — Column-level getters
  ! ==================================================================

  subroutine ELMxxGetTGrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTGrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTGrnd

  subroutine ELMxxGetEmg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEmg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEmg

  subroutine ELMxxGetHtvp(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetHtvp_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetHtvp

  subroutine ELMxxGetZii(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZii_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZii

  subroutine ELMxxGetZ0mg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0mg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0mg

  subroutine ELMxxGetZ0hg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0hg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0hg

  subroutine ELMxxGetZ0qg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0qg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0qg

  subroutine ELMxxGetQg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQg

  subroutine ELMxxGetQgSnow(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgSnow_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgSnow

  subroutine ELMxxGetQgSoil(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgSoil_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgSoil

  subroutine ELMxxGetQgH2osfc(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQgH2osfc_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQgH2osfc

  subroutine ELMxxGetDqgdT(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDqgdT_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDqgdT

  subroutine ELMxxGetSoilalpha(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSoilalpha_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSoilalpha

  subroutine ELMxxGetSoilbeta(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetSoilbeta_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetSoilbeta

  subroutine ELMxxGetTSsbef(elm, values, sz, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: sz(2)
    integer(c_int), intent(out) :: status
    call ELMxxGetTSsbef_C(elm%ptr, c_loc(values), sz, status)
  end subroutine ELMxxGetTSsbef

  subroutine ELMxxGetTH2osfcBef(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetTH2osfcBef_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetTH2osfcBef

  subroutine ELMxxGetThv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetThv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetThv

  ! ==================================================================
  !  CanopyTemperature — Patch-level getters
  ! ==================================================================

  subroutine ELMxxGetEmv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEmv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEmv

  subroutine ELMxxGetThm(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetThm_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetThm

  subroutine ELMxxGetZ0m(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0m_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0m

  subroutine ELMxxGetZ0mv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0mv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0mv

  subroutine ELMxxGetZ0hv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0hv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0hv

  subroutine ELMxxGetZ0qv(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetZ0qv_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetZ0qv

  subroutine ELMxxGetDispla(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetDispla_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetDispla

  subroutine ELMxxGetForcHgtUPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtUPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtUPatch

  subroutine ELMxxGetForcHgtTPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtTPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtTPatch

  subroutine ELMxxGetForcHgtQPatch(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetForcHgtQPatch_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetForcHgtQPatch

  subroutine ELMxxGetEflxShTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShTot

  subroutine ELMxxGetEflxLhTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxLhTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxLhTot

  subroutine ELMxxGetCgrnd(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrnd_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrnd

  subroutine ELMxxGetCgrnds(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrnds_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrnds

  subroutine ELMxxGetCgrndl(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetCgrndl_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetCgrndl

  subroutine ELMxxGetQflxEvapTot(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapTot_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapTot

  subroutine ELMxxGetQflxEvapVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxEvapVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxEvapVeg

  subroutine ELMxxGetQflxTranVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetQflxTranVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetQflxTranVeg

  subroutine ELMxxGetEflxShVeg(elm, values, length, status)
    type(ELMxxType), intent(in) :: elm
    real(c_double), target, intent(inout) :: values(*)
    integer(c_int), intent(in) :: length
    integer(c_int), intent(out) :: status
    call ELMxxGetEflxShVeg_C(elm%ptr, c_loc(values), length, status)
  end subroutine ELMxxGetEflxShVeg

  ! ==================================================================
  !  CanopyTemperature — Physics
  ! ==================================================================

  subroutine ELMxxComputeCanopyTemperature(elm, status)
    type(ELMxxType), intent(in) :: elm
    integer(c_int), intent(out) :: status
    call ELMxxComputeCanopyTemperature_C(elm%ptr, status)
  end subroutine ELMxxComputeCanopyTemperature

end module elmxx_mod
