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

end module elmxx_mod
