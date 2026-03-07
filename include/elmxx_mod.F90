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
                              state, status) &
        bind(C, name="ELMxxCreate")
      import :: c_ptr, c_int
      integer(c_int), value :: numNaturalColumns
      integer(c_int), value :: numNaturalPatches
      type(c_ptr)           :: state
      integer(c_int)        :: status
    end subroutine ELMxxCreate_C

    subroutine ELMxxDestroy_C(state, status) &
        bind(C, name="ELMxxDestroy")
      import :: c_ptr, c_int
      type(c_ptr)    :: state
      integer(c_int) :: status
    end subroutine ELMxxDestroy_C

    ! -----------------------------------------------------------------
    !  Physics (placeholders; uncomment as phases are completed)
    ! -----------------------------------------------------------------
    ! subroutine ELMxxComputeSurfaceRadiation_C(elm, status) &
    !     bind(C, name="ELMxxComputeSurfaceRadiation")
    !   import :: c_ptr, c_int
    !   type(c_ptr), value :: elm
    !   integer(c_int)     :: status
    ! end subroutine ELMxxComputeSurfaceRadiation_C

  end interface

  ! ----------------------------------------------------------------
  ! Public high-level wrappers
  ! ----------------------------------------------------------------
contains

  !> Create an ELMxx model object.
  subroutine ELMxxCreate(numNaturalColumns, numNaturalPatches, elm, status)
    integer(c_int), intent(in)  :: numNaturalColumns
    integer(c_int), intent(in)  :: numNaturalPatches
    type(ELMxxType), intent(out) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxCreate_C(numNaturalColumns, numNaturalPatches, elm%ptr, status)
  end subroutine ELMxxCreate

  !> Destroy an ELMxx model object.
  subroutine ELMxxDestroy(elm, status)
    type(ELMxxType), intent(inout) :: elm
    integer(c_int), intent(out) :: status

    call ELMxxDestroy_C(elm%ptr, status)
  end subroutine ELMxxDestroy

end module elmxx_mod
