! Fortran module interface for ELMxx library
module elmxx_mod
  use iso_c_binding
  implicit none

  ! Opaque handle type
  type, bind(C) :: ELMxxStateType
    type(c_ptr) :: ptr = c_null_ptr
  end type ELMxxStateType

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
    ! subroutine ELMxxComputeSurfaceRadiation_C(state, status) &
    !     bind(C, name="ELMxxComputeSurfaceRadiation")
    !   import :: c_ptr, c_int
    !   type(c_ptr), value :: state
    !   integer(c_int)     :: status
    ! end subroutine ELMxxComputeSurfaceRadiation_C

  end interface

  ! ----------------------------------------------------------------
  ! Public high-level wrappers
  ! ----------------------------------------------------------------
contains

  !> Create an ELMxx state object.
  subroutine ELMxxCreate(numNaturalColumns, numNaturalPatches, state, status)
    integer(c_int), intent(in)  :: numNaturalColumns
    integer(c_int), intent(in)  :: numNaturalPatches
    type(ELMxxStateType), intent(out) :: state
    integer(c_int), intent(out) :: status

    call ELMxxCreate_C(numNaturalColumns, numNaturalPatches, state%ptr, status)
  end subroutine ELMxxCreate

  !> Destroy an ELMxx state object.
  subroutine ELMxxDestroy(state, status)
    type(ELMxxStateType), intent(inout) :: state
    integer(c_int), intent(out) :: status

    call ELMxxDestroy_C(state%ptr, status)
  end subroutine ELMxxDestroy

end module elmxx_mod
