module kelm_kokkos_interface
  use iso_c_binding
  implicit none

  ! C++ wrapper interfaces for Kokkos functions
  interface
    subroutine kELMKokkosInitialize() bind(C, name="kELMKokkosInitialize")
      use iso_c_binding
    end subroutine kELMKokkosInitialize

    subroutine kELMKokkosFinalize() bind(C, name="kELMKokkosFinalize")
      use iso_c_binding
    end subroutine kELMKokkosFinalize

    subroutine kELMKokkosPrintConfiguration() bind(C, name="kELMKokkosPrintConfiguration")
      use iso_c_binding
    end subroutine kELMKokkosPrintConfiguration

    subroutine kELMKokkosFence() bind(C, name="kELMKokkosFence")
      use iso_c_binding
    end subroutine kELMKokkosFence

    ! C++ timers (src/utils/Timers.h): 1 if on, 0 if they stay off.
    function kELMTimersInitialize(fcomm, level) bind(C, name="kELMTimersInitialize")
      use iso_c_binding
      integer(c_int), value :: fcomm
      integer(c_int), value :: level
      integer(c_int) :: kELMTimersInitialize
    end function kELMTimersInitialize

    subroutine kELMTimersFinalize() bind(C, name="kELMTimersFinalize")
      use iso_c_binding
    end subroutine kELMTimersFinalize

    function kELMKokkosIsLayoutRight() bind(C, name="kELMKokkosIsLayoutRight")
      use iso_c_binding
      integer(c_int) :: kELMKokkosIsLayoutRight
    end function kELMKokkosIsLayoutRight

    function kELMKokkosIsLayoutLeft() bind(C, name="kELMKokkosIsLayoutLeft")
      use iso_c_binding
      integer(c_int) :: kELMKokkosIsLayoutLeft
    end function kELMKokkosIsLayoutLeft
  end interface

end module kelm_kokkos_interface
