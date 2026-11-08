module elmxx_kokkos_interface
  use iso_c_binding
  implicit none

  ! C++ wrapper interfaces for Kokkos functions
  interface
    subroutine ELMxxKokkosInitialize() bind(C, name="ELMxxKokkosInitialize")
      use iso_c_binding
    end subroutine ELMxxKokkosInitialize

    subroutine ELMxxKokkosFinalize() bind(C, name="ELMxxKokkosFinalize")
      use iso_c_binding
    end subroutine ELMxxKokkosFinalize

    subroutine ELMxxKokkosPrintConfiguration() bind(C, name="ELMxxKokkosPrintConfiguration")
      use iso_c_binding
    end subroutine ELMxxKokkosPrintConfiguration

    subroutine ELMxxKokkosFence() bind(C, name="ELMxxKokkosFence")
      use iso_c_binding
    end subroutine ELMxxKokkosFence

    ! C++ timers (src/utils/Timers.h): 1 if on, 0 if they stay off.
    function ELMxxTimersInitialize(fcomm, level) bind(C, name="ELMxxTimersInitialize")
      use iso_c_binding
      integer(c_int), value :: fcomm
      integer(c_int), value :: level
      integer(c_int) :: ELMxxTimersInitialize
    end function ELMxxTimersInitialize

    subroutine ELMxxTimersFinalize() bind(C, name="ELMxxTimersFinalize")
      use iso_c_binding
    end subroutine ELMxxTimersFinalize

    function ELMxxKokkosIsLayoutRight() bind(C, name="ELMxxKokkosIsLayoutRight")
      use iso_c_binding
      integer(c_int) :: ELMxxKokkosIsLayoutRight
    end function ELMxxKokkosIsLayoutRight

    function ELMxxKokkosIsLayoutLeft() bind(C, name="ELMxxKokkosIsLayoutLeft")
      use iso_c_binding
      integer(c_int) :: ELMxxKokkosIsLayoutLeft
    end function ELMxxKokkosIsLayoutLeft
  end interface

end module elmxx_kokkos_interface
