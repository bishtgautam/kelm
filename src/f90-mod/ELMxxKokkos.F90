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
