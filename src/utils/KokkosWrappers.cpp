/// @file KokkosWrappers.cpp
/// C-callable wrappers for Kokkos initialize/finalize and configuration queries.

#include <Kokkos_Core.hpp>
#include <iostream>

extern "C" {

void ELMxxKokkosInitialize() {
  int argc = 0;
  char **argv = nullptr;
  Kokkos::initialize(argc, argv);
}

void ELMxxKokkosFinalize() { Kokkos::finalize(); }

void ELMxxKokkosPrintConfiguration() {
  Kokkos::print_configuration(std::cout);
}

void ELMxxKokkosFence() { Kokkos::fence(); }

int ELMxxKokkosIsLayoutRight() {
#ifdef LAYOUT_RIGHT
  return 1;
#else
  return 0;
#endif
}

int ELMxxKokkosIsLayoutLeft() {
#ifdef LAYOUT_LEFT
  return 1;
#else
  return 0;
#endif
}

} // extern "C"
