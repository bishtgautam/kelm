/// @file KokkosWrappers.cpp
/// C-callable wrappers for Kokkos initialize/finalize and configuration queries.

#include <Kokkos_Core.hpp>
#include <iostream>

extern "C" {

void kELMKokkosInitialize() {
  int argc = 0;
  char **argv = nullptr;
  Kokkos::initialize(argc, argv);
}

void kELMKokkosFinalize() { Kokkos::finalize(); }

void kELMKokkosPrintConfiguration() {
  Kokkos::print_configuration(std::cout);
}

void kELMKokkosFence() { Kokkos::fence(); }

int kELMKokkosIsLayoutRight() {
#ifdef LAYOUT_RIGHT
  return 1;
#else
  return 0;
#endif
}

int kELMKokkosIsLayoutLeft() {
#ifdef LAYOUT_LEFT
  return 1;
#else
  return 0;
#endif
}

} // extern "C"
