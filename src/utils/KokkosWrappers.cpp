/// @file KokkosWrappers.cpp
/// C-callable wrappers for Kokkos initialize/finalize and configuration queries.

#include <Kokkos_Core.hpp>
#include <iostream>

namespace {
// True only if kELM itself started the Kokkos runtime. In a coupled E3SM
// case another component (e.g. EAMxx, through EKAT) may have started it
// first; kELM then shares that runtime and must leave finalizing it to its
// owner, which may still hold live views when kELM is finalized.
bool kelm_owns_kokkos = false;
} // namespace

extern "C" {

void kELMKokkosInitialize() {
  if (Kokkos::is_initialized()) return;
  int argc = 0;
  char **argv = nullptr;
  Kokkos::initialize(argc, argv);
  kelm_owns_kokkos = true;
}

void kELMKokkosFinalize() {
  if (kelm_owns_kokkos && Kokkos::is_initialized()) {
    Kokkos::finalize();
  }
  kelm_owns_kokkos = false;
}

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
