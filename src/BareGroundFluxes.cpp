/// @file BareGroundFluxes.cpp
/// Kokkos parallel_for launch for BareGroundFluxes (non-urban, non-lake).
///
/// Single kernel: BareGroundFluxesPatch — per-patch with frac_veg_nosno guard.
///
/// Invoked from the C API via ELMxxComputeBareGroundFluxes().

#include "private/ELMImpl.h"
#include "private/BareGroundFluxesImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch BareGroundFluxes over all natural-vegetation patches.
///
/// Only patches with frac_veg_nosno == 0 execute the kernel body;
/// the guard is inside the lambda to keep the parallel range simple.
void ComputeBareGroundFluxes(_p_ELMxx &elm) {
  const int nPatches = elm.numNaturalPatches;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;

  Kokkos::parallel_for(
      "BareGroundFluxesPatch", nPatches,
      KOKKOS_LAMBDA(const int p) {
        // Only bare-ground patches
        if (patch.frac_veg_nosno(p) == 0) {
          BareGroundFluxesPatch(p, col, patch);
        }
      });
  Kokkos::fence();
}

} // namespace ELMXX
