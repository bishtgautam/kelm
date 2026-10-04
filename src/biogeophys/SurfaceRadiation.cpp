/// @file SurfaceRadiation.cpp
/// Kokkos parallel_for launch for SurfaceRadiation (non-urban).
///
/// Invoked from the C API via ELMxxComputeSurfaceRadiation().

#include "main/ELMImpl.h"
#include "biogeophys/SurfaceRadiationImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch the SurfaceRadiation kernel over all natural-vegetation patches.
// ELM: SurfaceRadiationMod :: SurfaceRadiation (driver)
void ComputeSurfaceRadiation(_p_ELMxx &elm) {
  const int nPatches = elm.numNaturalPatches;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;

  Kokkos::parallel_for(
      "SurfaceRadiation", nPatches,
      KOKKOS_LAMBDA(const int p) {
        SurfaceRadiationPatch(p, col, patch);
      });
  Kokkos::fence();
}

} // namespace ELMXX
