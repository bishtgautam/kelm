/// @file CanopySunShadeFractions.cpp
/// Kokkos parallel_for launch for CanopySunShadeFractions (non-urban).
///
/// Invoked from the C API via kELMComputeCanopySunShadeFractions().

#include "main/ELMImpl.h"
#include "biogeophys/CanopySunShadeFractionsImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Launch the CanopySunShadeFractions kernel over all natural-vegetation
/// patches.  Purely patch-level — no column kernels, no p2c reduction.
// ELM: SurfaceRadiationMod :: CanopySunShadeFractions (driver)
void ComputeCanopySunShadeFractions(_p_kELM &elm) {
  const int nPatches = elm.numNaturalPatches;
  const auto patch = elm.naturalPatch;

  Kokkos::parallel_for(
      "CanopySunShadeFractions", nPatches,
      KOKKOS_LAMBDA(const int p) {
        CanopySunShadeFractionsPatch(p, patch);
      });
  Kokkos::fence();
}

} // namespace KELM
