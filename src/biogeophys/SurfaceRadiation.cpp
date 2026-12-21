/// @file SurfaceRadiation.cpp
/// Kokkos parallel_for launch for SurfaceRadiation (non-urban).
///
/// Invoked from the C API via kELMComputeSurfaceRadiation().

#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "biogeophys/SurfaceRadiationImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Launch the SurfaceRadiation kernel over all natural-vegetation patches.
// ELM: SurfaceRadiationMod :: SurfaceRadiation (driver)
void ComputeSurfaceRadiation(_p_kELM &elm, const ColumnSurfaceRef &s) {
  const int nPatches = s.np;
  const auto col   = s.col;
  const auto patch = s.patch;

  Kokkos::parallel_for(
      "SurfaceRadiation", nPatches,
      KOKKOS_LAMBDA(const int p) {
        SurfaceRadiationPatch(p, col, patch);
      });
  Kokkos::fence();
}

} // namespace KELM
