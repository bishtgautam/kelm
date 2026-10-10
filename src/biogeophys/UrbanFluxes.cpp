/// @file UrbanFluxes.cpp
/// Kokkos parallel_for launch for UrbanFluxes.
///
/// Invoked from the C API via ELMxxComputeUrbanFluxes().

#include "main/ELMImpl.h"
#include "biogeophys/UrbanFluxesImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch the UrbanFluxes kernel over all urban landunits.
// ELM: UrbanFluxesMod :: UrbanFluxes (driver)
void ComputeUrbanFluxes(_p_ELMxx &elm) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  const auto urban = elm.urban;

  // Zero-init per-surface flux outputs
  Kokkos::parallel_for(
      "UrbanFluxes_ZeroInit", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        // Per-surface: cgrnds, cgrndl, eflxShGrnd, qflxEvapSoil, qflxTranEvap
        urban.roof.cgrnds(l)       = 0.0;
        urban.roof.cgrndl(l)       = 0.0;
        urban.roof.eflxShGrnd(l)   = 0.0;
        urban.roof.qflxEvapSoil(l) = 0.0;
        urban.roof.qflxTranEvap(l) = 0.0;

        urban.sunlitWall.cgrnds(l)       = 0.0;
        urban.sunlitWall.cgrndl(l)       = 0.0;
        urban.sunlitWall.eflxShGrnd(l)   = 0.0;
        urban.sunlitWall.qflxEvapSoil(l) = 0.0;
        urban.sunlitWall.qflxTranEvap(l) = 0.0;

        urban.shadedWall.cgrnds(l)       = 0.0;
        urban.shadedWall.cgrndl(l)       = 0.0;
        urban.shadedWall.eflxShGrnd(l)   = 0.0;
        urban.shadedWall.qflxEvapSoil(l) = 0.0;
        urban.shadedWall.qflxTranEvap(l) = 0.0;

        urban.imperviousRoad.cgrnds(l)       = 0.0;
        urban.imperviousRoad.cgrndl(l)       = 0.0;
        urban.imperviousRoad.eflxShGrnd(l)   = 0.0;
        urban.imperviousRoad.qflxEvapSoil(l) = 0.0;
        urban.imperviousRoad.qflxTranEvap(l) = 0.0;

        urban.perviousRoad.cgrnds(l)       = 0.0;
        urban.perviousRoad.cgrndl(l)       = 0.0;
        urban.perviousRoad.eflxShGrnd(l)   = 0.0;
        urban.perviousRoad.qflxEvapSoil(l) = 0.0;
        urban.perviousRoad.qflxTranEvap(l) = 0.0;

        urban.ustarUrban(l) = 0.0;
        urban.ramu(l) = 0.0;
      });
  Kokkos::fence();

  // Run the flux kernel
  Kokkos::parallel_for(
      "UrbanFluxes", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanFluxesLandunit(l, urban);
      });
  Kokkos::fence();
}

} // namespace ELMXX
