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
        urban.roof.rad.cgrnds(l)       = 0.0;
        urban.roof.rad.cgrndl(l)       = 0.0;
        urban.roof.rad.eflxShGrnd(l)   = 0.0;
        urban.roof.rad.qflxEvapSoil(l) = 0.0;
        urban.roof.rad.qflxTranEvap(l) = 0.0;

        urban.sunlitWall.rad.cgrnds(l)       = 0.0;
        urban.sunlitWall.rad.cgrndl(l)       = 0.0;
        urban.sunlitWall.rad.eflxShGrnd(l)   = 0.0;
        urban.sunlitWall.rad.qflxEvapSoil(l) = 0.0;
        urban.sunlitWall.rad.qflxTranEvap(l) = 0.0;

        urban.shadedWall.rad.cgrnds(l)       = 0.0;
        urban.shadedWall.rad.cgrndl(l)       = 0.0;
        urban.shadedWall.rad.eflxShGrnd(l)   = 0.0;
        urban.shadedWall.rad.qflxEvapSoil(l) = 0.0;
        urban.shadedWall.rad.qflxTranEvap(l) = 0.0;

        urban.imperviousRoad.rad.cgrnds(l)       = 0.0;
        urban.imperviousRoad.rad.cgrndl(l)       = 0.0;
        urban.imperviousRoad.rad.eflxShGrnd(l)   = 0.0;
        urban.imperviousRoad.rad.qflxEvapSoil(l) = 0.0;
        urban.imperviousRoad.rad.qflxTranEvap(l) = 0.0;

        urban.perviousRoad.rad.cgrnds(l)       = 0.0;
        urban.perviousRoad.rad.cgrndl(l)       = 0.0;
        urban.perviousRoad.rad.eflxShGrnd(l)   = 0.0;
        urban.perviousRoad.rad.qflxEvapSoil(l) = 0.0;
        urban.perviousRoad.rad.qflxTranEvap(l) = 0.0;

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
