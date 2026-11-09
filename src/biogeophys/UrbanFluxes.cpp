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
/// U is the device copy of elm.urban (_p_ELMxx::urbanDevice): the kernels
/// read the record through it instead of capturing it, about a thousand
/// views (utils/DeviceStructCopy.h).
void ComputeUrbanFluxes(_p_ELMxx &elm, const UrbanData *U) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  // Zero-init per-surface flux outputs
  Kokkos::parallel_for(
      "UrbanFluxes_ZeroInit", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        const UrbanData &urban = *U;
        // Per-surface: cgrnds, cgrndl, eflx_sh_grnd; qflx_evap_soi, qflx_tran_veg
        // where the surface holds water (walls have none)
        urban.roof.energy.cgrnds(l)       = 0.0;
        urban.roof.energy.cgrndl(l)       = 0.0;
        urban.roof.energy.eflx_sh_grnd(l)   = 0.0;
        urban.roof.water.qflx_evap_soi(l) = 0.0;
        urban.roof.water.qflx_tran_veg(l) = 0.0;

        urban.sunlitWall.energy.cgrnds(l)       = 0.0;
        urban.sunlitWall.energy.cgrndl(l)       = 0.0;
        urban.sunlitWall.energy.eflx_sh_grnd(l)   = 0.0;

        urban.shadedWall.energy.cgrnds(l)       = 0.0;
        urban.shadedWall.energy.cgrndl(l)       = 0.0;
        urban.shadedWall.energy.eflx_sh_grnd(l)   = 0.0;

        urban.imperviousRoad.energy.cgrnds(l)       = 0.0;
        urban.imperviousRoad.energy.cgrndl(l)       = 0.0;
        urban.imperviousRoad.energy.eflx_sh_grnd(l)   = 0.0;
        urban.imperviousRoad.water.qflx_evap_soi(l) = 0.0;
        urban.imperviousRoad.water.qflx_tran_veg(l) = 0.0;

        urban.perviousRoad.energy.cgrnds(l)       = 0.0;
        urban.perviousRoad.energy.cgrndl(l)       = 0.0;
        urban.perviousRoad.energy.eflx_sh_grnd(l)   = 0.0;
        urban.perviousRoad.water.qflx_evap_soi(l) = 0.0;
        urban.perviousRoad.water.qflx_tran_veg(l) = 0.0;

        urban.ustarUrban(l) = 0.0;
        urban.ramu(l) = 0.0;
      });
  Kokkos::fence();

  // Run the flux kernel
  Kokkos::parallel_for(
      "UrbanFluxes", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        const UrbanData &urban = *U;
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanFluxesLandunit(l, urban);
      });
  Kokkos::fence();
}

void ComputeUrbanFluxes(_p_ELMxx &elm) {
  ComputeUrbanFluxes(elm, elm.urbanDevice.Sync(&elm.urban));
}

} // namespace ELMXX
