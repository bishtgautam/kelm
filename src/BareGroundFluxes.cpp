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
/// First zeros all output fields for every patch (matching Fortran's
/// CanopyTemperature initialisation of shared fields: cgrnds, cgrndl,
/// cgrnd, eflx_sh_tot, qflx_evap_tot).  Then computes the full kernel
/// only for bare-ground patches (frac_veg_nosno == 0).
// ELM: BareGroundFluxesMod :: BareGroundFluxes (driver)
void ComputeBareGroundFluxes(_p_ELMxx &elm) {
  const int nPatches = elm.numNaturalPatches;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;

  // Zero and compute outputs only for bare-ground patches.
  // Vegetated patches are left untouched (CanopyFluxes handles them).
  Kokkos::parallel_for(
      "BareGroundFluxesPatch", nPatches,
      KOKKOS_LAMBDA(const int p) {
        if (patch.frac_veg_nosno(p) == 0) {
          // Zero outputs for this bare-ground patch
          patch.ram1(p)           = 0.0;
          patch.taux(p)           = 0.0;
          patch.tauy(p)           = 0.0;
          patch.eflx_sh_grnd(p)  = 0.0;
          patch.eflx_sh_tot(p)   = 0.0;
          patch.eflx_sh_snow(p)  = 0.0;
          patch.eflx_sh_soil(p)  = 0.0;
          patch.eflx_sh_h2osfc(p)= 0.0;
          patch.qflx_evap_soi(p) = 0.0;
          patch.qflx_evap_tot(p) = 0.0;
          patch.qflx_ev_snow(p)  = 0.0;
          patch.qflx_ev_soil(p)  = 0.0;
          patch.qflx_ev_h2osfc(p)= 0.0;
          patch.dlrad(p)          = 0.0;
          patch.ulrad(p)          = 0.0;
          patch.cgrnds(p)         = 0.0;
          patch.cgrndl(p)         = 0.0;
          patch.cgrnd(p)          = 0.0;
          patch.t_ref2m(p)        = 0.0;
          patch.t_ref2m_r(p)      = 0.0;
          patch.q_ref2m(p)        = 0.0;
          patch.rh_ref2m(p)       = 0.0;
          patch.rh_ref2m_r(p)     = 0.0;

          BareGroundFluxesPatch(p, col, patch);
        }
      });
  Kokkos::fence();
}

} // namespace ELMXX
