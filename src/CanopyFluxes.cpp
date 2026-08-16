/// @file CanopyFluxes.cpp
/// Kokkos parallel_for launch for CanopyFluxes (vegetated patches).
///
/// Single kernel: CanopyFluxesPatch — per-patch with frac_veg_nosno guard.
///
/// Invoked from the C API via ELMxxComputeCanopyFluxes().

#include "private/ELMImpl.h"
#include "private/CanopyFluxesImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch CanopyFluxes over all natural-vegetation patches.
///
/// First zeros all output fields for every patch (matching Fortran's
/// initialisation of shared fields).  Then computes the full kernel
/// only for vegetated patches (frac_veg_nosno != 0).
void ComputeCanopyFluxes(_p_ELMxx &elm, const Real dtime) {
  const int nPatches = elm.numNaturalPatches;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;
  // Captured by value: the lambda runs on device and cannot dereference elm.
  const bool usePhoto = elm.usePhotosynthesis;
  const PhotoUniform photoUniform = elm.photoUniform;

  // Zero and compute outputs only for vegetated patches.
  // Bare-ground patches are left untouched (BareGroundFluxes handles them).
  Kokkos::parallel_for(
      "CanopyFluxesPatch", nPatches,
      KOKKOS_LAMBDA(const int p) {
        if (patch.frac_veg_nosno(p) != 0) {
          // Zero outputs for this vegetated patch
          patch.ram1(p)             = 0.0;
          patch.rb1(p)              = 0.0;
          patch.ustar(p)           = 0.0;
          patch.obu(p)             = 0.0;
          patch.um_patch(p)        = 0.0;
          patch.taux(p)             = 0.0;
          patch.tauy(p)             = 0.0;
          patch.eflx_sh_veg(p)    = 0.0;
          patch.eflx_sh_grnd(p)   = 0.0;
          patch.eflx_sh_tot(p)    = 0.0;
          patch.eflx_sh_snow(p)   = 0.0;
          patch.eflx_sh_soil(p)   = 0.0;
          patch.eflx_sh_h2osfc(p) = 0.0;
          patch.qflx_evap_veg(p)  = 0.0;
          patch.qflx_evap_soi(p)  = 0.0;
          patch.qflx_evap_tot(p)  = 0.0;
          patch.qflx_tran_veg(p)  = 0.0;
          patch.qflx_ev_snow(p)   = 0.0;
          patch.qflx_ev_soil(p)   = 0.0;
          patch.qflx_ev_h2osfc(p) = 0.0;
          patch.dlrad(p)           = 0.0;
          patch.ulrad(p)           = 0.0;
          patch.cgrnds(p)          = 0.0;
          patch.cgrndl(p)          = 0.0;
          patch.cgrnd(p)           = 0.0;
          patch.t_ref2m(p)         = 0.0;
          patch.t_ref2m_r(p)       = 0.0;
          patch.q_ref2m(p)         = 0.0;
          patch.rh_ref2m(p)        = 0.0;
          patch.rh_ref2m_r(p)      = 0.0;
          patch.rssun(p)           = 0.0;
          patch.rssha(p)           = 0.0;

          CanopyFluxesPatch(p, col, patch, dtime, usePhoto, photoUniform);
        }
      });
  Kokkos::fence();
}

} // namespace ELMXX
