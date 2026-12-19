#ifndef KELM_AEROSOL_IMPL_H
#define KELM_AEROSOL_IMPL_H

/// @file AerosolImpl.h
/// Black and organic carbon in snow, inside ("phi") or outside ("pho") the ice
/// grains. Shared by the natural, glacier, urban and lake snow kernels.
///
/// ELM chooses between two treatments at compile time (MODAL_AER: defined for
/// its BGC compsets, not for SP). kELM chooses at run time: `modal_aer`, from
/// the kelm_modal_aer namelist variable through kELMSetModalAer.

#include <Kokkos_Core.hpp>

namespace KELM {

/// Split one carbon species' three deposition fluxes (forc_aer 1-3 for BC, 4-6
/// for OC, in ELM's order) into the two stores. The total is the same.
// ELM: AerosolMod :: AerosolFluxes (flx_bc_dep_phi/pho, flx_oc_dep_phi/pho)
KOKKOS_INLINE_FUNCTION
void CarbonDepositionSplit(const double f1, const double f2, const double f3,
                           const bool modal_aer, double &phi, double &pho) {
  if (modal_aer) {
    phi = f3;
    pho = f1 + f2;
  } else {
    phi = f1 + f3;
    pho = f2;
  }
}

/// MODAL_AER only: the fraction of the top layer that sublimates leaves its
/// carbon outside the grains. ELM's refreezing counterpart is commented out.
// ELM: SnowHydrologyMod :: SnowWater (MODAL_AER block: frc_sub, dm_int)
KOKKOS_INLINE_FUNCTION
double SublimatedFraction(const double qflx_sub_snow, const double dtime,
                          const double liq, const double ice) {
  const double subsnow = Kokkos::fmax(0.0, qflx_sub_snow * dtime);
  const double frc = (liq + ice > 0.0) ? subsnow / (liq + ice) : 0.0;
  return (frc > 1.0) ? 1.0 : frc;
}

// ELM: SnowHydrologyMod :: SnowWater (MODAL_AER block: mss_*phi -> mss_*pho)
KOKKOS_INLINE_FUNCTION
void TransferCarbonOutOfIce(const double frc, double &phi, double &pho) {
  const double dm_int = phi * frc;
  phi = phi - dm_int;
  pho = pho + dm_int;
}

} // namespace KELM

#endif // KELM_AEROSOL_IMPL_H
