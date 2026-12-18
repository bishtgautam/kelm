#ifndef KELM_PHOSPHORUS_DYNAMICS_IMPL_H
#define KELM_PHOSPHORUS_DYNAMICS_IMPL_H

/// @file PhosphorusDynamicsImpl.h
/// Phosphorus deposition (ELM PhosphorusDynamicsMod, kELM BGC plan B4 group
/// (a), boundaries bgc_s0 -> bgc_s1), and the mineral-P transforms and
/// leaching that EcosystemDynLeaching calls (group (h), bgc_s10 -> bgc_s11):
/// weathering, adsorption, desorption, occlusion, biochemical mineralization
/// (nu_com_phosphatase is .false.) and leaching (use_vertsoilc). ELM runs the
/// transforms under nu_com = 'RD' too.

#include "biogeochem/GapMortalityImpl.h"
#include "data_types/BgcColumnData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// The soil-order rate constants, indexed by soil order (0:nsoilorder).
// ELM: SoilorderConType soilorderconType (soilordercon), from soilorder_varcon
struct SoilorderConParams {
  double r_weather[GAPM_MAX_SOILORDER] = {};     // ELM: soilordercon%r_weather [1/month]
  double r_adsorp[GAPM_MAX_SOILORDER] = {};      // ELM: soilordercon%r_adsorp [1/month]
  double r_desorp[GAPM_MAX_SOILORDER] = {};      // ELM: soilordercon%r_desorp [1/month]
  double r_occlude[GAPM_MAX_SOILORDER] = {};     // ELM: soilordercon%r_occlude [1/month]
  double k_s1_biochem[GAPM_MAX_SOILORDER] = {};  // ELM: soilordercon%k_s1_biochem [1/month]
  double smax[GAPM_MAX_SOILORDER] = {};          // ELM: soilordercon%smax [gP/m3]
  double ks_sorption[GAPM_MAX_SOILORDER] = {};   // ELM: soilordercon%ks_sorption [gP/m3]
};

/// Phosphorus deposition onto one column (every column, not only soil).
// ELM: PhosphorusDynamicsMod :: PhosphorusDeposition
KOKKOS_INLINE_FUNCTION
double PhosphorusDepositionColumn(double forc_pdep) { return forc_pdep; }

/// A monthly rate constant r turned into the fraction lost over one step.
// kELM-only: the three lines ELM repeats in every PhosphorusDynamicsMod transform
KOKKOS_INLINE_FUNCTION
double MonthlyRateToStepFraction(double r, double dt) {
  const double dtd = dt / (30.0 * SECSPDAY);
  const double rr = -Kokkos::log(1.0 - r);
  return 1.0 - Kokkos::exp(-rr * dtd);
}

// ELM: PhosphorusDynamicsMod :: PhosphorusWeathering (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusWeatheringColumn(int c, int nlevdecomp, int isoilorder, const SoilorderConParams &so, double dt,
                                const ColPhosphorusState &ps, const ColPhosphorusFlux &pf) {
  const double r = MonthlyRateToStepFraction(so.r_weather[isoilorder], dt);
  for (int j = 0; j < nlevdecomp; ++j) pf.primp_to_labilep_vr(c, j) = ps.primp_vr(c, j) * r / dt;
}

// ELM: PhosphorusDynamicsMod :: PhosphorusAdsportion (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusAdsportionColumn(int c, int nlevdecomp, int isoilorder, const SoilorderConParams &so, double dt,
                                const ColPhosphorusState &ps, const ColPhosphorusFlux &pf) {
  const double r = MonthlyRateToStepFraction(so.r_adsorp[isoilorder], dt);
  for (int j = 0; j < nlevdecomp; ++j)
    pf.labilep_to_secondp_vr(c, j) = ps.labilep_vr(c, j) > 0.0 ? ps.labilep_vr(c, j) * r / dt : 0.0;
}

// ELM: PhosphorusDynamicsMod :: PhosphorusDesoprtion (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusDesoprtionColumn(int c, int nlevdecomp, int isoilorder, const SoilorderConParams &so, double dt,
                                const ColPhosphorusState &ps, const ColPhosphorusFlux &pf) {
  const double r = MonthlyRateToStepFraction(so.r_desorp[isoilorder], dt);
  for (int j = 0; j < nlevdecomp; ++j)
    pf.secondp_to_labilep_vr(c, j) = ps.secondp_vr(c, j) > 0.0 ? ps.secondp_vr(c, j) * r / dt : 0.0;
}

// ELM: PhosphorusDynamicsMod :: PhosphorusOcclusion (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusOcclusionColumn(int c, int nlevdecomp, int isoilorder, const SoilorderConParams &so, double dt,
                               const ColPhosphorusState &ps, const ColPhosphorusFlux &pf) {
  const double r = MonthlyRateToStepFraction(so.r_occlude[isoilorder], dt);
  for (int j = 0; j < nlevdecomp; ++j)
    pf.secondp_to_occlp_vr(c, j) = ps.secondp_vr(c, j) > 0.0 ? ps.secondp_vr(c, j) * r / dt : 0.0;
}

/// A pool that is not positive keeps the rate it had (ELM does not set it).
// ELM: PhosphorusDynamicsMod :: PhosphorusBiochemMin (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusBiochemMinColumn(int c, int nlevdecomp, int npools, int isoilorder, const SoilorderConParams &so,
                                double dt, const ColElementState &ps, const CNStateColumn &cn,
                                const ColPhosphorusFlux &pf) {
  constexpr double r_bc = -5.0;  // ELM: PhosphorusBiochemMin parameter r_bc
  const double k = MonthlyRateToStepFraction(so.k_s1_biochem[isoilorder], dt);
  for (int l = 0; l < npools; ++l)
    for (int j = 0; j < nlevdecomp; ++j)
      if (ps.decomp_pools_vr(c, j, l) > 0.0)
        pf.biochem_pmin_ppools_vr(c, j, l) = ps.decomp_pools_vr(c, j, l) * k * cn.fpi_vr(c, j) *
                                             (1.0 - Kokkos::exp(r_bc * (1.0 - cn.fpi_p_vr(c, j)))) / dt;
  for (int j = 0; j < nlevdecomp; ++j) {
    double sum = 0.0;
    for (int l = 0; l < npools; ++l) sum = sum + pf.biochem_pmin_ppools_vr(c, j, l);
    pf.biochem_pmin_vr(c, j) = sum;
  }
}

/// use_vertsoilc: each layer leaches its own concentration, in proportion
/// to its share of the column's liquid water. col_pp%dz on a soil column is
/// dzsoi, which is dzsoi_decomp on the decomposing layers.
// ELM: PhosphorusDynamicsMod :: PhosphorusLeaching (one column)
KOKKOS_INLINE_FUNCTION
void PhosphorusLeachingColumn(int c, int nlevdecomp, int nlevbed, const Array1DReal &dz, const Array2DReal &h2osoi_liq,
                              double qflx_drain, double dt, const ColPhosphorusState &ps,
                              const ColPhosphorusFlux &pf) {
  double tot_water = 0.0;
  for (int j = 0; j < nlevbed; ++j) tot_water = tot_water + h2osoi_liq(c, j);
  for (int j = 0; j < nlevdecomp; ++j) {
    double disp_conc = 0.0;
    if (h2osoi_liq(c, j) > 0.0) disp_conc = (ps.solutionp_vr(c, j) * dz(j)) / h2osoi_liq(c, j);
    double l = disp_conc * qflx_drain * h2osoi_liq(c, j) / (tot_water * dz(j));
    l = Kokkos::fmin(l, ps.solutionp_vr(c, j) / dt);
    pf.sminp_leached_vr(c, j) = Kokkos::fmax(l, 0.0);
  }
}

}  // namespace KELM

#endif
