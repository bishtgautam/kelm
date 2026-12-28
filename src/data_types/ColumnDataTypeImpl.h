#ifndef KELM_COLUMN_DATA_TYPE_IMPL_H
#define KELM_COLUMN_DATA_TYPE_IMPL_H

/// @file ColumnDataTypeImpl.h
/// Summary routines of ELM's ColumnDataType that BGC calls mid-step,
/// kELM BGC plan B4 groups (g) and (h).

#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Litter and soil respiration totals. Under CTC, pools 1-3 are litter, 4 is
/// CWD and 5-8 are soil (ELM pool numbers, as cascade_donor_pool holds them).
// ELM: ColumnDataType :: col_cf_summary_for_ch4 (one column)
KOKKOS_INLINE_FUNCTION
void ColCfSummaryForCh4Column(int c, int nlevdecomp, int ntrans, const DecompCascadeCon &con,
                              const Array1DReal &dzsoi_decomp, const ColCarbonFlux &cf) {
  cf.somhr(c) = 0.0;
  cf.lithr(c) = 0.0;
  for (int k = 0; k < ntrans; ++k) cf.decomp_cascade_hr(c, k) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) cf.hr_vr(c, j) = 0.0;
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      cf.decomp_cascade_hr(c, k) = cf.decomp_cascade_hr(c, k) + cf.decomp_cascade_hr_vr(c, j, k) * dzsoi_decomp(j);
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k];
    if (d <= 3 || con.is_cwd[d]) cf.lithr(c) = cf.lithr(c) + cf.decomp_cascade_hr(c, k);
  }
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k];
    if (d >= 5) cf.somhr(c) = cf.somhr(c) + cf.decomp_cascade_hr(c, k);
  }
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j) cf.hr_vr(c, j) = cf.hr_vr(c, j) + cf.decomp_cascade_hr_vr(c, j, k);
}

namespace col_summary {
// ELM pool numbers (1-based, as DecompCascadeCon holds them) under CTC.
KOKKOS_INLINE_FUNCTION bool IsLitter(int pool) { return pool >= 1 && pool <= 3; }  // ELM: decomp_cascade_con%is_litter
KOKKOS_INLINE_FUNCTION bool IsCwd(int pool) { return pool == 4; }  // ELM: decomp_cascade_con%is_cwd
KOKKOS_INLINE_FUNCTION bool IsSoil(int pool) { return pool >= 5; }  // ELM: decomp_cascade_con%is_soil
}  // namespace col_summary

/// The vertical integrals ELM's col_cs/col_ns/col_ps_Summary share: the
/// decomposing pools (whole column and top metre), litter, SOM and CWD
/// totals, and the truncation sink. zisoi(j) is ELM's zisoi(j).
// kELM-only: the loops ELM repeats in col_cs_Summary, col_ns_Summary, col_ps_Summary
KOKKOS_INLINE_FUNCTION
void ColElementStateSummary(int c, int nlevdecomp, int npools, const Array1DReal &dz, const Array1DReal &zisoi,
                            const ColElementState &s) {
  using namespace col_summary;
  for (int l = 0; l < npools; ++l) {
    s.decomp_pools(c, l) = 0.0;
    for (int j = 0; j < nlevdecomp; ++j) s.decomp_pools(c, l) = s.decomp_pools(c, l) + s.decomp_pools_vr(c, j, l) * dz(j);
  }
  if (nlevdecomp > 1) {
    const double maxdepth = 1.0;
    for (int l = 0; l < npools; ++l) {
      s.decomp_pools_1m(c, l) = 0.0;
      for (int j = 0; j < nlevdecomp; ++j) {
        if (zisoi(j + 1) <= maxdepth)
          s.decomp_pools_1m(c, l) = s.decomp_pools_1m(c, l) + s.decomp_pools_vr(c, j, l) * dz(j);
        else if (zisoi(j) < maxdepth)
          s.decomp_pools_1m(c, l) = s.decomp_pools_1m(c, l) + s.decomp_pools_vr(c, j, l) * (maxdepth - zisoi(j));
      }
    }
    s.totlit_1m(c) = 0.0;
    for (int l = 0; l < npools; ++l)
      if (IsLitter(l + 1)) s.totlit_1m(c) = s.totlit_1m(c) + s.decomp_pools_1m(c, l);
    s.totsom_1m(c) = 0.0;
    for (int l = 0; l < npools; ++l)
      if (IsSoil(l + 1)) s.totsom_1m(c) = s.totsom_1m(c) + s.decomp_pools_1m(c, l);
  }
  s.totlit(c) = 0.0;
  for (int l = 0; l < npools; ++l)
    if (IsLitter(l + 1)) s.totlit(c) = s.totlit(c) + s.decomp_pools(c, l);
  s.totsom(c) = 0.0;
  for (int l = 0; l < npools; ++l)
    if (IsSoil(l + 1)) s.totsom(c) = s.totsom(c) + s.decomp_pools(c, l);
  s.cwd(c) = 0.0;
  for (int l = 0; l < npools; ++l)
    if (IsCwd(l + 1)) s.cwd(c) = s.cwd(c) + s.decomp_pools(c, l);
  s.trunc(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) s.trunc(c) = s.trunc(c) + s.trunc_vr(c, j) * dz(j);
}

/// No crop (cropseedc_deficit is not added); seedc is 0 without dynamic
/// land use and is left out.
// ELM: ColumnDataType :: col_cs_Summary (one column)
KOKKOS_INLINE_FUNCTION
void ColCsSummaryColumn(int c, int nlevdecomp, int npools, const Array1DReal &dz, const Array1DReal &zisoi,
                        const ColCarbonState &cs,
                        bool use_crop = false, double cropseed_deficit = 0.0) {
  const ColElementState &s = cs.base;
  ColElementStateSummary(c, nlevdecomp, npools, dz, zisoi, s);
  const double totprodc = s.prod10(c) + s.prod100(c) + s.prod1(c);
  s.totecosys(c) = s.cwd(c) + s.totlit(c) + s.totsom(c) + totprodc + s.totveg(c);
  s.totcol(c) = s.totpft(c) + s.cwd(c) + s.totlit(c) + s.totsom(c) + totprodc + s.trunc(c);
  if (use_crop) s.totcol(c) = s.totcol(c) + cropseed_deficit;
  cs.totabgc(c) = totprodc + s.trunc(c) + s.totpft(c);
}

/// No crop, no PFLOTRAN; seedn and fan_totn are 0 and left out.
// ELM: ColumnDataType :: col_ns_Summary (one column)
KOKKOS_INLINE_FUNCTION
void ColNsSummaryColumn(int c, int nlevdecomp, int npools, const Array1DReal &dz, const Array1DReal &zisoi,
                        const ColNitrogenState &ns,
                        bool use_crop = false, double cropseed_deficit = 0.0) {
  const ColElementState &s = ns.base;
  ns.smin_no3(c) = 0.0;
  ns.smin_nh4(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    ns.smin_no3(c) = ns.smin_no3(c) + ns.smin_no3_vr(c, j) * dz(j);
    ns.smin_nh4(c) = ns.smin_nh4(c) + ns.smin_nh4_vr(c, j) * dz(j);
  }
  ColElementStateSummary(c, nlevdecomp, npools, dz, zisoi, s);
  ns.sminn(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) ns.sminn(c) = ns.sminn(c) + ns.sminn_vr(c, j) * dz(j);
  const double totprodn = s.prod1(c) + s.prod10(c) + s.prod100(c);
  s.totecosys(c) = s.cwd(c) + s.totlit(c) + s.totsom(c) + ns.sminn(c) + totprodn + s.totveg(c);
  s.totcol(c) = s.totpft(c) + s.cwd(c) + s.totlit(c) + s.totsom(c) + ns.sminn(c) + totprodn + s.trunc(c) +
                ns.plant_n_buffer(c);
  if (use_crop) s.totcol(c) = s.totcol(c) + cropseed_deficit;
  ns.totabgn(c) = s.totpft(c) + totprodn + s.trunc(c) + ns.plant_n_buffer(c);
  ns.totblgn(c) = s.cwd(c) + s.totlit(c) + s.totsom(c) + ns.sminn(c);
}

/// No crop.
// ELM: ColumnDataType :: col_ps_Summary (one column)
KOKKOS_INLINE_FUNCTION
void ColPsSummaryColumn(int c, int nlevdecomp, int npools, const Array1DReal &dz, const Array1DReal &zisoi,
                        const ColPhosphorusState &ps,
                        bool use_crop = false, double cropseed_deficit = 0.0) {
  const ColElementState &s = ps.base;
  ps.solutionp(c) = 0.0;
  ps.labilep(c) = 0.0;
  ps.secondp(c) = 0.0;
  ps.occlp(c) = 0.0;
  ps.primp(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    ps.solutionp(c) = ps.solutionp(c) + ps.solutionp_vr(c, j) * dz(j);
    ps.labilep(c) = ps.labilep(c) + ps.labilep_vr(c, j) * dz(j);
    ps.secondp(c) = ps.secondp(c) + ps.secondp_vr(c, j) * dz(j);
    ps.occlp(c) = ps.occlp(c) + ps.occlp_vr(c, j) * dz(j);
    ps.primp(c) = ps.primp(c) + ps.primp_vr(c, j) * dz(j);
  }
  ColElementStateSummary(c, nlevdecomp, npools, dz, zisoi, s);
  ps.sminp(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) ps.sminp_vr(c, j) = ps.solutionp_vr(c, j) + ps.labilep_vr(c, j) + ps.secondp_vr(c, j);
  for (int j = 0; j < nlevdecomp; ++j) ps.sminp(c) = ps.sminp(c) + ps.sminp_vr(c, j) * dz(j);
  const double totprodp = s.prod1(c) + s.prod10(c) + s.prod100(c);
  s.totecosys(c) = s.cwd(c) + s.totlit(c) + s.totsom(c) + ps.solutionp(c) + ps.labilep(c) + ps.secondp(c) +
                   ps.primp(c) + ps.occlp(c) + totprodp + s.totveg(c);
  s.totcol(c) = s.totpft(c) + s.cwd(c) + s.totlit(c) + s.totsom(c) + totprodp + ps.solutionp(c) + ps.labilep(c) +
                ps.secondp(c) + s.trunc(c);
  if (use_crop) s.totcol(c) = s.totcol(c) + cropseed_deficit;
}

/// The flux totals ELM's col_cf/col_nf/col_pf_Summary share. ELM adds the
/// cascade and burned-pool integrals onto whatever the arrays hold (CNZero
/// zeroes them at the top of the step).
// kELM-only: the loops ELM repeats in col_cf_Summary, col_nf_Summary, col_pf_Summary
KOKKOS_INLINE_FUNCTION
void ColElementFluxSummary(int c, int nlevdecomp, int npools, int ntrans, const Array1DReal &dz,
                           const ColElementFlux &f) {
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      f.decomp_cascade_transfer(c, k) = f.decomp_cascade_transfer(c, k) + f.decomp_cascade_transfer_vr(c, j, k) * dz(j);
  for (int l = 0; l < npools; ++l)
    for (int j = 0; j < nlevdecomp; ++j)
      f.m_decomp_pools_to_fire(c, l) = f.m_decomp_pools_to_fire(c, l) + f.m_decomp_pools_to_fire_vr(c, j, l) * dz(j);
  f.fire_loss(c) = f.fire_loss_p2c(c);
  for (int l = 0; l < npools; ++l) f.fire_loss(c) = f.fire_loss(c) + f.m_decomp_pools_to_fire(c, l);
  f.dwt_loss(c) = f.dwt_conv_flux(c);
  f.product_loss(c) = f.prod10_loss(c) + f.prod100_loss(c) + f.prod1_loss(c);
  f.plant_to_litter_flux(c) = 0.0;
  f.plant_to_cwd_flux(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    f.plant_to_litter_flux(c) = f.plant_to_litter_flux(c) + f.phenology_to_litr_met(c, j) * dz(j) +
                                f.phenology_to_litr_cel(c, j) * dz(j) + f.phenology_to_litr_lig(c, j) * dz(j) +
                                f.gap_mortality_to_litr_met(c, j) * dz(j) + f.gap_mortality_to_litr_cel(c, j) * dz(j) +
                                f.gap_mortality_to_litr_lig(c, j) * dz(j) + f.m_to_litr_met_fire(c, j) * dz(j) +
                                f.m_to_litr_cel_fire(c, j) * dz(j) + f.m_to_litr_lig_fire(c, j) * dz(j);
    f.plant_to_cwd_flux(c) =
        f.plant_to_cwd_flux(c) + f.gap_mortality_to_cwd(c, j) * dz(j) + f.fire_mortality_to_cwd(c, j) * dz(j);
  }
}

/// The transport tendency integrated over the non-CWD pools (N and P).
// kELM-only: the leaching loop of col_nf_Summary and col_pf_Summary
KOKKOS_INLINE_FUNCTION
void ColDecompPoolsLeached(int c, int nlevdecomp, int npools, const Array1DReal &dz, const ColElementFlux &f) {
  for (int l = 0; l < npools; ++l) {
    f.decomp_pools_leached(c, l) = 0.0;
    if (!col_summary::IsCwd(l + 1))
      for (int j = 0; j < nlevdecomp; ++j)
        f.decomp_pools_leached(c, l) = f.decomp_pools_leached(c, l) + f.decomp_pools_transport_tendency(c, j, l) * dz(j);
    f.som_leached(c) = f.som_leached(c) + f.decomp_pools_leached(c, l);
  }
}

/// Bulk carbon; no erosion, no BeTR, no PFLOTRAN. hrv_xsmrpool_to_atm is 0
/// without harvest. Runs after col_cf_summary_for_ch4,
/// whose lithr and somhr give hr before it recomputes them.
// ELM: ColumnDataType :: col_cf_Summary (one column, isotope 'bulk')
KOKKOS_INLINE_FUNCTION
void ColCfSummaryColumn(int c, int nlevdecomp, int npools, int ntrans, const DecompCascadeCon &con,
                        const Array1DReal &dz, double nfix_timeconst, double dt, const ColCarbonFlux &cf) {
  using namespace col_summary;
  const ColElementFlux &f = cf.base;
  if (nfix_timeconst > 0.0 && nfix_timeconst < 500.0) {
    const double nfixlags = nfix_timeconst * SECSPDAY;
    if (cf.lag_npp(c) != SPVAL)
      cf.lag_npp(c) = cf.lag_npp(c) * Kokkos::exp(-dt / nfixlags) + cf.npp(c) * (1.0 - Kokkos::exp(-dt / nfixlags));
    else
      cf.lag_npp(c) = cf.npp(c);
  }
  cf.cwdc_loss(c) = 0.0;
  f.som_leached(c) = 0.0;
  f.som_erode(c) = 0.0;
  f.som_deposit(c) = 0.0;
  f.som_yield(c) = 0.0;
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      f.decomp_cascade_transfer(c, k) = f.decomp_cascade_transfer(c, k) + f.decomp_cascade_transfer_vr(c, j, k) * dz(j);
  cf.hr(c) = cf.lithr(c) + cf.somhr(c);
  ColCfSummaryForCh4Column(c, nlevdecomp, ntrans, con, dz, cf);
  cf.sr(c) = cf.rr(c) + cf.hr(c);
  cf.er(c) = cf.ar(c) + cf.hr(c);
  cf.litfire(c) = 0.0;
  f.product_loss(c) = f.prod10_loss(c) + f.prod100_loss(c) + f.prod1_loss(c);
  cf.somfire(c) = 0.0;
  cf.totfire(c) = cf.litfire(c) + cf.somfire(c) + cf.vegfire(c);
  for (int l = 0; l < npools; ++l)
    for (int j = 0; j < nlevdecomp; ++j)
      f.m_decomp_pools_to_fire(c, l) = f.m_decomp_pools_to_fire(c, l) + f.m_decomp_pools_to_fire_vr(c, j, l) * dz(j);
  f.fire_loss(c) = f.fire_loss_p2c(c);
  for (int l = 0; l < npools; ++l) f.fire_loss(c) = f.fire_loss(c) + f.m_decomp_pools_to_fire(c, l);
  f.dwt_loss(c) = f.dwt_conv_flux(c);
  cf.nep(c) = cf.gpp(c) - cf.er(c);
  cf.nbp(c) = cf.nep(c) - f.fire_loss(c) - f.dwt_loss(c) - f.product_loss(c);
  cf.nee(c) = -cf.nep(c) + f.fire_loss(c) + f.dwt_loss(c) + f.product_loss(c) + cf.hrv_xsmrpool_to_atm(c);
  cf.landuseflux(c) = f.dwt_loss(c) + f.product_loss(c);
  cf.landuptake(c) = cf.nee(c) - cf.landuseflux(c);
  cf.cwdc_hr(c) = 0.0;
  for (int l = 0; l < npools; ++l)
    if (IsCwd(l + 1)) cf.cwdc_loss(c) = cf.cwdc_loss(c) + f.m_decomp_pools_to_fire(c, l);
  for (int k = 0; k < ntrans; ++k)
    if (IsCwd(con.cascade_donor_pool[k])) cf.cwdc_loss(c) = cf.cwdc_loss(c) + f.decomp_cascade_transfer(c, k);
  cf.litterc_loss(c) = cf.lithr(c);
  for (int l = 0; l < npools; ++l)
    if (IsLitter(l + 1)) cf.litterc_loss(c) = cf.litterc_loss(c) + f.m_decomp_pools_to_fire(c, l);
  for (int k = 0; k < ntrans; ++k)
    if (IsLitter(con.cascade_donor_pool[k])) cf.litterc_loss(c) = cf.litterc_loss(c) + f.decomp_cascade_transfer(c, k);
  f.plant_to_litter_flux(c) = 0.0;
  f.plant_to_cwd_flux(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    f.plant_to_litter_flux(c) = f.plant_to_litter_flux(c) + f.phenology_to_litr_met(c, j) * dz(j) +
                                f.phenology_to_litr_cel(c, j) * dz(j) + f.phenology_to_litr_lig(c, j) * dz(j) +
                                f.gap_mortality_to_litr_met(c, j) * dz(j) + f.gap_mortality_to_litr_cel(c, j) * dz(j) +
                                f.gap_mortality_to_litr_lig(c, j) * dz(j) + f.m_to_litr_met_fire(c, j) * dz(j) +
                                f.m_to_litr_cel_fire(c, j) * dz(j) + f.m_to_litr_lig_fire(c, j) * dz(j);
    f.plant_to_cwd_flux(c) =
        f.plant_to_cwd_flux(c) + f.gap_mortality_to_cwd(c, j) * dz(j) + f.fire_mortality_to_cwd(c, j) * dz(j);
  }
}

/// No erosion, no PFLOTRAN, no FATES. The sminn_input diagnostics are not
/// carried. ELM adds the nitrification and leaching integrals onto whatever
/// the arrays hold (CNZero zeroes them at the top of the step).
// ELM: ColumnDataType :: col_nf_Summary (one column)
KOKKOS_INLINE_FUNCTION
void ColNfSummaryColumn(int c, int nlevdecomp, int npools, int ntrans, const Array1DReal &dz,
                        const ColNitrogenFlux &nf) {
  const ColElementFlux &f = nf.base;
  const ColNutrientFlux &u = nf.nutrient;
  nf.denit(c) = 0.0;
  u.supplement_to_smin(c) = 0.0;
  f.som_leached(c) = 0.0;
  f.som_erode(c) = 0.0;
  f.som_deposit(c) = 0.0;
  f.som_yield(c) = 0.0;
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      u.decomp_cascade_smin_flux(c, k) = u.decomp_cascade_smin_flux(c, k) + u.decomp_cascade_smin_flux_vr(c, j, k) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j) {
    nf.f_nit(c) = nf.f_nit(c) + nf.f_nit_vr(c, j) * dz(j);
    nf.f_denit(c) = nf.f_denit(c) + nf.f_denit_vr(c, j) * dz(j);
    nf.pot_f_nit(c) = nf.pot_f_nit(c) + nf.pot_f_nit_vr(c, j) * dz(j);
    nf.pot_f_denit(c) = nf.pot_f_denit(c) + nf.pot_f_denit_vr(c, j) * dz(j);
    nf.f_n2o_nit(c) = nf.f_n2o_nit(c) + nf.f_n2o_nit_vr(c, j) * dz(j);
    nf.f_n2o_denit(c) = nf.f_n2o_denit(c) + nf.f_n2o_denit_vr(c, j) * dz(j);
    nf.smin_no3_leached(c) = nf.smin_no3_leached(c) + nf.smin_no3_leached_vr(c, j) * dz(j);
    nf.smin_no3_runoff(c) = nf.smin_no3_runoff(c) + nf.smin_no3_runoff_vr(c, j) * dz(j);
  }
  nf.denit(c) = nf.f_denit(c);
  ColElementFluxSummary(c, nlevdecomp, npools, ntrans, dz, f);
  for (int j = 0; j < nlevdecomp; ++j) u.supplement_to_smin(c) = u.supplement_to_smin(c) + u.supplement_to_smin_vr(c, j) * dz(j);
  ColDecompPoolsLeached(c, nlevdecomp, npools, dz, f);
  nf.smin_no3_to_plant(c) = 0.0;
  nf.smin_nh4_to_plant(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    nf.smin_no3_to_plant(c) = nf.smin_no3_to_plant(c) + nf.smin_no3_to_plant_vr(c, j) * dz(j);
    nf.smin_nh4_to_plant(c) = nf.smin_nh4_to_plant(c) + nf.smin_nh4_to_plant_vr(c, j) * dz(j);
  }
}

/// No erosion, no PFLOTRAN, no FATES, use_elm_interface .false. (no
/// SummaryInt). ELM adds the transform and leaching integrals onto whatever
/// the arrays hold (CNZero zeroes them at the top of the step).
// ELM: ColumnDataType :: col_pf_Summary (one column)
KOKKOS_INLINE_FUNCTION
void ColPfSummaryColumn(int c, int nlevdecomp, int npools, int ntrans, const Array1DReal &dz,
                        const ColPhosphorusFlux &pf) {
  const ColElementFlux &f = pf.base;
  const ColNutrientFlux &u = pf.nutrient;
  u.supplement_to_smin(c) = 0.0;
  f.som_leached(c) = 0.0;
  f.som_erode(c) = 0.0;
  f.som_deposit(c) = 0.0;
  f.som_yield(c) = 0.0;
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      u.decomp_cascade_smin_flux(c, k) = u.decomp_cascade_smin_flux(c, k) + u.decomp_cascade_smin_flux_vr(c, j, k) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j) pf.primp_to_labilep(c) = pf.primp_to_labilep(c) + pf.primp_to_labilep_vr(c, j) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j)
    pf.labilep_to_secondp(c) = pf.labilep_to_secondp(c) + pf.labilep_to_secondp_vr(c, j) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j)
    pf.secondp_to_labilep(c) = pf.secondp_to_labilep(c) + pf.secondp_to_labilep_vr(c, j) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j) pf.secondp_to_occlp(c) = pf.secondp_to_occlp(c) + pf.secondp_to_occlp_vr(c, j) * dz(j);
  for (int j = 0; j < nlevdecomp; ++j) pf.sminp_leached(c) = pf.sminp_leached(c) + pf.sminp_leached_vr(c, j) * dz(j);
  ColElementFluxSummary(c, nlevdecomp, npools, ntrans, dz, f);
  for (int j = 0; j < nlevdecomp; ++j) u.supplement_to_smin(c) = u.supplement_to_smin(c) + u.supplement_to_smin_vr(c, j) * dz(j);
  ColDecompPoolsLeached(c, nlevdecomp, npools, dz, f);
  pf.biochem_pmin(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) pf.biochem_pmin(c) = pf.biochem_pmin(c) + pf.biochem_pmin_vr(c, j) * dz(j);
  pf.adsorb_to_labilep(c) = 0.0;
  pf.desorb_to_solutionp(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    pf.adsorb_to_labilep(c) = pf.adsorb_to_labilep(c) + pf.adsorb_to_labilep_vr(c, j) * dz(j);
    pf.desorb_to_solutionp(c) = pf.desorb_to_solutionp(c) + pf.desorb_to_solutionp_vr(c, j) * dz(j);
  }
  u.actual_immob(c) = 0.0;
  pf.smin_p_to_plant(c) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    u.actual_immob(c) = u.actual_immob(c) + u.actual_immob_vr(c, j) * dz(j);
    pf.smin_p_to_plant(c) = pf.smin_p_to_plant(c) + u.smin_to_plant_vr(c, j) * dz(j);
  }
}

}  // namespace KELM

#endif
