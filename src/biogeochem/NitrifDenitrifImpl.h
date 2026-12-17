#ifndef KELM_NITRIF_DENITRIF_IMPL_H
#define KELM_NITRIF_DENITRIF_IMPL_H

/// @file NitrifDenitrifImpl.h
/// Potential nitrification and denitrification (ELM NitrifDenitrifMod ::
/// nitrif_denitrif), kELM BGC plan B4 group (c).
///
/// A scalar KOKKOS_INLINE_FUNCTION per soil column on ELM's own inputs,
/// graded by test_bgc_val (bgc_s2 -> bgc_s3). Configuration covered:
/// use_lch4 (the anaerobic fraction and diffusivity; the no-CH4 branch
/// sets both to 0 and is not ported), both anoxia_wtsat settings, and
/// no_frozen_nitrif_denitrif.
///
/// ELM writes several literals as default (single precision) reals; they
/// are kept as such here: 0.56, 0.45, 0.16 and 0.8 in the pH and N2:N2O
/// expressions.

#include <Kokkos_Core.hpp>

namespace KELM {

/// Parameters of nitrif_denitrif, read once.
struct NitrifDenitrifParams {
  double surface_tension_water;  // ELM: NitrifDenitrifParamsInst%surface_tension_water [J/m2]
  double rij_kro_a;              // ELM: NitrifDenitrifParamsInst%rij_kro_a
  double rij_kro_alpha;          // ELM: NitrifDenitrifParamsInst%rij_kro_alpha
  double rij_kro_beta;           // ELM: NitrifDenitrifParamsInst%rij_kro_beta
  double rij_kro_gamma;          // ELM: NitrifDenitrifParamsInst%rij_kro_gamma
  double rij_kro_delta;          // ELM: NitrifDenitrifParamsInst%rij_kro_delta
  double organic_max;            // ELM: ParamsShareInst%organic_max [kg/m3]
  bool anoxia_wtsat;             // ELM: SharedParamsMod anoxia_wtsat
  bool no_frozen_nitrif_denitrif;  // ELM: NitrifDenitrifMod no_frozen_nitrif_denitrif (namelist, default .false.)
};

// ELM: elm_varcon d_con_g(2,:) and d_con_w(2,:), the O2 diffusion constants
constexpr double NITRIF_D_CON_G_O2_1 = 0.1759, NITRIF_D_CON_G_O2_2 = 0.00117;
constexpr double NITRIF_D_CON_W_O2_1 = 1.172, NITRIF_D_CON_W_O2_2 = 0.03443,
                 NITRIF_D_CON_W_O2_3 = 0.0005048;
constexpr double NITRIF_GRAV = 9.80616;                  // ELM: elm_varcon grav (SHR_CONST_G)
constexpr double NITRIF_RPI = 3.14159265358979323846;    // ELM: elm_varcon rpi (SHR_CONST_PI)
constexpr double NITRIF_SECSPDAY = 86400.0;              // ELM: elm_varcon secspday
constexpr double NITRIF_TKFRZ = 273.15;                  // ELM: shr_const_mod SHR_CONST_TKFRZ
constexpr double NITRIF_SPVAL = 1.0e36;                  // ELM: elm_varcon spval

/// Inputs of one soil column on its nlevdecomp layers (0-based, ELM soil
/// layer j+1); finundated is the column's.
struct NitrifDenitrifIn {
  const double *watsat, *bd, *watfc, *bsw, *cellorg, *sucsat, *soilpsi;  // ELM: soilstate_vars%*_col
  const double *h2osoi_vol, *h2osoi_liq;  // ELM: col_ws%h2osoi_vol, h2osoi_liq (soil layers)
  const double *t_soisno;                 // ELM: col_es%t_soisno (soil layers)
  const double *dz;                       // ELM: col_pp%dz (soil layers)
  const double *o2_decomp_depth_unsat, *conc_o2_unsat;  // ELM: ch4_vars%*_col
  const double *o2_decomp_depth_sat, *conc_o2_sat;      // ELM: ch4_vars%*_col
  const double *phr_vr, *w_scalar, *t_scalar;           // ELM: col_cf%phr_vr, w_scalar, t_scalar
  const double *smin_nh4_vr, *smin_no3_vr;              // ELM: col_ns%smin_nh4_vr, smin_no3_vr
  double finundated;                                    // ELM: ch4_vars%finundated_col
};

/// Outputs of one soil column (layer arrays, ELM col_nf members).
struct NitrifDenitrifOut {
  double *r_psi, *anaerobic_frac, *smin_no3_massdens_vr, *k_nitr_t_vr, *k_nitr_ph_vr,
      *k_nitr_h2o_vr, *k_nitr_vr, *wfps_vr, *fmax_denit_carbonsubstrate_vr,
      *fmax_denit_nitrate_vr, *f_denit_base_vr, *diffus, *ratio_k1, *ratio_no3_co2,
      *soil_co2_prod, *fr_WFPS, *soil_bulkdensity, *pot_f_nit_vr, *pot_f_denit_vr,
      *n2_n2o_ratio_denit_vr;
};

// ELM: NitrifDenitrifMod :: nitrif_denitrif
KOKKOS_INLINE_FUNCTION
void NitrifDenitrifColumn(const NitrifDenitrifParams &p, int nlevdecomp,
                          const NitrifDenitrifIn &in, const NitrifDenitrifOut &o) {
  constexpr double rho_w = 1.e3;               // ELM: local rho_w [kg/m3]
  constexpr double smallparameter = 1.E-20;    // ELM: local smallparameter
  const double k_nitr_max = 0.1 / NITRIF_SECSPDAY;  // ELM: local k_nitr_max [1/s]
  const double pH = 6.5;                       // ELM: local pH, the same placeholder on every soil
  const double r_max = 2 * p.surface_tension_water / (rho_w * NITRIF_GRAV * 0.1);
  for (int j = 0; j < nlevdecomp; ++j) {
    const double watsat = in.watsat[j], watfc = in.watfc[j], t = in.t_soisno[j];
    const double f_a = 1.0 - watfc / watsat;
    const double eps = watsat - watfc;  // air-filled fraction of total soil volume
    double om_frac;
    if (p.organic_max > 0.0) om_frac = Kokkos::fmin(in.cellorg[j] / p.organic_max, 1.0);
    else om_frac = 1.0;
    o.diffus[j] = (NITRIF_D_CON_G_O2_1 + NITRIF_D_CON_G_O2_2 * t) * 1.e-4 *
                  (om_frac * Kokkos::pow(f_a, 10.0 / 3.0) / (watsat * watsat) +
                   (1.0 - om_frac) * (eps * eps) * Kokkos::pow(f_a, 3.0 / in.bsw[j]));
    const double r_min = 2 * p.surface_tension_water / (rho_w * NITRIF_GRAV * Kokkos::fabs(in.soilpsi[j]));
    o.r_psi[j] = Kokkos::sqrt(r_min * r_max);
    const double ratio_diffusivity_water_gas =
        (NITRIF_D_CON_G_O2_1 + NITRIF_D_CON_G_O2_2 * t) * 1.e-4 /
        ((NITRIF_D_CON_W_O2_1 + NITRIF_D_CON_W_O2_2 * t + NITRIF_D_CON_W_O2_3 * (t * t)) * 1.e-9);
    if (in.o2_decomp_depth_unsat[j] != NITRIF_SPVAL && in.conc_o2_unsat[j] != NITRIF_SPVAL &&
        in.o2_decomp_depth_unsat[j] > smallparameter) {
      o.anaerobic_frac[j] =
          Kokkos::exp(-p.rij_kro_a * Kokkos::pow(o.r_psi[j], -p.rij_kro_alpha) *
                      Kokkos::pow(in.o2_decomp_depth_unsat[j], -p.rij_kro_beta) *
                      Kokkos::pow(in.conc_o2_unsat[j], p.rij_kro_gamma) *
                      Kokkos::pow(in.h2osoi_vol[j] + ratio_diffusivity_water_gas * watsat, p.rij_kro_delta));
    } else {
      o.anaerobic_frac[j] = 0.0;
    }
    if (p.anoxia_wtsat) {
      const double r_min_sat = 2.0 * p.surface_tension_water /
                               (rho_w * NITRIF_GRAV * Kokkos::fabs(NITRIF_GRAV * 1.e-6 * in.sucsat[j]));
      const double r_psi_sat = Kokkos::sqrt(r_min_sat * r_max);
      double anaerobic_frac_sat;
      if (in.o2_decomp_depth_sat[j] != NITRIF_SPVAL && in.conc_o2_sat[j] != NITRIF_SPVAL &&
          in.o2_decomp_depth_sat[j] > smallparameter) {
        anaerobic_frac_sat =
            Kokkos::exp(-p.rij_kro_a * Kokkos::pow(r_psi_sat, -p.rij_kro_alpha) *
                        Kokkos::pow(in.o2_decomp_depth_sat[j], -p.rij_kro_beta) *
                        Kokkos::pow(in.conc_o2_sat[j], p.rij_kro_gamma) *
                        Kokkos::pow(watsat + ratio_diffusivity_water_gas * watsat, p.rij_kro_delta));
      } else {
        anaerobic_frac_sat = 0.0;
      }
      o.anaerobic_frac[j] = (1.0 - in.finundated) * o.anaerobic_frac[j] + in.finundated * anaerobic_frac_sat;
    }
    o.k_nitr_t_vr[j] = Kokkos::fmin(in.t_scalar[j], 1.0);
    o.k_nitr_ph_vr[j] = static_cast<double>(0.56f) +
                        Kokkos::atan(NITRIF_RPI * static_cast<double>(0.45f) * (-5.0 + pH)) / NITRIF_RPI;
    o.k_nitr_h2o_vr[j] = in.w_scalar[j];
    o.k_nitr_vr[j] = k_nitr_max * o.k_nitr_t_vr[j] * o.k_nitr_h2o_vr[j] * o.k_nitr_ph_vr[j];
    o.pot_f_nit_vr[j] = Kokkos::fmax(in.smin_nh4_vr[j] * o.k_nitr_vr[j], 0.0);
    o.pot_f_nit_vr[j] = o.pot_f_nit_vr[j] * (1.0 - o.anaerobic_frac[j]);
    if (t <= NITRIF_TKFRZ && p.no_frozen_nitrif_denitrif) o.pot_f_nit_vr[j] = 0.0;
    const double soil_hr_vr = in.phr_vr[j];
    o.soil_bulkdensity[j] = in.bd[j] + in.h2osoi_liq[j] / in.dz[j];
    const double g_per_m3__to__ug_per_gsoil = 1.e3 / o.soil_bulkdensity[j];
    const double g_per_m3_sec__to__ug_per_gsoil_day = g_per_m3__to__ug_per_gsoil * NITRIF_SECSPDAY;
    o.smin_no3_massdens_vr[j] = Kokkos::fmax(in.smin_no3_vr[j], 0.0) * g_per_m3__to__ug_per_gsoil;
    o.soil_co2_prod[j] = (soil_hr_vr * (g_per_m3_sec__to__ug_per_gsoil_day));
    o.fmax_denit_carbonsubstrate_vr[j] =
        (0.1 * Kokkos::pow(o.soil_co2_prod[j], 1.3)) / g_per_m3_sec__to__ug_per_gsoil_day;
    o.fmax_denit_nitrate_vr[j] =
        (1.15 * Kokkos::pow(o.smin_no3_massdens_vr[j], 0.57)) / g_per_m3_sec__to__ug_per_gsoil_day;
    o.f_denit_base_vr[j] =
        Kokkos::fmax(Kokkos::fmin(o.fmax_denit_carbonsubstrate_vr[j], o.fmax_denit_nitrate_vr[j]), 0.0);
    if (t <= NITRIF_TKFRZ && p.no_frozen_nitrif_denitrif) o.f_denit_base_vr[j] = 0.0;
    o.pot_f_denit_vr[j] = o.f_denit_base_vr[j] * o.anaerobic_frac[j];
    o.ratio_k1[j] = Kokkos::fmax(1.7, 38.4 - 350.0 * o.diffus[j]);
    if (o.soil_co2_prod[j] > 0) o.ratio_no3_co2[j] = o.smin_no3_massdens_vr[j] / o.soil_co2_prod[j];
    else o.ratio_no3_co2[j] = 100.0;
    o.wfps_vr[j] = Kokkos::fmax(Kokkos::fmin(in.h2osoi_vol[j] / watsat, 1.0), 0.0) * 100.0;
    o.fr_WFPS[j] = Kokkos::fmax(0.1, 0.015 * o.wfps_vr[j] - 0.32);
    if (p.anoxia_wtsat) o.fr_WFPS[j] = o.fr_WFPS[j] * (1.0 - in.finundated) + in.finundated * 1.18;
    o.n2_n2o_ratio_denit_vr[j] =
        Kokkos::fmax(static_cast<double>(0.16f) * o.ratio_k1[j],
                     o.ratio_k1[j] * Kokkos::exp(-static_cast<double>(0.8f) * o.ratio_no3_co2[j])) *
        o.fr_WFPS[j];
  }
}

}  // namespace KELM

#endif  // KELM_NITRIF_DENITRIF_IMPL_H
