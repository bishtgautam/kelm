#ifndef KELM_SOIL_LITT_VERT_TRANSP_IMPL_H
#define KELM_SOIL_LITT_VERT_TRANSP_IMPL_H

/// @file SoilLittVertTranspImpl.h
/// Vertical transport of the decomposing pools by bio- and cryoturbation,
/// and the step's source/sink added to them (ELM SoilLittVertTranspMod),
/// kELM BGC plan B4 group (e). use_vertsoilc is .true.; no C13/C14.
///
/// Levels: kELM level j-1 is ELM level j; zisoi(j) is ELM zisoi(j). The
/// tridiagonal system has ELM's nodes 0..nlevdecomp+1, here 0..n+1.

#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// SoilLittVertTranspParamsInst and the module constants, read once.
// kELM-only: ELM SoilLittVertTranspMod :: SoilLittVertTranspParamsType and module variables
struct SoilLittVertTranspParams {
  double som_diffus = 0.0;                  // ELM: SoilLittVertTranspParamsInst%som_diffus [m2/s]
  double cryoturb_diffusion_k = 0.0;        // ELM: SoilLittVertTranspParamsInst%cryoturb_diffusion_k [m2/s]
  double max_altdepth_cryoturbation = 0.0;  // ELM: SoilLittVertTranspParamsInst%max_altdepth_cryoturbation [m]
  double som_adv_flux = 0.0;                // ELM: SoilLittVertTranspMod som_adv_flux [m/s]
  double max_depth_cryoturb = 3.0;          // ELM: SoilLittVertTranspMod max_depth_cryoturb [m]
};

/// Patankar's A function. ELM's (.)**5 is gfortran's integer power, x^4*x
/// with x^4 = (x^2)^2.
// ELM: SoilLittVertTranspMod :: aaa
KOKKOS_INLINE_FUNCTION
double SoilLittVertTranspAaa(double pe) {
  const double x = 1.0 - 0.1 * Kokkos::fabs(pe);
  const double x2 = x * x;
  return Kokkos::fmax(0.0, x2 * x2 * x);
}

// ELM: SoilLittVertTranspMod :: calc_diffus_advflux
KOKKOS_INLINE_FUNCTION
void CalcDiffusAdvflux(double spinup_term, int year, int spinup_state, double som_diffus_coef, double som_adv_coef,
                       double cnscalaravg_col, double &adv_fluxj, double &diffusj) {
  constexpr double eps = 1e-30;
  const bool use_scaling = (spinup_term > 1 && year >= 40 && spinup_state == 1);
  if (Kokkos::fabs(som_adv_coef) * spinup_term < eps) {
    adv_fluxj = eps;
  } else {
    adv_fluxj = som_adv_coef * spinup_term;
    if (use_scaling) adv_fluxj = adv_fluxj / cnscalaravg_col;
  }
  if (Kokkos::fabs(som_diffus_coef) * spinup_term < eps) {
    diffusj = eps;
  } else {
    diffusj = som_diffus_coef * spinup_term;
    if (use_scaling) diffusj = diffusj / cnscalaravg_col;
  }
}

/// The mixing coefficients of column c on ELM levels 1..n+1.
// ELM: SoilLittVertTranspMod :: SoilLittVertTransp (the som_diffus_coef / som_adv_coef loop)
KOKKOS_INLINE_FUNCTION
void SoilLittVertTranspCoefColumn(int c, const CNStateColumn &cn, const SoilLittVertTranspParams &sp, int n,
                                  double altmax, double altmax_lastyear, const Array1DReal &zisoi) {
  const double alt = Kokkos::fmax(altmax, altmax_lastyear);
  for (int j = 1; j <= n + 1; ++j) {
    if ((alt <= sp.max_altdepth_cryoturbation) && (alt > 0.0)) {
      if (zisoi(j) < alt) {
        cn.som_diffus_coef(c, j - 1) = sp.cryoturb_diffusion_k;
        cn.som_adv_coef(c, j - 1) = 0.0;
      } else {
        cn.som_diffus_coef(c, j - 1) =
            Kokkos::fmax(sp.cryoturb_diffusion_k * (1.0 - (zisoi(j) - alt) / (sp.max_depth_cryoturb - alt)), 0.0);
        cn.som_adv_coef(c, j - 1) = 0.0;
      }
    } else if (alt > 0.0) {
      cn.som_adv_coef(c, j - 1) = sp.som_adv_flux;
      cn.som_diffus_coef(c, j - 1) = sp.som_diffus;
    } else {
      cn.som_adv_coef(c, j - 1) = 0.0;
      cn.som_diffus_coef(c, j - 1) = 0.0;
    }
  }
}

/// Transport and source/sink of one element's decomposing pools in column
/// c: s holds decomp_pools_vr, f the sourcesink and transport tendency.
// ELM: SoilLittVertTranspMod :: SoilLittVertTransp (the body of its i_type loop)
KOKKOS_INLINE_FUNCTION
void SoilLittVertTranspColumn(int c, const ColElementState &s, const ColElementFlux &f, const CNStateColumn &cn,
                              const DecompCascadeCon &con, const double *spinup_factor, int spinup_state,
                              int year, int n, int npools, double dt, const Array1DReal &zsoi,
                              const Array1DReal &zisoi, const Array1DReal &dzsoi_decomp) {
  constexpr int NN = NLEVGRND + 2;
  double conc[NN], a[NN], b[NN], cc[NN], r[NN], gam[NN];
  // ELM-level accessors (1-based).
  auto z = [&](int j) { return zsoi(j - 1); };
  auto dz = [&](int j) { return dzsoi_decomp(j - 1); };
  for (int l = 0; l < npools; ++l) {
    if (con.is_cwd[l + 1]) continue;
    const double spinup_term = (spinup_state == 1) ? spinup_factor[l] : 1.0;
    auto mix = [&](int j, double &adv, double &dif) {
      CalcDiffusAdvflux(spinup_term, year, spinup_state, cn.som_diffus_coef(c, j - 1), cn.som_adv_coef(c, j - 1),
                        cn.scalaravg(c, j - 1), adv, dif);
    };
    conc[0] = 0.0;
    a[0] = 0.0;
    b[0] = 1.0;
    cc[0] = -1.0;
    r[0] = 0.0;
    conc[n + 1] = s.decomp_pools_vr(c, n, l);
    a[n + 1] = -1.0;
    b[n + 1] = 1.0;
    cc[n + 1] = 0.0;
    r[n + 1] = 0.0;
    for (int j = 1; j <= n; ++j) {
      double adv_j, dif_j, adv_jp1, dif_jp1;
      conc[j] = s.decomp_pools_vr(c, j - 1, l);
      mix(j, adv_j, dif_j);
      if (j == 1) {
        mix(j + 1, adv_jp1, dif_jp1);
        const double dz_nodep1 = z(j + 1) - z(j);
        const double d_m1_zm1 = 0.0;
        const double w_p1 = (z(j + 1) - zisoi(j)) / dz_nodep1;
        double d_p1;
        if (dif_jp1 > 0.0 && dif_j > 0.0) {
          d_p1 = 1.0 / ((1.0 - w_p1) / dif_j + w_p1 / dif_jp1);
        } else {
          d_p1 = 0.0;
        }
        const double d_p1_zp1 = d_p1 / dz_nodep1;
        const double pe_m1 = 0.0;
        const double pe_p1 = adv_jp1 / d_p1_zp1;
        const double a_p_0 = dz(j) / dt;
        a[j] = -(d_m1_zm1 * SoilLittVertTranspAaa(pe_m1) + Kokkos::fmax(adv_j, 0.0));
        cc[j] = -(d_p1_zp1 * SoilLittVertTranspAaa(pe_p1) + Kokkos::fmax(-adv_jp1, 0.0));
        b[j] = -a[j] - cc[j] + a_p_0;
        r[j] = f.decomp_pools_sourcesink(c, j - 1, l) * dz(j) / dt + (a_p_0 - adv_j) * conc[j];
      } else {
        double adv_jm1, dif_jm1;
        mix(j - 1, adv_jm1, dif_jm1);
        mix(j + 1, adv_jp1, dif_jp1);
        const double dz_node = z(j) - z(j - 1);
        const double w_m1 = (zisoi(j - 1) - z(j - 1)) / dz_node;
        double d_m1;
        if (dif_jm1 > 0.0 && dif_j > 0.0) {
          d_m1 = 1.0 / ((1.0 - w_m1) / dif_j + w_m1 / dif_jm1);
        } else {
          d_m1 = 0.0;
        }
        const double dz_nodep1 = z(j + 1) - z(j);
        const double w_p1 = (z(j + 1) - zisoi(j)) / dz_nodep1;
        double d_p1;
        if (dif_jp1 > 0.0 && dif_j > 0.0) {
          d_p1 = 1.0 / ((1.0 - w_p1) / dif_j + w_p1 / dif_jp1);
        } else {
          d_p1 = (1.0 - w_m1) * dif_j + w_p1 * dif_jp1;
        }
        const double d_m1_zm1 = d_m1 / dz_node;
        const double d_p1_zp1 = d_p1 / dz_nodep1;
        const double pe_m1 = adv_j / d_m1_zm1;
        const double pe_p1 = adv_jp1 / d_p1_zp1;
        const double a_p_0 = dz(j) / dt;
        a[j] = -(d_m1_zm1 * SoilLittVertTranspAaa(pe_m1) + Kokkos::fmax(adv_j, 0.0));
        cc[j] = -(d_p1_zp1 * SoilLittVertTranspAaa(pe_p1) + Kokkos::fmax(-adv_jp1, 0.0));
        b[j] = -a[j] - cc[j] + a_p_0;
        r[j] = f.decomp_pools_sourcesink(c, j - 1, l) * dz(j) / dt + a_p_0 * conc[j];
      }
    }
    for (int j = 1; j <= n; ++j)
      f.decomp_pools_transport_tendency(c, j - 1, l) = 0.0 - (conc[j] + f.decomp_pools_sourcesink(c, j - 1, l));
    // Tridiagonal solve.
    double bet = b[0];
    for (int j = 0; j <= n + 1; ++j) {
      if (j == 0) {
        conc[j] = r[j] / bet;
      } else {
        gam[j] = cc[j - 1] / bet;
        bet = b[j] - a[j] * gam[j];
        conc[j] = (r[j] - a[j] * conc[j - 1]) / bet;
      }
    }
    for (int j = n; j >= 1; --j) conc[j] = conc[j] - gam[j + 1] * conc[j + 1];
    for (int j = 1; j <= n; ++j)
      f.decomp_pools_transport_tendency(c, j - 1, l) = (f.decomp_pools_transport_tendency(c, j - 1, l) + conc[j]) / dt;
    for (int j = 1; j <= n; ++j) s.decomp_pools_vr(c, j - 1, l) = conc[j];
  }
  // CWD is not transported: the source/sink is added in place.
  for (int l = 0; l < npools; ++l) {
    if (!con.is_cwd[l + 1]) continue;
    for (int j = 0; j < n; ++j) s.decomp_pools_vr(c, j, l) = s.decomp_pools_vr(c, j, l) + f.decomp_pools_sourcesink(c, j, l);
  }
}

}  // namespace KELM

#endif
