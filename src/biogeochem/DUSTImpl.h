#ifndef KELM_DUST_IMPL_H
#define KELM_DUST_IMPL_H

/// @file DUSTImpl.h
/// Dust mobilization and turbulent dry deposition (ELM DUSTMod).
///
/// The per-patch physics are scalar KOKKOS_INLINE_FUNCTIONs on ELM's own
/// inputs, so the replay test (test_dust_val) grades exactly the code the
/// step runs. The launches, which gather those inputs from each surface's
/// containers, are in DUST.cpp.
///
/// Literals and their order follow ELM, quirks included: the drag
/// iteration averages its last two values at the 13th pass and gives up
/// after the 21st, keeping the unconverged value (InitDustVars, "goto 100").

#include "biogeochem/DUSTData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>

namespace KELM {

// ELM: shr_const_mod SHR_CONST_PI, SHR_CONST_RDAIR, SHR_CONST_BOLTZ; elm_varcon grav
constexpr double DUST_PI    = 3.14159265358979323846;
constexpr double DUST_RDAIR = RAIR;
constexpr double DUST_BOLTZ = BOLTZ;
constexpr double DUST_RHOFW = DENH2O;  // ELM: SHR_CONST_RHOFW [kg/m3]

/// One-time constants: source/sink overlap, saltation factor, bin diameters
/// and the Stokes-velocity correction. Host only; run once at create.
// ELM: DUSTMod :: InitDustVars
inline DustConstants InitDustVars(int dust_emis_scheme) {
  DustConstants k;
  k.dust_emis_scheme = dust_emis_scheme;

  const double dmt_vma_src[DST_SRC_NBR] = {0.832e-6, 4.82e-6, 19.38e-6};
  const double gsd_anl_src[DST_SRC_NBR] = {2.10, 1.90, 1.60};
  const double mss_frc_src[DST_SRC_NBR] = {0.036, 0.957, 0.007};
  const double dmt_grd[5] = {0.1e-6, 1.0e-6, 2.5e-6, 5.0e-6, 10.0e-6};
  const double dmt_slt_opt = 75.0e-6;  // [m] optimal diameter for saltation
  const double dns_slt = 2650.0;       // [kg m-3] density of optimal saltation particles

  // Overlap of the source lognormals with the sink bins.
  for (int m = 0; m < DST_SRC_NBR; ++m) {
    const double sqrt2lngsdi = std::sqrt(2.0) * std::log(gsd_anl_src[m]);
    for (int n = 0; n < NDST; ++n) {
      const double lndmaxjovrdmdni = std::log(dmt_grd[n + 1] / dmt_vma_src[m]);
      const double lndminjovrdmdni = std::log(dmt_grd[n] / dmt_vma_src[m]);
      const double ovr_src_snk_frc = 0.5 * (std::erf(lndmaxjovrdmdni / sqrt2lngsdi) -
                                            std::erf(lndminjovrdmdni / sqrt2lngsdi));
      k.ovr_src_snk_mss[m][n] = ovr_src_snk_frc * mss_frc_src[m];
    }
  }

  // Dry threshold friction velocity factor for saltation (wnd_frc_thr_slt_get).
  const double ryn_nbr_frc_thr_prx_opt = 0.38 + 1331.0 * std::pow(100.0 * dmt_slt_opt, 1.56);
  double ryn_nbr_frc_thr_opt_fnc;
  if (ryn_nbr_frc_thr_prx_opt < 0.03) {
    throw std::runtime_error("InitDustVars: ryn_nbr_frc_thr_prx_opt < 0.03");
  } else if (ryn_nbr_frc_thr_prx_opt < 10.0) {
    ryn_nbr_frc_thr_opt_fnc = -1.0 + 1.928 * std::pow(ryn_nbr_frc_thr_prx_opt, 0.0922);
    ryn_nbr_frc_thr_opt_fnc = 0.1291 * 0.1291 / ryn_nbr_frc_thr_opt_fnc;
  } else {
    ryn_nbr_frc_thr_opt_fnc = 1.0 - 0.0858 * std::exp(-0.0617 * (ryn_nbr_frc_thr_prx_opt - 10.0));
    ryn_nbr_frc_thr_opt_fnc = 0.120 * 0.120 * ryn_nbr_frc_thr_opt_fnc * ryn_nbr_frc_thr_opt_fnc;
  }
  const double icf_fct = 1.0 + 6.0e-07 / (dns_slt * GRAV * std::pow(dmt_slt_opt, 2.5));
  const double dns_fct = dns_slt * GRAV * dmt_slt_opt;
  k.tmp1 = std::sqrt(icf_fct * dns_fct * ryn_nbr_frc_thr_opt_fnc);

  // Bin grid (ELM's preset grid for ndst == 4).
  double dmt_min[NDST], dmt_max[NDST];
  for (int n = 0; n < NDST; ++n) {
    dmt_min[n] = dmt_grd[n];
    dmt_max[n] = dmt_grd[n + 1];
  }

  const double gsd_anl = 2.0;
  const double ln_gsd = std::log(gsd_anl);
  k.dns_aer = 2.5e+3;
  const double dmt_vma = 3.5000e-6;
  const double dmt_nma = dmt_vma * std::exp(-3.0 * ln_gsd * ln_gsd);

  // Resolved mass-weighted diameter of each bin (dst_sz_rsl).
  for (int n = 0; n < NDST; ++n) {
    double sz_min[SZ_NBR], sz_max[SZ_NBR], sz_ctr[SZ_NBR], sz_dlt[SZ_NBR];
    const double series_ratio = std::pow(dmt_max[n] / dmt_min[n], 1.0 / SZ_NBR);
    sz_min[0] = dmt_min[n];
    for (int m = 1; m < SZ_NBR; ++m) sz_min[m] = sz_min[m - 1] * series_ratio;
    for (int m = 0; m < SZ_NBR - 1; ++m) sz_max[m] = sz_min[m + 1];
    sz_max[SZ_NBR - 1] = dmt_max[n];
    for (int m = 0; m < SZ_NBR; ++m) {
      sz_ctr[m] = 0.5 * (sz_min[m] + sz_max[m]);
      sz_dlt[m] = sz_max[m] - sz_min[m];
    }
    const double lngsdsqrttwopi_rcp = 1.0 / (ln_gsd * std::sqrt(2.0 * DUST_PI));
    double dmt_vwr = 0.0, vlm_rsl = 0.0;
    for (int m = 0; m < SZ_NBR; ++m) {
      const double tmp = std::log(sz_ctr[m] / dmt_nma) / ln_gsd;
      const double lgn_dst = lngsdsqrttwopi_rcp * std::exp(-0.5 * tmp * tmp) / sz_ctr[m];
      dmt_vwr = dmt_vwr + sz_ctr[m] * DUST_PI / 6.0 * std::pow(sz_ctr[m], 3.0) * lgn_dst * sz_dlt[m];
      vlm_rsl = vlm_rsl + DUST_PI / 6.0 * std::pow(sz_ctr[m], 3.0) * lgn_dst * sz_dlt[m];
    }
    k.dmt_vwr[n] = dmt_vwr / vlm_rsl;
  }

  // Correction to Stokes' settling velocity (stk_crc_get), at a constant
  // midlayer pressure and temperature.
  const double eps_max = 1.0e-4;
  const double dns_mdp = 100000.0 / (295.0 * DUST_RDAIR);
  const double vsc_dyn_atm = 1.72e-5 * std::pow(295.0 / 273.0, 1.5) * 393.0 / (295.0 + 120.0);
  const double mfp_atm = 2.0 * vsc_dyn_atm /
                         (100000.0 * std::sqrt(8.0 / (DUST_PI * DUST_RDAIR * 295.0)));
  const double vsc_knm_atm = vsc_dyn_atm / dns_mdp;

  double slp_crc[NDST], vlc_stk[NDST], vlc_grv[NDST];
  for (int m = 0; m < NDST; ++m) {
    slp_crc[m] = 1.0 + 2.0 * mfp_atm *
                           (1.257 + 0.4 * std::exp(-1.1 * k.dmt_vwr[m] / (2.0 * mfp_atm))) /
                           k.dmt_vwr[m];
    vlc_stk[m] = (1.0 / 18.0) * k.dmt_vwr[m] * k.dmt_vwr[m] * k.dns_aer * GRAV * slp_crc[m] /
                 vsc_dyn_atm;
  }
  for (int m = 0; m < NDST; ++m) {
    double eps_crr = eps_max + 1.0;
    int itr_idx = 0;
    vlc_grv[m] = vlc_stk[m];
    while (eps_crr > eps_max) {
      const double vlc_grv_old = vlc_grv[m];
      const double ryn_nbr_grv = vlc_grv[m] * k.dmt_vwr[m] / vsc_knm_atm;
      double cff_drg_grv;
      if (ryn_nbr_grv < 0.1) {
        cff_drg_grv = 24.0 / ryn_nbr_grv;
      } else if (ryn_nbr_grv < 2.0) {
        cff_drg_grv = (24.0 / ryn_nbr_grv) *
                      (1.0 + 3.0 * ryn_nbr_grv / 16.0 +
                       9.0 * ryn_nbr_grv * ryn_nbr_grv * std::log(2.0 * ryn_nbr_grv) / 160.0);
      } else if (ryn_nbr_grv < 500.0) {
        cff_drg_grv = (24.0 / ryn_nbr_grv) * (1.0 + 0.15 * std::pow(ryn_nbr_grv, 0.687));
      } else if (ryn_nbr_grv < 2.0e5) {
        cff_drg_grv = 0.44;
      } else {
        throw std::runtime_error("InitDustVars: Reynolds number too large in stk_crc_get()");
      }
      vlc_grv[m] = std::sqrt(4.0 * GRAV * k.dmt_vwr[m] * slp_crc[m] * k.dns_aer /
                             (3.0 * cff_drg_grv * dns_mdp));
      eps_crr = std::fabs((vlc_grv[m] - vlc_grv_old) / vlc_grv[m]);
      if (itr_idx == 12) vlc_grv[m] = 0.5 * (vlc_grv[m] + vlc_grv_old);
      if (itr_idx > 20) break;  // ELM: "goto 100", unconverged value kept
      itr_idx = itr_idx + 1;
    }
  }
  for (int m = 0; m < NDST; ++m) k.stk_crc[m] = vlc_grv[m] / vlc_stk[m];
  return k;
}

/// One patch's share of its landunit's mean VAI (tlai_lu): ELM adds a patch
/// that is active and of nonzero landunit weight, in patch order, and
/// starts the sum from SPVAL until the first one.
// ELM: DUSTMod :: DustEmission (tlai_lu loop)
KOKKOS_INLINE_FUNCTION
void DustVaiAccumulate(bool active, double wtlunit, double vai, double &tlai_lu,
                       double &sumwt) {
  if (active && wtlunit != 0.0) {
    if (sumwt == 0.0) tlai_lu = 0.0;
    tlai_lu = tlai_lu + vai * wtlunit;
    sumwt = sumwt + wtlunit;
  }
}

/// Finish the landunit mean; false where ELM aborts (sumwt > 1 + 1e-6).
// ELM: DUSTMod :: DustEmission (tlai_lu normalization)
KOKKOS_INLINE_FUNCTION
bool DustVaiFinish(double sumwt, double &tlai_lu) {
  if (sumwt > 1.0 + 1.0e-6) return false;
  if (sumwt != 0.0) tlai_lu = tlai_lu / sumwt;
  return true;
}

/// The vegetation-and-snow limited fraction of a patch open to dust
/// mobilization. tlai_lu is the landunit's weighted mean tlai+tsai (SPVAL
/// when no patch of the landunit counts).
// ELM: DUSTMod :: DustEmission (lnd_frc_mbl block)
KOKKOS_INLINE_FUNCTION
double DustMobilizableFraction(bool soil_or_crop, double tlai_lu, double frac_sno) {
  constexpr double vai_mbl_thr = 0.3;  // [m2 m-2] VAI threshold quenching dust mobilization
  if (!soil_or_crop) return 0.0;
  double lnd_frc_mbl = (tlai_lu < vai_mbl_thr) ? 1.0 - tlai_lu / vai_mbl_thr : 0.0;
  return lnd_frc_mbl * (1.0 - frac_sno);
}

/// Total vertical dust flux of one patch whose lnd_frc_mbl > 0
/// (flx_mss_vrt_dst_ttl), both emission schemes.
// ELM: DUSTMod :: DustEmission (lnd_frc_mbl > 0 block)
KOKKOS_INLINE_FUNCTION
double DustEmissionTotal(const DustConstants &k, double lnd_frc_mbl, double forc_rho,
                         double watsat1, double h2osoi_vol1, double h2osoi_liq1,
                         double h2osoi_ice1, double gwc_thr, double mss_frc_cly_vld,
                         double mbl_bsn_fct, double fv, double u10) {
  constexpr double cst_slt = 2.61;           // [frc] saltation constant (scheme 1)
  constexpr double flx_mss_fdg_fct = 5.0e-4; // [frc] empirical mass flux tuning (scheme 1)
  constexpr double Cd0 = 4.4e-5;             // Kok et al. (2014) tuning constants (scheme 2)
  constexpr double Ca = 2.7;
  constexpr double Ce = 2.0;
  constexpr double C_tune = 0.05;
  constexpr double wnd_frc_thr_slt_std_min = 0.16;
  constexpr double forc_rho_std = 1.2250;

  const double frc_thr_rgh_fct = 1.0;
  const double bd = (1.0 - watsat1) * 2.7e3;
  const double gwc_sfc = h2osoi_vol1 * DUST_RHOFW / bd;
  double frc_thr_wet_fct;
  if (gwc_sfc > gwc_thr) {
    frc_thr_wet_fct =
        Kokkos::sqrt(1.0 + 1.21 * Kokkos::pow(100.0 * (gwc_sfc - gwc_thr), 0.68));
  } else {
    frc_thr_wet_fct = 1.0;
  }
  const double liqfrac = Kokkos::fmax(
      0.0, Kokkos::fmin(1.0, h2osoi_liq1 / (h2osoi_ice1 + h2osoi_liq1 + 1.0e-6)));

  const double wnd_frc_thr_slt =
      k.tmp1 / Kokkos::sqrt(forc_rho) * frc_thr_wet_fct * frc_thr_rgh_fct;
  double wnd_frc_thr_slt_std = 0.0;
  if (k.dust_emis_scheme == 2)
    wnd_frc_thr_slt_std = wnd_frc_thr_slt * Kokkos::sqrt(forc_rho / forc_rho_std);

  double wnd_frc_slt = fv;
  double flx_mss_hrz_slt_ttl = 0.0;
  double flx_mss_vrt_dst_ttl = 0.0;

  const double wnd_rfr_thr_slt = u10 * wnd_frc_thr_slt / fv;
  if (u10 >= wnd_rfr_thr_slt) {
    const double wnd_rfr_dlt = u10 - wnd_rfr_thr_slt;
    const double wnd_frc_slt_dlt = 0.003 * wnd_rfr_dlt * wnd_rfr_dlt;
    wnd_frc_slt = fv + wnd_frc_slt_dlt;
  }

  if (wnd_frc_slt > wnd_frc_thr_slt) {
    if (k.dust_emis_scheme == 1) {
      const double wnd_frc_rat = wnd_frc_thr_slt / wnd_frc_slt;
      flx_mss_hrz_slt_ttl = cst_slt * forc_rho * Kokkos::pow(wnd_frc_slt, 3.0) *
                            (1.0 - wnd_frc_rat) * (1.0 + wnd_frc_rat) * (1.0 + wnd_frc_rat) / GRAV;
      flx_mss_hrz_slt_ttl =
          flx_mss_hrz_slt_ttl * lnd_frc_mbl * mbl_bsn_fct * flx_mss_fdg_fct * liqfrac;
    }
    if (k.dust_emis_scheme == 2) {
      const double Cd = Cd0 * Kokkos::exp(-Ce * (wnd_frc_thr_slt_std - wnd_frc_thr_slt_std_min) /
                                          wnd_frc_thr_slt_std_min);
      flx_mss_vrt_dst_ttl =
          Cd * mss_frc_cly_vld * forc_rho *
          ((Kokkos::pow(wnd_frc_slt, 2.0) - Kokkos::pow(wnd_frc_thr_slt, 2.0)) /
           wnd_frc_thr_slt_std) *
          Kokkos::pow(wnd_frc_slt / wnd_frc_thr_slt,
                      Ca * (wnd_frc_thr_slt_std - wnd_frc_thr_slt_std_min) /
                          wnd_frc_thr_slt_std_min);
      flx_mss_vrt_dst_ttl = flx_mss_vrt_dst_ttl * lnd_frc_mbl * C_tune * liqfrac;
    }
  }

  if (k.dust_emis_scheme == 1) {
    const double dst_slt_flx_rat_ttl =
        100.0 * Kokkos::exp(Kokkos::log(10.0) * (13.4 * mss_frc_cly_vld - 6.0));
    flx_mss_vrt_dst_ttl = flx_mss_hrz_slt_ttl * dst_slt_flx_rat_ttl;
  }
  return flx_mss_vrt_dst_ttl;
}

/// Split a patch's total into the transport bins, ELM's summation order.
// ELM: DUSTMod :: DustEmission (flx_mss_vrt_dst_prt block)
KOKKOS_INLINE_FUNCTION
void DustEmissionBins(const DustConstants &k, double ttl, double flx[NDST], double &tot) {
  for (int n = 0; n < NDST; ++n) {
    flx[n] = 0.0;
    for (int m = 0; m < DST_SRC_NBR; ++m) flx[n] = flx[n] + k.ovr_src_snk_mss[m][n] * ttl;
  }
  tot = 0.0;
  for (int n = 0; n < NDST; ++n) tot = tot + flx[n];
}

/// Turbulent dry-deposition velocity of each bin through the lowest layer.
// ELM: DUSTMod :: DustDryDep
KOKKOS_INLINE_FUNCTION
void DustDryDepVelocity(const DustConstants &k, double forc_t, double forc_pbot,
                        double forc_rho, double fv, double ram1, double vlc_trb[NDST]) {
  constexpr double shm_nbr_xpn_lnd = -2.0 / 3.0;
  const double vsc_dyn_atm = 1.72e-5 * Kokkos::pow(forc_t / 273.0, 1.5) * 393.0 / (forc_t + 120.0);
  const double mfp_atm = 2.0 * vsc_dyn_atm /
                         (forc_pbot * Kokkos::sqrt(8.0 / (DUST_PI * DUST_RDAIR * forc_t)));
  const double vsc_knm_atm = vsc_dyn_atm / forc_rho;
  for (int m = 0; m < NDST; ++m) {
    const double slp_crc =
        1.0 + 2.0 * mfp_atm *
                  (1.257 + 0.4 * Kokkos::exp(-1.1 * k.dmt_vwr[m] / (2.0 * mfp_atm))) /
                  k.dmt_vwr[m];
    double vlc_grv = (1.0 / 18.0) * k.dmt_vwr[m] * k.dmt_vwr[m] * k.dns_aer * GRAV * slp_crc /
                     vsc_dyn_atm;
    vlc_grv = vlc_grv * k.stk_crc[m];
    const double stk_nbr = vlc_grv * fv * fv / (GRAV * vsc_knm_atm);
    const double dff_aer = DUST_BOLTZ * forc_t * slp_crc /
                           (3.0 * DUST_PI * vsc_dyn_atm * k.dmt_vwr[m]);
    const double shm_nbr = vsc_knm_atm / dff_aer;
    const double tmp = Kokkos::pow(shm_nbr, shm_nbr_xpn_lnd) + Kokkos::pow(10.0, -3.0 / stk_nbr);
    const double rss_lmn = 1.0 / (tmp * fv);
    const double rss_trb = ram1 + rss_lmn + ram1 * rss_lmn * vlc_grv;
    vlc_trb[m] = 1.0 / rss_trb;
  }
}

} // namespace KELM

#endif // KELM_DUST_IMPL_H
