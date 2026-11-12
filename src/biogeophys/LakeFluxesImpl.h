#ifndef KELM_LAKE_FLUXES_IMPL_H
#define KELM_LAKE_FLUXES_IMPL_H

/// @file LakeFluxesImpl.h
/// Kokkos kernel for lake surface fluxes.
///
/// Translated from LakeFluxesMod.F90 via ELMpy lake_fluxes.py.
/// Computes sensible/latent heat, longwave, momentum, and ground
/// temperature for a single lake patch using iterative Monin-Obukhov
/// similarity theory.
///
/// Reference: Subin et al. (2012), Earth Syst. Dynam., 3, 149–184.

#include "main/Constants.h"
#include "biogeophys/LakeData.h"
#include "biogeophys/FrictionVelocity.h"
#include "biogeophys/QSat.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ── Lake-specific constants (from LakeFluxesMod.F90 / lake_con.py) ──

namespace LakeCon {
  constexpr double TDMAX        = 277.0;    // max density temperature [K]
  constexpr double EMG_LAKE     = 0.97;     // lake surface emissivity
  constexpr double BETAVIS      = 0.0;      // VIS fraction absorbed at surface
  constexpr double Z0FRZLAKE    = 0.001;    // roughness of frozen lake [m]
  constexpr double CUR0         = 0.01;     // min Charnock coefficient
  constexpr double CUS          = 0.1;      // smooth-flow coefficient
  constexpr double CURM         = 0.1;      // wave-limited Charnock multiplier
  constexpr double FCRIT        = 100.0;    // critical fetch parameter
  constexpr double MINZ0LAKE    = 1.0e-10;  // minimum roughness length [m]
  constexpr double KVA0         = 1.51e-5;  // kinematic viscosity of air [m²/s]
  constexpr double KVA0PRES     = 1.013e5;  // reference pressure for KVA0 [Pa]
  constexpr double KVA0TEMP     = 293.15;   // 20 + TFRZ [K]
  constexpr double PRN          = 0.713;    // Prandtl number
  constexpr double SCH          = 0.66;     // Schmidt number
  constexpr double BETA1        = 1.0;      // convective velocity coefficient
  constexpr double ZII          = 1000.0;   // CBL height [m]
  constexpr int    ITMAX        = 4;        // max stability iterations
} // namespace LakeCon

// ── Lake fluxes kernel (operates on one lake patch) ─────────────────

/// Compute surface fluxes and updated ground T for one lake patch.
///
/// @param p   Dense lake-patch index (0-based)
/// @param lake  LakeData struct with all views populated
// ELM: LakeFluxesMod :: LakeFluxes
KOKKOS_INLINE_FUNCTION
void LakeFluxesPatch(int p, const LakeData &lake) {
  using namespace LakeCon;

  // ── Index lookups ──
  const int c = lake.patchColumn(p);
  const int t = lake.patchTopounit(p);
  const int g = lake.colGridcell(c);

  // ── Read forcing ──
  const double forc_t_val   = lake.forc_t(t);
  const double forc_th_val  = lake.forc_th(t);
  const double forc_q_val   = lake.forc_q(t);
  const double forc_pbot_val = lake.forc_pbot(t);
  const double forc_rho_val = lake.forc_rho(t);
  const double forc_u_val   = lake.forc_u(t);
  const double forc_v_val   = lake.forc_v(t);
  const double forc_lwrad_val = lake.forc_lwrad(t);
  const double forc_rain_val = lake.forc_rain(t);
  const double forc_snow_val = lake.forc_snow(t);
  const double lat_val      = lake.lat(g);

  // ── Read column state ──
  const int    snl_val       = lake.snl(c);
  double       t_grnd       = lake.t_grnd_in(c);
  const double lakedepth_val = lake.lakedepth(c);
  const double lakefetch_val = lake.lakefetch(c);
  const double savedtke1_val = lake.savedtke1(c);
  const double ust_lake_val  = lake.ust_lake_in(c);
  const double z0mg_col_val  = lake.z0mg_col_in(c);

  // ── Read patch state ──
  const double sabg_val      = lake.sabg(p);
  double forc_hgt_u          = lake.forc_hgt_u_patch(p);
  double forc_hgt_t          = lake.forc_hgt_t_patch(p);
  double forc_hgt_q          = lake.forc_hgt_q_patch(p);
  const double fsds_nir_d_val = lake.fsds_nir_d(p);
  const double fsds_nir_i_val = lake.fsds_nir_i(p);
  const double fsr_nir_d_val  = lake.fsr_nir_d(p);
  const double fsr_nir_i_val  = lake.fsr_nir_i(p);

  // ══════════════════════════════════════════════════════════════════
  //  FIRST LOOP — Initialisation
  // ══════════════════════════════════════════════════════════════════

  // ── Fetch estimation ──
  double fetch;
  if (lakefetch_val > 0.0) {
    fetch = lakefetch_val;
  } else {
    fetch = (lakedepth_val < 4.0) ? 100.0 : 25.0 * lakedepth_val;
  }

  // ── Top layer index ──
  const int jtop_idx = NLEVSNO + snl_val; // 0-based index into combined array

  // ── Initial roughness lengths — three cases ──
  double z0mg, z0hg, z0qg;
  double kva_init = KVA0 * Kokkos::pow(t_grnd / KVA0TEMP, 1.5)
                    * KVA0PRES / forc_pbot_val;

  bool is_uf0 = (t_grnd > TFRZ);
  bool is_fn0 = (snl_val == 0);

  if (is_uf0) {
    // Unfrozen lake
    z0mg = z0mg_col_val;
    double sqre0 = Kokkos::sqrt(
        Kokkos::fmax(z0mg * ust_lake_val / kva_init, 0.1));
    z0hg = Kokkos::fmax(
        z0mg * Kokkos::exp(-VKC / PRN * (4.0 * sqre0 - 3.2)), MINZ0LAKE);
    z0qg = Kokkos::fmax(
        z0mg * Kokkos::exp(-VKC / SCH * (4.0 * sqre0 - 4.2)), MINZ0LAKE);
  } else if (is_fn0) {
    // Frozen, no snow
    z0mg = Z0FRZLAKE;
    z0hg = z0mg / Kokkos::exp(
        0.13 * Kokkos::pow(ust_lake_val * z0mg / 1.5e-5, 0.45));
    z0qg = z0hg;
  } else {
    // Frozen, with snow
    z0mg = ZSNO;
    z0hg = z0mg / Kokkos::exp(
        0.13 * Kokkos::pow(ust_lake_val * z0mg / 1.5e-5, 0.45));
    z0qg = z0hg;
  }

  // ── Adjust observation heights ──
  forc_hgt_u += z0mg;
  forc_hgt_t += z0mg;
  forc_hgt_q += z0mg;

  // ── betaprime & dzsur ──
  double bp, dzsur;
  bool has_snow = (snl_val < 0);
  if (has_snow) {
    bp = lake.sabg_lyr(p, jtop_idx)
         / Kokkos::fmax(1.0e-5, sabg_val);
    dzsur = lake.dz(c, jtop_idx) / 2.0;
  } else {
    double sabg_nir = fsds_nir_d_val + fsds_nir_i_val
                    - fsr_nir_d_val  - fsr_nir_i_val;
    sabg_nir = Kokkos::fmin(sabg_nir, sabg_val);
    bp = sabg_nir / Kokkos::fmax(1.0e-5, sabg_val);
    bp = bp + (1.0 - bp) * BETAVIS;
    dzsur = lake.dz_lake(c, 0) / 2.0;
  }

  // ── QSat at ground surface ──
  double es, esdT, qsatg, qsatgdT;
  QSat(t_grnd, forc_pbot_val, es, esdT, qsatg, qsatgdT);

  // ── Potential / virtual temperature ──
  const double thm = forc_t_val + 0.0098 * forc_hgt_t;
  const double thv = forc_th_val * (1.0 + 0.61 * forc_q_val);

  // ══════════════════════════════════════════════════════════════════
  //  SECOND LOOP — Initialise stability variables
  // ══════════════════════════════════════════════════════════════════

  double htvp = (t_grnd > TFRZ) ? HVAP : HSUB;
  const double ur = Kokkos::fmax(
      1.0, Kokkos::sqrt(forc_u_val * forc_u_val + forc_v_val * forc_v_val));
  double dth  = thm - t_grnd;
  double dqh  = forc_q_val - qsatg;
  double dthv = dth * (1.0 + 0.61 * forc_q_val)
              + 0.61 * forc_th_val * dqh;

  const double displa = 0.0;
  double um, obu;
  MoninObukIni(ur, thv, dthv, forc_hgt_u - displa, z0mg, um, obu);
  // ELM starts obuold at 0, so the first iteration never counts as a sign
  // change. Starting it at MoninObukIni's obu did: when the first iteration
  // flipped stability, nmozsgn reached 3 one iteration early and the loop
  // stopped on the wrong side of the oscillation (ram1 2787 s/m vs ELM's
  // 621; 5 steps of a brazil lake year, all Aug-Sep, 2026-10-04).
  double obuold = 0.0;
  int nmozsgn = 0;

  // Iteration state
  double ustar = 0.0, temp1 = 0.0, temp2 = 0.0;
  // ELM: u10_elm from the last FrictionVelocity call. kELM's lake forcing
  // carries no atmospheric gustiness (ur above has none), so ugust_total is
  // only the convective velocity of the last unstable iteration.
  double u10_val = 0.0, ugust_total = 0.0;
  double temp12m = 0.0, temp22m = 0.0;
  double ram_val = 0.0, rah = 0.0, raw = 0.0;
  double eflx_sh = 0.0, qflx_ev = 0.0;

  // ══════════════════════════════════════════════════════════════════
  //  STABILITY ITERATION (4 iterations, MO loop)
  // ══════════════════════════════════════════════════════════════════

  for (int iter = 0; iter < ITMAX; ++iter) {
    if (nmozsgn >= 3) continue;

    // ── FrictionVelocity ──
    FrictionVelocity(forc_hgt_u, forc_hgt_t, forc_hgt_q,
                     displa, z0mg, z0hg, z0qg, obu, ur, um,
                     ustar, temp1, temp2, temp12m, temp22m);
    u10_val = RemoveGustiness(ComputeU10WithGusts(um, forc_hgt_u - displa, z0mg, obu, ustar),
                              um, ugust_total);

    // ── tksur / tsur — three cases ──
    double tksur, tsur;
    int jtop_it = NLEVSNO + snl_val;

    bool is_tf_tl_ns = (t_grnd > TFRZ)
                     && (lake.t_lake(c, 0) > TFRZ)
                     && (snl_val == 0);
    bool is_ns_it = (snl_val == 0);

    if (is_tf_tl_ns) {
      // Unfrozen lake, no snow
      tksur = savedtke1_val;
      tsur  = lake.t_lake(c, 0);
    } else if (is_ns_it) {
      // Frozen, no snow
      tksur = TKICE;
      tsur  = lake.t_lake(c, 0);
    } else {
      // Snow layers present
      double bw = (lake.h2osoi_ice(c, jtop_it) + lake.h2osoi_liq(c, jtop_it))
                / Kokkos::fmax(lake.dz(c, jtop_it), 1.0e-30);
      tksur = TKAIR + (7.75e-5 * bw + 1.105e-6 * bw * bw) * (TKICE - TKAIR);
      tsur  = lake.t_soisno(c, jtop_it);
    }

    // ── Aerodynamic resistances ──
    ram_val = um / Kokkos::fmax(ustar * ustar, 1.0e-30);
    rah     = 1.0 / Kokkos::fmax(temp1 * ustar, 1.0e-30);
    raw     = 1.0 / Kokkos::fmax(temp2 * ustar, 1.0e-30);

    // ── t_grnd update (linearised energy balance: ax / bx) ──
    double tgbef   = t_grnd;
    double stftg3  = EMG_LAKE * SB * tgbef * tgbef * tgbef;
    double ax = bp * sabg_val
              + EMG_LAKE * forc_lwrad_val
              + 3.0 * stftg3 * tgbef
              + forc_rho_val * CPAIR / rah * thm
              - htvp * forc_rho_val / raw
                * (qsatg - qsatgdT * tgbef - forc_q_val)
              + tksur * tsur / dzsur;
    double bx = 4.0 * stftg3
              + forc_rho_val * CPAIR / rah
              + htvp * forc_rho_val / raw * qsatgdT
              + tksur / dzsur;
    t_grnd = ax / bx;
    t_grnd = Kokkos::fmax(t_grnd, tgbef - 20.0);
    t_grnd = Kokkos::fmin(t_grnd, tgbef + 20.0);

    // ── htvp update ──
    htvp = (t_grnd > TFRZ) ? HVAP : HSUB;

    // ── Surface fluxes ──
    eflx_sh = forc_rho_val * CPAIR * (t_grnd - thm) / rah;
    qflx_ev = forc_rho_val
            * (qsatg + qsatgdT * (t_grnd - tgbef) - forc_q_val) / raw;

    // ── QSat update ──
    QSat(t_grnd, forc_pbot_val, es, esdT, qsatg, qsatgdT);

    // ── dth, dqh update ──
    dth = thm - t_grnd;
    dqh = forc_q_val - qsatg;

    // ── zeta computation ──
    double tstar   = temp1 * dth;
    double qstar   = temp2 * dqh;
    double thvstar = tstar * (1.0 + 0.61 * forc_q_val)
                   + 0.61 * forc_th_val * qstar;
    double zeta    = forc_hgt_u * VKC * GRAV * thvstar
                   / Kokkos::fmax(ustar * ustar * thv, 1.0e-30);

    if (zeta >= 0.0) {
      // Stable
      zeta = Kokkos::fmax(0.01, Kokkos::fmin(zeta, 2.0));
      um   = Kokkos::fmax(ur, 0.1);
    } else {
      // Unstable
      double thv_safe = (thv != 0.0) ? thv : 1.0;
      double wc_arg = -GRAV * ustar * thvstar * ZII / thv_safe;
      double wc = BETA1 * Kokkos::pow(Kokkos::fmax(wc_arg, 0.0), 0.333);
      zeta = Kokkos::fmax(-100.0, Kokkos::fmin(zeta, -0.01));
      um = Kokkos::sqrt(Kokkos::fmax(ur * ur + wc * wc, 0.0));
      ugust_total = wc;
    }

    obu = forc_hgt_u / zeta;

    // ── nmozsgn update ──
    if (obuold * obu < 0.0) nmozsgn++;
    obuold = obu;

    // ── Roughness update — three cases ──
    // Note: iteration condition differs from initial condition.
    // Initial: is_uf = (t_grnd > TFRZ), regardless of snow
    // Iteration: is_uf = (t_grnd > TFRZ) AND (snl == 0)
    bool is_uf_it = (t_grnd > TFRZ) && (snl_val == 0);
    bool is_fn_it = !(t_grnd > TFRZ) && (snl_val == 0);

    if (is_uf_it) {
      // Unfrozen lake, no snow
      double kva_c = KVA0 * Kokkos::pow(t_grnd / KVA0TEMP, 1.5)
                   * KVA0PRES / forc_pbot_val;
      double cur_e1 = -Kokkos::pow(
          fetch * GRAV / Kokkos::fmax(ustar * ustar, 1.0e-10),
          1.0 / 3.0) / FCRIT;
      double cur_e2 = -Kokkos::sqrt(
          lakedepth_val * GRAV / Kokkos::fmax(ur * ur, 1.0e-10));
      double cur_c = CUR0 + CURM * Kokkos::exp(
          Kokkos::fmax(cur_e1, cur_e2));
      z0mg = Kokkos::fmax(
          Kokkos::fmax(CUS * kva_c / Kokkos::fmax(ustar, 1.0e-4),
                       cur_c * ustar * ustar / GRAV),
          MINZ0LAKE);
      double sqre0 = Kokkos::sqrt(
          Kokkos::fmax(z0mg * ustar / Kokkos::fmax(kva_c, 1.0e-30), 0.1));
      z0hg = Kokkos::fmax(
          z0mg * Kokkos::exp(-VKC / PRN * (4.0 * sqre0 - 3.2)),
          MINZ0LAKE);
      z0qg = Kokkos::fmax(
          z0mg * Kokkos::exp(-VKC / SCH * (4.0 * sqre0 - 4.2)),
          MINZ0LAKE);
    } else if (is_fn_it) {
      // Frozen, no snow
      z0mg = Z0FRZLAKE;
      z0hg = z0mg / Kokkos::exp(
          0.13 * Kokkos::pow(ustar * z0mg / 1.5e-5, 0.45));
      z0qg = z0hg;
    } else {
      // Snow: z0mg unchanged, update z0hg/z0qg
      z0hg = z0mg / Kokkos::exp(
          0.13 * Kokkos::pow(ustar * z0mg / 1.5e-5, 0.45));
      z0qg = z0hg;
    }
  } // end iteration loop

  // ══════════════════════════════════════════════════════════════════
  //  POST-ITERATION — surface flux corrections
  // ══════════════════════════════════════════════════════════════════

  // Case A: frozen/snow constraint — clamp t_grnd to TFRZ
  bool cond_A = ((snl_val < 0) || (lake.t_lake(c, 0) <= TFRZ))
             && (t_grnd > TFRZ);

  // Case B: convective mixing at surface
  bool cond_B = (!cond_A)
    && (((lake.t_lake(c, 0) > t_grnd) && (t_grnd > TDMAX))
     || ((lake.t_lake(c, 0) < t_grnd)
      && (lake.t_lake(c, 0) > TFRZ)
      && (t_grnd < TDMAX)));

  double tg_old = t_grnd;

  if (cond_A) {
    t_grnd  = TFRZ;
    eflx_sh = forc_rho_val * CPAIR * (TFRZ - thm) / rah;
    qflx_ev = forc_rho_val
            * (qsatg + qsatgdT * (TFRZ - tg_old) - forc_q_val) / raw;
  } else if (cond_B) {
    double tg_B = lake.t_lake(c, 0);
    t_grnd  = tg_B;
    eflx_sh = forc_rho_val * CPAIR * (tg_B - thm) / rah;
    qflx_ev = forc_rho_val
            * (qsatg + qsatgdT * (tg_B - tg_old) - forc_q_val) / raw;
  }

  // Final htvp
  htvp = (t_grnd > TFRZ) ? HVAP : HSUB;

  // ── Longwave radiation ──
  double eflx_lwrad_out_val =
      (1.0 - EMG_LAKE) * forc_lwrad_val
    + EMG_LAKE * SB * t_grnd * t_grnd * t_grnd * t_grnd;

  // ── Ground heat flux ──
  double eflx_soil_grnd_val =
      sabg_val + forc_lwrad_val - eflx_lwrad_out_val
    - eflx_sh - htvp * qflx_ev;

  // ── Momentum fluxes ──
  double taux_val = -forc_rho_val * forc_u_val / ram_val;
  double tauy_val = -forc_rho_val * forc_v_val / ram_val;

  // ── Totals ──
  double eflx_sh_tot_val    = eflx_sh;
  double qflx_evap_tot_val  = qflx_ev;
  double eflx_lh_tot_val    = htvp * qflx_ev;
  double eflx_lh_grnd_val   = htvp * qflx_ev;

  // ── 2-m reference temperature ──
  double safe_temp1   = (Kokkos::fabs(temp1)   > 1.0e-30) ? temp1   : 1.0;
  double safe_temp12m = (Kokkos::fabs(temp12m) > 1.0e-30) ? temp12m : 1.0;
  double t_ref2m_val  = thm + temp1 * dth
                      * (1.0 / safe_temp12m - 1.0 / safe_temp1);

  // ── 2-m reference humidity ──
  double safe_temp2   = (Kokkos::fabs(temp2)   > 1.0e-30) ? temp2   : 1.0;
  double safe_temp22m = (Kokkos::fabs(temp22m) > 1.0e-30) ? temp22m : 1.0;
  double q_ref2m_val  = forc_q_val + temp2 * dqh
                      * (1.0 / safe_temp22m - 1.0 / safe_temp2);

  // ── 2-m relative humidity ──
  double es_ref, esdT_ref, qs_ref, qsdT_ref;
  QSat(t_ref2m_val, forc_pbot_val, es_ref, esdT_ref, qs_ref, qsdT_ref);
  double rh_ref2m_val = Kokkos::fmin(
      100.0, q_ref2m_val / Kokkos::fmax(qs_ref, 1.0e-30) * 100.0);

  // ── Net ground heat flux (for LakeTemperature) ──
  double eflx_gnet_val =
      bp * sabg_val + forc_lwrad_val
    - (eflx_lwrad_out_val + eflx_sh_tot_val + eflx_lh_tot_val);

  // ── 2-m wind speed → ws, ks ──
  double u2m = Kokkos::fmax(
      0.1, ustar / VKC * Kokkos::log(2.0 / Kokkos::fmax(z0mg, 1.0e-30)));
  double ws_val = 1.2e-3 * u2m;
  double ks_val = 6.6 * Kokkos::sqrt(Kokkos::fabs(Kokkos::sin(lat_val)))
                * Kokkos::pow(u2m, -1.84);

  // ── Longwave net ──
  double eflx_lwrad_net_val = eflx_lwrad_out_val - forc_lwrad_val;

  // ── Precipitation through-fall ──
  double qflx_prec_grnd_val = forc_rain_val + forc_snow_val;

  // ══════════════════════════════════════════════════════════════════
  //  Write outputs
  // ══════════════════════════════════════════════════════════════════

  // Column-level
  lake.t_grnd_out(c)    = t_grnd;
  lake.z0mg_col_out(c)  = z0mg;
  lake.z0hg_col(c)      = z0hg;
  lake.z0qg_col(c)      = z0qg;
  lake.ust_lake_out(c)  = ustar;
  lake.betaprime(c)     = bp;
  lake.ks(c)            = ks_val;
  lake.ws(c)            = ws_val;
  lake.lake_raw(c)      = raw;

  // Patch-level
  lake.eflx_sh_grnd(p)   = eflx_sh;
  lake.eflx_sh_tot(p)    = eflx_sh_tot_val;
  lake.eflx_lh_grnd(p)   = eflx_lh_grnd_val;
  lake.eflx_lh_tot(p)    = eflx_lh_tot_val;
  lake.eflx_lwrad_out(p) = eflx_lwrad_out_val;
  lake.eflx_lwrad_net(p) = eflx_lwrad_net_val;
  lake.eflx_gnet(p)      = eflx_gnet_val;
  lake.eflx_soil_grnd(p) = eflx_soil_grnd_val;
  lake.taux(p)           = taux_val;
  lake.tauy(p)           = tauy_val;
  lake.qflx_evap_soi(p)  = qflx_ev;
  lake.qflx_evap_tot(p)  = qflx_evap_tot_val;
  lake.qflx_prec_grnd(p) = qflx_prec_grnd_val;
  lake.ram1(p)           = ram_val;
  lake.u10_elm(p)        = u10_val;
  lake.fv(p)             = ustar;
  lake.ram1_lake(p)      = ram_val;
  lake.t_ref2m(p)        = t_ref2m_val;
  lake.q_ref2m(p)        = q_ref2m_val;
  lake.rh_ref2m(p)       = rh_ref2m_val;
  lake.t_veg(p)          = forc_t_val;
  lake.sabg_chk(p)       = sabg_val;
}

} // namespace KELM

#endif // KELM_LAKE_FLUXES_IMPL_H
