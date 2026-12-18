#ifndef KELM_BARE_GROUND_FLUXES_IMPL_H
#define KELM_BARE_GROUND_FLUXES_IMPL_H

/// @file BareGroundFluxesImpl.h
/// Per-patch KOKKOS_INLINE_FUNCTION kernel for BareGroundFluxes.
///
/// Computes sensible/latent heat fluxes and their derivatives with
/// respect to ground temperature for bare-ground patches
/// (frac_veg_nosno == 0) using Monin-Obukhov similarity theory.
///
/// Translated from ELMpy bare_ground_fluxes.py / BareGroundFluxesMod.F90.
/// Implements the non-implicit-stress iteration path (3 fixed iterations).

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "biogeophys/FrictionVelocity.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"
#include "biogeophys/QSat.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Bare-ground flux kernel for a single patch.
///
/// Only patches with frac_veg_nosno == 0 should call this kernel;
/// the caller is responsible for the guard.
///
/// Writes results to both column-level views (fluxes, aerodynamic
/// resistance) and patch-level views (2-m diagnostics, derivatives).
///
/// @param p     Patch index
/// @param col   Column-level data
/// @param patch Patch-level data
// ELM: BareGroundFluxesMod :: BareGroundFluxes
// Templated on the containers: the natural surface passes naturalCol and
// naturalPatch, the glacier surface its merged column for both.
template <class Col, class Patch>
KOKKOS_INLINE_FUNCTION
void BareGroundFluxesPatch(int p,
                           const Col &col,
                           const Patch &patch,
                           const Array1DReal &grnd_ch4_cond = Array1DReal()) {
  using Kokkos::fmax;
  using Kokkos::fmin;

  const int c = patch.patch_column(p);

  // ── Displacement height (zero for bare ground) ────────────────────
  const double displa = 0.0;

  // ── Atmospheric forcing (column-level, scattered from topounit) ───
  const double forc_u     = col.forc_u_col(c);
  const double forc_v     = col.forc_v_col(c);
  const double forc_q     = col.forc_q_col(c);
  const double forc_th    = col.forc_th_col(c);
  const double forc_pbot  = col.forc_pbot_col(c);
  const double forc_rho   = col.forc_rho_col(c);
  const double ugust      = col.ugust_col(c);

  // ── Column-level state ────────────────────────────────────────────
  const double t_grnd     = col.t_grnd(c);
  const double thv        = col.thv(c);
  const double zii        = col.zii(c);
  const double htvp       = col.htvp(c);
  double z0mg             = col.z0mg(c);
  double z0hg             = col.z0hg(c);
  double z0qg             = col.z0qg(c);
  const double qg_val     = col.qg(c);
  const double dqgdT      = col.dqgdT(c);
  const double soilbeta   = col.soilbeta(c);
  const double frac_sno   = col.snowsoil.frac_sno(c);
  const double t_h2osfc   = col.t_h2osfc(c);
  const double qg_snow    = col.qg_snow(c);
  const double qg_soil    = col.qg_soil(c);
  const double qg_h2osfc  = col.qg_h2osfc(c);
  const int    snl        = col.snowsoil.snl(c);

  // ── Patch-level state ─────────────────────────────────────────────
  const double thm        = patch.thm(p);
  const double forc_hgt_u = patch.forc_hgt_u_patch(p);
  const double forc_hgt_t = patch.forc_hgt_t_patch(p);
  const double forc_hgt_q = patch.forc_hgt_q_patch(p);

  // ── Wind speed at reference height ────────────────────────────────
  const double ur = fmax(1.0, Kokkos::sqrt(forc_u * forc_u
                                         + forc_v * forc_v
                                         + ugust * ugust));
  double ugust_total = ugust;

  // ── Temperature and humidity differences ──────────────────────────
  const double dth  = thm - t_grnd;
  const double dqh  = forc_q - qg_val;
  const double dthv = dth * (1.0 + 0.61 * forc_q) + 0.61 * forc_th * dqh;

  // ── Zldis for MO initialisation ───────────────────────────────────
  const double zldis = forc_hgt_u;  // displa = 0 for bare ground

  // ── Initialise Obukhov length ─────────────────────────────────────
  double um, obu;
  MoninObukIni(ur, thv, dthv, zldis, z0mg, um, obu);

  // ── Stability iteration (3 fixed iterations) ─────────────────────
  constexpr int N_ITERS = 3;
  constexpr double BETA = 1.0;

  double ustar = 0.0, temp1 = 0.0, temp2 = 0.0;
  double u10_val = 0.0;  // ELM: u10_elm from the last FrictionVelocity call
  double fm = 0.0, u10_dust = 0.0;  // ELM: BareGroundFluxes local fm; u10_patch
  double temp12m = 0.0, temp22m = 0.0;

  for (int iter = 0; iter < N_ITERS; ++iter) {

    FrictionVelocity(forc_hgt_u, forc_hgt_t, forc_hgt_q,
                     displa, z0mg, z0hg, z0qg,
                     obu, ur, um,
                     ustar, temp1, temp2, temp12m, temp22m);
    u10_val = RemoveGustiness(ComputeU10WithGusts(um, zldis, z0mg, obu, ustar), um,
                              ugust_total);
    u10_dust = ComputeU10Dust(forc_hgt_u, displa, obu, ur, ustar, iter == 0, fm);

    // Zilitinkevich roughness update
    const double tstar = temp1 * dth;
    const double qstar = temp2 * dqh;
    z0hg = z0mg / Kokkos::exp(0.13 * Kokkos::pow(ustar * z0mg / 1.5e-5, 0.45));
    z0qg = z0hg;

    // Update Obukhov length
    const double thvstar = tstar * (1.0 + 0.61 * forc_q) + 0.61 * forc_th * qstar;
    double zeta = zldis * VKC * GRAV * thvstar / (ustar * ustar * thv);

    if (zeta >= 0.0) {
      // Stable
      zeta = fmax(0.01, fmin(zeta, 2.0));
      um   = fmax(ur, 0.1);
    } else {
      // Unstable
      zeta = fmax(-100.0, fmin(zeta, -0.01));
      const double arg = fmax(-GRAV * ustar * thvstar * zii / thv, 0.0);
      const double wc  = BETA * Kokkos::pow(arg, 0.333);
      um = Kokkos::sqrt(ur * ur + wc * wc);
      ugust_total = Kokkos::sqrt(ugust * ugust + wc * wc);
    }

    obu = zldis / zeta;
  }

  // ── Post-iteration: compute fluxes ────────────────────────────────

  // Aerodynamic resistances
  const double ram = 1.0 / (ustar * ustar / um);
  const double rah = 1.0 / (temp1 * ustar);
  const double raw = 1.0 / (temp2 * ustar);
  // BGC mode (B7a): the CH4 model's ground conductance (use_lch4).
  if (grnd_ch4_cond.data() != nullptr) grnd_ch4_cond(p) = 1.0 / raw;

  const double raih = forc_rho * CPAIR / rah;

  // Soil evaporation resistance (Lee-Pielke beta)
  const double raiw = (dqh > 0.0)
                    ? forc_rho / raw                     // dew: no resistance
                    : soilbeta * forc_rho / raw;         // evap: beta factor

  // ── Store aerodynamic resistance ──────────────────────────────────
  patch.ram1(p) = ram;
  patch.fvdiag.u10_elm(p) = u10_val;
  patch.fvdiag.fv(p) = ustar;
  patch.fvdiag.u10(p) = u10_dust;

  // ── Flux derivatives w.r.t. ground temperature ────────────────────
  const double cgrnds_val = raih;
  const double cgrndl_val = raiw * dqgdT;
  const double cgrnd_val  = cgrnds_val + htvp * cgrndl_val;

  patch.cgrnds(p) = cgrnds_val;
  patch.cgrndl(p) = cgrndl_val;
  patch.cgrnd(p)  = cgrnd_val;

  // ── Momentum fluxes ───────────────────────────────────────────────
  patch.taux(p) = -forc_rho * forc_u / ram;
  patch.tauy(p) = -forc_rho * forc_v / ram;

  // ── Sensible heat fluxes ──────────────────────────────────────────
  const double eflx_sh_grnd_val = -raih * dth;
  patch.eflx_sh_grnd(p) = eflx_sh_grnd_val;
  patch.eflx_sh_tot(p)  = eflx_sh_grnd_val;

  // Component sensible heat fluxes
  // t_soisno/h2osoi_* here are the NLEVTOT views, which keep ELM's ordering:
  // the top snow layer is NLEVSNO + snl, not -snl-1. The latter is the H7
  // snow-slot convention and belongs only to the _sno arrays; used on an
  // ELM-ordered array it picks an INACTIVE slot (0 for snl = -1) and reads
  // zero, which made the snow surface look infinitely cold.
  const int top_snow_idx = (snl < 0) ? (NLEVSNO + snl) : NLEVSNO;
  const double t_top_snow = col.t_soisno(c, top_snow_idx);
  const double t_soil1    = col.t_soisno(c, NLEVSNO);

  patch.eflx_sh_snow(p)   = -raih * (thm - t_top_snow);
  patch.eflx_sh_soil(p)   = -raih * (thm - t_soil1);
  patch.eflx_sh_h2osfc(p) = -raih * (thm - t_h2osfc);

  // ── Latent heat / evaporation fluxes ──────────────────────────────
  const double qflx_evap_soi_val = -raiw * dqh;
  patch.qflx_evap_soi(p) = qflx_evap_soi_val;
  patch.qflx_evap_tot(p) = qflx_evap_soi_val;

  patch.qflx_ev_snow(p)   = -raiw * (forc_q - qg_snow);
  patch.qflx_ev_soil(p)   = -raiw * (forc_q - qg_soil);
  patch.qflx_ev_h2osfc(p) = -raiw * (forc_q - qg_h2osfc);

  // ── Radiation (zero for bare ground) ──────────────────────────────
  patch.dlrad(p) = 0.0;
  patch.ulrad(p) = 0.0;

  // ── 2-m diagnostics ───────────────────────────────────────────────
  const double t_ref2m_val = thm + temp1 * dth * (1.0 / temp12m - 1.0 / temp1);
  patch.t_ref2m(p) = t_ref2m_val;

  const double q_ref2m_val = forc_q + temp2 * dqh * (1.0 / temp22m - 1.0 / temp2);
  patch.q_ref2m(p) = q_ref2m_val;

  // 2-m relative humidity via QSat
  double es_2m, esdT_2m, qs_2m, qsdT_2m;
  QSat(t_ref2m_val, forc_pbot, es_2m, esdT_2m, qs_2m, qsdT_2m);
  patch.rh_ref2m(p) = fmin(100.0, q_ref2m_val / qs_2m * 100.0);

}

} // namespace KELM

#endif // KELM_BARE_GROUND_FLUXES_IMPL_H
