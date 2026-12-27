#ifndef KELM_CANOPY_FLUXES_IMPL_H
#define KELM_CANOPY_FLUXES_IMPL_H

/// @file CanopyFluxesImpl.h
/// Per-patch KOKKOS_INLINE_FUNCTION kernel for CanopyFluxes.
///
/// Computes leaf temperature, sensible/latent heat fluxes, momentum fluxes,
/// and 2-m diagnostics for vegetated patches (frac_veg_nosno != 0) using
/// Newton-Raphson iteration on the canopy energy balance.
///
/// Translated from ELMpy canopy_fluxes.py / CanopyFluxesMod.F90.
/// Per-iteration stomatal resistances (rssun, rssha) are read from
/// pre-computed 2D lookup tables rather than calling inline photosynthesis.

#include "biogeophys/PhotosynthesisImpl.h"
#include "biogeophys/PhotosynthesisHydraulicStressImpl.h"
#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "biogeophys/FrictionVelocity.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"
#include "biogeophys/QSat.h"

#include <Kokkos_Core.hpp>
#include "utils/FortranPow.h"

namespace KELM {

/// Canopy flux kernel for a single vegetated patch.
///
/// Only patches with frac_veg_nosno != 0 should call this kernel;
/// the caller is responsible for the guard.
///
/// @param p     Patch index
/// @param col   Column-level data
/// @param patch Patch-level data
/// @param dtime Timestep [s]
/// @param soybean A crop N fixer (ELM: crop >= 1 and nfixer == 1), whose
///   btran ELM raises inside the iteration
/// @param useHydrStress ELM's use_hydrstress; needs usePhotosynthesis and the
///   phs members of col and patch
// ELM: CanopyFluxesMod :: CanopyFluxes
KOKKOS_INLINE_FUNCTION
void CanopyFluxesPatch(int p,
                       const NaturalColumnData &col,
                       const NaturalPatchData &patch,
                       double dtime,
                       bool usePhotosynthesis = false,
                       const PhotoUniform &photoUniform = PhotoUniform{},
                       bool soybean = false,
                       bool useHydrStress = false) {
  using Kokkos::fmax;
  using Kokkos::fmin;

  const int c = patch.patch_column(p);

  // ── CanopyFluxes constants ────────────────────────────────────────
  constexpr double BTRAN0     = 0.0;
  constexpr double ZII_CF     = 1000.0;
  constexpr double BETA_CF    = 1.0;
  constexpr double DELMAX     = 1.0;     // max allowed |dt_veg| per iteration [K]
  constexpr double DLEMIN     = 0.1;     // energy balance convergence [W/m²]
  constexpr double DTMIN      = 0.01;    // temperature convergence [K]
  constexpr double CSOILC     = 0.004;   // under-canopy soil conductance
  constexpr double TLSAI_CRIT = 2.0;     // unused (kept for reference)
  constexpr double LAI_DL     = 0.5;     // litter LAI for rdl
  constexpr double Z_DL       = 0.05;    // depth scale for litter [m]
  constexpr double RIA_CF     = 0.5;     // Richardson number coefficient
  constexpr int    ITMAX      = CANOPY_FLUX_ITMAX;
  constexpr int    ITMIN      = CANOPY_FLUX_ITMIN;

  // ── Atmospheric forcing (column-level) ────────────────────────────
  const double forc_u     = col.forc_u_col(c);
  const double forc_v     = col.forc_v_col(c);
  const double forc_q     = col.forc_q_col(c);
  const double forc_th    = col.forc_th_col(c);
  const double forc_pbot  = col.forc_pbot_col(c);
  const double forc_rho   = col.forc_rho_col(c);
  const double forc_lwrad = col.forc_lwrad_col(c);
  const double ugust      = col.ugust_col(c);

  // ── Column-level state ────────────────────────────────────────────
  const double t_grnd     = col.t_grnd(c);
  const double thv        = col.thv(c);
  const double htvp       = col.htvp(c);
  const double z0mg       = col.z0mg(c);
  const double qg_val     = col.qg(c);
  const double dqgdT      = col.dqgdT(c);
  const double soilbeta   = col.soilbeta(c);
  // CanopyFluxes uses the physical snow fraction for the emitted-ground
  // longwave mixture. frac_sno_eff is for the ground thermodynamics, and
  // differs from frac_sno when snow is patchy.
  const double frac_sno   = col.snowsoil.frac_sno(c);
  const double frac_h2osfc = col.frac_h2osfc(c);
  const double snow_depth = col.snowsoil.snow_depth(c);
  const double t_h2osfc   = col.t_h2osfc(c);
  const double emg        = col.emg(c);
  const double qg_snow    = col.qg_snow(c);
  const double qg_soil    = col.qg_soil(c);
  const double qg_h2osfc  = col.qg_h2osfc(c);
  const int    snl        = col.snowsoil.snl(c);

  // Top snow / soil temperatures for component flux decomposition
  // t_soisno/h2osoi_* here are the NLEVTOT views, which keep ELM's ordering:
  // the top snow layer is NLEVSNO + snl, not -snl-1. The latter is the H7
  // snow-slot convention and belongs only to the _sno arrays; used on an
  // ELM-ordered array it picks an INACTIVE slot (0 for snl = -1) and reads
  // zero, which made the snow surface look infinitely cold.
  const int top_snow_idx = (snl < 0) ? (NLEVSNO + snl) : NLEVSNO;
  const double t_top_snow = col.t_soisno(c, top_snow_idx);
  const double t_soil1    = col.t_soisno(c, NLEVSNO);

  // ── Patch-level state ─────────────────────────────────────────────
  const double thm         = patch.thm(p);
  const double forc_hgt_u  = patch.forc_hgt_u_patch(p);
  const double emv         = patch.emv(p);
  const double elai        = patch.elai(p);
  const double esai        = patch.esai(p);
  const double laisun      = patch.laisun(p);
  const double laisha      = patch.laisha(p);
  const double sabv        = patch.sabv(p);
  const double fwet        = patch.fwet(p);
  const double fdry        = patch.fdry(p);
  const double htop_val    = patch.htop(p);
  const double dleaf       = patch.dleaf(p);
  const double displa_val  = patch.displa(p);
  const double z0mv_val    = patch.z0mv(p);
  const double z0hv_val    = patch.z0hv(p);
  const double z0qv_val    = patch.z0qv(p);

  // In/out state
  double t_veg   = patch.t_veg(p);
  double h2ocan  = patch.h2ocan(p);
  double btran = patch.btran(p);
  const int fvn  = patch.frac_veg_nosno(p);

  // ── LW radiation coefficients ─────────────────────────────────────
  const double air = emv * (1.0 + (1.0 - emv) * (1.0 - emg)) * forc_lwrad;
  double bir = -(2.0 - emv * (1.0 - emg)) * emv * SB;
  double cir = emv * emg * SB;
  // fineTOP: emission per unit horizontal area of a sloped surface.
  // ELM: CanopyFluxesMod :: CanopyFluxes (use_finetop_rad)
  const bool finetop = col.use_finetop;
  const double cos_slope = finetop ? col.cos_slope(c) : 1.0;
  if (finetop) {
    bir = bir / cos_slope;
    cir = cir / cos_slope;
  }

  // ── QSat at initial leaf temperature ──────────────────────────────
  double es_l, esdT_l, qsatl, qsatldT;
  QSat(t_veg, forc_pbot, es_l, esdT_l, qsatl, qsatldT);

  // ── Wind speed at reference height ────────────────────────────────
  const double ur = fmax(1.0, Kokkos::sqrt(forc_u * forc_u
                                         + forc_v * forc_v
                                         + ugust * ugust));

  // ── Initialize canopy air ─────────────────────────────────────────
  double taf  = (t_grnd + thm) / 2.0;
  double qaf  = (forc_q + qg_val) / 2.0;
  double delq = qg_val - qaf;

  const double dth  = thm - taf;
  const double dqh  = forc_q - qaf;
  const double dthv = dth * (1.0 + 0.61 * forc_q) + 0.61 * forc_th * dqh;

  const double zldis = forc_hgt_u - displa_val;

  // ── MoninObukIni ──────────────────────────────────────────────────
  double um, obu_val;
  MoninObukIni(ur, thv, dthv, zldis, z0mv_val, um, obu_val);

  // ── Iteration state ───────────────────────────────────────────────
  int nmozsgn = 0;
  double del_val = 0.0, del2_val = 0.0;
  double efeb = 0.0;
  double obuold = 0.0;

  // Convergence tracking: save state when each patch converges
  bool converged = false;
  double sv_t_veg = 0.0, sv_obu = 0.0, sv_um = 0.0;
  double sv_qsatl = 0.0, sv_qsatldT = 0.0;
  double sv_wtg = 0.0, sv_wta0 = 0.0, sv_wtl0 = 0.0, sv_wtal = 0.0;
  double sv_wtgq = 0.0, sv_wtlq0 = 0.0, sv_wtaq0 = 0.0, sv_wtalq = 0.0;
  double sv_dth = 0.0, sv_dqh = 0.0, sv_delq = 0.0;
  double sv_rb = 0.0, sv_tlbef = 0.0, sv_dt_veg = 0.0;
  double sv_eflx_sh_veg = 0.0;
  double sv_qflx_evap_veg = 0.0, sv_qflx_tran_veg = 0.0;
  double sv_ustar = 0.0, sv_temp1 = 0.0, sv_temp2 = 0.0;
  // ELM's u10 comes from the last FrictionVelocity call; ugust_total is the
  // gustiness that call was given (CanopyFluxesMod ugust_total).
  double u10_val = 0.0, ugust_total = ugust;
  // ELM: CanopyFluxes local fm and frictionvel_vars%u10_patch, the dust
  // model's 10-m wind, from the last FrictionVelocity call like u10_elm.
  double fm = 0.0, u10_dust = 0.0;
  double sv_temp12m = 0.0, sv_temp22m = 0.0;
  double sv_ram1 = 0.0;
  double sv_rssun = 0.0, sv_rssha = 0.0;
  // BGC mode (B7a): the converged Photosynthesis outputs, kept like rssun.
  double psnsun_val = 0.0, psnsha_val = 0.0, lmrsun_val = 0.0, lmrsha_val = 0.0;
  double sv_psnsun = 0.0, sv_psnsha = 0.0, sv_lmrsun = 0.0, sv_lmrsha = 0.0;
  double ch4cond_val = 0.0, sv_ch4cond = 0.0;  // ELM: CanopyFluxes grnd_ch4_cond (use_lch4)
  double num_iter_val = 0.0;

  // Last-iteration values (always updated)
  double ustar_val = 0.0, temp1_val = 0.0, temp2_val = 0.0;
  double temp12m_val = 0.0, temp22m_val = 0.0;
  double ram1_val = 0.0, rb_val = 0.0;
  double tlbef = 0.0, dt_veg_val = 0.0;
  double eflx_sh_veg_val = 0.0;
  double qflx_evap_veg_val = 0.0, qflx_tran_veg_val = 0.0;
  double rssun_val = 0.0, rssha_val = 0.0;
  double wtg = 0.0, wta0 = 0.0, wtl0 = 0.0, wtal = 0.0;
  double wtgq = 0.0, wtlq0 = 0.0, wtaq0 = 0.0, wtalq = 0.0;
  double dth_val = 0.0, dqh_val = 0.0;

  // Plant hydraulics: what stays the same over the iteration. vegwp, like
  // btran, carries from one iterate to the next and is stored after the loop:
  // the loop stops at the converged iterate, so neither needs a snapshot.
  PhsPlant plant;
  double vegwp[NVEGWCS];
  if (useHydrStress) {
    for (int i = 0; i < NVEGWCS; ++i) {
      plant.par.kmax[i]  = patch.phs.kmax(p, i);
      plant.par.psi50[i] = patch.phs.psi50(p, i);
      plant.par.ck[i]    = patch.phs.ck(p, i);
      vegwp[i]           = patch.phs.vegwp(p, i);
    }
    for (int j = 0; j < NLEVSOI; ++j) {
      plant.k_soil_root[j] = patch.phs.k_soil_root(p, j);
      plant.smp[j]         = col.phs.smp_l(c, j);
      plant.z[j]           = col.thermal.zc_soi(c, j);
    }
    plant.laisun    = laisun;
    plant.laisha    = laisha;
    plant.elai      = elai;
    plant.esai      = esai;
    plant.tsai      = patch.tsai(p);
    plant.htop      = htop_val;
    plant.fdry      = fdry;
    plant.forc_pbot = forc_pbot;
    plant.forc_rho  = forc_rho;
    plant.tgcm      = thm;
  }

  // ================================================================
  //  NEWTON-RAPHSON ITERATION LOOP (ITMAX = 41)
  // ================================================================
  for (int it = 0; it < ITMAX; ++it) {

    // ── FrictionVelocity ────────────────────────────────────────────
    // Note: for canopy, forc_hgt_t == forc_hgt_u, z0h == z0hv, z0q == z0qv
    FrictionVelocity(forc_hgt_u, forc_hgt_u, forc_hgt_u,
                     displa_val, z0mv_val, z0hv_val, z0qv_val,
                     obu_val, ur, um,
                     ustar_val, temp1_val, temp2_val,
                     temp12m_val, temp22m_val);
    u10_val = RemoveGustiness(ComputeU10WithGusts(um, zldis, z0mv_val, obu_val, ustar_val),
                              um, ugust_total);
    u10_dust = ComputeU10Dust(forc_hgt_u, displa_val, obu_val, ur, ustar_val, it == 0, fm);

    // ── Aerodynamic resistances ─────────────────────────────────────
    tlbef = t_veg;
    del2_val = del_val;

    ram1_val = 1.0 / (ustar_val * ustar_val / um);
    const double rah_above = 1.0 / (temp1_val * ustar_val);
    const double raw_above = 1.0 / (temp2_val * ustar_val);

    // ── Bulk boundary layer resistance of leaves ────────────────────
    const double uaf = um * Kokkos::sqrt(1.0 / (ram1_val * um));
    const double cf  = 0.01 / (Kokkos::sqrt(uaf) * Kokkos::sqrt(dleaf));
    rb_val = 1.0 / (cf * uaf);

    // ── Under-canopy turbulence (Sakaguchi & Zeng 2008) ─────────────
    const double w_val = Kokkos::exp(-(elai + esai));
    const double csoilb = VKC / (0.13 * Kokkos::pow(z0mg * uaf / 1.5e-5, 0.45));
    const double ri = GRAV * htop_val * (taf - t_grnd) / (taf * uaf * uaf);

    const double ricsoilc = ((taf - t_grnd) > 0.0)
        ? CSOILC / (1.0 + RIA_CF * fmin(ri, 10.0))
        : CSOILC;
    const double csoilcn = csoilb * w_val + ricsoilc * (1.0 - w_val);

    const double rah_below = 1.0 / (csoilcn * uaf);
    const double raw_below = rah_below;
    ch4cond_val = 1.0 / (raw_above + raw_below);

    // ── Stomatal resistance for this iterate ────────────────────────
    //
    // ELM recomputes this every iteration "to account for differences in eah,
    // tv" (CanopyFluxesMod:973). t_veg and rb have both just changed, so a
    // resistance from any earlier iterate is the wrong one.
    //
    // With photosynthesis off, the caller-supplied trajectory is read instead:
    // that is what the validation harness feeds and what the rsmax0
    // placeholder writes, so an existing caller is unaffected.
    // Soybean stress (AgroIBIS): ELM scales btran before the sunlit AND before
    // the shaded solve, in every iteration, so it compounds towards 1. Kept.
    if (soybean) btran = fmin(1.0, btran * 1.25);
    if (usePhotosynthesis) {
      PhotoInput pin;
      pin.t_veg       = t_veg;
      pin.t10         = patch.t10(p);
      pin.tgcm        = thm;
      pin.forc_pbot   = forc_pbot;
      pin.btran       = btran;
      pin.rb          = rb_val;
      pin.dayl_factor = patch.dayl_factor(p);
      // esat at the current leaf temperature, and the canopy air vapour
      // pressure: ELM's svpts and eah, formed at this same point in the loop.
      pin.esat_tv     = es_l;
      pin.eair        = forc_pbot * qaf / 0.622;
      pin.oair        = patch.oair(p);
      pin.cair        = patch.cair(p);
      pin.tlai_z      = patch.tlai_z(p);

      PhotoPftParams pft;
      pft.c3psn    = patch.ps_c3psn(p);
      pft.leafcn   = patch.ps_leafcn(p);
      pft.flnr     = patch.ps_flnr(p);
      pft.fnitr    = patch.ps_fnitr(p);
      pft.slatop   = patch.ps_slatop(p);
      pft.qe       = patch.ps_qe(p);
      pft.theta_cj = patch.ps_theta_cj(p);
      pft.bbbopt   = patch.ps_bbbopt(p);
      pft.mbbopt   = patch.ps_mbbopt(p);

      if (useHydrStress) {
        // Both leaves, btran and transpiration come from one solve.
        PhsInput hin;
        hin.t_veg        = pin.t_veg;
        hin.t10          = pin.t10;
        hin.rb           = pin.rb;
        hin.dayl_factor  = pin.dayl_factor;
        hin.esat_tv      = pin.esat_tv;
        hin.eair         = pin.eair;
        hin.oair         = pin.oair;
        hin.cair         = pin.cair;
        hin.parsun_z     = patch.parsun_z(p);
        hin.parsha_z     = patch.parsha_z(p);
        hin.laisun_z     = laisun;
        hin.laisha_z     = laisha;
        hin.vcmaxcintsun = patch.vcmaxcintsun(p);
        hin.vcmaxcintsha = patch.vcmaxcintsha(p);
        plant.qsatl = qsatl;
        plant.qaf   = qaf;
        PhsOutput hout{};
        PhotosynthesisHydraulicStressPatch(hin, plant, pft, photoUniform, vegwp, hout);
        rssun_val  = hout.sun.rs;
        rssha_val  = hout.sha.rs;
        psnsun_val = hout.sun.psn;
        psnsha_val = hout.sha.psn;
        lmrsun_val = hout.sun.lmr;
        lmrsha_val = hout.sha.lmr;
        btran = hout.btran;
        qflx_tran_veg_val = hout.qflx_tran_veg;
        if (soybean) btran = fmin(1.0, btran * 1.25);
      } else {
        PhotoOutput pout{};
        pin.par_z     = patch.parsun_z(p);
        pin.lai_z     = laisun;
        pin.vcmaxcint = patch.vcmaxcintsun(p);
        PhotosynthesisPatch(pin, pft, photoUniform, pout);
        rssun_val = pout.rs;
        psnsun_val = pout.psn;
        lmrsun_val = pout.lmr;

        if (soybean) btran = fmin(1.0, btran * 1.25);
        pin.btran     = btran;
        pin.par_z     = patch.parsha_z(p);
        pin.lai_z     = laisha;
        pin.vcmaxcint = patch.vcmaxcintsha(p);
        PhotosynthesisPatch(pin, pft, photoUniform, pout);
        rssha_val = pout.rs;
        psnsha_val = pout.psn;
        lmrsha_val = pout.lmr;
      }
    } else {
      rssun_val = patch.rssun_iter(p, it);
      rssha_val = patch.rssha_iter(p, it);
    }

    // ── Sensible heat conductances ──────────────────────────────────
    const double wta  = 1.0 / rah_above;
    const double wtl  = (elai + esai) / rb_val;
    wtg = 1.0 / rah_below;
    const double wtshi = 1.0 / (wta + wtl + wtg);
    wtl0 = wtl * wtshi;
    const double wtg0 = wtg * wtshi;
    wta0 = wta * wtshi;

    const double wtga = wta0 + wtg0;
    wtal = wta0 + wtl0;

    // ── Fraction of potential evaporation from leaf ──────────────────
    double rppdry = 0.0;
    if (fdry > 0.0) {
      rppdry = fdry * rb_val * (laisun / (rb_val + rssun_val)
                                + laisha / (rb_val + rssha_val)) / elai;
    }

    const double efpot = forc_rho * wtl * (qsatl - qaf);

    // Under plant hydraulics qflx_tran_veg is the solver's and is only read.
    double rpp;
    if (!useHydrStress) qflx_tran_veg_val = 0.0;
    if (efpot > 0.0) {
      if (btran > BTRAN0) {
        rpp = rppdry + fwet;
        if (!useHydrStress) qflx_tran_veg_val = efpot * rppdry;
      } else {
        rpp = fwet;
      }
      rpp = fmin(rpp, (qflx_tran_veg_val + h2ocan / dtime) / efpot);
    } else {
      rpp = 1.0;
    }

    // ── Latent heat conductances ────────────────────────────────────
    const double wtaq  = static_cast<double>(fvn) / raw_above;
    const double wtlq  = static_cast<double>(fvn) * (elai + esai) / rb_val * rpp;

    // Litter layer resistance (Sakaguchi)
    const double fsno_dl = snow_depth / Z_DL;
    const double elai_dl = LAI_DL * (1.0 - fmin(fsno_dl, 1.0));
    const double rdl = (1.0 - Kokkos::exp(-elai_dl)) / (0.004 * uaf);

    // Ground latent heat conductance with Lee-Pielke beta
    wtgq = (delq < 0.0)
        ? static_cast<double>(fvn) / (raw_below + rdl)
        : soilbeta * static_cast<double>(fvn) / (raw_below + rdl);

    const double wtsqi = 1.0 / (wtaq + wtlq + wtgq);
    const double wtgq0 = wtgq * wtsqi;
    wtlq0 = wtlq * wtsqi;
    wtaq0 = wtaq * wtsqi;

    const double wtgaq = wtaq0 + wtgq0;
    wtalq = wtaq0 + wtlq0;

    // ── Energy fluxes ───────────────────────────────────────────────
    const double dc1 = forc_rho * CPAIR * wtl;
    const double dc2 = HVAP * forc_rho * wtlq;

    const double efsh = dc1 * (wtga * t_veg - wtg0 * t_grnd - wta0 * thm);
    double efe  = dc2 * (wtgaq * qsatl - wtgq0 * qg_val - wtaq0 * forc_q);

    // Limit efe sign changes (damping)
    double erre = 0.0;
    if (efe * efeb < 0.0) {
      const double efeold = efe;
      efe = 0.1 * efeold;
      erre = efe - efeold;
    }

    // Fractionate ground-emitted longwave
    const double lw_grnd = frac_sno * ElmPow4(t_top_snow)
        + (1.0 - frac_sno - frac_h2osfc) * ElmPow4(t_soil1)
        + frac_h2osfc * ElmPow4(t_h2osfc);

    // Newton-Raphson update for t_veg
    dt_veg_val = (sabv + air + bir * ElmPow4(t_veg)
                  + cir * lw_grnd - efsh - efe)
               / (-4.0 * bir * ElmPow3(t_veg)
                  + dc1 * wtga
                  + dc2 * wtgaq * qsatldT);

    t_veg = tlbef + dt_veg_val;
    del_val = Kokkos::fabs(dt_veg_val);
    double err = 0.0;

    // Clamp large temperature changes
    if (del_val > DELMAX) {
      const double safe_del = (del_val > 0.0) ? del_val : 1.0;
      dt_veg_val = DELMAX * dt_veg_val / safe_del;
      t_veg = tlbef + dt_veg_val;
      err = sabv + air + bir * ElmPow3(tlbef) * (tlbef + 4.0 * dt_veg_val)
            + cir * lw_grnd
            - (efsh + dc1 * wtga * dt_veg_val)
            - (efe + dc2 * wtgaq * qsatldT * dt_veg_val);
    }

    // ── Fluxes from leaves to canopy space ──────────────────────────
    const double efpot2 = forc_rho * wtl * (
        wtgaq * (qsatl + qsatldT * dt_veg_val)
        - wtgq0 * qg_val - wtaq0 * forc_q);
    qflx_evap_veg_val = rpp * efpot2;

    // Evaporative limits
    if (!useHydrStress)
      qflx_tran_veg_val = (efpot2 > 0.0 && btran > BTRAN0)
          ? efpot2 * rppdry : 0.0;
    const double ecidif = fmax(0.0,
        qflx_evap_veg_val - qflx_tran_veg_val - h2ocan / dtime);
    qflx_evap_veg_val = fmin(qflx_evap_veg_val,
        qflx_tran_veg_val + h2ocan / dtime);

    // Sensible heat from vegetation
    eflx_sh_veg_val = efsh + dc1 * wtga * dt_veg_val
                      + err + erre + HVAP * ecidif;

    // ── QSat update ─────────────────────────────────────────────────
    QSat(t_veg, forc_pbot, es_l, esdT_l, qsatl, qsatldT);

    // ── Canopy air temperature and humidity ─────────────────────────
    taf  = wtg0 * t_grnd + wta0 * thm + wtl0 * t_veg;
    qaf  = wtlq0 * qsatl + wtgq0 * qg_val + forc_q * wtaq0;

    // ── Obukhov length update ───────────────────────────────────────
    dth_val  = thm - taf;
    dqh_val  = forc_q - qaf;
    delq     = wtalq * qg_val - wtlq0 * qsatl - wtaq0 * forc_q;

    const double tstar   = temp1_val * dth_val;
    const double qstar   = temp2_val * dqh_val;
    const double thvstar = tstar * (1.0 + 0.61 * forc_q) + 0.61 * forc_th * qstar;
    double zeta = zldis * VKC * GRAV * thvstar / (ustar_val * ustar_val * thv);

    if (zeta >= 0.0) {
      // Stable
      zeta = fmax(0.01, fmin(zeta, 2.0));
      um   = fmax(ur, 0.1);
    } else {
      // Unstable
      zeta = fmax(-100.0, fmin(zeta, -0.01));
      const double arg = fmax(-GRAV * ustar_val * thvstar * ZII_CF / thv, 0.0);
      const double wc  = BETA_CF * Kokkos::pow(arg, 0.333);
      um = Kokkos::sqrt(ur * ur + wc * wc);
      ugust_total = Kokkos::sqrt(ugust * ugust + wc * wc);
    }
    obu_val = zldis / zeta;

    // Obukhov sign change counter
    if (obuold * obu_val < 0.0) {
      ++nmozsgn;
    }
    if (nmozsgn >= 4) {
      obu_val = zldis / (-0.01);
    }
    obuold = obu_val;

    // ── Convergence test (after ITMIN-1 iterations) ─────────────────
    if (it >= (ITMIN - 1)) {
      const double dele = Kokkos::fabs(efe - efeb);
      efeb = efe;
      const double det = fmax(del_val, del2_val);
      const bool converged_now = (det < DTMIN) && (dele < DLEMIN);

      if (converged_now && !converged) {
        // Save snapshot of converged state
        converged = true;
        sv_t_veg = t_veg;
        sv_obu = obu_val;
        sv_um = um;
        sv_qsatl = qsatl;
        sv_qsatldT = qsatldT;
        sv_wtg = wtg;
        sv_wta0 = wta0;
        sv_wtl0 = wtl0;
        sv_wtal = wtal;
        sv_wtgq = wtgq;
        sv_wtlq0 = wtlq0;
        sv_wtaq0 = wtaq0;
        sv_wtalq = wtalq;
        sv_dth = dth_val;
        sv_dqh = dqh_val;
        sv_delq = delq;
        sv_rb = rb_val;
        sv_tlbef = tlbef;
        sv_dt_veg = dt_veg_val;
        sv_eflx_sh_veg = eflx_sh_veg_val;
        sv_qflx_evap_veg = qflx_evap_veg_val;
        sv_qflx_tran_veg = qflx_tran_veg_val;
        sv_ustar = ustar_val;
        sv_temp1 = temp1_val;
        sv_temp2 = temp2_val;
        sv_temp12m = temp12m_val;
        sv_temp22m = temp22m_val;
        sv_ram1 = ram1_val;
        sv_rssun = rssun_val;
        sv_rssha = rssha_val;
        sv_psnsun = psnsun_val; sv_psnsha = psnsha_val;
        sv_lmrsun = lmrsun_val; sv_lmrsha = lmrsha_val;
        sv_ch4cond = ch4cond_val;
        num_iter_val = static_cast<double>(it + 2);
        // ELM drops a converged patch from the iteration filter, so it
        // iterates no further. Everything read after the loop is restored
        // from the snapshot just taken, so further iterations only cost:
        // running all ITMAX (41) of them, two photosynthesis solves each,
        // made CanopyFluxes 2.6x ELM's time on global f09 (2026-11-08).
        break;
      }
    }
    // Track num_iter for non-converged patches
    if (it >= (ITMIN - 1) && !converged) {
      num_iter_val = static_cast<double>(it + 2);
    }

  }  // end iteration loop

  // ================================================================
  //  RESTORE CONVERGED STATE
  // ================================================================
  if (converged) {
    t_veg         = sv_t_veg;
    obu_val       = sv_obu;
    um            = sv_um;
    qsatl         = sv_qsatl;
    qsatldT       = sv_qsatldT;
    wtg           = sv_wtg;
    wta0          = sv_wta0;
    wtl0          = sv_wtl0;
    wtal          = sv_wtal;
    wtgq          = sv_wtgq;
    wtlq0         = sv_wtlq0;
    wtaq0         = sv_wtaq0;
    wtalq         = sv_wtalq;
    dth_val       = sv_dth;
    dqh_val       = sv_dqh;
    delq          = sv_delq;
    rb_val        = sv_rb;
    tlbef         = sv_tlbef;
    dt_veg_val    = sv_dt_veg;
    eflx_sh_veg_val   = sv_eflx_sh_veg;
    qflx_evap_veg_val = sv_qflx_evap_veg;
    qflx_tran_veg_val = sv_qflx_tran_veg;
    ustar_val     = sv_ustar;
    temp1_val     = sv_temp1;
    temp2_val     = sv_temp2;
    temp12m_val   = sv_temp12m;
    temp22m_val   = sv_temp22m;
    ram1_val      = sv_ram1;
    rssun_val     = sv_rssun;
    rssha_val     = sv_rssha;
    psnsun_val    = sv_psnsun;
    psnsha_val    = sv_psnsha;
    lmrsun_val    = sv_lmrsun;
    lmrsha_val    = sv_lmrsha;
    ch4cond_val   = sv_ch4cond;
  }

  // ================================================================
  //  POST-ITERATION COMPUTATIONS
  // ================================================================

  // ── Ground-emitted longwave for post-iteration ────────────────────
  const double lw_grnd_post = frac_sno * ElmPow4(t_top_snow)
      + (1.0 - frac_sno - frac_h2osfc) * ElmPow4(t_soil1)
      + frac_h2osfc * ElmPow4(t_h2osfc);

  // ── Ground fluxes ────────────────────────────────────────────────
  const double delt = wtal * t_grnd - wtl0 * t_veg - wta0 * thm;

  patch.taux(p) = -forc_rho * forc_u / ram1_val;
  patch.tauy(p) = -forc_rho * forc_v / ram1_val;

  patch.eflx_sh_grnd(p) = CPAIR * forc_rho * wtg * delt;

  // Component sensible heat fluxes
  const double delt_snow = wtal * t_top_snow - wtl0 * t_veg - wta0 * thm;
  patch.eflx_sh_snow(p) = CPAIR * forc_rho * wtg * delt_snow;

  const double delt_soil = wtal * t_soil1 - wtl0 * t_veg - wta0 * thm;
  patch.eflx_sh_soil(p) = CPAIR * forc_rho * wtg * delt_soil;

  const double delt_h2osfc = wtal * t_h2osfc - wtl0 * t_veg - wta0 * thm;
  patch.eflx_sh_h2osfc(p) = CPAIR * forc_rho * wtg * delt_h2osfc;

  // ── Ground evaporation ────────────────────────────────────────────
  patch.qflx_evap_soi(p) = forc_rho * wtgq * delq;

  // Component latent heat fluxes
  const double delq_snow = wtalq * qg_snow - wtlq0 * qsatl - wtaq0 * forc_q;
  patch.qflx_ev_snow(p) = forc_rho * wtgq * delq_snow;

  const double delq_soil = wtalq * qg_soil - wtlq0 * qsatl - wtaq0 * forc_q;
  patch.qflx_ev_soil(p) = forc_rho * wtgq * delq_soil;

  const double delq_h2osfc = wtalq * qg_h2osfc - wtlq0 * qsatl - wtaq0 * forc_q;
  patch.qflx_ev_h2osfc(p) = forc_rho * wtgq * delq_h2osfc;

  // ── Vegetation fluxes ─────────────────────────────────────────────
  patch.eflx_sh_veg(p) = eflx_sh_veg_val;
  patch.qflx_evap_veg(p) = qflx_evap_veg_val;
  patch.qflx_tran_veg(p) = qflx_tran_veg_val;

  // ── 2-m diagnostics ───────────────────────────────────────────────
  const double t_ref2m_val = thm + temp1_val * dth_val * (1.0 / temp12m_val - 1.0 / temp1_val);
  patch.t_ref2m(p)   = t_ref2m_val;

  const double q_ref2m_val = forc_q + temp2_val * dqh_val * (1.0 / temp22m_val - 1.0 / temp2_val);
  patch.q_ref2m(p) = q_ref2m_val;

  // 2-m relative humidity via QSat
  double es_2m, esdT_2m, qs_2m, qsdT_2m;
  QSat(t_ref2m_val, forc_pbot, es_2m, esdT_2m, qs_2m, qsdT_2m);
  const double rh_ref2m_val = fmin(100.0, q_ref2m_val / qs_2m * 100.0);
  patch.rh_ref2m(p)   = rh_ref2m_val;

  // ── Downward / upward longwave radiation ──────────────────────────
  if (finetop) {
    // ELM: CanopyFluxesMod :: CanopyFluxes (use_finetop_rad dlrad/ulrad)
    patch.dlrad(p) = (1.0 - emv) * emg * forc_lwrad
        + emv * emg * SB * ElmPow3(tlbef) * (tlbef + 4.0 * dt_veg_val) / cos_slope;

    patch.ulrad(p) = ((1.0 - emg) * (1.0 - emv) * (1.0 - emv) * forc_lwrad
        + emv * (1.0 + (1.0 - emg) * (1.0 - emv))
          * SB * ElmPow3(tlbef) * (tlbef + 4.0 * dt_veg_val) / cos_slope
        + emg * (1.0 - emv) * SB * lw_grnd_post / cos_slope);
  } else {
  patch.dlrad(p) = (1.0 - emv) * emg * forc_lwrad
      + emv * emg * SB * ElmPow3(tlbef) * (tlbef + 4.0 * dt_veg_val);

  patch.ulrad(p) = (1.0 - emg) * (1.0 - emv) * (1.0 - emv) * forc_lwrad
      + emv * (1.0 + (1.0 - emg) * (1.0 - emv))
        * SB * ElmPow3(tlbef) * (tlbef + 4.0 * dt_veg_val)
      + emg * (1.0 - emv) * SB * lw_grnd_post;
  }

  // ── Ground flux derivatives (for soil temperature solver) ─────────
  const double cgrnds_val = CPAIR * forc_rho * wtg * wtal;
  const double cgrndl_val = forc_rho * wtgq * wtalq * dqgdT;
  patch.cgrnds(p) = cgrnds_val;
  patch.cgrndl(p) = cgrndl_val;
  patch.cgrnd(p)  = cgrnds_val + cgrndl_val * htvp;

  // ── Aerodynamic resistance and MO outputs ─────────────────────────
  patch.ram1(p)     = ram1_val;
  patch.rb1(p)      = rb_val;
  patch.ustar(p)    = ustar_val;
  patch.obu(p)      = obu_val;
  patch.um_patch(p) = um;
  patch.fvdiag.u10_elm(p) = u10_val;
  patch.fvdiag.fv(p)      = ustar_val;
  patch.fvdiag.u10(p)     = u10_dust;

  // ── Stomatal resistance outputs ───────────────────────────────────
  patch.rssun(p) = rssun_val;
  patch.rssha(p) = rssha_val;

  // ── BGC mode (B7a): ELM's photosyns_vars psn/lmr, as the converged
  // iteration's Photosynthesis calls left them ──
  if (patch.ch4cond.grnd_ch4_cond.data() != nullptr) patch.ch4cond.grnd_ch4_cond(p) = ch4cond_val;
  if (usePhotosynthesis && patch.photoCN.psnsun.data() != nullptr) {
    patch.photoCN.psnsun(p) = psnsun_val;
    patch.photoCN.psnsha(p) = psnsha_val;
    patch.photoCN.lmrsun(p) = lmrsun_val;
    patch.photoCN.lmrsha(p) = lmrsha_val;
  }

  // ── Update canopy water and leaf temperature ──────────────────────
  patch.h2ocan(p) = fmax(0.0, h2ocan + (qflx_tran_veg_val - qflx_evap_veg_val) * dtime);
  patch.t_veg(p)  = t_veg;
  // ELM keeps the scaled value (its BTRAN); every other patch is unchanged.
  if (soybean || useHydrStress) patch.btran(p) = btran;
  if (useHydrStress)
    for (int i = 0; i < NVEGWCS; ++i) patch.phs.vegwp(p, i) = vegwp[i];
}

} // namespace KELM

#endif // KELM_CANOPY_FLUXES_IMPL_H
