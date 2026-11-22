#ifndef KELM_CANOPY_TEMPERATURE_IMPL_H
#define KELM_CANOPY_TEMPERATURE_IMPL_H

/// @file CanopyTemperatureImpl.h
/// Per-column and per-patch KOKKOS_INLINE_FUNCTION kernels for
/// CanopyTemperature (non-urban, non-lake natural soil/crop columns).
///
/// Translated from ELMpy canopy_temperature.py.  Natural-only simplification:
/// all columns are soil/crop → soilbeta always uses Lee-Pielke path,
/// emg is always blended (never from data file), no urban humidity reduction.

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"
#include "biogeophys/QSat.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

/// The glacier (istice) column's part of CanopyTemperature's column loop,
/// after t_ssbef is saved. ELM takes its non-soil branches here: soilbeta 1
/// (calc_soilevap_stress), no humidity reduction (qred = 1) with qg from
/// t_grnd, soilalpha spval, emissivity 0.97. A glacier column has no
/// standing water, so frac_h2osfc is 0 and t_grnd is the snow/ice blend.
// ELM: CanopyTemperatureMod :: CanopyTemperature (column loop, istice)
// ELM: SurfaceResistanceMod :: calc_beta_leepielke1992 (istice: soilbeta = 1)
template <class Col>
KOKKOS_INLINE_FUNCTION
void CanopyTemperatureColumnGlacier(int c, const Col &col) {
  col.soilbeta(c) = 1.0;

  const int snl = col.snowsoil.snl(c);
  const int top_snow_idx = (snl < 0) ? (NLEVSNO + snl) : NLEVSNO;
  const double frac_sno_c     = col.snowsoil.frac_sno(c);
  const double frac_sno_eff_c = col.snowsoil.frac_sno_eff(c);
  const double frac_h2osfc_c  = col.frac_h2osfc(c);
  const double t_soil1        = col.t_soisno(c, NLEVSNO);
  double t_grnd_c;
  if (snl < 0) {
    t_grnd_c = frac_sno_eff_c * col.t_soisno(c, top_snow_idx)
             + (1.0 - frac_sno_eff_c - frac_h2osfc_c) * t_soil1
             + frac_h2osfc_c * col.t_h2osfc(c);
  } else {
    t_grnd_c = (1.0 - frac_h2osfc_c) * t_soil1 + frac_h2osfc_c * col.t_h2osfc(c);
  }
  col.t_grnd(c) = t_grnd_c;

  col.soilalpha(c) = SPVAL;

  const double forc_q = col.forc_q_col(c);
  double es, esdT, qsatg, qsatgdT;
  QSat(t_grnd_c, col.forc_pbot_col(c), es, esdT, qsatg, qsatgdT);
  double qg_val = qsatg;          // qred = 1
  double dqgdT_val = qsatgdT;
  if (qsatg > forc_q && forc_q > qsatg) {   // ELM's limiter, inert for qred = 1
    qg_val = forc_q;
    dqgdT_val = 0.0;
  }
  col.qg(c)        = qg_val;
  col.dqgdT(c)     = dqgdT_val;
  col.qg_snow(c)   = qg_val;
  col.qg_soil(c)   = qg_val;
  col.qg_h2osfc(c) = qg_val;

  col.emg(c) = 0.97;

  const double liq_top = col.h2osoi_liq(c, top_snow_idx);
  const double ice_top = col.h2osoi_ice(c, top_snow_idx);
  col.htvp(c) = (liq_top <= 0.0 && ice_top > 0.0) ? HSUB : HVAP;

  const double z0mg_val = (frac_sno_c > 0.0) ? ZSNO : ZLND;
  col.z0mg(c) = z0mg_val;
  col.z0hg(c) = z0mg_val;
  col.z0qg(c) = z0mg_val;

  col.zii(c) = 1000.0;
  col.thv(c) = col.forc_th_col(c) * (1.0 + 0.61 * forc_q);
}

/// Column-level CanopyTemperature kernel (sections 1–7 from ELMpy).
///
/// Computes: t_ssbef, soilbeta, t_grnd, surface humidity (QSat),
///           emg, htvp, z0mg, thv, zii.
///
/// Soil/crop columns and the glacier (istice) column; no urban, wetland or
/// lake branches. Templated on the column container so the glacier surface
/// (GlacierColumnData) runs the same source as the natural one.
// ELM: CanopyTemperatureMod :: CanopyTemperature (column loop)
template <class Col>
KOKKOS_INLINE_FUNCTION
void CanopyTemperatureColumn(int c, const Col &col) {
  using Kokkos::fmax;
  using Kokkos::fmin;

  // ── (1) Save previous temperatures ──────────────────────────────────
  for (int j = 0; j < NLEVTOT; ++j)
    col.t_ssbef(c, j) = col.t_soisno(c, j);
  col.t_h2osfc_bef(c) = col.t_h2osfc(c);

  if (col.lun_itype(c) == ISTICE) {
    CanopyTemperatureColumnGlacier(c, col);
    return;
  }

  // ── (2) Soilbeta (Lee-Pielke 1992) ─────────────────────────────────
  // For natural soil/crop columns: always in is_soil_crop branch.
  const int soil_top = NLEVSNO;  // index of soil layer 1 in combined array
  const double h2osoi_liq_top = col.h2osoi_liq(c, soil_top);
  const double h2osoi_ice_top = col.h2osoi_ice(c, soil_top);
  const double dz_top         = col.dz(c, soil_top);
  const double watsat0        = col.watsat(c, 0);
  const double watfc0         = col.watfc(c, 0);
  const double frac_sno_c     = col.snowsoil.frac_sno(c);
  const double frac_h2osfc_c  = col.frac_h2osfc(c);

  const double wx = (h2osoi_liq_top / DENH2O + h2osoi_ice_top / DENICE) / dz_top;

  double soilbeta_val;
  if (wx < watfc0) {
    double fac_fc = fmax(0.01, fmin(1.0, wx / watfc0));
    double cos_val = Kokkos::cos(RPI * fac_fc);
    soilbeta_val = (1.0 - frac_sno_c - frac_h2osfc_c)
                   * 0.25 * (1.0 - cos_val) * (1.0 - cos_val)
                   + frac_sno_c + frac_h2osfc_c;
  } else {
    soilbeta_val = 1.0;
  }
  col.soilbeta(c) = soilbeta_val;

  // ── (3) Ground temperature ──────────────────────────────────────────
  const int snl = col.snowsoil.snl(c);
  // t_soisno/h2osoi_* here are the NLEVTOT views, which keep ELM's ordering:
  // the top snow layer is NLEVSNO + snl, not -snl-1. The latter is the H7
  // snow-slot convention and belongs only to the _sno arrays; used on an
  // ELM-ordered array it picks an INACTIVE slot (0 for snl = -1) and reads
  // zero, which made the snow surface look infinitely cold.
  const int top_snow_idx = (snl < 0) ? (NLEVSNO + snl) : NLEVSNO;
  const double frac_sno_eff_c = col.snowsoil.frac_sno_eff(c);
  const double t_h2osfc_c     = col.t_h2osfc(c);
  const double t_top_snow     = col.t_soisno(c, top_snow_idx);
  const double t_soil1        = col.t_soisno(c, soil_top);

  double t_grnd_c;
  if (snl < 0) {
    t_grnd_c = frac_sno_eff_c * t_top_snow
             + (1.0 - frac_sno_eff_c - frac_h2osfc_c) * t_soil1
             + frac_h2osfc_c * t_h2osfc_c;
  } else {
    t_grnd_c = (1.0 - frac_h2osfc_c) * t_soil1
             + frac_h2osfc_c * t_h2osfc_c;
  }
  col.t_grnd(c) = t_grnd_c;

  // ── (4) Surface humidity via QSat ───────────────────────────────────
  const double forc_pbot = col.forc_pbot_col(c);
  const double forc_q    = col.forc_q_col(c);

  // Humidity reduction: compute hr from soil moisture
  double fac = fmax(0.01, fmin(1.0, wx / watsat0));
  double psit = -col.sucsat(c, 0) * Kokkos::pow(fac, -col.bsw(c, 0));
  psit = fmax(col.smpmin(c), psit);
  double hr = Kokkos::exp(psit / ROVERG / t_soil1);
  double qred = (1.0 - frac_sno_c - frac_h2osfc_c) * hr + frac_sno_c + frac_h2osfc_c;
  col.soilalpha(c) = qred;

  // QSat at snow surface
  double es_snow, esdT_snow, qsatg_snow, qsdT_snow;
  QSat(t_top_snow, forc_pbot, es_snow, esdT_snow, qsatg_snow, qsdT_snow);
  double qg_snow_val = qsatg_snow;
  double dqgdT_acc   = frac_sno_c * qsdT_snow;

  // QSat at soil surface
  double es_soil, esdT_soil, qsatg_soil, qsdT_soil;
  QSat(t_soil1, forc_pbot, es_soil, esdT_soil, qsatg_soil, qsdT_soil);
  // Limiter: if qsatg > forc_q > hr*qsatg → saturate
  if (qsatg_soil > forc_q && forc_q > hr * qsatg_soil) {
    qsatg_soil = forc_q;
    qsdT_soil  = 0.0;
  }
  double qg_soil_val = hr * qsatg_soil;
  dqgdT_acc += (1.0 - frac_sno_c - frac_h2osfc_c) * hr * qsdT_soil;

  // For columns with no snow layers, set qg_snow = qg_soil
  if (snl >= 0) {
    qg_snow_val = qg_soil_val;
    // Fortran: dqgdT = (1-frac_h2osfc)*hr*dqgdT (uses accumulated)
    dqgdT_acc = (1.0 - frac_h2osfc_c) * hr * dqgdT_acc;
  }

  // QSat at h2osfc surface
  double es_h2o, esdT_h2o, qsatg_h2o, qsdT_h2o;
  QSat(t_h2osfc_c, forc_pbot, es_h2o, esdT_h2o, qsatg_h2o, qsdT_h2o);
  double qg_h2osfc_val = qsatg_h2o;
  dqgdT_acc += frac_h2osfc_c * qsdT_h2o;

  // Combined qg
  double qg_val = frac_sno_eff_c * qg_snow_val
                + (1.0 - frac_sno_eff_c - frac_h2osfc_c) * qg_soil_val
                + frac_h2osfc_c * qg_h2osfc_val;

  col.qg(c)         = qg_val;
  col.qg_snow(c)    = qg_snow_val;
  col.qg_soil(c)    = qg_soil_val;
  col.qg_h2osfc(c)  = qg_h2osfc_val;
  col.dqgdT(c)      = dqgdT_acc;

  // ── (5) Ground emissivity and latent heat ───────────────────────────
  // Natural (non-urban, non-ice): blend
  col.emg(c) = (1.0 - frac_sno_c) * 0.96 + frac_sno_c * 0.97;

  // htvp: sublimation if top layer has no liquid but has ice
  const double liq_top = col.h2osoi_liq(c, top_snow_idx);
  const double ice_top = col.h2osoi_ice(c, top_snow_idx);
  col.htvp(c) = (liq_top <= 0.0 && ice_top > 0.0) ? HSUB : HVAP;

  // ── (6) Ground roughness lengths ────────────────────────────────────
  double z0mg_val = (frac_sno_c > 0.0) ? ZSNO : ZLND;
  col.z0mg(c) = z0mg_val;
  col.z0hg(c) = z0mg_val;
  col.z0qg(c) = z0mg_val;

  // ── (7) Virtual potential temperature and boundary height ───────────
  const double forc_th = col.forc_th_col(c);
  col.zii(c) = 1000.0;
  col.thv(c) = forc_th * (1.0 + 0.61 * forc_q);
}

/// The glacier patch's part of CanopyTemperature's patch loops: bare ice,
/// pft 0, so z0m = displa = 0 and emv = 0; forcing heights over the ice
/// roughness (ELM's istice branch: forc_hgt + z0mg); fluxes zeroed.
/// `g` is the merged glacier container (patch p = column p).
// ELM: CanopyTemperatureMod :: CanopyTemperature (patch loops, istice)
template <class Glc>
KOKKOS_INLINE_FUNCTION
void CanopyTemperaturePatchGlacier(int p, const Glc &g) {
  g.eflx_sh_tot(p)   = 0.0;
  g.eflx_lh_tot(p)   = 0.0;
  g.eflx_sh_veg(p)   = 0.0;
  g.cgrnd(p)         = 0.0;
  g.cgrnds(p)        = 0.0;
  g.cgrndl(p)        = 0.0;
  g.qflx_evap_tot(p) = 0.0;
  g.qflx_evap_veg(p) = 0.0;
  g.qflx_tran_veg(p) = 0.0;
  const double h = g.forc_hgt(p) + g.z0mg(p);
  g.forc_hgt_u_patch(p) = h;
  g.forc_hgt_t_patch(p) = h;
  g.forc_hgt_q_patch(p) = h;
  g.thm(p) = g.forc_t_col(p) + 0.0098 * h;
}

/// Patch-level CanopyTemperature kernel (sections 8–13 from ELMpy).
///
/// Computes: z0m/displa from PFT params, zero flux arrays, emv,
///           z0mv/z0hv/z0qv, forcing height adjustments, thm.
///
/// Natural soil/crop patches only — no urban/wetland/ice/lake branches.
// ELM: CanopyTemperatureMod :: CanopyTemperature (patch loop)
KOKKOS_INLINE_FUNCTION
void CanopyTemperaturePatch(int p,
                            const NaturalColumnData &col,
                            const NaturalPatchData &patch,
                            const Array1DReal &z0mr_pft,
                            const Array1DReal &displar_pft) {

  const int pft = patch.patch_itype(p);
  const double htop_p = patch.htop(p);

  // ── (8) Vegetation roughness and displacement height ────────────────
  const double z0m_val   = z0mr_pft(pft) * htop_p;
  const double displa_val = displar_pft(pft) * htop_p;
  patch.z0m(p)    = z0m_val;
  patch.displa(p) = displa_val;

  // ── (9) Initialize flux variables to zero ───────────────────────────
  patch.eflx_sh_tot(p)   = 0.0;
  patch.eflx_lh_tot(p)   = 0.0;
  patch.eflx_sh_veg(p)   = 0.0;
  patch.cgrnd(p)          = 0.0;
  patch.cgrnds(p)         = 0.0;
  patch.cgrndl(p)         = 0.0;
  patch.qflx_evap_tot(p) = 0.0;
  patch.qflx_evap_veg(p) = 0.0;
  patch.qflx_tran_veg(p) = 0.0;

  // ── (10) Vegetation emissivity ──────────────────────────────────────
  const double avmuir = 1.0;
  if (col.use_finetop) {
    // fineTOP: leaf and stem area projected onto the slope.
    // ELM: CanopyTemperatureMod :: CanopyTemperature (use_finetop_rad, non-urban)
    patch.emv(p) = 1.0 - Kokkos::exp(-(patch.elai(p) + patch.esai(p))
                                     * col.cos_slope(patch.patch_column(p)) / avmuir);
  } else {
    patch.emv(p) = 1.0 - Kokkos::exp(-(patch.elai(p) + patch.esai(p)) / avmuir);
  }

  // ── (11) Vegetation roughness lengths ───────────────────────────────
  patch.z0mv(p) = z0m_val;
  patch.z0hv(p) = z0m_val;
  patch.z0qv(p) = z0m_val;

  // ── (12) Forcing height adjustments ─────────────────────────────────
  const int c = patch.patch_column(p);
  const double z0mg_c = col.z0mg(c);
  const double forc_hgt = patch.forc_hgt_patch(p);

  const int frac_veg = patch.frac_veg_nosno(p);
  if (frac_veg == 0) {
    // Bare soil/crop: use ground roughness
    const double h = forc_hgt + z0mg_c + displa_val;
    patch.forc_hgt_u_patch(p) = h;
    patch.forc_hgt_t_patch(p) = h;
    patch.forc_hgt_q_patch(p) = h;
  } else {
    // Vegetated: use canopy roughness
    const double h = forc_hgt + z0m_val + displa_val;
    patch.forc_hgt_u_patch(p) = h;
    patch.forc_hgt_t_patch(p) = h;
    patch.forc_hgt_q_patch(p) = h;
  }

  // ── (13) Intermediate potential temperature ─────────────────────────
  patch.thm(p) = patch.forc_t(p) + 0.0098 * patch.forc_hgt_t_patch(p);
}

} // namespace KELM

#endif // KELM_CANOPY_TEMPERATURE_IMPL_H
