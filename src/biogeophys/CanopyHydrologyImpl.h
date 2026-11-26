/// @file CanopyHydrologyImpl.h
/// Per-entity CanopyHydrology kernels for natural-vegetation columns/patches.
///
/// Translates the non-urban, non-lake path of ELM CanopyHydrologyMod.F90 /
/// ELMpy canopy_hydrology.py into KOKKOS_INLINE_FUNCTION kernels.
///
/// Four kernels:
///   1. CanopyInterceptionPatch — patch-level canopy interception & throughfall
///   2. FracWetPatch            — patch-level wet/dry canopy fractions
///   3. CanopyHydrologyColumn   — column-level snow depth/SWE/frac_sno update
///   4. FracH2OSfcColumn        — column-level Newton-Raphson for surface water
///
/// Reference: components/elm/src/biogeophys/CanopyHydrologyMod.F90
/// ELMpy:     elmpy/biogeophys/canopy_hydrology.py

#ifndef KELM_CANOPY_HYDROLOGY_IMPL_H
#define KELM_CANOPY_HYDROLOGY_IMPL_H

#include "main/Constants.h"
#include "main/SnowIndexing.h"
#include "utils/DataTypes.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

// ========================================================================
// 1. CanopyInterceptionPatch — per-patch canopy interception & throughfall
// ========================================================================

/// Compute canopy interception, throughfall, and ground precipitation for a
/// single non-urban natural-vegetation patch.
///
/// @param p       0-based patch index
/// @param col     Column-level data (reads do_capsnow)
/// @param patch   Patch-level data (reads/writes h2ocan and output fluxes)
/// @param dtime   Timestep length [s]
///
/// All patches are assumed non-urban, non-lake, soil/crop (natural-vegetation
/// columns in the kELM design exclude urban and lake).
// ELM: CanopyHydrologyMod :: CanopyHydrology (interception and throughfall block)
KOKKOS_INLINE_FUNCTION
void CanopyInterceptionPatch(
    const int p,
    const NaturalColumnData &col,
    const NaturalPatchData &patch,
    const Real dtime) {

  // Column for this patch
  const int c = patch.patch_column(p);

  // Read patch-level inputs
  const Real forc_rain_p = patch.forc_rain(p);
  const Real forc_snow_p = patch.forc_snow(p);
  const Real elai_p      = patch.elai(p);
  const Real esai_p      = patch.esai(p);
  const int  fvn         = patch.frac_veg_nosno(p);
  const Real dewmx_p     = patch.dewmx(p);
  Real       h2ocan_p    = patch.h2ocan(p);

  // Column-level flag
  const int do_capsnow_c = col.snowsoil.do_capsnow(c);

  const Real total_precip = forc_rain_p + forc_snow_p;

  // --- Interception for vegetated patches with precipitation ---
  const bool active = (fvn == 1) && (total_precip > 0.0);

  Real fracsnow = 0.0;
  Real fracrain = 0.0;
  Real prec_intr = 0.0;
  Real through_snow = 0.0;
  Real through_rain = 0.0;
  Real candrip = 0.0;

  if (active) {
    const Real safe_precip = Kokkos::fmax(total_precip, 1.0e-30);
    fracsnow = forc_snow_p / safe_precip;
    fracrain = forc_rain_p / safe_precip;

    // Interception capacity and coefficient
    const Real h2ocanmx = dewmx_p * (elai_p + esai_p);
    const Real fpi = 0.25 * (1.0 - Kokkos::exp(-0.5 * (elai_p + esai_p)));

    // Throughfall and interception
    through_snow = forc_snow_p * (1.0 - fpi);
    through_rain = forc_rain_p * (1.0 - fpi);
    prec_intr = total_precip * fpi;

    // Update canopy water storage
    h2ocan_p = Kokkos::fmax(0.0, h2ocan_p + dtime * prec_intr);

    // Canopy drip (excess over capacity)
    const Real xrun = (h2ocan_p - h2ocanmx) / dtime;
    if (xrun > 0.0) {
      candrip = xrun;
      h2ocan_p = h2ocanmx;
    }
  }

  // --- Precipitation onto ground ---
  Real grnd_snow = 0.0;
  Real grnd_rain = 0.0;

  if (fvn == 0) {
    // Bare ground: all precip goes directly to ground
    grnd_snow = forc_snow_p;
    grnd_rain = forc_rain_p;
  } else {
    // Vegetated: throughfall + canopy drip partitioned by snow/rain fraction
    grnd_snow = through_snow + candrip * fracsnow;
    grnd_rain = through_rain + candrip * fracrain;
  }

  const Real grnd_total = grnd_snow + grnd_rain;

  // --- Snow capping (ice-sheet dynamics, rare for soil/crop) ---
  Real snow_onto_ground = grnd_snow;
  Real rain_onto_ground = grnd_rain;
  if (do_capsnow_c != 0) {
    snow_onto_ground = 0.0;
    rain_onto_ground = 0.0;
  }

  // --- Write outputs ---
  patch.h2ocan(p)              = h2ocan_p;
  patch.qflx_prec_intr(p)     = prec_intr;
  patch.qflx_prec_grnd(p)     = grnd_total;
  patch.qflx_snow_grnd_patch(p) = snow_onto_ground;
  patch.qflx_rain_grnd_patch(p) = rain_onto_ground;
  // ELM: a capped column sends what reaches the ground to the capping
  // fluxes (ice runoff), not to the pack; SoilFluxes adds dew and frost to
  // them. Without this the capped precipitation left the water balance.
  patch.qflx_snwcp_liq(p) = (do_capsnow_c != 0) ? grnd_rain : 0.0;
  patch.qflx_snwcp_ice(p) = (do_capsnow_c != 0) ? grnd_snow : 0.0;
}

// ========================================================================
// 2. FracWetPatch — per-patch wet/dry canopy fractions
// ========================================================================

/// Compute wet and dry fractions of vegetated canopy for a single patch.
///
/// @param p     0-based patch index
/// @param patch Patch-level data (reads h2ocan/elai/esai/dewmx/frac_veg_nosno,
///              writes fwet/fdry)
///
/// Fortran ref: CanopyHydrologyMod::FracWet
// ELM: CanopyHydrologyMod :: FracWet
/// The glacier patch's part of CanopyHydrology: no canopy (h2ocan and the
/// interception fluxes 0, ELM's istice branch), all precipitation reaches
/// the ice, and a capped column sends it to the capping fluxes. Also the
/// p2c onto the column (one patch of weight 1) and FracWet (0, 0).
/// `g` is the merged glacier container (patch p = column p).
// ELM: CanopyHydrologyMod :: CanopyHydrology (patch loop, istice)
template <class Glc>
KOKKOS_INLINE_FUNCTION
void CanopyHydrologyPatchGlacier(const int p, const Glc &g) {
  const Real snow = g.forc_snow(p);
  const Real rain = g.forc_rain(p);
  const bool capped = g.snowsoil.do_capsnow(p) != 0;
  g.h2ocan(p)               = 0.0;
  g.qflx_prec_intr(p)       = 0.0;
  g.qflx_prec_grnd(p)       = snow + rain;
  g.qflx_snow_grnd_patch(p) = capped ? 0.0 : snow;
  g.qflx_rain_grnd_patch(p) = capped ? 0.0 : rain;
  g.qflx_snwcp_liq(p)       = capped ? rain : 0.0;
  g.qflx_snwcp_ice(p)       = capped ? snow : 0.0;
  g.snowsoil.qflx_snow_grnd(p) = g.qflx_snow_grnd_patch(p);
  g.snowsoil.qflx_rain_grnd(p) = g.qflx_rain_grnd_patch(p);
  g.qflx_prec_grnd_col(p)      = g.qflx_prec_grnd(p);
  g.fwet(p) = 0.0;
  g.fdry(p) = 0.0;
}

KOKKOS_INLINE_FUNCTION
void FracWetPatch(
    const int p,
    const NaturalPatchData &patch) {

  const int  fvn    = patch.frac_veg_nosno(p);
  const Real h2ocan = patch.h2ocan(p);
  const Real elai   = patch.elai(p);
  const Real esai   = patch.esai(p);
  const Real dewmx  = patch.dewmx(p);

  Real fwet = 0.0;
  Real fdry = 0.0;

  if (fvn == 1) {
    const Real vegt = elai + esai;
    if (h2ocan > 0.0 && vegt > 0.0 && dewmx > 0.0) {
      const Real dewmxi = 1.0 / dewmx;
      // fwet = min(1, (dewmxi/vegt * h2ocan)^0.666666666666)
      //
      // THE EXPONENT IS ELM'S LITERAL, NOT 2/3. CanopyHydrologyMod:762 writes
      // 0.666666666666_r8 -- twelve sixes, truncated -- which differs from the
      // nearest double to 2/3 by 1.0e-12 relative. Through x^a that lands as
      // 1.1-1.5e-12 on fwet, just over the 1e-12 the suite compares at.
      // Writing 2.0/3.0 here is arguably more accurate and is still wrong for
      // this purpose: the port exists to reproduce ELM, and a gratuitous
      // difference costs the tolerance that would otherwise catch a real one.
      // If the truncation is ever worth fixing, fix it in both.
      const Real arg = (dewmxi / vegt) * h2ocan;
      fwet = Kokkos::fmin(Kokkos::pow(arg, 0.666666666666), 1.0);
    }
    if (vegt > 0.0) {
      fdry = (1.0 - fwet) * elai / vegt;
    }
  }

  patch.fwet(p) = fwet;
  patch.fdry(p) = fdry;
}

// ========================================================================
// 3. CanopyHydrologyColumn — per-column snow depth / SWE / frac_sno update
// ========================================================================

/// Update snow depth, h2osno, int_snow, frac_sno, and initialise new snow
/// layers for a single natural-vegetation column.
///
/// @param c     0-based column index
/// @param col   Column-level data (reads/writes snow state)
/// @param dtime Timestep length [s]
///
/// Fortran ref: CanopyHydrologyMod lines 442–720 (column loop)
/// ELMpy ref:   canopy_hydrology.py lines 397–598
///
/// Assumes non-urban, non-lake, soil/crop columns (Phase 3.1 pilot).
/// Wetland warm-reset and ice paths are stubbed with TODO markers.
// ELM: CanopyHydrologyMod :: CanopyHydrology
KOKKOS_INLINE_FUNCTION
void CanopyHydrologyColumn(
    const int c,
    const SnowSoilColumnData &col,
    const Real dtime,
    const bool urbpoi = false,     // ELM: lun_pp%urbpoi (urban surface, Stage 6.7)
    const bool glacier = false) {  // ELM: lun_pp%itype == istice (glacier surface)

  // --- Read column inputs ---
  const int  do_capsnow    = col.do_capsnow(c);
  const Real n_melt_c      = col.n_melt(c);
  const Real qflx_snow_grnd_c = col.qflx_snow_grnd(c);
  const Real qflx_snow_melt_c = col.qflx_snow_melt(c);
  const Real forc_t_c      = col.forc_t_col(c);

  // ELM CanopyHydrologyMod, "save initial snow content": zero for inactive
  // layers, liq+ice for active ones, saved before anything updates the pack.
  // SnowCompaction's melt term differences against it. swe_old is an
  // ELM-ordered NLEVTOT array, so H7 slots go through ElmSnowSlot().
  {
    const int nsnow_now = -col.snl(c);
    for (int sslot = 0; sslot < NLEVSNO; ++sslot) {
      const int e = ElmSnowSlot(sslot);
      col.swe_old(c, e) = (sslot < nsnow_now)
          ? (col.h2osoi_liq_sno(c, sslot) + col.h2osoi_ice_sno(c, sslot))
          : 0.0;
    }
  }

  Real h2osno     = col.h2osno(c);
  Real snow_depth = col.snow_depth(c);
  // ELM's temp_snow_depth (CanopyHydrologyMod.F90:512), saved before anything
  // updates the pack so the depth increment attributable to this step's
  // snowfall can be recovered at :640 as dz_snowf.
  const Real temp_snow_depth = snow_depth;
  Real int_snow   = col.int_snow(c);
  Real frac_sno   = col.frac_sno(c);
  int  snl        = col.snl(c);

  // --- Bulk density of new snow (bifall) [kg/m³] ---
  // Fortran: NewSnowBulkDensity (inlined here)
  Real bifall;
  if (forc_t_c > TFRZ + 2.0) {
    bifall = 50.0 + 1.7 * Kokkos::pow(17.0, 1.5);
  } else if (forc_t_c > TFRZ - 15.0) {
    const Real tdiff = Kokkos::fmax(forc_t_c - TFRZ + 15.0, 0.0);
    bifall = 50.0 + 1.7 * Kokkos::pow(tdiff, 1.5);
  } else {
    bifall = 50.0;
  }

  const Real newsnow = qflx_snow_grnd_c * dtime;
  // ELM: `real(r8) :: accum_factor` then `accum_factor=0.1`
  // (CanopyHydrologyMod.F90:172, :548). `0.1` without `_r8` is a
  // single-precision literal, so ELM runs with 0.1f widened to double,
  // 0.10000000149011612 -- 1.5e-8 above 0.1. Matching the twin as compiled:
  // with 0.1 here, frac_sno/int_snow/soilbeta drift 1e-9..1e-12 from ELM.
  constexpr Real accum_factor = static_cast<Real>(0.1f);

  // ── Branch selection ──────────────────────────────────────────────
  Real frac_sno_eff;

  if (do_capsnow != 0) {
    // ---- capsnow path ----
    frac_sno = 1.0;
    int_snow = 500.0;
    // snow_depth unchanged (dz_snowf = 0)
    // h2osno unchanged
  } else if (h2osno > 0.0) {
    // ---- existing snow, non-capsnow ----
    int_snow = Kokkos::fmax(int_snow, h2osno);
    const Real snowmelt = qflx_snow_melt_c * dtime;

    // -- melt update to frac_sno --
    if (snowmelt > 0.0) {
      const Real smr = Kokkos::fmin(1.0, h2osno / Kokkos::fmax(int_snow, 1.0e-30));
      const Real acos_arg = Kokkos::fmin(1.0, 2.0 * smr - 1.0);
      frac_sno = 1.0 - Kokkos::pow(Kokkos::acos(acos_arg) / RPI, n_melt_c);
    }

    // -- new snow accumulation update to frac_sno --
    if (newsnow > 0.0) {
      frac_sno = 1.0 - (1.0 - Kokkos::tanh(accum_factor * newsnow)) * (1.0 - frac_sno);
    }

    // -- update int_snow after accumulation --
    if (newsnow > 0.0) {
      const Real fsno_safe = Kokkos::fmax(frac_sno, 1.0e-6);
      Real cos_term = 0.5 * (Kokkos::cos(RPI * Kokkos::pow(1.0 - fsno_safe, 1.0 / n_melt_c)) + 1.0);
      cos_term = Kokkos::fmax(cos_term, 1.0e-30);
      const Real temp_intsnow = (h2osno + newsnow) / cos_term;
      int_snow = Kokkos::fmin(1.0e8, temp_intsnow);
    }

    // -- update snow_depth: subgridflag==1 and non-urban spreads the new
    //    snow over the snow-covered fraction; urban columns take ELM's
    //    else branch, a uniform layer --
    if (urbpoi) {
      snow_depth = snow_depth + newsnow / bifall;
    } else if (frac_sno > 0.0) {
      snow_depth = snow_depth + newsnow / (bifall * frac_sno);
    } else {
      snow_depth = 0.0;
    }

    // -- update h2osno / int_snow with new snowfall --
    h2osno   += newsnow;
    int_snow += newsnow;

  } else if (newsnow > 0.0) {
    // ---- no existing snow, but new snow arrives ----
    frac_sno = Kokkos::tanh(accum_factor * newsnow);

    // int_snow from cos-based formula
    const Real fsno_safe = Kokkos::fmax(frac_sno, 1.0e-6);
    Real cos_term = 0.5 * (Kokkos::cos(RPI * Kokkos::pow(1.0 - fsno_safe, 1.0 / n_melt_c)) + 1.0);
    cos_term = Kokkos::fmax(cos_term, 1.0e-30);
    const Real temp_intsnow = newsnow / cos_term;
    int_snow = Kokkos::fmin(1.0e8, temp_intsnow);

    // snow_depth (subgridflag==1, non-urban; urban: ELM's else branch)
    const Real z_avg = newsnow / bifall;
    snow_depth = (!urbpoi && frac_sno > 0.0) ? z_avg / frac_sno : newsnow / bifall;

    // update h2osno / int_snow
    h2osno   += newsnow;
    int_snow += newsnow;

  } else {
    // ---- no snow and no new snow ----
    snow_depth = 0.0;
    frac_sno   = 0.0;
    // h2osno unchanged (already 0)
  }

  // -- non-capsnow: h2osno and int_snow already updated above --
  // (capsnow: no snowfall added)

  // ELM's dz_snowf (CanopyHydrologyMod.F90:521, :640): zero under capsnow,
  // otherwise the snow-depth change this step, which is what the existing
  // top snow layer thickens by below.
  const Real dz_snowf = (do_capsnow != 0)
                      ? 0.0
                      : (snow_depth - temp_snow_depth) / dtime;

  // TODO: wetland warm override (ltype == ISTWET && t_grnd > TFRZ → zero snow)
  // Skipped for Phase 3.1 pilot (no wetland columns in 2×1 Brazil)

  // -- frac_sno_eff: for soil/crop = frac_sno; for others (urban, glacier)
  //    = 1.0 (ELM tests col_pp%is_soil .or. is_crop) --
  frac_sno_eff = (urbpoi || glacier) ? 1.0 : frac_sno;

  // -- new snow layer initialisation --
  // ELM CanopyHydrologyMod: the condition alone is not the whole block. ELM
  // also gives the new layer its geometry and state, and omitting that left
  // the layer born with dz = 0 and t_soisno = 0 K, which dragged the ground
  // temperature toward absolute zero from the step it first appeared (G2).
  //
  // ELM's snow index j = 0 -- the soil-adjacent layer, and the only one that
  // exists when snl = -1 -- is slot 0 under the H7 convention.
  int newnode = 0;
  if (snl == 0 && qflx_snow_grnd_c > 0.0 && frac_sno * snow_depth >= 0.01) {
    newnode = 1;
    snl = -1;
    constexpr int NEW_SNOW_SLOT = 0;   // soil-adjacent (H7)
    // dz_sno only. The combined col.dz is ELM-ordered and rebuilt from the
    // split views (RefreshCombinedFromSplit); writing it here with an H7 slot
    // hit the wrong layer and was overwritten at the next gather anyway (C2).
    col.dz_sno(c, NEW_SNOW_SLOT)         = snow_depth;
    col.t_soisno_sno(c, NEW_SNOW_SLOT)   = Kokkos::fmin(TFRZ, forc_t_c);
    col.h2osoi_ice_sno(c, NEW_SNOW_SLOT) = h2osno;
    col.h2osoi_liq_sno(c, NEW_SNOW_SLOT) = 0.0;
    // frac_iceold is ELM-ordered over NLEVTOT, like swe_old and imelt.
    col.frac_iceold(c, ElmSnowSlot(NEW_SNOW_SLOT)) = 1.0;
    col.snw_rds(c, NEW_SNOW_SLOT)        = SNW_RDS_MIN;
  }

  // "The change of ice partial density of surface node due to precipitation"
  // -- ELM CanopyHydrologyMod.F90:705-708. Only the ice part of the snowfall
  // goes in here; SnowWater adds the liquid later.
  //
  // kELM did not have this block at all, and the omission destroyed snow
  // mass on every step after the first: bulk h2osno was incremented with
  // newsnow above, the per-layer arrays were not, and CombineSnowLayers then
  // RESUMS h2osno from those layers (SnowHydrologyImpl, the resum G12 traced
  // to that routine). So each snowfall event was added to the bulk and thrown
  // away again a few kernels later. The per-kernel water budget shows it
  // directly: -94 mm attributed to `snowlayers` over four 1x1_glc months,
  // with no flux to match, against a snowpack ELM grows to 74 mm and kELM
  // to 28. 1x1_brazil never sees it -- snl is 0 there in every step, so
  // this branch is unreachable.
  if (snl < 0 && newnode == 0) {
    const int jtop = -snl - 1;   // top (surface) snow layer under H7
    col.h2osoi_ice_sno(c, jtop) += newsnow;
    col.dz_sno(c, jtop) += dz_snowf * dtime;
    // ELM updates dz here but leaves z/zi until Combine/Divide, so its
    // SoilTemperature places the top layer as it was before this snowfall.
    // Recorded for ExpandSoilTemperatureNaturalState, which consumes it.
    col.dz_snowf_top(c) = dz_snowf * dtime;
  }

  // --- Write column outputs ---
  col.h2osno(c)       = h2osno;
  col.snow_depth(c)   = snow_depth;
  col.int_snow(c)     = int_snow;
  col.frac_sno(c)     = frac_sno;
  col.frac_sno_eff(c) = frac_sno_eff;
  col.snl(c)          = snl;
}

// ========================================================================
// 4. FracH2OSfcColumn — per-column surface water fraction (Newton-Raphson)
// ========================================================================

/// Compute fractional area of surface water using Newton-Raphson for a single
/// natural-vegetation column.
///
/// @param c   0-based column index
/// @param col Column-level data (reads h2osfc/micro_sigma/h2osno/frac_sno/
///            frac_sno_eff, writes frac_h2osfc and frac_h2osfc_act, moves a
///            vanishing pond into the top soil layer and may adjust
///            frac_sno/frac_sno_eff)
///
/// Fortran ref: CanopyHydrologyMod::FracH2OSfc (lines 802-920)
/// ELMpy ref:   canopy_hydrology.py _frac_h2osfc (lines 140-215)
///
/// Assumes all natural columns are soil/crop (Phase 3.1 pilot).
// ELM: CanopyHydrologyMod :: FracH2OSfc
template <class Col>
KOKKOS_INLINE_FUNCTION
void FracH2OSfcColumn(
    const int c,
    const Col &col) {

  // ELM computes standing water only on soil/crop columns; any other
  // (the glacier) gets frac_h2osfc = 0 and keeps its snow fractions.
  if (col.lun_itype(c) == ISTICE) {
    col.frac_h2osfc(c) = 0.0;
    col.frac_h2osfc_act(c) = 0.0;
    return;
  }

  constexpr Real min_h2osfc = 1.0e-8;
  constexpr Real sqrt2      = 1.4142135623730951;  // sqrt(2)
  constexpr Real inv_sqrt2pi = 0.3989422804014327; // 1/sqrt(2*pi)

  const Real h2osfc  = col.h2osfc(c);
  const Real h2osno  = col.snowsoil.h2osno(c);
  Real frac_sno      = col.snowsoil.frac_sno(c);
  Real frac_sno_eff  = col.snowsoil.frac_sno_eff(c);
  Real frac_h2osfc   = 0.0;

  // All natural columns assumed soil/crop (is_soil_or_crop = true)
  if (h2osfc > min_h2osfc) {
    // sigma in mm (micro_sigma is in m → ×1000)
    const Real sigma = 1.0e3 * col.micro_sigma(c);
    const Real sigma_safe = Kokkos::fmax(sigma, 1.0e-30);

    // Newton-Raphson: solve for d such that integral = h2osfc
    Real d = 0.0;
    for (int k = 0; k < 10; ++k) {
      const Real z = d / (sigma_safe * sqrt2);
      const Real erf_val = Kokkos::erf(z);
      const Real fd = 0.5 * d * (1.0 + erf_val)
                    + sigma_safe * inv_sqrt2pi * Kokkos::exp(-d * d / (2.0 * sigma_safe * sigma_safe))
                    - h2osfc;
      Real dfdd = 0.5 * (1.0 + erf_val);
      if (Kokkos::fabs(dfdd) < 1.0e-30) dfdd = 1.0e-30;
      d = d - fd / dfdd;
    }

    frac_h2osfc = 0.5 * (1.0 + Kokkos::erf(d / (sigma_safe * sqrt2)));
  } else {
    // ELM moves a vanishing pond into the top soil layer
    // (CanopyHydrologyMod.F90:882-885). Its flux, qflx_h2osfc2topsoi,
    // only feeds BeTR/EMI, so it is not kept.
    col.snowsoil.h2osoi_liq_soi(c, 0) += h2osfc;
    col.h2osfc(c) = 0.0;
  }

  // Fraction before the snow adjustment; use_modified_infil's ponded
  // runoff reads it (SoilHydrologyMod.F90:566, CanopyHydrologyMod.F90:888).
  col.frac_h2osfc_act(c) = frac_h2osfc;

  // --- Adjust frac_sno vs frac_h2osfc when they conflict ---
  if (frac_sno > (1.0 - frac_h2osfc) && h2osno > 0.0) {
    if (frac_h2osfc > 0.01) {
      frac_h2osfc = Kokkos::fmax(1.0 - frac_sno, 0.01);
    }
    frac_sno     = 1.0 - frac_h2osfc;
    frac_sno_eff = frac_sno;
  }

  // --- Write outputs ---
  col.frac_h2osfc(c) = frac_h2osfc;
  col.snowsoil.frac_sno(c)    = frac_sno;
  col.snowsoil.frac_sno_eff(c) = frac_sno_eff;
}

} // namespace KELM

#endif // KELM_CANOPY_HYDROLOGY_IMPL_H
