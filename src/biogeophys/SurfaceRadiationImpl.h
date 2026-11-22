/// @file SurfaceRadiationImpl.h
/// Per-patch SurfaceRadiation kernel (non-urban natural vegetation).
///
/// Translates the non-urban path of ELM SurfaceRadiationMod.F90 / ELMpy
/// surface_radiation.py into a `KOKKOS_INLINE_FUNCTION` that operates on
/// a single patch.
///
/// Called from `ComputeSurfaceRadiation()` in SurfaceRadiation.cpp via
/// `Kokkos::parallel_for` over all natural patches.
///
/// Reference: components/elm/src/biogeophys/SurfaceRadiationMod.F90
/// ELMpy:     elmpy/biogeophys/surface_radiation.py

#ifndef KELM_SURFACE_RADIATION_IMPL_H
#define KELM_SURFACE_RADIATION_IMPL_H

#include "main/Constants.h"
#include "main/SnowIndexing.h"
#include "utils/DataTypes.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Compute SurfaceRadiation for a single non-urban natural-vegetation patch.
///
/// @param p       0-based patch index
/// @param col     Column-level data (const views — inputs only)
/// @param patch   Patch-level data (views for both inputs and outputs)
///
/// All patches are assumed non-urban and soil/crop (Phase 1 pilot).
/// Urban and lake patches have their own radiation; the glacier patch runs
/// this kernel on the glacier container (kELMGlacier.cpp).
// ELM: SurfaceRadiationMod :: SurfaceRadiation
// Templated on the containers: the natural surface passes naturalCol and
// naturalPatch, the glacier surface its merged column for both.
template <class Col, class Patch>
KOKKOS_INLINE_FUNCTION
void SurfaceRadiationPatch(
    const int p,
    const Col &col,
    const Patch &patch) {

  constexpr int NLYR = NLEVSNO + 1; // 6

  // Column for this patch
  const int c = patch.patch_column(p);

  // Get column-level snow state
  const int snl_c     = col.snowsoil.snl(c);           // <= 0
  const Real depth    = col.snowsoil.snow_depth(c);
  // const Real frac   = col.frac_sno(c);     // unused when use_snicar_frc=F
  const bool has_snow = (snl_c < 0);
  const int n_active  = -snl_c;               // 0..5
  const int top_dyn   = n_active - 1;         // top non-buried snow layer idx

  // ── Accumulate canopy & ground absorption over VIS/NIR bands ─────────
  Real l_fsa       = 0.0;
  Real l_sabv      = 0.0;
  Real l_sabg      = 0.0;
  Real l_sabg_soil = 0.0;
  Real l_sabg_snow = 0.0;
  Real l_parveg    = 0.0;

  Real trd[NUMRAD] = {0.0, 0.0};
  Real tri[NUMRAD] = {0.0, 0.0};

  for (int ib = 0; ib < NUMRAD; ++ib) {
    // Absorbed by canopy
    const Real cad_ib = patch.forc_solad(p, ib) * patch.fabd(p, ib);
    const Real cai_ib = patch.forc_solai(p, ib) * patch.fabi(p, ib);
    l_sabv += cad_ib + cai_ib;
    l_fsa  += cad_ib + cai_ib;

    if (ib == 0) {
      l_parveg = cad_ib + cai_ib; // PAR = VIS band
    }


    // Transmitted = solar fluxes incident on ground
    trd[ib] = patch.forc_solad(p, ib) * patch.ftdd(p, ib);
    tri[ib] = patch.forc_solad(p, ib) * patch.ftid(p, ib)
            + patch.forc_solai(p, ib) * patch.ftii(p, ib);

    // Absorbed by soil ground
    const Real absrad_soil = trd[ib] * (1.0 - col.albsod(c, ib))
                           + tri[ib] * (1.0 - col.albsoi(c, ib));
    l_sabg_soil += absrad_soil;

    // Absorbed by snow ground
    const Real absrad_snow = trd[ib] * (1.0 - col.albsnd_hst(c, ib))
                           + tri[ib] * (1.0 - col.albsni_hst(c, ib));
    l_sabg_snow += absrad_snow;

    // Absorbed by ground (composite albedo)
    const Real absrad = trd[ib] * (1.0 - col.albgrd(c, ib))
                      + tri[ib] * (1.0 - col.albgri(c, ib));
    l_sabg  += absrad;
    l_fsa   += absrad;

    // No snow layers → sabg_snow = sabg_soil = sabg (after band loop)
    // (handled below, after the band accumulation is complete)
  }

  // No-snow override: when snl==0, sabg_snow = sabg_soil = sabg
  if (!has_snow) {
    l_sabg_snow = l_sabg;
    l_sabg_soil = l_sabg;
  }

  // Note: subgridflag==0 and deep-lake overrides are not implemented (Phase 1
  // pilot = natural vegetation only, subgridflag=1, no lakes).

  // ── Snow layer absorption (SNICAR) ──────────────────────────────────
  Real lyr[NLYR];

  if (has_snow) {
    // SNICAR distribution across layers.
    //
    // REFLECT. flx_abs* are ELM-ordered -- SNICAR indexes snl_top =
    // NLEVSNO+snl, snl_btm = NLEVSNO-1 (SnowSnicarRTImpl.h), and HarvestSnicar
    // scatters them without reflecting, as its comment says. Everything
    // downstream of `lyr` here is H7: top_dyn = n_active-1, the sabg_snl_sum
    // and sub_surf_abs_SW loops take slots 0..n_active-1, and the consumers of
    // patch.sabg_lyr read H7 (GroundHeatFluxImpl).
    //
    // Filling lyr[] straight from flx_abs* mixed the two. It was invisible
    // wherever the redistribution branch below fires -- that branch WRITES H7,
    // so it overwrote the mis-ordered profile with a consistent one. And it
    // fired almost always, because a partially-filled pack makes the
    // sabg_snl_sum loop read inactive ELM-ordered slots, giving a large `err`.
    // The exception is a FULL pack: at snl == -5 every slot is active, the sum
    // is order-independent, err is ~0, no redistribution -- and the raw
    // ELM-ordered profile reached the consumers inverted. On 1x1_glc in
    // December that put 30 W/m2 in the soil-adjacent layer and 0.15 at the top,
    // against ELM's 26.3/8.8 in the top two.
    for (int j = 0; j < NLYR; ++j) {
      const int e = (j < NLEVSNO) ? ElmSnowSlot(j) : NLEVSNO;
      lyr[j] = col.flx_absdv(c, e) * trd[0]    // direct VIS
             + col.flx_absdn(c, e) * trd[1]    // direct NIR
             + col.flx_absiv(c, e) * tri[0]    // diffuse VIS
             + col.flx_absin(c, e) * tri[1];   // diffuse NIR
    }

    // Compute sabg_snl_sum = sum over active snow layers + soil surface
    Real sabg_snl_sum = 0.0;
    for (int j = 0; j < n_active; ++j) {
      sabg_snl_sum += lyr[j];
    }
    sabg_snl_sum += lyr[NLEVSNO]; // soil surface layer

    // ── sub_surf_abs_SW: sub-surface fraction ─────────────────────
    // Everything below the topmost snow layer, soil included, over the
    // active total. From SNICAR's profile, BEFORE the redistribution below
    // rewrites lyr[] -- ELM accumulates it inside the same loop that builds
    // sabg_snl_sum (SurfaceRadiationMod.F90:606-623). It used to be computed
    // after, from the redistributed 75/25 or 60/40 split; since that branch
    // fires on every sunlit snow step (G30) the diagnostic was wrong on all of
    // them, by 12-33% on 1x1_glc ts 208-211. Diagnostic only: nothing reads it.
    Real ssw_raw = lyr[NLEVSNO]; // soil always included
    for (int j = 0; j < n_active - 1; ++j) {
      ssw_raw += lyr[j]; // sub-surface snow layers
    }
    col.sub_surf_abs_SW(c) = (sabg_snl_sum != 0.0) ? ssw_raw / sabg_snl_sum : 0.0;

    // ── Error redistribution ────────────────────────────────────────
    const Real err = sabg_snl_sum - l_sabg_snow;
    if (Kokkos::fabs(err) > 0.00001) {
      // Redistribute: use sabg_snow as the correct total
      for (int j = 0; j < NLYR; ++j) lyr[j] = 0.0;

      if (snl_c == -1) {
        // Single snow layer: 60% top, 40% soil
        lyr[0]       = l_sabg_snow * 0.6;
        lyr[NLEVSNO] = l_sabg_snow * 0.4;
      } else {
        // Multiple snow layers: 75% top, 25% second-from-top
        lyr[top_dyn]     = l_sabg_snow * 0.75;
        lyr[top_dyn - 1] = l_sabg_snow * 0.25;
      }
    }

    // ── Shallow snow override ─────────────────────────────────────
    // Phase 1: subgridflag==1, not a lake → shallow override only when
    // subgridflag==0.  For the pilot we skip this path.
    // (If subgridflag==0 or col_is_lake: override with sabg-based split.)
    // Left as a placeholder for Phase 2+.

  } else {
    // No snow: all absorption at soil surface
    for (int j = 0; j < NLYR; ++j) lyr[j] = 0.0;
    lyr[NLEVSNO] = l_sabg;
    col.sub_surf_abs_SW(c) = 0.0;
  }

  // ── Write sabg_lyr ──────────────────────────────────────────────────
  for (int j = 0; j < NLYR; ++j) {
    patch.sabg_lyr(p, j) = lyr[j];
  }

  // ── sabg_pen: energy penetrating the topmost snow/soil layer ────────
  // Phase 1: all patches are soil/crop
  const int top_pen = has_snow ? top_dyn : NLEVSNO;
  patch.sabg_pen(p) = l_sabg - lyr[top_pen];

  // ── Radiation diagnostics ───────────────────────────────────────────
  const Real rvis = patch.albd(p, 0) * patch.forc_solad(p, 0)
                  + patch.albi(p, 0) * patch.forc_solai(p, 0);
  const Real rnir = patch.albd(p, 1) * patch.forc_solad(p, 1)
                  + patch.albi(p, 1) * patch.forc_solai(p, 1);

  // ── Write patch-level outputs ───────────────────────────────────────
  patch.fsa(p)       = l_fsa;
  patch.fsr(p)       = rvis + rnir;
  patch.sabv(p)      = l_sabv;
  patch.sabg(p)      = l_sabg;
  patch.sabg_soil(p) = l_sabg_soil;
  patch.sabg_snow(p) = l_sabg_snow;
  patch.parveg(p)    = l_parveg;

  // fsun: pass-through (already set via setter before compute)

  // Diagnostics
  patch.fsds_vis_d(p) = patch.forc_solad(p, 0);
  patch.fsds_nir_d(p) = patch.forc_solad(p, 1);
  patch.fsds_vis_i(p) = patch.forc_solai(p, 0);
  patch.fsds_nir_i(p) = patch.forc_solai(p, 1);
  patch.fsr_vis_d(p)  = patch.albd(p, 0) * patch.forc_solad(p, 0);
  patch.fsr_nir_d(p)  = patch.albd(p, 1) * patch.forc_solad(p, 1);
  patch.fsr_vis_i(p)  = patch.albi(p, 0) * patch.forc_solai(p, 0);
  patch.fsr_nir_i(p)  = patch.albi(p, 1) * patch.forc_solai(p, 1);
}

} // namespace KELM

#endif // KELM_SURFACE_RADIATION_IMPL_H
