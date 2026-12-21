/// @file BalanceCheckImpl.h
/// BeginColWaterBalance — ELM BalanceCheckMod.F90:46.
///
/// ELM calls this near the top of the timestep (elm_driver.F90:559), before
/// any physics, so kELM dispatches it first in the kernel loop. It takes the
/// column's water inventory before anything moves; ColWaterBalanceCheck later
/// differences that against `endwb` plus the step's fluxes.
///
/// Natural (non-lake) columns only. ELM's urban branch drops h2osfc and the
/// aquifer from the inventory and is kept here because the check is cheap and
/// `ctype` is already to hand, but no kELM natural column is urban today.
#ifndef KELM_BALANCE_CHECK_IMPL_H
#define KELM_BALANCE_CHECK_IMPL_H

#include "biogeophys/BalanceCheckData.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// The column water inventory: canopy + snow + surface water + aquifer +
/// every soil layer's ice and liquid + stored plant water. Factored out so
/// that begwb, endwb's counterpart and the per-kernel water budget cannot
/// drift apart -- a budget computed with a different inventory than the
/// balance check would report leaks that are only bookkeeping.
///
/// Also refreshes h2ocan_col from the patch canopy, since the inventory
/// needs it current and it has no other producer at this point in the step.
// ELM: BalanceCheckMod :: BeginColWaterBalance / ColWaterBalanceCheck (water-inventory block)
KOKKOS_INLINE_FUNCTION
double ColumnWaterInventory(const BalanceCheckData &d, int c) {
  // p2c the patch canopy water. ELM uses subgridAveMod's p2c, a wtcol
  // average; wtcol > 0 is tested BEFORE the multiply because kELM carries
  // zero-weight patches holding junk and 0 * NaN is NaN.
  double h2ocan_c = 0.0;
  const int np = d.col_npfts(c);
  const int p0 = d.col_pfti(c);
  for (int pi = 0; pi < np; ++pi) {
    const int p = p0 + pi;
    if (d.wtcol(p) > 0.0) h2ocan_c += d.h2ocan(p) * d.wtcol(p);
  }
  d.h2ocan_col(c) = h2ocan_c;

  const int ct = d.ctype(c);
  const bool is_urban_no_perv =
      (ct == ICOL_ROOF || ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL ||
       ct == ICOL_ROAD_IMPERV);

  double wb = is_urban_no_perv
                  ? h2ocan_c + d.h2osno(c)
                  : h2ocan_c + d.h2osno(c) + d.h2osfc(c) + d.wa(c);

  const bool is_wall_roof =
      (ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL || ct == ICOL_ROOF);
  for (int j = 0; j < NLEVGRND; ++j) {
    if (is_wall_roof && j >= NLEVURB) continue;
    wb += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
  }

  // Zero unless FATES is active, but carried so the inventory matches
  // endwb's term for term.
  wb += d.total_plant_stored_h2o(c);
  return wb;
}

/// Write the current inventory into `wbal_inv`. Drives the per-kernel water
/// budget: call it between kernels and difference the results.
// kELM-only: per-kernel water-budget diagnostic
inline void WaterInventoryColumn(const BalanceCheckData &d) {
  Kokkos::parallel_for(
      "WaterInventory", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        d.wbal_inv(c) = ColumnWaterInventory(d, c);
      });
  Kokkos::fence();
}

// ELM: BalanceCheckMod :: BeginColWaterBalance
inline void BeginColWaterBalanceColumn(const BalanceCheckData &d) {
  Kokkos::parallel_for(
      "BeginColWaterBalance", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        d.begwb(c) = ColumnWaterInventory(d, c);

        // The snow balance's reference mass. ELM takes it in elm_drv_init
        // (elm_driver.F90:1794), which runs at :725 -- after this routine at
        // :595 -- but nothing between the two touches h2osno; CanopyHydrology
        // is the first kernel that does. Taking it here keeps the pair
        // (begwb, h2osno_old) at one instant and under one dispatch, so a
        // kernel list that runs the balance check without its prerequisite
        // fails the same way for both.
        d.h2osno_old(c) = d.h2osno(c);
        // ELM decides here (elm_drv_init) whether to cap the snow this step:
        // a pack over h2osno_max sends the step's precipitation, dew and
        // frost to the capping fluxes instead (use_firn_percolation... off).
        // It was never ported; no natural column reaches 1000 mm, but a
        // glacier cold-starts at h2osno_max.
        d.do_capsnow(c) = (d.h2osno(c) > H2OSNO_MAX) ? 1 : 0;
      });
  Kokkos::fence();
}

// ======================================================================
// ColWaterBalanceCheck — ELM BalanceCheckMod.F90:148
// ======================================================================
//
// ELM calls this after the hydrology is finished (elm_driver.F90:1333), so
// kELM runs it last in the step. Natural, non-urban columns only.
//
// One piece of ELM's routine is deliberately NOT ported:
//
//   The abort-on-exceedance logic. ELM calls endrun when |errh2o| passes a
//   tolerance; that is driver policy, not physics. kELM records the errors
//   as fields and lets the caller decide, which also means a run that does
//   not conserve still finishes and writes a tape showing where and by how
//   much -- more useful than a stack trace.
// ELM: BalanceCheckMod :: ColWaterBalanceCheck
inline void ColWaterBalanceCheckColumn(const BalanceCheckData &d) {
  const double dt = d.dtime;

  // ── Water: endwb - begwb against the step's fluxes ──
  Kokkos::parallel_for(
      "ColWaterBalanceCheck", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        if (!d.col_active(c)) {
          d.errh2o(c) = 0.0;
          d.dwb(c) = 0.0;
          return;
        }
        const int t = d.col_topounit(c);
        const int g = d.col_gridcell(c);

        // ELM's errh2o, with the terms this configuration does not have
        // dropped rather than carried as always-zero views: over-supply
        // (two-way irrigation only), the hillslope uphill/downhill
        // pair and qflx_lateral (no hillslope hydrology), the river and
        // ocean drain terms (no two-way coupling), and qflx_ice_runoff_xs,
        // which ELM only populates under
        // use_firn_percolation_and_compaction -- false here, so excess
        // layer-1 ice always goes to qflx_snwcp_ice instead.
        // Surface irrigation (crop plan C6): zero off the crop surface.
        const Real surf_irrig =
            (d.qflx_surf_irrig.data() != nullptr) ? d.qflx_surf_irrig(c) : 0.0;
        d.errh2o(c) =
            (d.endwb(c) - d.begwb(c)) -
            (d.forc_rain(t) + d.forc_snow(t) + d.qflx_floodg(g) + surf_irrig -
             d.qflx_evap_tot(c) - d.qflx_surf(c) - d.qflx_h2osfc_surf(c) -
             d.qflx_qrgwl(c) - d.qflx_drain(c) - d.qflx_drain_perched(c) -
             d.qflx_snwcp_ice(c) - d.qflx_lnd2ocn(c)) *
                dt;

        d.dwb(c) = (d.endwb(c) - d.begwb(c)) / dt;
      });

  // ── Snow mass: h2osno - h2osno_old against the step's snow fluxes ──
  //
  // ELM BalanceCheckMod.F90:456-540. Gated on snl < 0 exactly as ELM gates
  // it, and for the same reason ELM states in its own comment: sources minus
  // sinks equals the change in h2osno only when the pack is resolved into
  // layers. A column that lost its last layer this step moved its liquid to
  // the soil inside CombineSnowLayers with no flux to name, so ELM declines
  // to grade that step and reports zero rather than a spurious leak.
  //
  // kELM's natural columns are istsoil only (kelmKokkosStateMod.F90 packs
  // no other landunit), so only ELM's is_soil branch can fire. The lake
  // branch belongs to a landunit this filter excludes; the istice_mec default
  // and every use_firn_percolation_and_compaction variant belong to
  // configurations kELM does not build. Porting them here would mean
  // carrying four more untestable branches through a routine whose whole
  // value is that its answer is checkable against zero.
  //
  // Also dropped, with reason: glc_dyn_runoff_routing's qflx_glcice_frz
  // (two-way glacier coupling is off, and it is a glacier-column term
  // regardless).
  //
  // qflx_snow_h2osfc IS carried and is identically zero -- in ELM too. ELM
  // declares it "snow falling on surface water" but assigns it only 0
  // (CanopyHydrologyMod.F90:511 and :635); kELM has no producer for the same
  // reason. It is kept in the expression rather than dropped so that if
  // either model ever starts diverting snowfall onto the pond, the term is
  // already in the place ELM puts it.
  Kokkos::parallel_for(
      "ColSnowBalanceCheck", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        if (!d.col_active(c) || d.snl(c) >= 0) {
          d.snow_sources(c) = 0.0;
          d.snow_sinks(c) = 0.0;
          d.errh2osno(c) = 0.0;
          return;
        }

        const double fse = d.frac_sno_eff(c);
        double sources, sinks;

        if (d.ctype(c) == ISTICE) {
          // The glacier (istice) column takes ELM's default: no
          // snow-covered-fraction scaling, no standing water.
          sources = d.qflx_prec_grnd(c) + d.qflx_dew_snow(c) + d.qflx_dew_grnd(c);
          sinks = d.qflx_sub_snow(c) + d.qflx_evap_grnd(c) + d.qflx_snow_melt(c) +
                  d.qflx_snwcp_ice(c) + d.qflx_snwcp_liq(c) + d.qflx_sl_top_soil(c);
        } else if (d.do_capsnow(c) != 0) {
          // Capping: precipitation is routed straight to runoff by
          // CanopyHydrology, so the pack gains only dew and pond ice, and
          // the capped mass leaves as qflx_snwcp_*.
          sources = fse * (d.qflx_dew_snow(c) + d.qflx_dew_grnd(c)) +
                    d.qflx_h2osfc_to_ice(c) + d.qflx_prec_grnd(c);

          sinks = fse * (d.qflx_sub_snow(c) + d.qflx_evap_grnd(c)) +
                  d.qflx_snwcp_ice(c) + d.qflx_snwcp_liq(c) +
                  d.qflx_snow_melt(c) + d.qflx_sl_top_soil(c);
        } else {
          // Snowfall reaches the pack minus whatever landed on standing
          // water; rain, dew and evaporation act only on the snow-covered
          // fraction; melt leaves for the soil, and so does the top layer
          // when CombineSnowLayers eliminates it.
          sources = (d.qflx_snow_grnd(c) - d.qflx_snow_h2osfc(c)) +
                    fse * (d.qflx_rain_grnd(c) + d.qflx_dew_snow(c) +
                           d.qflx_dew_grnd(c)) +
                    d.qflx_h2osfc_to_ice(c);

          sinks = fse * (d.qflx_sub_snow(c) + d.qflx_evap_grnd(c)) +
                  d.qflx_snow_melt(c) + d.qflx_sl_top_soil(c);
        }

        d.snow_sources(c) = sources;
        d.snow_sinks(c) = sinks;
        d.errh2osno(c) =
            (d.h2osno(c) - d.h2osno_old(c)) - (sources - sinks) * dt;
      });

  // ── Energy, per patch ──
  Kokkos::parallel_for(
      "ColEnergyBalanceCheck", d.numFilterP, KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        if (!d.patch_active(p)) return;
        const int c = d.patch_column(p);

        d.errsol(p) = d.fsa(p) + d.fsr(p) -
                      (d.forc_solad(p, 0) + d.forc_solad(p, 1) +
                       d.forc_solai(p, 0) + d.forc_solai(p, 1));

        d.errlon(p) =
            d.eflx_lwrad_out(p) - d.eflx_lwrad_net(p) - d.forc_lwrad(c);

        // sabg_chk, not sabg: it carries the frac_sno_eff in force when the
        // ground heat flux was computed, which is the whole reason ELM saves
        // it separately.
        d.errseb(p) = d.sabv(p) + d.sabg_chk(p) + d.forc_lwrad(c) -
                      d.eflx_lwrad_out(p) - d.eflx_sh_tot(p) -
                      d.eflx_lh_tot(p) - d.eflx_soil_grnd(p);

        d.netrad(p) = d.fsa(p) - d.eflx_lwrad_net(p);
      });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_BALANCE_CHECK_IMPL_H
