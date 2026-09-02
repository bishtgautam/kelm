/// @file BalanceCheckImpl.h
/// BeginColWaterBalance — ELM BalanceCheckMod.F90:46.
///
/// ELM calls this near the top of the timestep (elm_driver.F90:559), before
/// any physics, so ELMxx dispatches it first in the kernel loop. It takes the
/// column's water inventory before anything moves; ColWaterBalanceCheck later
/// differences that against `endwb` plus the step's fluxes.
///
/// Natural (non-lake) columns only. ELM's urban branch drops h2osfc and the
/// aquifer from the inventory and is kept here because the check is cheap and
/// `ctype` is already to hand, but no ELMxx natural column is urban today.
#ifndef ELMXX_BALANCE_CHECK_IMPL_H
#define ELMXX_BALANCE_CHECK_IMPL_H

#include "private/BalanceCheckData.h"
#include "private/Constants.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// The column water inventory: canopy + snow + surface water + aquifer +
/// every soil layer's ice and liquid + stored plant water. Factored out so
/// that begwb, endwb's counterpart and the per-kernel water budget cannot
/// drift apart -- a budget computed with a different inventory than the
/// balance check would report leaks that are only bookkeeping.
///
/// Also refreshes h2ocan_col from the patch canopy, since the inventory
/// needs it current and it has no other producer at this point in the step.
KOKKOS_INLINE_FUNCTION
double ColumnWaterInventory(const BalanceCheckData &d, int c) {
  // p2c the patch canopy water. ELM uses subgridAveMod's p2c, a wtcol
  // average; wtcol > 0 is tested BEFORE the multiply because ELMxx carries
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
inline void WaterInventoryColumn(const BalanceCheckData &d) {
  Kokkos::parallel_for(
      "WaterInventory", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        d.wbal_inv(c) = ColumnWaterInventory(d, c);
      });
  Kokkos::fence();
}

inline void BeginColWaterBalanceColumn(const BalanceCheckData &d) {
  Kokkos::parallel_for(
      "BeginColWaterBalance", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        d.begwb(c) = ColumnWaterInventory(d, c);
      });
  Kokkos::fence();
}

// ======================================================================
// ColWaterBalanceCheck — ELM BalanceCheckMod.F90:148
// ======================================================================
//
// ELM calls this after the hydrology is finished (elm_driver.F90:1333), so
// ELMxx runs it last in the step. Natural, non-urban columns only.
//
// Two pieces of ELM's routine are deliberately NOT ported yet, rather than
// ported against inputs that do not exist:
//
//   errh2osno, the snow-mass balance. It is gated on snl < 0, so it is
//   identically inactive on 1x1_brazil, and four of its inputs are absent
//   from ELMxx entirely: h2osno_old, qflx_h2osfc_to_ice, qflx_sl_top_soil
//   (lake-only today) and a column-level qflx_prec_grnd. Wire those before
//   taking this to 1x1_glc.
//
//   The abort-on-exceedance logic. ELM calls endrun when |errh2o| passes a
//   tolerance; that is driver policy, not physics. ELMxx records the errors
//   as fields and lets the caller decide, which also means a run that does
//   not conserve still finishes and writes a tape showing where and by how
//   much -- more useful than a stack trace.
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
        // dropped rather than carried as always-zero views: irrigation and
        // over-supply (no crop/irrigation), the hillslope uphill/downhill
        // pair and qflx_lateral (no hillslope hydrology), the river and
        // ocean drain terms (no two-way coupling), and qflx_ice_runoff_xs,
        // which ELM only populates under
        // use_firn_percolation_and_compaction -- false here, so excess
        // layer-1 ice always goes to qflx_snwcp_ice instead.
        d.errh2o(c) =
            (d.endwb(c) - d.begwb(c)) -
            (d.forc_rain(t) + d.forc_snow(t) + d.qflx_floodg(g) -
             d.qflx_evap_tot(c) - d.qflx_surf(c) - d.qflx_h2osfc_surf(c) -
             d.qflx_qrgwl(c) - d.qflx_drain(c) - d.qflx_drain_perched(c) -
             d.qflx_snwcp_ice(c) - d.qflx_lnd2ocn(c)) *
                dt;

        d.dwb(c) = (d.endwb(c) - d.begwb(c)) / dt;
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

} // namespace ELMXX

#endif // ELMXX_BALANCE_CHECK_IMPL_H
