/// @file BalanceCheckData.h
/// Aliased view for ELM's BalanceCheckMod.F90.
///
/// Carries both halves of ELM's BalanceCheckMod: `BeginColWaterBalance`, which
/// takes the inventory at the top of the step, and `ColWaterBalanceCheck`,
/// which differences it at the end. Porting the first also fixed an existing
/// defect on its own: kELM's
/// `endwb` (HydrologyDrainageImpl.h) reads `naturalCol.h2ocan_col`, which had
/// no producer -- written only by an `kELMSet*` setter the Fortran side never
/// calls -- so the water inventory was silently missing its canopy term while
/// the real canopy water sat in `naturalPatch.h2ocan`. ELM fills that column
/// view by p2c inside BeginColWaterBalance itself
/// (BalanceCheckMod.F90:93-95), so porting this routine supplies it.
#ifndef KELM_BALANCE_CHECK_DATA_H
#define KELM_BALANCE_CHECK_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

struct BalanceCheckData {
  int numCols;
  int numFilterC; ///< length of the nolakec filter

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec)
  DECLARE_DEVICE_VIEW(1DI4, ctype)
  DECLARE_DEVICE_VIEW(1DI4, col_npfts)
  DECLARE_DEVICE_VIEW(1DI4, col_pfti)

  // Patch-level canopy water and the weights that reduce it onto its column.
  DECLARE_DEVICE_VIEW(1DReal, h2ocan)
  DECLARE_DEVICE_VIEW(1DReal, wtcol)

  // Column-level inventory
  DECLARE_DEVICE_VIEW(1DReal, h2ocan_col)
  DECLARE_DEVICE_VIEW(1DReal, h2osno)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)
  DECLARE_DEVICE_VIEW(1DReal, wa)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)
  DECLARE_DEVICE_VIEW(1DReal, total_plant_stored_h2o)

  DECLARE_DEVICE_VIEW(1DReal, begwb)

  // ── ColWaterBalanceCheck ────────────────────────────────────────────
  int numFilterP;   ///< length of the nolakep filter
  int numTopounits;
  int numGridcells;
  double dtime;

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakep)
  DECLARE_DEVICE_VIEW(1DI4, col_active)
  DECLARE_DEVICE_VIEW(1DI4, col_topounit)
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell)
  DECLARE_DEVICE_VIEW(1DI4, patch_active)
  DECLARE_DEVICE_VIEW(1DI4, patch_column)

  DECLARE_DEVICE_VIEW(1DReal, endwb)
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)     // [topounit]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)     // [topounit]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodg)   // [gridcell]
  // Irrigation added at the surface (crop plan C6; ELM qflx_surf_irrig_col).
  // Optional: left empty on surfaces without irrigation (read as 0).
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf_irrig)  // ELM: col_wf%qflx_surf_irrig
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_surf)
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn)

  DECLARE_DEVICE_VIEW(1DReal, errh2o)
  DECLARE_DEVICE_VIEW(1DReal, dwb)
  DECLARE_DEVICE_VIEW(1DReal, wbal_inv)   // per-kernel water budget scratch

  // ── Snow mass balance (errh2osno) ───────────────────────────────────
  DECLARE_DEVICE_VIEW(1DI4,   snl)
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)
  DECLARE_DEVICE_VIEW(1DReal, h2osno_old)
  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)      // column, p2c of the patch flux
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd)      // column
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)      // column
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_h2osfc)
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_to_ice)
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)      // column
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)
  DECLARE_DEVICE_VIEW(1DReal, qflx_sl_top_soil)

  DECLARE_DEVICE_VIEW(1DReal, errh2osno)
  DECLARE_DEVICE_VIEW(1DReal, snow_sources)
  DECLARE_DEVICE_VIEW(1DReal, snow_sinks)

  // Energy balance, patch level
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad)    // [column]
  DECLARE_DEVICE_VIEW(2DReal, forc_solad)    // (patch, 2)
  DECLARE_DEVICE_VIEW(2DReal, forc_solai)    // (patch, 2)
  DECLARE_DEVICE_VIEW(1DReal, fsa)
  DECLARE_DEVICE_VIEW(1DReal, fsr)
  DECLARE_DEVICE_VIEW(1DReal, sabv)
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk)
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out)
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net)
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd)

  DECLARE_DEVICE_VIEW(1DReal, errsol)
  DECLARE_DEVICE_VIEW(1DReal, errlon)
  DECLARE_DEVICE_VIEW(1DReal, errseb)
  DECLARE_DEVICE_VIEW(1DReal, netrad)
};

} // namespace KELM

#endif // KELM_BALANCE_CHECK_DATA_H
