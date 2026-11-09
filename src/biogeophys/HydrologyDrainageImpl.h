#ifndef ELMXX_HYDROLOGY_DRAINAGE_IMPL_H
#define ELMXX_HYDROLOGY_DRAINAGE_IMPL_H

/// @file HydrologyDrainageImpl.h
/// Multi-pass HydrologyDrainage kernel for ELMxx.
///
/// Translated from ELMpy hydrology_drainage.py / Fortran
/// HydrologyDrainageMod.F90.
///
/// Computes post-Drainage bookkeeping:
///   1. h2osoi_vol — volumetric soil water content
///   2. endwb — end-of-timestep water balance
///   3. Glacier SMB — qflx_glcice_frz (zeroed, no glacier in test case)
///   4. Wetland/ice/urban flux adjustments
///   5. Total runoff, irrigation demand, urban/rural split
///
/// 2D arrays use NLEVGRND-element second dimension (soil layers only).
/// Fortran layer j=1..15 maps to C++ index [0..14].
///
/// This is the first kernel with three-level indexing:
///   column → topounit → gridcell

#include "main/Constants.h"
#include "biogeophys/HydrologyDrainageData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace ELMXX {

/// HydrologyDrainageCommon pass 1 (h2osoi_vol) for one filter column.
KOKKOS_INLINE_FUNCTION
void HydrologyDrainageVolColumn(const int c, const HydrologyDrainageData &d) {
  const int ct = d.ctype(c);
  const bool is_wall_roof = (ct == ICOL_SUNWALL ||
                             ct == ICOL_SHADEWALL ||
                             ct == ICOL_ROOF);
  for (int j = 0; j < NLEVGRND; ++j) {
    if (is_wall_roof && j >= NLEVURB) continue;
    d.h2osoi_vol(c, j) = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                        + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
  }
}

/// HydrologyDrainageCommon pass 2 (endwb) for one filter column.
KOKKOS_INLINE_FUNCTION
void HydrologyDrainageEndWBColumn(const int c, const HydrologyDrainageData &d) {
  const int ct = d.ctype(c);

  // Base endwb
  const bool is_urban_no_perv =
      (ct == ICOL_ROOF || ct == ICOL_SUNWALL ||
       ct == ICOL_SHADEWALL || ct == ICOL_ROAD_IMPERV);

  double wb;
  if (is_urban_no_perv) {
    wb = d.h2ocan(c) + d.h2osno(c);
  } else {
    wb = d.h2ocan(c) + d.h2osno(c) + d.h2osfc(c) + d.wa(c);
  }

  // Accumulate depth integrals and soil water
  double liq_intg = d.h2osoi_liq_depth_intg(c);
  double ice_intg = d.h2osoi_ice_depth_intg(c);

  const bool is_wall_roof = (ct == ICOL_SUNWALL ||
                             ct == ICOL_SHADEWALL ||
                             ct == ICOL_ROOF);
  for (int j = 0; j < NLEVGRND; ++j) {
    if (is_wall_roof && j >= NLEVURB) continue;
    wb += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
    liq_intg += d.h2osoi_liq(c, j);
    ice_intg += d.h2osoi_ice(c, j);
  }

  // Add stored plant water
  wb += d.total_plant_stored_h2o(c);

  d.endwb(c) = wb;
  d.h2osoi_liq_depth_intg(c) = liq_intg;
  d.h2osoi_ice_depth_intg(c) = ice_intg;
}

/// HydrologyDrainageCommon pass 4 (flux adjustments, runoff) for one filter column.
KOKKOS_INLINE_FUNCTION
void HydrologyDrainageFluxAdjColumn(const int c, const HydrologyDrainageData &d, const int urban) {
  const double dt = d.dtime;

  const int ct = d.ctype(c);
  const int lt = d.lun_itype(c);
  const int t0 = d.col_topounit(c);  // 0-based topounit index
  const int g0 = d.col_gridcell(c);   // 0-based gridcell index
  const bool urbpoi_c = (urban < 0) ? (d.lun_urbpoi(c) != 0) : (urban != 0);

  // ── Wetland / ice / ice_mec adjustments ──
  if (lt == ISTWET || lt == ISTICE || lt == ISTICE_MEC) {
    d.qflx_drain(c)         = 0.0;
    d.qflx_drain_perched(c) = 0.0;
    d.qflx_h2osfc_surf(c)   = 0.0;
    d.qflx_surf(c)          = 0.0;
    d.qflx_infl(c)          = 0.0;
    d.qflx_lnd2ocn(c)       = 0.0;
    d.qflx_qrgwl(c) = d.forc_rain(t0) + d.forc_snow(t0)
                     + d.qflx_floodg(g0)
                     - d.qflx_evap_tot(c) - d.qflx_snwcp_ice(c)
                     - (d.endwb(c) - d.begwb(c)) / dt;

  } else if (urbpoi_c && ct != ICOL_ROAD_PERV) {
    // ── Urban non-pervious ──
    d.qflx_drain_perched(c) = 0.0;
    d.qflx_h2osfc_surf(c)   = 0.0;
    d.qflx_rsub_sat(c)      = SPVAL;
  }

  // ── Total runoff ──
  d.qflx_runoff(c) = d.qflx_drain(c) + d.qflx_surf(c)
                    + d.qflx_h2osfc_surf(c) + d.qflx_qrgwl(c)
                    + d.qflx_drain_perched(c);

  // ── Irrigation demand ──
  if ((d.col_is_soil(c) || d.col_is_crop(c)) && d.col_active(c)) {
    d.qflx_irr_demand(c) = -1.0 * d.f_surf_col(c) * d.qflx_irrig(c);
  }

  // ── Urban / rural runoff split ──
  if (urbpoi_c) {
    if (urban < 0) d.qflx_runoff_u(c) = d.qflx_runoff(c);
  } else if (d.col_is_soil(c) || d.col_is_crop(c)) {
    if (urban < 0) d.qflx_runoff_r(c) = d.qflx_runoff(c);
  }
}

/// The zeroing HydrologyDrainageCommon does with deep_copy, for one column.
KOKKOS_INLINE_FUNCTION
void HydrologyDrainageZeroColumn(const int c, const HydrologyDrainageData &d, const int urban) {
  for (int j = 0; j < static_cast<int>(d.h2osoi_vol.extent(1)); ++j) d.h2osoi_vol(c, j) = 0.0;
  d.endwb(c) = 0.0;
  d.h2osoi_liq_depth_intg(c) = 0.0;
  d.h2osoi_ice_depth_intg(c) = 0.0;
  d.qflx_glcice_frz(c) = 0.0;
  d.qflx_runoff(c) = 0.0;
  if (urban < 0) {
    d.qflx_runoff_u(c) = 0.0;
    d.qflx_runoff_r(c) = 0.0;
  }
  d.qflx_irr_demand(c) = 0.0;
}

/// One column of HydrologyDrainageCommon: the zeroing, then (for a column in
/// the filter) its three passes, in order. Each reads and writes only column c.
KOKKOS_INLINE_FUNCTION
void HydrologyDrainageColumn(const int c, const bool inFilter, const HydrologyDrainageData &d,
                             const int urban) {
  HydrologyDrainageZeroColumn(c, d, urban);
  if (!inFilter) return;
  HydrologyDrainageVolColumn(c, d);
  HydrologyDrainageEndWBColumn(c, d);
  HydrologyDrainageFluxAdjColumn(c, d, urban);
}

/// Host-level multi-pass HydrologyDrainage function.
// ELM: HydrologyDrainageMod :: HydrologyDrainage
//
// `urban`: 1 on the urban surface, 0 on the natural one (whose data carry no
// urban flags); -1 reads d.lun_urbpoi per column (the standalone replay of
// all column types).
static void HydrologyDrainageCommon(HydrologyDrainageData &d, int urban = -1) {
  const int nfc    = d.numFilterC;
  const int nc     = d.numCols;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: h2osoi_vol — volumetric soil water content
  //
  // Fortran: do j = 1, nlevgrnd; do fc = 1, num_nolakec
  //   Skip urban wall/roof layers j > nlevurb
  //   h2osoi_vol(c,j) = liq/(dz*denh2o) + ice/(dz*denice)
  // ════════════════════════════════════════════════════════════════════

  // First zero all h2osoi_vol (in case some columns are not in filter)
  Kokkos::deep_copy(d.h2osoi_vol, 0.0);

  Kokkos::parallel_for("HydroDrain_Vol", nfc,
      KOKKOS_LAMBDA(const int fc) { HydrologyDrainageVolColumn(d.filter_nolakec(fc), d); });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: endwb — end-of-timestep water balance (base + soil + plant)
  //
  // Fortran:
  //   Urban non-pervious: endwb = h2ocan + h2osno
  //   Others:             endwb = h2ocan + h2osno + h2osfc + wa
  //   Then accumulate soil water + depth integrals
  //   Then add total_plant_stored_h2o
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.endwb, 0.0);
  Kokkos::deep_copy(d.h2osoi_liq_depth_intg, 0.0);
  Kokkos::deep_copy(d.h2osoi_ice_depth_intg, 0.0);

  Kokkos::parallel_for("HydroDrain_EndWB", nfc,
      KOKKOS_LAMBDA(const int fc) { HydrologyDrainageEndWBColumn(d.filter_nolakec(fc), d); });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Zero pure-output fluxes that will be selectively set.
  // In/out fluxes are modified in-place (no deep_copy needed).
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.qflx_glcice_frz, 0.0);
  Kokkos::deep_copy(d.qflx_runoff, 0.0);
  // The urban/rural runoff split exists only for the standalone replay of
  // mixed columns: an urban surface record is all urban and the natural
  // surface all rural, so their runoff is qflx_runoff.
  if (urban < 0) {
    Kokkos::deep_copy(d.qflx_runoff_u, 0.0);
    Kokkos::deep_copy(d.qflx_runoff_r, 0.0);
  }
  Kokkos::deep_copy(d.qflx_irr_demand, 0.0);

  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Wetland/ice/urban adjustments, runoff, irrigation demand
  //
  // Fortran nolakec loop: adjust fluxes, compute runoff, irr demand
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("HydroDrain_FluxAdj", nfc,
      KOKKOS_LAMBDA(const int fc) { HydrologyDrainageFluxAdjColumn(d.filter_nolakec(fc), d, urban); });
  Kokkos::fence();
}

// ======================================================================
// Surface-specific orchestrators (Phase 1 refactoring)
// ======================================================================

/// Natural-only HydrologyDrainage (soil/crop/wetland columns).
// ELM: HydrologyDrainageMod :: HydrologyDrainage (natural columns)
static void HydrologyDrainageNatural(HydrologyDrainageData &d) {
  HydrologyDrainageCommon(d, 0);
}

/// Urban-only HydrologyDrainage.
// ELM: HydrologyDrainageMod :: HydrologyDrainage (urban columns)
static void HydrologyDrainageUrban(HydrologyDrainageData &d) {
  HydrologyDrainageCommon(d, 1);
}

} // namespace ELMXX

#endif // ELMXX_HYDROLOGY_DRAINAGE_IMPL_H
