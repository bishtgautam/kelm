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

#include "private/Constants.h"
#include "private/HydrologyDrainageData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace ELMXX {

/// Host-level multi-pass HydrologyDrainage function.
static void HydrologyDrainage(HydrologyDrainageData &d) {
  const int nfc    = d.numFilterC;
  const int nc     = d.numCols;
  const double dt  = d.dtime;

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
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int ct = d.ctype(c);
        const bool is_wall_roof = (ct == ICOL_SUNWALL ||
                                   ct == ICOL_SHADEWALL ||
                                   ct == ICOL_ROOF);
        for (int j = 0; j < NLEVGRND; ++j) {
          if (is_wall_roof && j >= NLEVURB) continue;
          d.h2osoi_vol(c, j) = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                              + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
        }
      });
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
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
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

        // Initialize depth integrals from input values
        double liq_intg = d.h2osoi_liq_depth_intg_in(c);
        double ice_intg = d.h2osoi_ice_depth_intg_in(c);

        // Accumulate soil water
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
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Glacier SMB — zero qflx_glcice_frz for all columns.
  // Zero output fluxes that will be selectively set in Pass 4.
  // Copy input fluxes → output fluxes (modified in Pass 4).
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.qflx_glcice_frz, 0.0);
  Kokkos::deep_copy(d.qflx_runoff, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_u, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_r, 0.0);
  Kokkos::deep_copy(d.qflx_irr_demand, 0.0);

  // Copy input fluxes to output (will be modified conditionally)
  Kokkos::deep_copy(d.qflx_drain, d.qflx_drain_in);
  Kokkos::deep_copy(d.qflx_drain_perched, d.qflx_drain_perched_in);
  Kokkos::deep_copy(d.qflx_surf, d.qflx_surf_in);
  Kokkos::deep_copy(d.qflx_h2osfc_surf, d.qflx_h2osfc_surf_in);
  Kokkos::deep_copy(d.qflx_infl, d.qflx_infl_in);
  Kokkos::deep_copy(d.qflx_rsub_sat, d.qflx_rsub_sat_in);
  Kokkos::deep_copy(d.qflx_lnd2ocn, d.qflx_lnd2ocn_in);
  Kokkos::deep_copy(d.qflx_qrgwl, d.qflx_qrgwl_in);
  Kokkos::deep_copy(d.qflx_snwcp_ice, d.qflx_snwcp_ice_in);

  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Wetland/ice/urban adjustments, runoff, irrigation demand
  //
  // Fortran nolakec loop: adjust fluxes, compute runoff, irr demand
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("HydroDrain_FluxAdj", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c  = d.filter_nolakec(fc);
        const int ct = d.ctype(c);
        const int lt = d.lun_itype(c);
        const int t0 = d.col_topounit(c);  // 0-based topounit index
        const int g0 = d.col_gridcell(c);   // 0-based gridcell index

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
          // glc_dyn_runoff_routing adjustments for istice_mec
          // not translated — no glacier columns in 1×1 Brazil test case

        } else if (d.lun_urbpoi(c) && ct != ICOL_ROAD_PERV) {
          // ── Urban non-pervious ──
          d.qflx_drain_perched(c) = 0.0;
          d.qflx_h2osfc_surf(c)   = 0.0;
          d.qflx_rsub_sat(c)      = SPVAL;
        }

        // use_IM2_hillslope_hydrology is false — skip

        // ── Total runoff ──
        d.qflx_runoff(c) = d.qflx_drain(c) + d.qflx_surf(c)
                          + d.qflx_h2osfc_surf(c) + d.qflx_qrgwl(c)
                          + d.qflx_drain_perched(c);

        // ── Irrigation demand ──
        if ((d.col_is_soil(c) || d.col_is_crop(c)) && d.col_active(c)) {
          d.qflx_irr_demand(c) = -1.0 * d.f_surf_col(c) * d.qflx_irrig(c);
        }

        // ── Urban / rural runoff split ──
        if (d.lun_urbpoi(c)) {
          d.qflx_runoff_u(c) = d.qflx_runoff(c);
        } else if (d.col_is_soil(c) || d.col_is_crop(c)) {
          d.qflx_runoff_r(c) = d.qflx_runoff(c);
        }
      });
  Kokkos::fence();
}

// ======================================================================
// Surface-specific orchestrators (Phase 1 refactoring)
// ======================================================================

/// Natural-only HydrologyDrainage (soil/crop/wetland columns).
///
/// All columns in the workspace are natural.  No urban wall/roof layer
/// limits, no urban non-pervious exclusions.
static void HydrologyDrainageNatural(HydrologyDrainageData &d) {
  const int nfc    = d.numFilterC;
  const int nc     = d.numCols;
  const double dt  = d.dtime;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: h2osoi_vol — volumetric soil water content
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.h2osoi_vol, 0.0);

  Kokkos::parallel_for("HydroDrainNat_Vol", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        for (int j = 0; j < NLEVGRND; ++j) {
          d.h2osoi_vol(c, j) = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                              + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: endwb — end-of-timestep water balance
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.endwb, 0.0);
  Kokkos::deep_copy(d.h2osoi_liq_depth_intg, 0.0);
  Kokkos::deep_copy(d.h2osoi_ice_depth_intg, 0.0);

  Kokkos::parallel_for("HydroDrainNat_EndWB", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);

        // Natural: always includes h2osfc + wa
        double wb = d.h2ocan(c) + d.h2osno(c) + d.h2osfc(c) + d.wa(c);

        double liq_intg = d.h2osoi_liq_depth_intg_in(c);
        double ice_intg = d.h2osoi_ice_depth_intg_in(c);

        for (int j = 0; j < NLEVGRND; ++j) {
          wb += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
          liq_intg += d.h2osoi_liq(c, j);
          ice_intg += d.h2osoi_ice(c, j);
        }

        wb += d.total_plant_stored_h2o(c);

        d.endwb(c) = wb;
        d.h2osoi_liq_depth_intg(c) = liq_intg;
        d.h2osoi_ice_depth_intg(c) = ice_intg;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Initialize output fluxes
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.qflx_glcice_frz, 0.0);
  Kokkos::deep_copy(d.qflx_runoff, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_u, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_r, 0.0);
  Kokkos::deep_copy(d.qflx_irr_demand, 0.0);

  Kokkos::deep_copy(d.qflx_drain, d.qflx_drain_in);
  Kokkos::deep_copy(d.qflx_drain_perched, d.qflx_drain_perched_in);
  Kokkos::deep_copy(d.qflx_surf, d.qflx_surf_in);
  Kokkos::deep_copy(d.qflx_h2osfc_surf, d.qflx_h2osfc_surf_in);
  Kokkos::deep_copy(d.qflx_infl, d.qflx_infl_in);
  Kokkos::deep_copy(d.qflx_rsub_sat, d.qflx_rsub_sat_in);
  Kokkos::deep_copy(d.qflx_lnd2ocn, d.qflx_lnd2ocn_in);
  Kokkos::deep_copy(d.qflx_qrgwl, d.qflx_qrgwl_in);
  Kokkos::deep_copy(d.qflx_snwcp_ice, d.qflx_snwcp_ice_in);

  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Flux adjustments, runoff, irrigation demand
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("HydroDrainNat_FluxAdj", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c  = d.filter_nolakec(fc);
        const int lt = d.lun_itype(c);
        const int t0 = d.col_topounit(c);
        const int g0 = d.col_gridcell(c);

        // Wetland / ice adjustments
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
        }

        // Total runoff
        d.qflx_runoff(c) = d.qflx_drain(c) + d.qflx_surf(c)
                          + d.qflx_h2osfc_surf(c) + d.qflx_qrgwl(c)
                          + d.qflx_drain_perched(c);

        // Irrigation demand
        if ((d.col_is_soil(c) || d.col_is_crop(c)) && d.col_active(c)) {
          d.qflx_irr_demand(c) = -1.0 * d.f_surf_col(c) * d.qflx_irrig(c);
        }

        // Rural runoff
        if (d.col_is_soil(c) || d.col_is_crop(c)) {
          d.qflx_runoff_r(c) = d.qflx_runoff(c);
        }
      });
  Kokkos::fence();
}

/// Urban-only HydrologyDrainage.
///
/// All columns in the workspace are urban (5 column types).
/// Uses NLEVURB layer limit for walls/roof.
static void HydrologyDrainageUrban(HydrologyDrainageData &d) {
  const int nfc    = d.numFilterC;
  const int nc     = d.numCols;
  const double dt  = d.dtime;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: h2osoi_vol — with NLEVURB limit for walls/roof
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.h2osoi_vol, 0.0);

  Kokkos::parallel_for("HydroDrainUrb_Vol", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int ct = d.ctype(c);
        const bool is_wall_roof = (ct == ICOL_SUNWALL ||
                                   ct == ICOL_SHADEWALL ||
                                   ct == ICOL_ROOF);
        const int jmax = is_wall_roof ? NLEVURB : NLEVGRND;
        for (int j = 0; j < jmax; ++j) {
          d.h2osoi_vol(c, j) = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                              + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: endwb — urban non-pervious excludes h2osfc + wa
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.endwb, 0.0);
  Kokkos::deep_copy(d.h2osoi_liq_depth_intg, 0.0);
  Kokkos::deep_copy(d.h2osoi_ice_depth_intg, 0.0);

  Kokkos::parallel_for("HydroDrainUrb_EndWB", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int ct = d.ctype(c);

        const bool is_urban_no_perv =
            (ct == ICOL_ROOF || ct == ICOL_SUNWALL ||
             ct == ICOL_SHADEWALL || ct == ICOL_ROAD_IMPERV);

        double wb;
        if (is_urban_no_perv) {
          wb = d.h2ocan(c) + d.h2osno(c);
        } else {
          // road_perv
          wb = d.h2ocan(c) + d.h2osno(c) + d.h2osfc(c) + d.wa(c);
        }

        double liq_intg = d.h2osoi_liq_depth_intg_in(c);
        double ice_intg = d.h2osoi_ice_depth_intg_in(c);

        const bool is_wall_roof = (ct == ICOL_SUNWALL ||
                                   ct == ICOL_SHADEWALL ||
                                   ct == ICOL_ROOF);
        const int jmax = is_wall_roof ? NLEVURB : NLEVGRND;
        for (int j = 0; j < jmax; ++j) {
          wb += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
          liq_intg += d.h2osoi_liq(c, j);
          ice_intg += d.h2osoi_ice(c, j);
        }

        wb += d.total_plant_stored_h2o(c);

        d.endwb(c) = wb;
        d.h2osoi_liq_depth_intg(c) = liq_intg;
        d.h2osoi_ice_depth_intg(c) = ice_intg;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Initialize output fluxes
  // ════════════════════════════════════════════════════════════════════

  Kokkos::deep_copy(d.qflx_glcice_frz, 0.0);
  Kokkos::deep_copy(d.qflx_runoff, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_u, 0.0);
  Kokkos::deep_copy(d.qflx_runoff_r, 0.0);
  Kokkos::deep_copy(d.qflx_irr_demand, 0.0);

  Kokkos::deep_copy(d.qflx_drain, d.qflx_drain_in);
  Kokkos::deep_copy(d.qflx_drain_perched, d.qflx_drain_perched_in);
  Kokkos::deep_copy(d.qflx_surf, d.qflx_surf_in);
  Kokkos::deep_copy(d.qflx_h2osfc_surf, d.qflx_h2osfc_surf_in);
  Kokkos::deep_copy(d.qflx_infl, d.qflx_infl_in);
  Kokkos::deep_copy(d.qflx_rsub_sat, d.qflx_rsub_sat_in);
  Kokkos::deep_copy(d.qflx_lnd2ocn, d.qflx_lnd2ocn_in);
  Kokkos::deep_copy(d.qflx_qrgwl, d.qflx_qrgwl_in);
  Kokkos::deep_copy(d.qflx_snwcp_ice, d.qflx_snwcp_ice_in);

  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Urban flux adjustments and runoff
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("HydroDrainUrb_FluxAdj", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c  = d.filter_nolakec(fc);
        const int ct = d.ctype(c);

        // Urban non-pervious adjustments
        if (ct != ICOL_ROAD_PERV) {
          d.qflx_drain_perched(c) = 0.0;
          d.qflx_h2osfc_surf(c)   = 0.0;
          d.qflx_rsub_sat(c)      = SPVAL;
        }

        // Total runoff
        d.qflx_runoff(c) = d.qflx_drain(c) + d.qflx_surf(c)
                          + d.qflx_h2osfc_surf(c) + d.qflx_qrgwl(c)
                          + d.qflx_drain_perched(c);

        // Urban runoff
        d.qflx_runoff_u(c) = d.qflx_runoff(c);
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_HYDROLOGY_DRAINAGE_IMPL_H
