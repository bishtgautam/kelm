#ifndef ELMXX_HYDROLOGY_DRAINAGE_DATA_H
#define ELMXX_HYDROLOGY_DRAINAGE_DATA_H

/// @file HydrologyDrainageData.h
/// Kokkos view struct for the HydrologyDrainage kernel I/O.
///
/// Column-level only (no patch dimension). This is the first kernel with
/// three-level indexing: column → topounit → gridcell.
///
/// 2D soil arrays use NLEVGRND-element second dimension (soil layers only,
/// no snow). Fortran layer j=1..15 maps to C++ index [0..14].
///
/// Translated from ELMpy hydrology_drainage.py / Fortran
/// HydrologyDrainageMod.F90.

#include "private/Constants.h"
#include "private/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Kokkos view type aliases for HydrologyDrainage ──────────────────
// Use MemLayout (from DataTypes.h) for consistency with the rest of the
// codebase.  Without it the views default to LayoutRight on CPU, which
// mismatches the LayoutLeft data sent through the C-API.

#define HYDRODRAIN_DECLARE_VIEW(TYPE, DIM, NAME) \
  Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace> NAME

#define HYDRODRAIN_ALLOCATE_VIEW(TYPE, DIM, NAME, ...) \
  NAME = Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace>( \
      Kokkos::view_alloc(Kokkos::WithoutInitializing, #NAME), __VA_ARGS__)

/// Column-level data for the HydrologyDrainage kernel.
struct HydrologyDrainageData {
  int numCols;        ///< total columns in domain
  int numTopounits;   ///< total topounits (for forc_rain/snow indexing)
  int numGridcells;   ///< total gridcells (for qflx_floodg indexing)
  int numFilterC;     ///< length of nolakec filter
  double dtime;       ///< time step [s]

  // ══════════════════════════════════════════════════════════════════
  // Column metadata (nc)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(int, *, ctype);           // column type code
  HYDRODRAIN_DECLARE_VIEW(int, *, lun_itype);       // landunit type (at column level)
  HYDRODRAIN_DECLARE_VIEW(int, *, lun_urbpoi);      // 0/1: is urban landunit
  HYDRODRAIN_DECLARE_VIEW(int, *, col_is_soil);     // 0/1: is soil column
  HYDRODRAIN_DECLARE_VIEW(int, *, col_is_crop);     // 0/1: is crop column
  HYDRODRAIN_DECLARE_VIEW(int, *, col_active);      // 0/1: is active column
  HYDRODRAIN_DECLARE_VIEW(int, *, col_topounit);    // column→topounit (0-based)
  HYDRODRAIN_DECLARE_VIEW(int, *, col_gridcell);    // column→gridcell (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Column-level state (nc)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, *, h2ocan);               // canopy water [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osno);               // snow water [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osfc);               // surface water [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, wa);                   // aquifer water [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, begwb);                // beginning water balance [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, total_plant_stored_h2o); // plant water [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osoi_liq_depth_intg_in); // initial depth-intg liq [kg/m²]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osoi_ice_depth_intg_in); // initial depth-intg ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column-level 2D soil arrays (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, **, dz);          // layer thickness [m]
  HYDRODRAIN_DECLARE_VIEW(double, **, h2osoi_liq);  // liquid water [kg/m²]
  HYDRODRAIN_DECLARE_VIEW(double, **, h2osoi_ice);  // ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Flux inputs from Drainage (nc)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_drain_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_drain_perched_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_surf_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_h2osfc_surf_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_infl_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_rsub_sat_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_lnd2ocn_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_qrgwl_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_evap_tot);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_snwcp_ice_in);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_irrig);
  HYDRODRAIN_DECLARE_VIEW(double, *, f_surf_col);

  // ══════════════════════════════════════════════════════════════════
  // Topounit forcing
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, *, forc_rain);   // [nt] rain [kg/m²/s]
  HYDRODRAIN_DECLARE_VIEW(double, *, forc_snow);   // [nt] snow [kg/m²/s]

  // ══════════════════════════════════════════════════════════════════
  // Gridcell level
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_floodg); // [ng] flood flux [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Filter (variable length)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(int, *, filter_nolakec);  // [nfc] 0-based column filter

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc)
  // ══════════════════════════════════════════════════════════════════

  HYDRODRAIN_DECLARE_VIEW(double, **, h2osoi_vol);          // [nc, NLEVGRND] vol. water
  HYDRODRAIN_DECLARE_VIEW(double, *, endwb);                // end water balance [mm]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osoi_liq_depth_intg); // depth-intg liq [kg/m²]
  HYDRODRAIN_DECLARE_VIEW(double, *, h2osoi_ice_depth_intg); // depth-intg ice [kg/m²]
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_drain);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_drain_perched);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_surf);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_h2osfc_surf);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_infl);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_rsub_sat);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_lnd2ocn);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_qrgwl);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_runoff);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_runoff_u);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_runoff_r);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_snwcp_ice);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_glcice_frz);
  HYDRODRAIN_DECLARE_VIEW(double, *, qflx_irr_demand);

  // ══════════════════════════════════════════════════════════════════
  // Constructor: allocate all views
  // ══════════════════════════════════════════════════════════════════

  HydrologyDrainageData()
      : numCols(0), numTopounits(0), numGridcells(0),
        numFilterC(0), dtime(0.0) {}

  explicit HydrologyDrainageData(int nc, int nt, int ng, int nfc, double dt)
      : numCols(nc), numTopounits(nt), numGridcells(ng),
        numFilterC(nfc), dtime(dt) {

    // ── Column metadata ──
    HYDRODRAIN_ALLOCATE_VIEW(int, *, ctype, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, lun_itype, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, lun_urbpoi, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, col_is_soil, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, col_is_crop, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, col_active, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, col_topounit, nc);
    HYDRODRAIN_ALLOCATE_VIEW(int, *, col_gridcell, nc);

    // ── Column state ──
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2ocan, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osno, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osfc, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, wa, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, begwb, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, total_plant_stored_h2o, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osoi_liq_depth_intg_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osoi_ice_depth_intg_in, nc);

    // ── 2D soil arrays ──
    HYDRODRAIN_ALLOCATE_VIEW(double, **, dz, nc, NLEVGRND);
    HYDRODRAIN_ALLOCATE_VIEW(double, **, h2osoi_liq, nc, NLEVGRND);
    HYDRODRAIN_ALLOCATE_VIEW(double, **, h2osoi_ice, nc, NLEVGRND);

    // ── Flux inputs ──
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_drain_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_drain_perched_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_surf_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_h2osfc_surf_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_infl_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_rsub_sat_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_lnd2ocn_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_qrgwl_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_evap_tot, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_snwcp_ice_in, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_irrig, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, f_surf_col, nc);

    // ── Topounit forcing ──
    HYDRODRAIN_ALLOCATE_VIEW(double, *, forc_rain, nt);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, forc_snow, nt);

    // ── Gridcell ──
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_floodg, ng);

    // ── Filter ──
    HYDRODRAIN_ALLOCATE_VIEW(int, *, filter_nolakec, nfc);

    // ── Outputs ──
    HYDRODRAIN_ALLOCATE_VIEW(double, **, h2osoi_vol, nc, NLEVGRND);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, endwb, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osoi_liq_depth_intg, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, h2osoi_ice_depth_intg, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_drain, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_drain_perched, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_surf, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_h2osfc_surf, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_infl, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_rsub_sat, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_lnd2ocn, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_qrgwl, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_runoff, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_runoff_u, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_runoff_r, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_snwcp_ice, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_glcice_frz, nc);
    HYDRODRAIN_ALLOCATE_VIEW(double, *, qflx_irr_demand, nc);
  }
};

#undef HYDRODRAIN_DECLARE_VIEW
#undef HYDRODRAIN_ALLOCATE_VIEW

} // namespace ELMXX

#endif // ELMXX_HYDROLOGY_DRAINAGE_DATA_H
