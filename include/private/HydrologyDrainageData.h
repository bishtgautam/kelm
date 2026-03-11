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
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {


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

  DECLARE_DEVICE_VIEW(1DI4, ctype);           // column type code
  DECLARE_DEVICE_VIEW(1DI4, lun_itype);       // landunit type (at column level)
  DECLARE_DEVICE_VIEW(1DI4, lun_urbpoi);      // 0/1: is urban landunit
  DECLARE_DEVICE_VIEW(1DI4, col_is_soil);     // 0/1: is soil column
  DECLARE_DEVICE_VIEW(1DI4, col_is_crop);     // 0/1: is crop column
  DECLARE_DEVICE_VIEW(1DI4, col_active);      // 0/1: is active column
  DECLARE_DEVICE_VIEW(1DI4, col_topounit);    // column→topounit (0-based)
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell);    // column→gridcell (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Column-level state (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, h2ocan);               // canopy water [mm]
  DECLARE_DEVICE_VIEW(1DR8, h2osno);               // snow water [mm]
  DECLARE_DEVICE_VIEW(1DR8, h2osfc);               // surface water [mm]
  DECLARE_DEVICE_VIEW(1DR8, wa);                   // aquifer water [mm]
  DECLARE_DEVICE_VIEW(1DR8, begwb);                // beginning water balance [mm]
  DECLARE_DEVICE_VIEW(1DR8, total_plant_stored_h2o); // plant water [mm]
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_liq_depth_intg_in); // initial depth-intg liq [kg/m²]
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_ice_depth_intg_in); // initial depth-intg ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column-level 2D soil arrays (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, dz);          // layer thickness [m]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);  // liquid water [kg/m²]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);  // ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Flux inputs from Drainage (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, qflx_drain_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_drain_perched_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_surf_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_h2osfc_surf_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_infl_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_rsub_sat_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_lnd2ocn_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_qrgwl_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_tot);
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice_in);
  DECLARE_DEVICE_VIEW(1DR8, qflx_irrig);
  DECLARE_DEVICE_VIEW(1DR8, f_surf_col);

  // ══════════════════════════════════════════════════════════════════
  // Topounit forcing
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, forc_rain);   // [nt] rain [kg/m²/s]
  DECLARE_DEVICE_VIEW(1DR8, forc_snow);   // [nt] snow [kg/m²/s]

  // ══════════════════════════════════════════════════════════════════
  // Gridcell level
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, qflx_floodg); // [ng] flood flux [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Filter (variable length)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec);  // [nfc] 0-based column filter

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, h2osoi_vol);          // [nc, NLEVGRND] vol. water
  DECLARE_DEVICE_VIEW(1DR8, endwb);                // end water balance [mm]
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_liq_depth_intg); // depth-intg liq [kg/m²]
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_ice_depth_intg); // depth-intg ice [kg/m²]
  DECLARE_DEVICE_VIEW(1DR8, qflx_drain);
  DECLARE_DEVICE_VIEW(1DR8, qflx_drain_perched);
  DECLARE_DEVICE_VIEW(1DR8, qflx_surf);
  DECLARE_DEVICE_VIEW(1DR8, qflx_h2osfc_surf);
  DECLARE_DEVICE_VIEW(1DR8, qflx_infl);
  DECLARE_DEVICE_VIEW(1DR8, qflx_rsub_sat);
  DECLARE_DEVICE_VIEW(1DR8, qflx_lnd2ocn);
  DECLARE_DEVICE_VIEW(1DR8, qflx_qrgwl);
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff);
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff_u);
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff_r);
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice);
  DECLARE_DEVICE_VIEW(1DR8, qflx_glcice_frz);
  DECLARE_DEVICE_VIEW(1DR8, qflx_irr_demand);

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
    ALLOCATE_DEVICE_VIEW_UNINIT(ctype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(lun_itype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(lun_urbpoi, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_soil, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_crop, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_active, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_topounit, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_gridcell, Array1DI4, nc)

    // ── Column state ──
    ALLOCATE_DEVICE_VIEW_UNINIT(h2ocan, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osno, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(wa, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(begwb, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(total_plant_stored_h2o, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq_depth_intg_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice_depth_intg_in, Array1DR8, nc)

    // ── 2D soil arrays ──
    ALLOCATE_DEVICE_VIEW_UNINIT(dz, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice, Array2DR8, nc, NLEVGRND)

    // ── Flux inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_drain_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_drain_perched_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_surf_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_h2osfc_surf_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_infl_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_rsub_sat_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_lnd2ocn_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_qrgwl_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_tot, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snwcp_ice_in, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_irrig, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(f_surf_col, Array1DR8, nc)

    // ── Topounit forcing ──
    ALLOCATE_DEVICE_VIEW_UNINIT(forc_rain, Array1DR8, nt)
    ALLOCATE_DEVICE_VIEW_UNINIT(forc_snow, Array1DR8, nt)

    // ── Gridcell ──
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_floodg, Array1DR8, ng)

    // ── Filter ──
    ALLOCATE_DEVICE_VIEW_UNINIT(filter_nolakec, Array1DI4, nfc)

    // ── Outputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_vol, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(endwb, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq_depth_intg, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice_depth_intg, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_drain, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_drain_perched, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_surf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_h2osfc_surf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_infl, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_rsub_sat, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_lnd2ocn, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_qrgwl, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_runoff, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_runoff_u, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_runoff_r, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snwcp_ice, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_glcice_frz, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_irr_demand, Array1DR8, nc)
  }
};


} // namespace ELMXX

#endif // ELMXX_HYDROLOGY_DRAINAGE_DATA_H
