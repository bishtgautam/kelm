#ifndef KELM_SOIL_FLUXES_DATA_H
#define KELM_SOIL_FLUXES_DATA_H

/// @file SoilFluxesData.h
/// Kokkos view struct for the SoilFluxes kernel I/O.
///
/// This is the first dual-level (column + patch) data struct in kELM.
/// Column-level arrays have dimension (numCols, ...) and patch-level
/// arrays have dimension (numPatches, ...).
///
/// 2D column arrays use the standard 20-element layout:
///   snow[0..4] + soil[5..19]  (matching binary diagnostic format)
///
/// Fortran-index ↔ binary-position mapping:
///   j_fort ∈ [-4, 0]  → binary pos [0..4]   (snow layers)
///   j_fort ∈ [1, 15]  → binary pos [5..19]  (soil layers)

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {


/// Dual-level data for the SoilFluxes kernel (column + patch).
struct SoilFluxesData {
  int numCols;      ///< number of active columns
  int numPatches;   ///< number of active patches
  int numLandunits; ///< number of landunits (for urbpoi)
  int numFilterC;   ///< length of nolakec filter
  int numFilterP;   ///< length of nolakep filter
  /// fineTOP (ELM: use_finetop_rad): ground emission per unit horizontal
  /// area of the slope. Natural columns only; cos_slope (C) read only then.
  bool use_finetop = false;
  DECLARE_DEVICE_VIEW(1DReal, cos_slope);
  double dtime;     ///< time step [s]

  // ══════════════════════════════════════════════════════════════════
  // Column-level inputs  (ncol)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, snl);                // snow layer count (≤0)
  DECLARE_DEVICE_VIEW(1DI4, col_itype);          // column type code
  DECLARE_DEVICE_VIEW(1DR8, frac_sno_eff);    // effective snow fraction
  DECLARE_DEVICE_VIEW(1DR8, frac_sno);        // snow fraction
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc);     // surface water fraction
  DECLARE_DEVICE_VIEW(1DR8, h2osfc);          // standing water [mm]
  DECLARE_DEVICE_VIEW(1DR8, t_grnd);          // ground temperature [K]
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc);        // surface water T [K]
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc_bef);    // previous surface water T [K]
  DECLARE_DEVICE_VIEW(1DR8, emg);             // ground emissivity
  DECLARE_DEVICE_VIEW(1DR8, htvp);            // latent heat [J/kg]
  DECLARE_DEVICE_VIEW(1DR8, xmf);             // melting heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, xmf_h2osfc);      // surface water melt [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, c_h2osfc);        // surface water heat cap factor
  DECLARE_DEVICE_VIEW(1DR8, eflx_building_heat); // building heat [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_h2osfc_to_snow); // h2osfc→snow flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, forc_lwrad);      // downward LW [W/m²]
  DECLARE_DEVICE_VIEW(1DI4, do_capsnow);         // snow capping flag
  DECLARE_DEVICE_VIEW(1DI4, col_npfts);          // patches per column
  DECLARE_DEVICE_VIEW(1DI4, col_pfti);           // first patch index (0-based)

  // Column-level 2D inputs  (ncol, NLEVTOT=20)
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);     // ice [kg/m²]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);     // liquid water [kg/m²]
  DECLARE_DEVICE_VIEW(2DR8, tssbef);          // T before update [K]
  DECLARE_DEVICE_VIEW(2DR8, t_soisno);       // current T [K]
  DECLARE_DEVICE_VIEW(2DR8, fact);            // dt/cv

  // ══════════════════════════════════════════════════════════════════
  // Patch-level inputs  (npatch)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, patch_column);       // patch→column (0-based)
  DECLARE_DEVICE_VIEW(1DI4, patch_landunit);     // patch→landunit (0-based)
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno);     // vegetation cover flag
  DECLARE_DEVICE_VIEW(1DI4, patch_active);       // active flag
  DECLARE_DEVICE_VIEW(1DI4, is_on_soil_col);     // soil column flag
  DECLARE_DEVICE_VIEW(1DI4, is_on_crop_col);     // crop column flag
  DECLARE_DEVICE_VIEW(1DR8, wtcol);           // patch weight in column
  DECLARE_DEVICE_VIEW(1DR8, sabg_soil);       // absorbed solar by soil [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, sabg_snow);       // absorbed solar by snow [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, sabg);            // total absorbed solar [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, dlrad);           // downward LW below canopy [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, ulrad);           // upward LW above canopy [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, cgrnds);          // dSH/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DR8, cgrndl);          // dLH/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_veg);     // veg sensible heat [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_veg);   // veg evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_tran_veg);   // veg transpiration [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, eflx_wasteheat);  // waste heat (urban) [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_heat_from_ac); // AC heat (urban) [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_traffic);    // traffic heat (urban) [W/m²]

  // Landunit-level flag
  DECLARE_DEVICE_VIEW(1DI4, urbpoi);             // (nlun) urban flag

  // ══════════════════════════════════════════════════════════════════
  // Filters  (variable length)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec);     // (numFilterC) col filter (0-based)
  DECLARE_DEVICE_VIEW(1DI4, filter_nolakep);     // (numFilterP) patch filter (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Patch-level in/out  (modified in-place)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_grnd);    // SH from ground [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_soi);   // soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_snow);    // evap from snow [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_soil);    // evap from soil [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_h2osfc);  // evap from surface water [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out);  // outgoing LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net);  // net LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net_u);// urban net LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_liq);  // snow capping liq [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice);  // snow capping ice [mm/s]
  // Column-level counterparts. ELM forms these by p2c in the driver right
  // after SoilFluxes (elm_driver.F90:1855-1863); they are what the water
  // balance reads, and nothing produced them before 2026-09-01.
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_liq_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_tot_col);
  DECLARE_DEVICE_VIEW(1DR8, h2ocan);       // patch canopy water [mm]
  DECLARE_DEVICE_VIEW(1DR8, h2ocan_col);   // its column p2c
  // The ground-evaporation family, likewise p2c'd in the same driver block
  // (elm_driver.F90:1811-1821, 1869-1901). These are the column values the
  // hydrology removes water with: Infiltration subtracts qflx_evap_grnd_col
  // and qflx_ev_h2osfc_col, and the dew/sublimation renewal moves
  // qflx_dew_grnd_col / qflx_dew_snow_col / qflx_sub_snow_col into and out of
  // the top soil layer. Before 2026-09-02 the only producer was
  // ComputeSnowWater, so on any configuration without the snowwater kernel
  // they were identically zero -- ground evaporation was reported in
  // qflx_evap_tot and never taken out of storage.
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_grnd_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_sub_snow_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_snow_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_grnd_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_soil_col);
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_h2osfc_col);

  // ══════════════════════════════════════════════════════════════════
  // Patch-level outputs  (npatch)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot);     // total SH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot_r);   // rural total SH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot_u);   // urban total SH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot);     // total LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot_r);   // rural total LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot_u);   // urban total LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_vege);    // veg evap LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_vegt);    // veg transp LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_grnd);    // ground evap LH [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd);  // soil heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd_r); // rural soil heat [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd_u); // urban soil heat [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net_r); // rural net LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out_r); // rural outgoing LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out_u); // urban outgoing LW [W/m²]
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_tot);   // total evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_can);   // canopy evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_grnd);  // ground evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_sub_snow);   // sublimation from snow [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_snow);   // dew on snow [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_grnd);   // dew on ground [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, errsoi_patch);     // patch energy error [W/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column-level output
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, errsoi_col);      // column energy error [W/m²]

  // ══════════════════════════════════════════════════════════════════
  // Scratch / temporaries  (column-level)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, t_grnd0);         // previous ground T [K]
  DECLARE_DEVICE_VIEW(1DR8, tinc);            // T increment [K]
  DECLARE_DEVICE_VIEW(1DR8, egsmax);          // max ground evap [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, topsoil_evap_tot); // weighted evap total [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, egirat);          // evap ratio

  // ══════════════════════════════════════════════════════════════════
  // Constructor: allocate all views
  // ══════════════════════════════════════════════════════════════════

  SoilFluxesData()
      : numCols(0), numPatches(0), numLandunits(0),
        numFilterC(0), numFilterP(0), dtime(0.0) {}

  explicit SoilFluxesData(int nc, int np, int nlun, int nfc, int nfp, double dt)
      : numCols(nc), numPatches(np), numLandunits(nlun),
        numFilterC(nfc), numFilterP(nfp), dtime(dt) {
    const int NL = NLEVTOT; // 20 = NLEVSNO + NLEVGRND

    // ── Column-level 1D inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(snl, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_itype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_sno_eff, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_sno, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_grnd, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_h2osfc_bef, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(emg, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(htvp, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(xmf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(xmf_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(c_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_building_heat, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_h2osfc_to_snow, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(forc_lwrad, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(do_capsnow, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_npfts, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_pfti, Array1DI4, nc)

    // ── Column-level 2D inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice, Array2DR8, nc, NL)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq, Array2DR8, nc, NL)
    ALLOCATE_DEVICE_VIEW_UNINIT(tssbef, Array2DR8, nc, NL)
    ALLOCATE_DEVICE_VIEW_UNINIT(t_soisno, Array2DR8, nc, NL)
    ALLOCATE_DEVICE_VIEW_UNINIT(fact, Array2DR8, nc, NL)

    // ── Patch-level inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(patch_column, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(patch_landunit, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_veg_nosno, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(patch_active, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(is_on_soil_col, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(is_on_crop_col, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(wtcol, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(sabg_soil, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(sabg_snow, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(sabg, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(dlrad, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(ulrad, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(cgrnds, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(cgrndl, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_sh_veg, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_veg, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_tran_veg, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_wasteheat, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_heat_from_ac, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_traffic, Array1DR8, np)

    // ── Landunit flag ──
    ALLOCATE_DEVICE_VIEW_UNINIT(urbpoi, Array1DI4, nlun)

    // ── Filters ──
    ALLOCATE_DEVICE_VIEW_UNINIT(filter_nolakec, Array1DI4, nfc)
    ALLOCATE_DEVICE_VIEW_UNINIT(filter_nolakep, Array1DI4, nfp)

    // ── Patch-level in/out ──
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_sh_grnd, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_soi, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_ev_snow, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_ev_soil, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_ev_h2osfc, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_out, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_net, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_net_u, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snwcp_liq, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snwcp_ice, Array1DR8, np)

    // ── Patch-level outputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_sh_tot, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_sh_tot_r, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_sh_tot_u, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_tot, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_tot_r, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_tot_u, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_vege, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_vegt, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lh_grnd, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_soil_grnd, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_soil_grnd_r, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_soil_grnd_u, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_net_r, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_out_r, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(eflx_lwrad_out_u, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_tot, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_can, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_grnd, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_sub_snow, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_dew_snow, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_dew_grnd, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(errsoi_patch, Array1DR8, np)

    // ── Column-level output ──
    ALLOCATE_DEVICE_VIEW_UNINIT(errsoi_col, Array1DR8, nc)

    // ── Scratch ──
    ALLOCATE_DEVICE_VIEW_UNINIT(t_grnd0, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(tinc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(egsmax, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(topsoil_evap_tot, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(egirat, Array1DR8, nc)
  }
};


} // namespace KELM

#endif // KELM_SOIL_FLUXES_DATA_H
