#ifndef ELMXX_SOIL_FLUXES_DATA_H
#define ELMXX_SOIL_FLUXES_DATA_H

/// @file SoilFluxesData.h
/// Kokkos view struct for the SoilFluxes kernel I/O.
///
/// This is the first dual-level (column + patch) data struct in ELMxx.
/// Column-level arrays have dimension (numCols, ...) and patch-level
/// arrays have dimension (numPatches, ...).
///
/// 2D column arrays use the standard 20-element layout:
///   snow[0..4] + soil[5..19]  (matching binary diagnostic format)
///
/// Fortran-index ↔ binary-position mapping:
///   j_fort ∈ [-4, 0]  → binary pos [0..4]   (snow layers)
///   j_fort ∈ [1, 15]  → binary pos [5..19]  (soil layers)

#include "private/Constants.h"
#include "private/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Kokkos view type aliases for SoilFluxes ─────────────────────────
// Use MemLayout (from DataTypes.h) for consistency with the rest of the
// codebase.  Without it the views default to LayoutRight on CPU, which
// mismatches the LayoutLeft data sent through the C-API.

#define SOILFLX_DECLARE_DEVICE_VIEW(TYPE, DIM, NAME) \
  Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace> NAME

#define SOILFLX_ALLOCATE_DEVICE_VIEW(TYPE, DIM, NAME, ...) \
  NAME = Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace>( \
      Kokkos::view_alloc(Kokkos::WithoutInitializing, #NAME), __VA_ARGS__)

/// Dual-level data for the SoilFluxes kernel (column + patch).
struct SoilFluxesData {
  int numCols;      ///< number of active columns
  int numPatches;   ///< number of active patches
  int numLandunits; ///< number of landunits (for urbpoi)
  int numFilterC;   ///< length of nolakec filter
  int numFilterP;   ///< length of nolakep filter
  double dtime;     ///< time step [s]

  // ══════════════════════════════════════════════════════════════════
  // Column-level inputs  (ncol)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(int, *, snl);                // snow layer count (≤0)
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, col_itype);          // column type code
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, frac_sno_eff);    // effective snow fraction
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, frac_sno);        // snow fraction
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, frac_h2osfc);     // surface water fraction
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, h2osfc);          // standing water [mm]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, t_grnd);          // ground temperature [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, t_h2osfc);        // surface water T [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, t_h2osfc_bef);    // previous surface water T [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, emg);             // ground emissivity
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, htvp);            // latent heat [J/kg]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, xmf);             // melting heat flux [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, xmf_h2osfc);      // surface water melt [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, c_h2osfc);        // surface water heat cap factor
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_building_heat); // building heat [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_h2osfc_to_snow); // h2osfc→snow flux [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, forc_lwrad);      // downward LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, do_capsnow);         // snow capping flag
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, col_npfts);          // patches per column
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, col_pfti);           // first patch index (0-based)

  // Column-level 2D inputs  (ncol, NLEVTOT=20)
  SOILFLX_DECLARE_DEVICE_VIEW(double, **, h2osoi_ice);     // ice [kg/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, **, h2osoi_liq);     // liquid water [kg/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, **, tssbef);          // T before update [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, **, t_soisno);       // current T [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, **, fact);            // dt/cv

  // ══════════════════════════════════════════════════════════════════
  // Patch-level inputs  (npatch)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(int, *, patch_column);       // patch→column (0-based)
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, patch_landunit);     // patch→landunit (0-based)
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, frac_veg_nosno);     // vegetation cover flag
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, patch_active);       // active flag
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, is_on_soil_col);     // soil column flag
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, is_on_crop_col);     // crop column flag
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, wtcol);           // patch weight in column
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, sabg_soil);       // absorbed solar by soil [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, sabg_snow);       // absorbed solar by snow [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, sabg);            // total absorbed solar [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, dlrad);           // downward LW below canopy [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, ulrad);           // upward LW above canopy [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, cgrnds);          // dSH/dT [W/m²/K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, cgrndl);          // dLH/dT [W/m²/K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_sh_veg);     // veg sensible heat [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_evap_veg);   // veg evaporation [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_tran_veg);   // veg transpiration [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_wasteheat);  // waste heat (urban) [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_heat_from_ac); // AC heat (urban) [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_traffic);    // traffic heat (urban) [W/m²]

  // Landunit-level flag
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, urbpoi);             // (nlun) urban flag

  // ══════════════════════════════════════════════════════════════════
  // Filters  (variable length)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(int, *, filter_nolakec);     // (numFilterC) col filter (0-based)
  SOILFLX_DECLARE_DEVICE_VIEW(int, *, filter_nolakep);     // (numFilterP) patch filter (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Patch-level in/out  (modified in-place)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_sh_grnd);    // SH from ground [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_evap_soi);   // soil evaporation [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_ev_snow);    // evap from snow [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_ev_soil);    // evap from soil [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_ev_h2osfc);  // evap from surface water [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_out);  // outgoing LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_net);  // net LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_net_u);// urban net LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_snwcp_liq);  // snow capping liq [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_snwcp_ice);  // snow capping ice [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Patch-level outputs  (npatch)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_sh_tot);     // total SH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_sh_tot_r);   // rural total SH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_sh_tot_u);   // urban total SH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_tot);     // total LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_tot_r);   // rural total LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_tot_u);   // urban total LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_vege);    // veg evap LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_vegt);    // veg transp LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lh_grnd);    // ground evap LH [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_soil_grnd);  // soil heat flux [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_soil_grnd_r); // rural soil heat [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_soil_grnd_u); // urban soil heat [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_net_r); // rural net LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_out_r); // rural outgoing LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, eflx_lwrad_out_u); // urban outgoing LW [W/m²]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_evap_tot);   // total evaporation [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_evap_can);   // canopy evaporation [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_evap_grnd);  // ground evaporation [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_sub_snow);   // sublimation from snow [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_dew_snow);   // dew on snow [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, qflx_dew_grnd);   // dew on ground [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, errsoi_patch);     // patch energy error [W/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column-level output
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(double, *, errsoi_col);      // column energy error [W/m²]

  // ══════════════════════════════════════════════════════════════════
  // Scratch / temporaries  (column-level)
  // ══════════════════════════════════════════════════════════════════

  SOILFLX_DECLARE_DEVICE_VIEW(double, *, t_grnd0);         // previous ground T [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, tinc);            // T increment [K]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, egsmax);          // max ground evap [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, topsoil_evap_tot); // weighted evap total [mm/s]
  SOILFLX_DECLARE_DEVICE_VIEW(double, *, egirat);          // evap ratio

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
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, snl, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, col_itype, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, frac_sno_eff, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, frac_sno, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, frac_h2osfc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, h2osfc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, t_grnd, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, t_h2osfc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, t_h2osfc_bef, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, emg, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, htvp, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, xmf, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, xmf_h2osfc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, c_h2osfc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_building_heat, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_h2osfc_to_snow, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, forc_lwrad, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, do_capsnow, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, col_npfts, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, col_pfti, nc);

    // ── Column-level 2D inputs ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_ice, nc, NL);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, **, h2osoi_liq, nc, NL);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, **, tssbef, nc, NL);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, **, t_soisno, nc, NL);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, **, fact, nc, NL);

    // ── Patch-level inputs ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, patch_column, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, patch_landunit, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, frac_veg_nosno, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, patch_active, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, is_on_soil_col, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, is_on_crop_col, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, wtcol, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, sabg_soil, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, sabg_snow, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, sabg, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, dlrad, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, ulrad, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, cgrnds, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, cgrndl, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_sh_veg, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_evap_veg, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_tran_veg, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_wasteheat, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_heat_from_ac, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_traffic, np);

    // ── Landunit flag ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, urbpoi, nlun);

    // ── Filters ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, filter_nolakec, nfc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(int, *, filter_nolakep, nfp);

    // ── Patch-level in/out ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_sh_grnd, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_evap_soi, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_ev_snow, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_ev_soil, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_ev_h2osfc, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_out, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_net, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_net_u, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_snwcp_liq, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_snwcp_ice, np);

    // ── Patch-level outputs ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_sh_tot, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_sh_tot_r, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_sh_tot_u, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_tot, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_tot_r, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_tot_u, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_vege, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_vegt, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lh_grnd, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_soil_grnd, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_soil_grnd_r, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_soil_grnd_u, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_net_r, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_out_r, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, eflx_lwrad_out_u, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_evap_tot, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_evap_can, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_evap_grnd, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_sub_snow, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_dew_snow, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, qflx_dew_grnd, np);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, errsoi_patch, np);

    // ── Column-level output ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, errsoi_col, nc);

    // ── Scratch ──
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, t_grnd0, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, tinc, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, egsmax, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, topsoil_evap_tot, nc);
    SOILFLX_ALLOCATE_DEVICE_VIEW(double, *, egirat, nc);
  }
};

#undef SOILFLX_DECLARE_DEVICE_VIEW
#undef SOILFLX_ALLOCATE_DEVICE_VIEW

} // namespace ELMXX

#endif // ELMXX_SOIL_FLUXES_DATA_H
