#ifndef KELM_LAKE_HYDROLOGY_DATA_H
#define KELM_LAKE_HYDROLOGY_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// Data structure for the LakeHydrology kernel.
///
/// Holds Kokkos views for lake snow hydrology, precipitation partitioning,
/// snow dynamics (accumulation, compaction, combine, divide), soil saturation,
/// and water balance closure.
///
/// Index convention:
///   - Column 2D arrays with NLEVTOT dim:  indices 0..4 snow, 5..19 soil
///   - Column 2D arrays with NLEVLAK dim:  indices 0..9 lake layers
///   - Column 2D arrays with NLEVGRND dim: indices 0..14 soil properties
///   - Column 2D arrays with NLEVSNO dim:  indices 0..4 snow
///
/// Like urban columns, lakes use **separate memory** — views are sized to
/// lake-only entities. No filter arrays needed; parallel_for iterates
/// directly over 0..numCols-1 / 0..numPatches-1.
struct LakeHydrologyData {
  int numCols = 0;
  int numPatches = 0;
  int numTopounits = 0;
  int numGridcells = 0;
  double dtime = 1800.0;      // timestep [s]

  // ── Config constants ──
  static constexpr double lsadz   = 0.03;   // lake snow depth offset [m]
  static constexpr double snow_bd = 250.0;   // assumed snow bulk density [kg/m³]

  // ── Mapping (0-based C++ indices) ──
  DECLARE_DEVICE_VIEW(1DI4, patchColumn)     // patch → column
  DECLARE_DEVICE_VIEW(1DI4, patchTopounit)   // patch → topounit
  DECLARE_DEVICE_VIEW(1DI4, colTopounit)     // column → topounit
  DECLARE_DEVICE_VIEW(1DI4, colGridcell)     // column → gridcell

  // ── Topounit-level forcing ──
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)     // (numTopounits) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)     // (numTopounits) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_t)        // (numTopounits) [K]

  // ── Gridcell-level ──
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodg)  // (numGridcells) [mm/s]

  // ── Column-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DI4,   snl)           // snow layer count (≤ 0)
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)    // cap-snow flag (0/1)
  DECLARE_DEVICE_VIEW(1DReal, h2osno)        // snow water equivalent [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)    // snow depth [m]
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)        // ground temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, begwb)         // beginning water balance [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_liq_depth_intg) // [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_ice_depth_intg) // [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)  // snow melt flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt) // snow melt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, eflx_snomelt)  // snow melt energy [W/m²]

  // ── Column-level inputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, dz)            // (numCols, NLEVTOT) [m]
  DECLARE_DEVICE_VIEW(2DReal, z)             // (numCols, NLEVTOT) [m]
  DECLARE_DEVICE_VIEW(2DReal, zi)            // (numCols, NLEVTOT+1) [m]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)    // (numCols, NLEVTOT) [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)    // (numCols, NLEVTOT) [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)      // (numCols, NLEVTOT) [K]
  DECLARE_DEVICE_VIEW(2DReal, frac_iceold)   // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, snw_rds)       // (numCols, NLEVSNO) [µm]
  DECLARE_DEVICE_VIEW(2DReal, watsat)        // (numCols, NLEVGRND) [m³/m³]
  DECLARE_DEVICE_VIEW(2DReal, dz_lake)       // (numCols, NLEVLAK) [m]
  DECLARE_DEVICE_VIEW(2DReal, t_lake)        // (numCols, NLEVLAK) [K]
  DECLARE_DEVICE_VIEW(2DReal, lake_icefrac)  // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DI4,   imelt)         // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(1DI4,   in_snow_filter) // kELM-only: ELM filter_shlakesnowc membership, as built before SnowWater

  // Aerosol in the lake snow (Stage 6.5 L3). Optional: left unallocated by
  // the standalone constructor, and every aerosol step is skipped then.
  DECLARE_DEVICE_VIEW(2DReal, mss_bcphi) // ELM: aerosol_vars%mss_bcphi_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_bcpho) // ELM: aerosol_vars%mss_bcpho_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_ocphi) // ELM: aerosol_vars%mss_ocphi_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_ocpho) // ELM: aerosol_vars%mss_ocpho_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_dst1) // ELM: aerosol_vars%mss_dst1_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_dst2) // ELM: aerosol_vars%mss_dst2_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_dst3) // ELM: aerosol_vars%mss_dst3_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, mss_dst4) // ELM: aerosol_vars%mss_dst4_col (numCols, NLEVSNO), ELM order
  DECLARE_DEVICE_VIEW(2DReal, forc_aer)    // ELM: atm2lnd_vars%forc_aer_grc (numCols, 14) [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_bc_dep)  // ELM: aerosol_vars%flx_bc_dep_col [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_oc_dep)  // ELM: aerosol_vars%flx_oc_dep_col [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_dst_dep) // ELM: aerosol_vars%flx_dst_dep_col [kg/m2/s]

  // ── Patch-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi) // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot) // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)   // [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)  // [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd) // [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)     // [W/m²]

  // ── Column-level outputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, endwb)         // [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)   // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff)   // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)     // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)    // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_top_soil) // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sl_top_soil) // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodc)   // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl)     // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snowice)       // [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, snowliq)       // [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, h2osno_top)    // [kg]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)  // [-]
  DECLARE_DEVICE_VIEW(1DReal, snowdp)        // [m] snow_depth*frac_sno_eff on entry (ELM snowdp)
  DECLARE_DEVICE_VIEW(1DReal, snot_top)      // [K] or SPVAL
  DECLARE_DEVICE_VIEW(1DReal, dTdz_top)      // [K/m] or SPVAL
  DECLARE_DEVICE_VIEW(1DReal, snw_rds_top)   // [µm] or SPVAL
  DECLARE_DEVICE_VIEW(1DReal, sno_liq_top)   // [frac] or SPVAL

  // ── Column-level outputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)    // (numCols, NLEVGRND) [m³/m³]

  // ── Patch-level outputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)       // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch)  // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)        // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)        // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)         // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)         // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)         // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)        // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)        // [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, eflx_grnd_lake)        // [W/m²]

  // ── Constructors ──
  /// ELM's MODAL_AER treatment of BC and OC (kELMSetModalAer).
  bool modal_aer = false;

  LakeHydrologyData() = default;

  explicit LakeHydrologyData(int nCols, int nPatches,
                             int nTopounits = 1, int nGridcells = 1)
      : numCols(nCols), numPatches(nPatches),
        numTopounits(nTopounits), numGridcells(nGridcells) {

    const int nc = nCols;
    const int np = nPatches;
    const int nt = nTopounits;
    const int ng = nGridcells;

    // Mapping
    ALLOCATE_DEVICE_VIEW_INT(patchColumn,   Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_INT(patchTopounit, Array1DI4, np)
    ALLOCATE_DEVICE_VIEW_INT(colTopounit,   Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(colGridcell,   Array1DI4, nc)

    // Topounit forcing
    ALLOCATE_DEVICE_VIEW(forc_rain,   Array1DReal, nt)
    ALLOCATE_DEVICE_VIEW(forc_snow,   Array1DReal, nt)
    ALLOCATE_DEVICE_VIEW(forc_t,      Array1DReal, nt)

    // Gridcell
    ALLOCATE_DEVICE_VIEW(qflx_floodg, Array1DReal, ng)

    // Column 1D inputs
    ALLOCATE_DEVICE_VIEW_INT(snl,        Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(h2osno,               Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_depth,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_grnd,               Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(begwb,                Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg,Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg,Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_snomelt,         Array1DReal, nc)

    // Column 2D inputs
    const int nlevtotp1 = NLEVTOT + 1;
    ALLOCATE_DEVICE_VIEW(dz,            Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(z,             Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(zi,            Array2DReal, nc, nlevtotp1)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,    Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,    Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_soisno,      Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(frac_iceold,   Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(snw_rds,       Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(watsat,        Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(dz_lake,       Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(t_lake,        Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(lake_icefrac,  Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW_INT(imelt,     Array2DI4,   nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW_INT(in_snow_filter, Array1DI4, nc)

    // Patch 1D inputs
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,  Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,  Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,    Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,   Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_gnet,      Array1DReal, np)

    // Column 1D outputs
    ALLOCATE_DEVICE_VIEW(endwb,            Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_runoff,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_surf,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_drain,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_top_soil,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_sl_top_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_floodc,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_infl,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snowice,          Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snowliq,          Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osno_top,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,     Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snowdp,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snot_top,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dTdz_top,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snw_rds_top,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sno_liq_top,      Array1DReal, nc)

    // Column 2D outputs
    ALLOCATE_DEVICE_VIEW(h2osoi_vol, Array2DReal, nc, NLEVGRND)

    // Patch 1D outputs
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd,      Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_grnd_lake,       Array1DReal, np)
  }
};

} // namespace KELM

#endif // KELM_LAKE_HYDROLOGY_DATA_H
