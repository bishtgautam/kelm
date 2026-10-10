#ifndef ELMXX_SNOW_SOIL_COLUMN_DATA_H
#define ELMXX_SNOW_SOIL_COLUMN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace ELMXX {

/// Snow, layer water, and the water fluxes the snow and hydrology kernels
/// move, for a surface that holds them (docs/data_structures.md §7.2).
///
/// The natural column, the roof and both roads have one; the walls do not,
/// because a wall never holds snow or water. Embedded as member `snowsoil`
/// (C-like composition, no inheritance). The snow kernels (SnowWater,
/// Compaction, Combine, Divide, AerosolFluxes, CanopyHydrology's column
/// part) read only this struct.
///
/// Indexed by the surface's entity (natural column, or urban landunit for an
/// urban surface record). Snow layers use ELMxx's reversed index
/// (SnowIndexing.h: slot 0 touches the ground); `frac_iceold`, `swe_old`,
/// `imelt`, `z`, `zi` are ELM-ordered over snow + soil (NLEVTOT). The
/// layer-water arrays have the surface's layer count, the same as its
/// `thermal` member.
// ELMxx-only: ELM keeps these in col_ws / col_wf / col_pp for every column type
struct SnowSoilColumnData {

  // ── Snow layers (reversed index) ─────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DI4,   snl)             // ELM: col_pp%snl — negative snow layer count
  DECLARE_DEVICE_VIEW(2DReal, dz_sno)          // ELM: col_pp%dz — (n, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_sno)    // ELM: col_es%t_soisno — (n, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_sno)  // ELM: col_ws%h2osoi_liq — (n, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_sno)  // ELM: col_ws%h2osoi_ice — (n, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, snw_rds)         // ELM: col_ws%snw_rds — snow grain radius (n, NLEVSNO) [µm]
  DECLARE_DEVICE_VIEW(2DReal, frac_iceold)     // ELM: col_ws%frac_iceold — previous ice fraction (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, swe_old)         // ELM: col_ws%swe_old — start-of-step layer SWE (n, NLEVTOT) [kg/m2]
  DECLARE_DEVICE_VIEW(2DI4,   imelt)           // ELM: col_ef%imelt — melt flag (n, NLEVTOT)
  // Thickness [m] CanopyHydrology added to the top snow layer this step.
  // ELM moves dz there but not z/zi, so SoilTemperature sees the top layer
  // at last step's position; the _p1 geometry rebuild needs this to match.
  DECLARE_DEVICE_VIEW(1DReal, dz_snowf_top)    // ELM: CanopyHydrology local dz_snowf — (n)

  // ── Snow aerosol ─────────────────────────────────────────────────────
  // Aerosol mass in snow, aerosol_vars%mss_*_col (n, NLEVSNO) [kg].
  // Carried so SnowWater/Combine/Divide can transport them; SNICAR consumes them.
  DECLARE_DEVICE_VIEW(2DReal, mss_bcphi)   // ELM: aerosol_vars%mss_bcphi_col — hydrophilic BC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_bcpho)   // ELM: aerosol_vars%mss_bcpho_col — hydrophobic BC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_ocphi)   // ELM: aerosol_vars%mss_ocphi_col — hydrophilic OC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_ocpho)   // ELM: aerosol_vars%mss_ocpho_col — hydrophobic OC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst1)    // ELM: aerosol_vars%mss_dst1_col — dust species 1 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst2)    // ELM: aerosol_vars%mss_dst2_col — dust species 2 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst3)    // ELM: aerosol_vars%mss_dst3_col — dust species 3 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst4)    // ELM: aerosol_vars%mss_dst4_col — dust species 4 mass
  // atm2lnd_vars%forc_aer_grc, pushed per column rather than per gridcell:
  // ELMxx has no gridcell-level forcing store, and ELM's AerosolFluxes reads
  // it as forc_aer(col_gridcell(c), :) anyway. Order is ELM's, 1-based there
  // and 0-based here:
  //   0-2  BC  phidry, phodry, phiwet
  //   3-5  OC  phidry, phodry, phiwet
  //   6-13 dust wet1, dry1, wet2, dry2, wet3, dry3, wet4, dry4
  // Without a producer for this the snowpack is optically pure and SNICAR
  // returns a visible albedo near 0.96 where ELM, whose snow carries BC and
  // dust, returns 0.85 -- which is what made 1x1_glc melt out a month late.
  DECLARE_DEVICE_VIEW(2DReal, forc_aer)        // ELM: atm2lnd_vars%forc_aer_grc — aerosol deposition (n, NFORCAER) [kg/m2/s]
  // Totals, carried so the tape can show the deposition actually arriving.
  // ELM h0 names.
  DECLARE_DEVICE_VIEW(1DReal, flx_bc_dep)      // ELM: aerosol_vars%flx_bc_dep_col — total BC deposition [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_oc_dep)      // ELM: aerosol_vars%flx_oc_dep_col — total OC deposition [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_dst_dep)     // ELM: aerosol_vars%flx_dst_dep_col — total dust deposition [kg/m2/s]

  // ── Snow scalars ─────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, h2osno)          // ELM: col_ws%h2osno — snow water [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)      // ELM: col_ws%snow_depth — [m]
  DECLARE_DEVICE_VIEW(1DReal, int_snow)        // ELM: col_ws%int_snow — integrated snowfall [mm]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno)        // ELM: col_ws%frac_sno — [0–1]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)    // ELM: col_ws%frac_sno_eff — effective snow fraction
  DECLARE_DEVICE_VIEW(1DReal, n_melt)          // ELM: col_pp%n_melt — SCA shape parameter
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)      // ELM: col_ws%do_capsnow — cap-snow flag (0/1)

  // ── Snow geometry (combined, ELM-ordered) ────────────────────────────
  DECLARE_DEVICE_VIEW(2DReal, z)               // ELM: col_pp%z — layer midpoint depth [m] (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, zi)              // ELM: col_pp%zi — interface depth [m] (n, NLEVTOT+1)

  // ── Layer water (the surface's layer count) ──────────────────────────
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_soi)  // ELM: col_ws%h2osoi_liq — layer liquid water [kg/m²] (n, nlev)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_soi)  // ELM: col_ws%h2osoi_ice — layer ice water [kg/m²] (n, nlev)

  // ── Water fluxes ─────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd)  // ELM: col_wf%qflx_snow_grnd — snow on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)  // ELM: col_wf%qflx_rain_grnd — rain on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_top_soil)   // ELM: col_wf%qflx_top_soil — net water input to soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)    // ELM: col_wf%qflx_snomelt — thermal snow melt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)  // ELM: col_wf%qflx_snow_melt — snowmelt [mm/s]
  // col_wf%qflx_sl_top_soil — mass of the top snow layer handed to the soil
  // when CombineSnowLayers eliminates it (SnowHydrologyImpl.h).
  DECLARE_DEVICE_VIEW(1DReal, qflx_sl_top_soil) // ELM: col_wf%qflx_sl_top_soil — top snow layer → soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)   // ELM: col_wf%qflx_sub_snow — snow sublimation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)   // ELM: col_wf%qflx_dew_snow — snow dew [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)   // ELM: col_wf%qflx_dew_grnd — ground dew [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd_col) // ELM: col_wf%qflx_evap_grnd — column ground evaporation [mm/s]

  // ── Forcing ──────────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, forc_t_col)      // ELM: top_as%tbot — via column — atm temp [K] (for bifall)

  SnowSoilColumnData() = default;

  SnowSoilColumnData(int n, int nlev) {
    ALLOCATE_DEVICE_VIEW_INT(snl,        Array1DI4,   n)
    ALLOCATE_DEVICE_VIEW(dz_sno,         Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(t_soisno_sno,   Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_sno, Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_sno, Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(snw_rds,        Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(frac_iceold,    Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(swe_old,        Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW_INT(imelt,      Array2DI4,   n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz_snowf_top,   Array1DReal, n)

    ALLOCATE_DEVICE_VIEW(mss_bcphi,      Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_bcpho,      Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocphi,      Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocpho,      Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst1,       Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst2,       Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst3,       Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst4,       Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(forc_aer,       Array2DReal, n, NFORCAER)
    ALLOCATE_DEVICE_VIEW(flx_bc_dep,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(flx_oc_dep,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(flx_dst_dep,    Array1DReal, n)

    ALLOCATE_DEVICE_VIEW(h2osno,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(snow_depth,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(int_snow,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frac_sno,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(n_melt,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4,   n)

    ALLOCATE_DEVICE_VIEW(z,              Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(zi,             Array2DReal, n, NLEVTOT + 1)

    ALLOCATE_DEVICE_VIEW(h2osoi_liq_soi, Array2DReal, n, nlev)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_soi, Array2DReal, n, nlev)

    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_top_soil,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_sl_top_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd_col, Array1DReal, n)

    ALLOCATE_DEVICE_VIEW(forc_t_col,     Array1DReal, n)
  }
};

} // namespace ELMXX

#endif // ELMXX_SNOW_SOIL_COLUMN_DATA_H
