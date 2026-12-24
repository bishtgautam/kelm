#ifndef KELM_CELL_DATA_H
#define KELM_CELL_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// Cell-level state: the atmospheric forcing, the quantities derived from it
/// and from the cell's position, and the cell's static surface parameters.
/// Indexed by rank-local gridcell (one topounit per cell, ELM's default).
///
/// The single source of what every surface of a cell shares. The driver
/// pushes it once per cell; the natural, lake and urban surfaces each take
/// what they need from here by their own gridcell index, so no surface reads
/// another's container (docs/data_structures.md §1).
// kELM-only: ELM keeps these in atm2lnd_vars / top_as / top_af and grc_pp
struct CellData {

  // ── Atmospheric forcing ─────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, forc_t)      // ELM: top_as%tbot — air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_th)     // ELM: top_as%thbot — potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_q)      // ELM: top_as%qbot — specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot)   // ELM: top_as%pbot — surface pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad)  // ELM: top_af%lwrad — downward longwave [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, forc_u)      // ELM: top_as%ubot — zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v)      // ELM: top_as%vbot — meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt)    // ELM: atm2lnd_vars%forc_hgt_grc — atmospheric reference height [m]
  DECLARE_DEVICE_VIEW(1DR8,   forc_rain)   // ELM: top_af%rain — rain rate [mm/s]
  DECLARE_DEVICE_VIEW(1DR8,   forc_snow)   // ELM: top_af%snow — snow rate [mm/s]
  DECLARE_DEVICE_VIEW(1DR8,   qflx_floodg) // ELM: atm2lnd_vars%forc_flood_grc — flood water [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, forc_solad)  // ELM: top_af%solad — direct beam (n, NUMRAD) [W/m²]
  DECLARE_DEVICE_VIEW(2DReal, forc_solai)  // ELM: top_af%solai — diffuse (n, NUMRAD) [W/m²]
  // Aerosol deposition, ELM's order (0-2 BC phidry, phodry, phiwet; 3-5 OC;
  // 6-13 dust wet1, dry1, ..., wet4, dry4). AerosolFluxes indexes it by
  // number: a permutation puts dust where black carbon belongs.
  DECLARE_DEVICE_VIEW(2DReal, forc_aer)    // ELM: atm2lnd_vars%forc_aer_grc — (n, NFORCAER) [kg/m2/s]

  // ── Derived on the device (ForcingDerived) ──────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, forc_rho)    // ELM: top_as%rhobot — air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, coszen)      // ELM: shr_orb_cosz at the next radiation time [-]

  // ── Position and static surface parameters ──────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, lat_rad)     // ELM: grc_pp%lat — latitude [radians]
  DECLARE_DEVICE_VIEW(1DReal, lon_rad)     // ELM: grc_pp%lon — longitude [radians]
  DECLARE_DEVICE_VIEW(1DReal, topo_slope)  // ELM: col_pp%topo_slope, the cell's — slope [degrees]
  DECLARE_DEVICE_VIEW(1DReal, wtfact)      // ELM: soilstate_vars%wtfact, the cell's (surfdata FMAX) [-]
  DECLARE_DEVICE_VIEW(1DReal, n_melt)      // ELM: col_pp%n_melt, the cell's — 200/max(10, topo_std) [-]
  DECLARE_DEVICE_VIEW(1DReal, micro_sigma) // ELM: col_pp%micro_sigma, the cell's [m]
  DECLARE_DEVICE_VIEW(1DReal, smpmin)      // ELM: soilstate_vars%smpmin [mm]
  DECLARE_DEVICE_VIEW(1DR8,   fover)       // ELM: soilhydrology_vars%fover — runoff decay factor [1/m]
  DECLARE_DEVICE_VIEW(1DR8,   fdrain)      // ELM: SoilHydrologyType InitCold fdrain — drainage decay factor [1/m]
  DECLARE_DEVICE_VIEW(1DR8,   pc)          // ELM: soilhydrology_vars%pc — surface water threshold probability [-]

  // ── TOP sub-grid topographic solar radiation (use_top_solar_rad) ─────
  // Read from surfdata only when TOP is on; zero otherwise, which makes
  // AlbedoTopFactors inactive (it requires stdev_elev > 0).
  DECLARE_DEVICE_VIEW(1DReal, stdev_elev)     // ELM: grc_pp%stdev_elev — std. dev. of elevation [m]
  DECLARE_DEVICE_VIEW(1DReal, sky_view)       // ELM: grc_pp%sky_view — sky view factor [-]
  DECLARE_DEVICE_VIEW(1DReal, terrain_config) // ELM: grc_pp%terrain_config — terrain configuration factor [-]
  DECLARE_DEVICE_VIEW(1DReal, sinsl_cosas)    // ELM: grc_pp%sinsl_cosas — sin(slope)*cos(aspect) [-]
  DECLARE_DEVICE_VIEW(1DReal, sinsl_sinas)    // ELM: grc_pp%sinsl_sinas — sin(slope)*sin(aspect) [-]

  // ── fineTOP grid-scale topographic radiation (use_finetop_rad) ───────
  // Terrain, read from surfdata only when fineTOP is on (zero otherwise).
  DECLARE_DEVICE_VIEW(1DReal, slope_deg)             // ELM: grc_pp%slope_deg — slope [degrees]
  DECLARE_DEVICE_VIEW(1DReal, aspect_deg)            // ELM: grc_pp%aspect_deg — aspect [degrees]
  DECLARE_DEVICE_VIEW(1DReal, sky_view_factor)       // ELM: grc_pp%sky_view_factor [-]
  DECLARE_DEVICE_VIEW(1DReal, terrain_config_factor) // ELM: grc_pp%terrain_config_factor [-]
  DECLARE_DEVICE_VIEW(2DReal, horizon_angle_deg)     // ELM: grc_pp%horizon_angle_deg — (n, NDIR_HORIZON_ANGLE) [degrees]
  // kELM-only: cos(slope_deg * pi/180), the factor every fineTOP site uses.
  DECLARE_DEVICE_VIEW(1DReal, cos_slope)
  // The plane-parallel (unadjusted) radiation, kept beside the adjusted
  // forc_solad/forc_solai/forc_lwrad (ELM: atm2lnd_vars%forc_sol?d_pp_grc,
  // forc_lwrad_not_downscaled_pp_grc). Urban radiation and the apparent
  // albedo read these. Equal to the adjusted ones with fineTOP off.
  DECLARE_DEVICE_VIEW(2DReal, forc_solad_pp)
  DECLARE_DEVICE_VIEW(2DReal, forc_solai_pp)
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad_pp)
  // Cosine of the solar incidence angle on the local slope, next radiation
  // step, floored at 0.1 (ELM: SurfaceAlbedoMod cosinc_gcell / surfalb%cosinc_col).
  DECLARE_DEVICE_VIEW(1DReal, cosinc)
  // Last step's gridcell albedo and outgoing longwave (already x sky view
  // factor), from Lnd2Atm. The next step's forcing adjustment reads them
  // (ELM: lnd2atm_vars%albd_grc, albi_grc, eflx_lwrad_out_grc).
  DECLARE_DEVICE_VIEW(2DReal, l2a_albd)
  DECLARE_DEVICE_VIEW(2DReal, l2a_albi)
  DECLARE_DEVICE_VIEW(1DReal, l2a_lwup)

  int numCells = 0;

  CellData() = default;

  explicit CellData(int n) : numCells(n) {
    ALLOCATE_DEVICE_VIEW(forc_t,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_th,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_q,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_pbot,   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_lwrad,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_u,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_v,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_hgt,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_rain,   Array1DR8,   n)
    ALLOCATE_DEVICE_VIEW(forc_snow,   Array1DR8,   n)
    ALLOCATE_DEVICE_VIEW(qflx_floodg, Array1DR8,   n)
    ALLOCATE_DEVICE_VIEW(forc_solad,  Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_solai,  Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_aer,    Array2DReal, n, NFORCAER)
    ALLOCATE_DEVICE_VIEW(forc_rho,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(coszen,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(lat_rad,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(lon_rad,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(topo_slope,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(wtfact,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(n_melt,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(micro_sigma, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(smpmin,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fover,       Array1DR8,   n)
    ALLOCATE_DEVICE_VIEW(fdrain,      Array1DR8,   n)
    ALLOCATE_DEVICE_VIEW(pc,          Array1DR8,   n)
    // ELM's defaults when fsurdat has no fdrain / pc (SoilHydrologyType.F90)
    Kokkos::deep_copy(fdrain, 2.5);
    Kokkos::deep_copy(pc, 0.4);
    ALLOCATE_DEVICE_VIEW(stdev_elev,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sky_view,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(terrain_config, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sinsl_cosas,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sinsl_sinas,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(slope_deg,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(aspect_deg,            Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sky_view_factor,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(terrain_config_factor, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(horizon_angle_deg,     Array2DReal, n, NDIR_HORIZON_ANGLE)
    ALLOCATE_DEVICE_VIEW(cos_slope,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(forc_solad_pp,         Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_solai_pp,         Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_lwrad_pp,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cosinc,                Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(l2a_albd,              Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(l2a_albi,              Array2DReal, n, NUMRAD)
    ALLOCATE_DEVICE_VIEW(l2a_lwup,              Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_CELL_DATA_H
