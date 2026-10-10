#ifndef ELMXX_URBAN_DATA_H
#define ELMXX_URBAN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/ThermalLayerData.h"
#include "data_types/SnowSoilColumnData.h"

namespace ELMXX {

/// View factors describing the 2-D canyon geometry for radiation exchange.
///
/// All arrays are 1-D, indexed by urban landunit (0:numLandunits).
/// Computed from canyon height-to-width ratio (H/W) during initialisation:
///   skyFromRoad       = sqrt(H/W² + 1) − H/W
///   wallFromRoad      = 0.5 × (1 − skyFromRoad)
///   skyFromWall       = (0.5(H/W + 1 − sqrt(H/W² + 1))) / (H/W)
///   roadFromWall      = skyFromWall          (reciprocity)
///   otherWallFromWall = 1 − skyFromWall − roadFromWall
///
/// Consistency constraints:
///   skyFromRoad + 2 × wallFromRoad = 1
///   skyFromWall + roadFromWall + otherWallFromWall = 1
///
/// Fortran cross-reference (UrbanParamsType.F90):
///   ELMxx field          → Fortran variable
///   skyFromRoad            urbanparams_vars%vf_sr
///   skyFromWall            urbanparams_vars%vf_sw
///   wallFromRoad           urbanparams_vars%vf_wr
///   roadFromWall           urbanparams_vars%vf_rw
///   otherWallFromWall      urbanparams_vars%vf_ww
struct UrbanViewFactors {
  DECLARE_DEVICE_VIEW(1DReal, skyFromRoad)        // ELM: urbanparams_vars%vf_sr — vf_sr(l)
  DECLARE_DEVICE_VIEW(1DReal, skyFromWall)        // ELM: urbanparams_vars%vf_sw — vf_sw(l)
  DECLARE_DEVICE_VIEW(1DReal, wallFromRoad)       // ELM: urbanparams_vars%vf_wr — vf_wr(l)
  DECLARE_DEVICE_VIEW(1DReal, roadFromWall)       // ELM: urbanparams_vars%vf_rw — vf_rw(l)
  DECLARE_DEVICE_VIEW(1DReal, otherWallFromWall)  // ELM: urbanparams_vars%vf_ww — vf_ww(l)

  UrbanViewFactors() = default;

  explicit UrbanViewFactors(int numLandunits) {
    ALLOCATE_DEVICE_VIEW(skyFromRoad,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(skyFromWall,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(wallFromRoad,      Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(roadFromWall,      Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(otherWallFromWall, Array1DReal, numLandunits)
  }
};

/// Radiation data for one urban surface type (roof, wall, or road).
///
/// Inputs are set per-timestep before calling UrbanRadiation.
/// Outputs are written by the UrbanRadiation kernel.
///
/// SW absorption factors (sabsDir, sabsDif) are pre-computed by the
/// upstream UrbanAlbedo module for each band (VIS, NIR).  The
/// UrbanRadiation kernel simply does: sabg = Σ_band (sabsDir·solad +
/// sabsDif·solai).
///
/// LW outputs (netLongwave, upwardLongwave) are computed by the
/// iterative multi-reflection algorithm.
struct UrbanSurfaceRadData {

  // ── Inputs ─────────────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, emissivity)     // ELM: em_* (per surface: em_roof, em_sunwall, em_shadewall, em_improad, em_perroad) — effective (snow-blended) emissivity (L)
  DECLARE_DEVICE_VIEW(1DReal, temperature)    // ELM: t_* (per surface: t_roof, t_sunwall, t_shadewall, t_improad, t_perroad) — effective surface temperature [K] (L)

  // SW absorption factors: (numLandunits, NUMRAD)
  // Pre-computed by UrbanAlbedo; band 0=VIS, 1=NIR
  DECLARE_DEVICE_VIEW(2DReal, sabsDir)        // ELM: solarabs_vars%sabs_*_dir_lun (per surface: sabs_roof, sabs_sunwall, sabs_shadewall, sabs_improad, sabs_perroad) + _dir — sabs_*_dir_lun(l, ib)
  DECLARE_DEVICE_VIEW(2DReal, sabsDif)        // ELM: solarabs_vars%sabs_*_dif_lun (per surface: sabs_roof, sabs_sunwall, sabs_shadewall, sabs_improad, sabs_perroad) + _dif — sabs_*_dif_lun(l, ib)

  // Ground humidity, from CanopyTemperature's urban branch (UrbanFluxes
  // inputs; unused on the walls, which exchange no moisture).
  DECLARE_DEVICE_VIEW(1DReal, qg)             // ELM: col_ws%qg, the surface's column [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, dqgdT)          // ELM: col_ws%dqgdT, the surface's column [1/K]

  // Snow-free albedos, (numLandunits, NUMRAD): UrbanAlbedo inputs, from
  // surfdata. ELM has one wall albedo; both wall surfaces carry it.
  DECLARE_DEVICE_VIEW(2DReal, baseAlbedoDir)  // ELM: urbanparams_vars%alb_{roof,wall,improad,perroad}_dir(l, ib)
  DECLARE_DEVICE_VIEW(2DReal, baseAlbedoDif)  // ELM: urbanparams_vars%alb_{roof,wall,improad,perroad}_dif(l, ib)

  // ── Outputs — UrbanAlbedo (written by ComputeUrbanAlbedo) ─────────
  // sabsDir/sabsDif above are UrbanAlbedo's main outputs. These two pairs are
  // the surface's reflected solar per unit incident flux: the ground albedo
  // of its column and the albedo of its patch. They differ only at night,
  // where ELM leaves the column at 0 and the patch at its p2g sentinel.
  DECLARE_DEVICE_VIEW(2DReal, grndAlbedoDir)  // ELM: surfalb_vars%albgrd_col(c, ib), the surface's column
  DECLARE_DEVICE_VIEW(2DReal, grndAlbedoDif)  // ELM: surfalb_vars%albgri_col(c, ib)
  DECLARE_DEVICE_VIEW(2DReal, surfAlbedoDir)  // ELM: surfalb_vars%albd_patch(p, ib), the surface's patch
  DECLARE_DEVICE_VIEW(2DReal, surfAlbedoDif)  // ELM: surfalb_vars%albi_patch(p, ib)

  // ── Thermal properties of the surface's layers (L, NLEVURB) ───────
  // Roof and walls: every layer. Impervious road: its top nlevImproad
  // layers; below, and on the pervious road, the soil properties apply.
  DECLARE_DEVICE_VIEW(2DReal, tkLayer)        // ELM: urbanparams_vars%tk_{roof,wall,improad}(l, j) [W/m/K]
  DECLARE_DEVICE_VIEW(2DReal, cvLayer)        // ELM: urbanparams_vars%cv_{roof,wall,improad}(l, j) [J/m3/K]

  // ── Outputs — Radiation ────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, netLongwave)    // ELM: net_longwave lwnet_* (per surface: lwnet_roof, lwnet_sunwall, lwnet_shadewall, lwnet_improad, lwnet_perroad) — lwnet per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, upwardLongwave) // ELM: net_longwave lwup_* (per surface: lwup_roof, lwup_sunwall, lwup_shadewall, lwup_improad, lwup_perroad) — lwup per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg)           // ELM: solarabs_vars%sabg_patch, one urban column per surface — absorbed shortwave [W/m²] (scalar sum)
  DECLARE_DEVICE_VIEW(1DReal, fsa)            // ELM: solarabs_vars%fsa_patch, one urban column per surface — total absorbed solar = sabg (urban: no veg)
  DECLARE_DEVICE_VIEW(1DReal, fsa_u)          // ELM: solarabs_vars%fsa_u_patch, one urban column per surface — urban-specific absorbed solar = fsa

  // ── Outputs — Fluxes (written by UrbanFluxes kernel) ──────────────

  DECLARE_DEVICE_VIEW(1DReal, cgrnds)         // ELM: veg_ef%cgrnds, one urban column per surface — dSH/dT derivative [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrndl)         // ELM: veg_ef%cgrndl, one urban column per surface — dLH/dT derivative [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, eflxShGrnd)     // ELM: veg_ef%eflx_sh_grnd, one urban column per surface — sensible heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflxEvapSoil)   // ELM: veg_wf%qflx_evap_soi, one urban column per surface — soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflxTranEvap)   // ELM: veg_wf%qflx_tran_veg, one urban column per surface — transpiration/evap [mm/s]

  // ── Constructor ────────────────────────────────────────────────────

  UrbanSurfaceRadData() = default;

  explicit UrbanSurfaceRadData(int numLandunits) {
    const int nBands = NUMRAD;  // VIS, NIR

    // Inputs
    ALLOCATE_DEVICE_VIEW(emissivity,  Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(temperature, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabsDir,     Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(sabsDif,     Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(qg,            Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(dqgdT,         Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(baseAlbedoDir, Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(baseAlbedoDif, Array2DReal, numLandunits, nBands)

    // Outputs — UrbanAlbedo
    ALLOCATE_DEVICE_VIEW(grndAlbedoDir, Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(grndAlbedoDif, Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(surfAlbedoDir, Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(surfAlbedoDif, Array2DReal, numLandunits, nBands)

    ALLOCATE_DEVICE_VIEW(tkLayer, Array2DReal, numLandunits, NLEVURB)
    ALLOCATE_DEVICE_VIEW(cvLayer, Array2DReal, numLandunits, NLEVURB)

    // Outputs — Radiation
    ALLOCATE_DEVICE_VIEW(netLongwave,    Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(upwardLongwave, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabg,           Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa,            Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa_u,          Array1DReal, numLandunits)

    // Outputs — Fluxes
    ALLOCATE_DEVICE_VIEW(cgrnds,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(cgrndl,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(eflxShGrnd,   Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(qflxEvapSoil, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(qflxTranEvap, Array1DReal, numLandunits)
  }
};

/// The column and patch state every urban surface carries beyond `rad` and
/// `thermal`: the surface energy balance, the layer heat solve's combined and
/// SoilTemperature (_p1) layouts, and the patch's radiative and turbulent
/// fluxes. One record is one ELM urban column and its single patch (wtcol 1),
/// indexed by urban landunit (docs/data_structures.md §7.3).
// ELMxx-only: ELM keeps these in col_es/col_ef and veg_es/veg_ef for every column type
struct UrbanSurfaceEnergyData {

  DECLARE_DEVICE_VIEW(1DReal, t_grnd)          // ELM: col_es%t_grnd — ground temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc)        // ELM: col_es%t_h2osfc — surface water temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc_bef)    // ELM: col_es%t_h2osfc_bef — saved h2osfc temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, emg)             // ELM: col_es%emg — ground emissivity [-]
  DECLARE_DEVICE_VIEW(1DReal, htvp)            // ELM: col_ef%htvp — latent heat vap/sub [J/kg]
  DECLARE_DEVICE_VIEW(1DReal, z0mg)            // ELM: frictionvel_vars%z0mg_col — ground roughness, momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hg)            // ELM: frictionvel_vars%z0hg_col — ground roughness, sens heat [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg)            // ELM: frictionvel_vars%z0qg_col — ground roughness, lat heat [m]
  DECLARE_DEVICE_VIEW(1DReal, zii)             // ELM: col_pp%zii — convective boundary height [m]
  DECLARE_DEVICE_VIEW(1DReal, thv)             // ELM: col_es%thv — virtual potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, qg)              // ELM: col_ws%qg — ground specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_snow)         // ELM: col_ws%qg_snow — snow surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_soil)         // ELM: col_ws%qg_soil — soil surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_h2osfc)       // ELM: col_ws%qg_h2osfc — h2osfc surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, dqgdT)           // ELM: col_ws%dqgdT — d(qg)/dT [1/K]
  DECLARE_DEVICE_VIEW(2DReal, t_ssbef)         // ELM: col_es%t_ssbef — saved temperatures (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)        // ELM: col_es%t_soisno — soil/snow temperature [K] (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, dz)              // ELM: col_pp%dz — layer thickness [m] (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, dz_p1)           // ELM: col_pp%dz — SoilTemperature layer thickness [m] (n, NLEVTOT_P1)
  DECLARE_DEVICE_VIEW(2DReal, z_p1)            // ELM: col_pp%z — SoilTemperature midpoint depth [m] (n, NLEVTOT_P1)
  DECLARE_DEVICE_VIEW(2DReal, zi_p1)           // ELM: col_pp%zi — SoilTemperature interface depth [m] (n, NLEVTOT_P1+1)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_p1)     // ELM: col_es%t_soisno — SoilTemperature snow+SSW+soil temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, fact)            // ELM: col_es%fact — (n, NLEVTOT) dt/cv factor (used by SoilFluxes)
  DECLARE_DEVICE_VIEW(1DReal, hs_soil)         // ELM: SoilTemperature local hs_soil — soil surface heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, hs_top_snow)     // ELM: SoilTemperature local hs_top_snow — top-snow heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, hs_h2osfc)       // ELM: SoilTemperature local hs_h2osfc — SSW heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, dhsdT)           // ELM: SoilTemperature local dhsdT — d(hs)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr_col)    // ELM: solarabs_vars%sabg_lyr_patch, p2c to column — (n, NLEVTOT) absorbed solar by layer [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_bot)        // ELM: col_ef%eflx_bot — bottom heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, t_building)      // ELM: lun_es%t_building — building internal temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, thk_urban)       // ELMxx-only: urban-layer thk from SoilThermProp; (n, NLEVURB) urban conductivity [W/m/K]
  DECLARE_DEVICE_VIEW(2DReal, cv_urban)        // ELMxx-only: urban-layer cv from SoilThermProp; (n, NLEVURB) urban heat capacity [J/m²]
  DECLARE_DEVICE_VIEW(1DReal, xmf)             // ELM: col_ef%xmf — phase-change heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_building_heat) // ELM: col_ef%eflx_building_heat — urban building heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_urban_ac)    // ELM: col_ef%eflx_urban_ac — urban air conditioning flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_urban_heat)  // ELM: col_ef%eflx_urban_heat — urban heating flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, errsoi_col)      // ELM: col_ef%errsoi — column energy balance error [W/m²]
  DECLARE_DEVICE_VIEW(2DReal, albgrd)       // ELM: surfalb_vars%albgrd_col — direct (n, 2)
  DECLARE_DEVICE_VIEW(2DReal, albgri)       // ELM: surfalb_vars%albgri_col — diffuse (n, 2)
  DECLARE_DEVICE_VIEW(1DReal, dz_h2osfc)       // ELM: SoilTemperature local dz_h2osfc — SSW thickness [m]
  DECLARE_DEVICE_VIEW(1DReal, c_h2osfc)        // ELM: col_es%c_h2osfc — surface water heat cap factor
  DECLARE_DEVICE_VIEW(1DReal, xmf_h2osfc)      // ELM: col_ef%xmf_h2osfc — surface water melt flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_h2osfc_to_snow) // ELM: col_ef%eflx_h2osfc_to_snow — h2osfc→snow flux [W/m²]
  DECLARE_DEVICE_VIEW(2DReal, qflx_snofrz_lyr) // ELM: col_wf%qflx_snofrz_lyr
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_to_ice) // ELM: col_wf%qflx_h2osfc_to_ice — h2osfc→snow ice flux [mm/s]
  // patch (one per surface: ELM's urban column has one patch, wtcol = 1)
  DECLARE_DEVICE_VIEW(2DReal, albd)         // ELM: surfalb_vars%albd_patch — direct
  DECLARE_DEVICE_VIEW(2DReal, albi)         // ELM: surfalb_vars%albi_patch — diffuse
  DECLARE_DEVICE_VIEW(1DReal, cgrnd)             // ELM: energyflux_vars%cgrnd_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, cgrndl)            // ELM: energyflux_vars%cgrndl_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, cgrnds)            // ELM: energyflux_vars%cgrnds_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, dgnetdT)           // ELM: veg_ef%dgnetdT — d(eflx_gnet)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, dlrad)             // ELM: energyflux_vars%dlrad_patch — downward LW below canopy [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, ulrad)             // ELM: energyflux_vars%ulrad_patch — upward LW above surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_anthro)       // ELM: veg_ef%eflx_anthro — urban anthropogenic heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)         // ELM: veg_ef%eflx_gnet — urban net ground heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_heat_from_ac) // ELM: veg_ef%eflx_heat_from_ac — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_wasteheat)    // ELM: veg_ef%eflx_wasteheat — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_traffic)      // ELM: veg_ef%eflx_traffic — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd)      // ELM: veg_ef%eflx_lh_grnd — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)       // ELM: energyflux_vars%eflx_lh_tot_patch — [W/m²] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot_r)     // ELM: veg_ef%eflx_lh_tot_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot_u)     // ELM: veg_ef%eflx_lh_tot_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vege)      // ELM: veg_ef%eflx_lh_vege — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vegt)      // ELM: veg_ef%eflx_lh_vegt — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net)    // ELM: veg_ef%eflx_lwrad_net — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net_r)  // ELM: veg_ef%eflx_lwrad_net_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net_u)  // ELM: veg_ef%eflx_lwrad_net_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out)    // ELM: veg_ef%eflx_lwrad_out — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out_r)  // ELM: veg_ef%eflx_lwrad_out_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out_u)  // ELM: veg_ef%eflx_lwrad_out_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)     // ELM: energyflux_vars%eflx_sh_grnd_patch — ground SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_h2osfc)   // ELM: energyflux_vars%eflx_sh_h2osfc_patch — h2osfc SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_snow)     // ELM: energyflux_vars%eflx_sh_snow_patch — snow SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_soil)     // ELM: energyflux_vars%eflx_sh_soil_patch — soil SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)       // ELM: energyflux_vars%eflx_sh_tot_patch — [W/m²] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_r)     // ELM: veg_ef%eflx_sh_tot_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_u)     // ELM: veg_ef%eflx_sh_tot_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_veg)       // ELM: energyflux_vars%eflx_sh_veg_patch — [W/m²] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd)    // ELM: veg_ef%eflx_soil_grnd — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_r)  // ELM: veg_ef%eflx_soil_grnd_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_u)  // ELM: veg_ef%eflx_soil_grnd_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, errlon) // ELM: veg_ef%errlon
  DECLARE_DEVICE_VIEW(1DReal, errseb) // ELM: veg_ef%errseb
  DECLARE_DEVICE_VIEW(1DReal, errsoi_patch)      // ELM: energyflux_vars%errsoi_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, errsol) // ELM: veg_ef%errsol
  DECLARE_DEVICE_VIEW(1DReal, fsa)          // ELM: solarabs_vars%fsa_patch — total absorbed [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsa_u)             // ELM: solarabs_vars%fsa_u_patch — urban absorbed solar [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr)          // ELM: solarabs_vars%fsr_patch — reflected [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)    // ELM: solarabs_vars%fsr_nir_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)    // ELM: solarabs_vars%fsr_nir_i_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_d)    // ELM: surfrad_vars%fsr_vis_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_i)    // ELM: surfrad_vars%fsr_vis_i_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, netrad) // ELM: veg_ef%netrad
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m)           // ELM: waterstate_vars%q_ref2m_patch — 2-m spec humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, ram1)              // ELM: frictionvel_vars%ram1_patch — aero resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m)          // ELM: waterstate_vars%rh_ref2m_patch — 2-m RH [%]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m_u)        // ELM: veg_ws%rh_ref2m_u — urban 2 m relative humidity [%]
  DECLARE_DEVICE_VIEW(1DReal, sabg)         // ELM: solarabs_vars%sabg_patch — absorbed by ground [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk) // ELM: solarabs_vars%sabg_chk_patch
  DECLARE_DEVICE_VIEW(1DReal, sabg_snow)    // ELM: solarabs_vars%sabg_snow_patch — absorbed by snow [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg_soil)    // ELM: solarabs_vars%sabg_soil_patch — absorbed by soil [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabv)         // ELM: solarabs_vars%sabv_patch — absorbed by veg [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)           // ELM: temperature_vars%t_ref2m_patch — 2-m air temp [K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_u)         // ELM: veg_es%t_ref2m_u — urban 2 m air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, t_veg)             // ELM: veg_es%t_veg — leaf temperature [K] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, taux)              // ELM: energyflux_vars%taux_patch — zonal wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, tauy)              // ELM: energyflux_vars%tauy_patch — merid. wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, thm)               // ELM: temperature_vars%thm_patch — intermediate pot. temp [K]

  UrbanSurfaceEnergyData() = default;

  explicit UrbanSurfaceEnergyData(int n) {
    const int nBands = NUMRAD;
    ALLOCATE_DEVICE_VIEW(t_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_h2osfc_bef, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(emg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(htvp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(z0mg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(z0hg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(z0qg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(zii, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(thv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qg_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qg_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qg_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dqgdT, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_ssbef, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_soisno, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz_p1, Array2DReal, n, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(z_p1, Array2DReal, n, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(zi_p1, Array2DReal, n, NLEVTOT_P1 + 1)
    ALLOCATE_DEVICE_VIEW(t_soisno_p1, Array2DReal, n, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(fact, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(hs_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hs_top_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hs_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dhsdT, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabg_lyr_col, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(eflx_bot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_building, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(thk_urban, Array2DReal, n, NLEVURB)
    ALLOCATE_DEVICE_VIEW(cv_urban, Array2DReal, n, NLEVURB)
    ALLOCATE_DEVICE_VIEW(xmf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_building_heat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_urban_ac, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_urban_heat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errsoi_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, n, nBands)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, n, nBands)
    ALLOCATE_DEVICE_VIEW(dz_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(c_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(xmf_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_h2osfc_to_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DReal, n, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_to_ice, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(albd, Array2DReal, n, nBands)
    ALLOCATE_DEVICE_VIEW(albi, Array2DReal, n, nBands)
    ALLOCATE_DEVICE_VIEW(cgrnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cgrndl, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(cgrnds, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dgnetdT, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dlrad, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(ulrad, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_anthro, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_gnet, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_heat_from_ac, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_wasteheat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_traffic, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vege, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vegt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_sh_veg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errlon, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errseb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errsoi_patch, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errsol, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsa, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsa_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsr_vis_d, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsr_vis_i, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(netrad, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(q_ref2m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(ram1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(rh_ref2m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(rh_ref2m_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabg_chk, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabg_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabg_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(sabv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_ref2m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_ref2m_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(t_veg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(taux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(tauy, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(thm, Array1DReal, n)
  }
};

/// The water state and budget of an urban surface that holds water: roof,
/// impervious road, pervious road (not the walls, which never do). Column
/// fields first, then the patch's water fluxes.
// ELMxx-only: ELM keeps these in col_ws/col_wf and veg_ws/veg_wf for every column type
struct UrbanSurfaceWaterData {

  DECLARE_DEVICE_VIEW(1DReal, h2osno_old)      // ELM: col_ws%h2osno_old — snow water at step start [mm]
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)          // ELM: col_ws%h2osfc — surface water [mm] (input)
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)     // ELM: col_ws%frac_h2osfc — surface water fraction
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc_act) // ELM: col_ws%frac_h2osfc_act — actual h2osfc fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, h2osfc_thresh)   // ELM: soilhydrology_vars%h2osfc_thresh_col — h2osfc threshold [mm]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)      // ELM: col_ws%h2osoi_liq — soil liquid water [kg/m²] (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)      // ELM: col_ws%h2osoi_ice — soil ice water [kg/m²] (n, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_p1)   // ELM: col_ws%h2osoi_liq — SoilTemperature liquid water [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_p1)   // ELM: col_ws%h2osoi_ice — SoilTemperature ice water [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)      // ELM: col_ws%h2osoi_vol — (n, NLEVGRND) volumetric water content
  DECLARE_DEVICE_VIEW(1DReal, begwb)           // ELM: col_ws%begwb — beginning-of-timestep water balance [mm]
  DECLARE_DEVICE_VIEW(1DReal, endwb)           // ELM: col_ws%endwb — end-of-timestep water balance [mm]
  DECLARE_DEVICE_VIEW(1DReal, errh2o)          // ELM: col_ws%errh2o — water conservation error [mm]
  DECLARE_DEVICE_VIEW(1DReal, dwb)             // ELM: col_wf%dwb — net change in water mass [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, wbal_inv)        // ELMxx-only: scratch: per-kernel water budget
  DECLARE_DEVICE_VIEW(1DReal, errh2osno)       // ELM: col_ws%errh2osno — snow mass conservation error [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_sources)    // ELM: col_wf%snow_sources — snow mass sources [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snow_sinks)      // ELM: col_wf%snow_sinks — snow mass sinks [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, h2ocan_col)      // ELM: col_ws%h2ocan — column canopy water [mm]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodc)     // ELM: col_wf%qflx_floodc — column flood flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_h2osfc) // ELM: col_wf%qflx_snow_h2osfc — snow→h2osfc flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd_col) // ELM: col_wf%qflx_prec_grnd — column ground precipitation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil_col) // ELM: col_wf%qflx_ev_soil — column soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc_col) // ELM: col_wf%qflx_ev_h2osfc — column h2osfc evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)       // ELM: col_wf%qflx_surf — surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl)       // ELM: col_wf%qflx_infl — infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_surf) // ELM: col_wf%qflx_h2osfc_surf — h2osfc surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_gross_infl_soil) // ELM: col_wf%qflx_gross_infl_soil — gross infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_gross_evap_soil) // ELM: col_wf%qflx_gross_evap_soil — gross evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg_col) // ELM: col_wf%qflx_tran_veg — column transpiration [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot_col) // ELM: col_wf%qflx_evap_tot — total evaporation (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice_col) // ELM: col_wf%qflx_snwcp_ice — snow capping ice (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq_col) // ELM: col_wf%qflx_snwcp_liq — snow capping liquid (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_irrig)      // ELM: col_wf%qflx_irrig — irrigation flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, f_surf_col)       // ELM: elm_varsur f_surf — surface flux factor
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_liq_depth_intg) // ELM: col_ws%h2osoi_liq_depth_intg — depth-integrated liquid [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_ice_depth_intg) // ELM: col_ws%h2osoi_ice_depth_intg — depth-integrated ice [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)      // ELM: col_wf%qflx_drain — drainage [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched) // ELM: col_wf%qflx_drain_perched — perched drainage [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rsub_sat)   // ELM: col_wf%qflx_rsub_sat — sub-surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn)    // ELM: col_wf%qflx_lnd2ocn — land-ocean flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)      // ELM: col_wf%qflx_qrgwl — groundwater recharge [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff)     // ELM: col_wf%qflx_runoff — total runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff_u)   // ELM: col_wf%qflx_runoff_u — urban runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff_r)   // ELM: col_wf%qflx_runoff_r — rural runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_frz) // ELM: col_wf%qflx_glcice_frz — glacier ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_irr_demand) // ELM: col_wf%qflx_irr_demand — irrigation demand [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, total_plant_stored_h2o) // ELM: col_ws%total_plant_stored_h2o — plant stored water [mm]
  DECLARE_DEVICE_VIEW(1DReal, fsat)            // ELM: soilhydrology_vars%fsat_col — saturated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, fcov)            // ELM: soilhydrology_vars%fcov_col — fractional impermeable area [-]
  // patch (one per surface: ELM's urban column has one patch, wtcol = 1)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)    // ELM: waterflux_vars%qflx_evap_soi_patch — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg)     // ELM: waterflux_vars%qflx_tran_veg_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)     // ELM: veg_wf%qflx_sub_snow — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)     // ELM: veg_wf%qflx_dew_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)     // ELM: veg_wf%qflx_dew_snow — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_snow)     // ELM: waterflux_vars%qflx_ev_snow_patch — snow evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil)     // ELM: waterflux_vars%qflx_ev_soil_patch — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc)   // ELM: waterflux_vars%qflx_ev_h2osfc_patch — h2osfc evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)    // ELM: veg_wf%qflx_evap_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)     // ELM: waterflux_vars%qflx_evap_tot_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_veg)     // ELM: waterflux_vars%qflx_evap_veg_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_can)     // ELM: veg_wf%qflx_evap_can — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)    // ELM: veg_wf%qflx_snwcp_ice — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)    // ELM: veg_wf%qflx_snwcp_liq — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)       // ELM: veg_wf%qflx_prec_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_intr)       // ELM: veg_wf%qflx_prec_intr — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd_patch) // ELM: veg_wf%qflx_rain_grnd — per-patch [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch) // ELM: veg_wf%qflx_snow_grnd — per-patch [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, h2ocan)           // ELM: veg_ws%h2ocan — canopy water [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, fwet)                  // ELM: waterstate_vars%fwet_patch — [0–1]
  DECLARE_DEVICE_VIEW(1DReal, fdry)                  // ELM: waterstate_vars%fdry_patch — [0–1]
  DECLARE_DEVICE_VIEW(2DReal, rootr_patch)       // ELM: soilstate_vars%rootr_patch — (n, NLEVGRND) [-]

  UrbanSurfaceWaterData() = default;

  explicit UrbanSurfaceWaterData(int n) {
    ALLOCATE_DEVICE_VIEW(h2osno_old, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc_act, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2osfc_thresh, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice, Array2DReal, n, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_p1, Array2DReal, n, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_p1, Array2DReal, n, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_vol, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(begwb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(endwb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errh2o, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(wbal_inv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(errh2osno, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(snow_sources, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(snow_sinks, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2ocan_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_floodc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snow_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_surf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_infl, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_surf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_gross_infl_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_gross_evap_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_irrig, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(f_surf_col, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_drain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_drain_perched, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_rsub_sat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_lnd2ocn, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_runoff, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_r, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_frz, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_irr_demand, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(total_plant_stored_h2o, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fsat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fcov, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_ev_snow, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_veg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_evap_can, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_prec_intr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd_patch, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(h2ocan, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fwet, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fdry, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(rootr_patch, Array2DReal, n, NLEVGRND)
  }
};

/// What only the roads need: the soil thermal properties below the
/// impervious layers, the pervious road's hydraulic properties, roots and
/// humidity factor, and its water table and aquifer. The impervious road
/// carries the hydraulic and water-table groups unused (§7.9).
// ELMxx-only: ELM keeps these in soilstate_vars/soilhydrology_vars for every column type
struct UrbanRoadSoilData {

  DECLARE_DEVICE_VIEW(2DReal, watsat)          // ELM: soilstate_vars%watsat_col — saturated vol water content (n, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, watsat_soi)      // ELM: soilstate_vars%watsat_col — hydrology soil-only porosity [-] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, bsw)             // ELM: soilstate_vars%bsw_col — Clapp-Hornberger "b" parameter (n, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, sucsat)          // ELM: soilstate_vars%sucsat_col — saturated matric potential [mm] (n, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, hksat)           // ELM: soilstate_vars%hksat_col — (n, NLEVGRND) sat hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, watfc)           // ELM: soilstate_vars%watfc_col — field capacity water content (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, tkmg)            // ELM: soilstate_vars%tkmg_col — (n, NLEVGRND) mineral thermal conductivity [W/m/K]
  DECLARE_DEVICE_VIEW(2DReal, tkdry)           // ELM: soilstate_vars%tkdry_col — (n, NLEVGRND) dry thermal conductivity
  DECLARE_DEVICE_VIEW(2DReal, tksatu)          // ELM: soilstate_vars%tksatu_col — (n, NLEVGRND) saturated thermal conductivity
  DECLARE_DEVICE_VIEW(2DReal, csol)            // ELM: soilstate_vars%csol_col — (n, NLEVGRND) heat capacity of solids [J/m³/K]
  DECLARE_DEVICE_VIEW(2DReal, watdry)           // ELM: soilstate_vars%watdry_col — (n, NLEVGRND) water content at wilting [v/v]
  DECLARE_DEVICE_VIEW(2DReal, watopt)           // ELM: soilstate_vars%watopt_col — (n, NLEVGRND) optimal water content [v/v]
  DECLARE_DEVICE_VIEW(1DReal, smpmin)          // ELM: soilstate_vars%smpmin_col — minimum allowed matric potential [mm]
  DECLARE_DEVICE_VIEW(1DReal, hkdepth)         // ELM: soilhydrology_vars%hkdepth_col — drainage decay depth [m]
  DECLARE_DEVICE_VIEW(1DReal, wtfact)          // ELM: soilstate_vars%wtfact_col — max saturated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, topo_slope)      // ELM: col_pp%topo_slope — topographic slope [degrees]
  DECLARE_DEVICE_VIEW(2DReal, eff_porosity)    // ELM: soilstate_vars%eff_porosity_col — (n, NLEVGRND) effective porosity [-]
  DECLARE_DEVICE_VIEW(2DReal, icefrac)         // ELM: soilhydrology_vars%icefrac_col — (n, NLEVGRND) ice fraction [-]
  DECLARE_DEVICE_VIEW(2DReal, fracice)         // ELM: soilhydrology_vars%fracice_col — (n, NLEVGRND) frac impermeability [-]
  DECLARE_DEVICE_VIEW(2DReal, rootfr_road_perv) // ELM: soilstate_vars%rootfr_road_perv_col — (n, NLEVGRND) pervious-road root fraction
  DECLARE_DEVICE_VIEW(2DReal, rootr_road_perv)  // ELM: soilstate_vars%rootr_road_perv_col — (n, NLEVGRND) effective pervious-road root fraction
  DECLARE_DEVICE_VIEW(1DReal, soilalpha_u)      // ELM: soilstate_vars%soilalpha_u_col — pervious-road humidity factor [-]
  DECLARE_DEVICE_VIEW(1DReal, wa)              // ELM: soilhydrology_vars%wa_col — aquifer water [mm]
  DECLARE_DEVICE_VIEW(1DReal, zwt)             // ELM: soilhydrology_vars%zwt_col — water table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, zwt_perched)     // ELM: soilhydrology_vars%zwt_perched_col — perched water table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, frost_table)     // ELM: soilhydrology_vars%frost_table_col — frost table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, qcharge)         // ELM: soilhydrology_vars%qcharge_col — aquifer recharge [mm/s]
  DECLARE_DEVICE_VIEW(1DI4,   jwt)             // ELM: SoilHydrologyMod local jwt — layer holding the water table
  DECLARE_DEVICE_VIEW(2DReal, hk)              // ELM: soilwater_zengdecker2009 local hk — hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, smp)             // ELM: soilwater_zengdecker2009 local smp — matric potential [mm]
  DECLARE_DEVICE_VIEW(2DReal, sw_amx) // ELM: soilwater_zengdecker2009 local amx
  DECLARE_DEVICE_VIEW(2DReal, sw_bmx) // ELM: soilwater_zengdecker2009 local bmx
  DECLARE_DEVICE_VIEW(2DReal, sw_cmx) // ELM: soilwater_zengdecker2009 local cmx
  DECLARE_DEVICE_VIEW(2DReal, sw_rmx) // ELM: soilwater_zengdecker2009 local rmx
  DECLARE_DEVICE_VIEW(2DReal, sw_dwat) // ELM: soilwater_zengdecker2009 local dwat
  DECLARE_DEVICE_VIEW(1DReal, qflx_deficit)    // ELM: col_wf%qflx_deficit — deficit to zero the column [mm]
  DECLARE_DEVICE_VIEW(2DReal, qflx_rootsoi)    // ELM: col_wf%qflx_rootsoi — (n, NLEVGRND) root water exchange [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, rootr_col)       // ELM: soilstate_vars%rootr_col — (n, NLEVGRND) column root fraction

  UrbanRoadSoilData() = default;

  explicit UrbanRoadSoilData(int n) {
    ALLOCATE_DEVICE_VIEW(watsat, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watsat_soi, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(bsw, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sucsat, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(hksat, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watfc, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkmg, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkdry, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tksatu, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(csol, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watdry, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watopt, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(smpmin, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hkdepth, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(wtfact, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(topo_slope, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(eff_porosity, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(icefrac, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(fracice, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootfr_road_perv, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootr_road_perv, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(soilalpha_u, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(wa, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(zwt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(zwt_perched, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frost_table, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qcharge, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_INT(jwt, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW(hk, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(smp, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_amx, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_bmx, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_cmx, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_rmx, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_dwat, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(qflx_deficit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(qflx_rootsoi, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootr_col, Array2DReal, n, NLEVGRND)
    Kokkos::deep_copy(hkdepth, 0.4); // = 1/2.5, ELM's fdrain default
  }
};

/// Roof, impervious road, pervious road: a surface that holds snow and water.
/// The layer count is the surface's: NLEVURB building-material layers on the
/// roof, the NLEVGRND soil grid on the roads (ELM initVerticalMod).
// ELMxx-only: one ELM urban column (itype 71, 74, 75) and its patch
struct UrbanSurfaceData {
  UrbanSurfaceRadData    rad;       // radiation and flux fields of the landunit kernels
  ThermalLayerData       thermal;   // layer temperatures and geometry
  SnowSoilColumnData     snowsoil;  // snow, layer water, the water fluxes on them
  UrbanSurfaceEnergyData energy;    // surface energy balance, heat-solve layouts, patch fluxes
  UrbanSurfaceWaterData  water;     // water state and budget

  UrbanSurfaceData() = default;

  UrbanSurfaceData(int numLandunits, int nlev)
      : rad(numLandunits), thermal(numLandunits, nlev),
        snowsoil(numLandunits, nlev), energy(numLandunits),
        water(numLandunits) {}
};

/// Sunlit and shaded wall: no snow, no water. NLEVURB layers today; the
/// layer count is the wall record's own, so a wall with more layers (and its
/// own heat solve, called per wall surface) needs no other surface to change.
// ELMxx-only: one ELM urban column (itype 72, 73) and its patch
struct UrbanWallData {
  UrbanSurfaceRadData    rad;       // radiation and flux fields of the landunit kernels
  ThermalLayerData       thermal;   // layer temperatures and geometry
  UrbanSurfaceEnergyData energy;    // surface energy balance, heat-solve layouts, patch fluxes

  UrbanWallData() = default;

  UrbanWallData(int numLandunits, int nlev)
      : rad(numLandunits), thermal(numLandunits, nlev), energy(numLandunits) {}
};

/// Urban landunit-level data for the UrbanRadiation kernel.
///
/// All arrays use the leading dimension 0:numLandunits (dense, no filter
/// indirection), following URBANxx's per-surface-type memory architecture.
/// The five urban surface types (roof, sunlit wall, shaded wall, impervious
/// road, pervious road) each have their own `UrbanSurfaceRadData`, avoiding
/// the Fortran column-type dispatch pattern entirely.
///
/// Phase 2 fields cover UrbanRadiation inputs and outputs only.
/// Later phases (UrbanFluxes, SoilTemperature) will extend the surface
/// structs or add additional fields.
///
/// Fortran cross-reference (UrbanRadiationMod.F90):
///   ELMxx field          → Fortran variable
///   canyonHWR              lun_pp%canyon_hwr
///   wtRoadPerv             lun_pp%wtroad_perv
///   forcLwDown             top_af%forc_lwrad (at landunit level)
///   forcSolad              top_af%forc_solad (at landunit level)
///   forcSolai              top_af%forc_solai (at landunit level)
///   fracSnoRoof            col_ws%frac_sno (roof column)
///   fracSnoImproad         col_ws%frac_sno (improad column)
///   fracSnoPerroad         col_ws%frac_sno (perroad column)
struct UrbanData {

  int numLandunits;

  // ── Canyon geometry ────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, canyonHWR)    // ELM: lun_pp%canyon_hwr — height-to-width ratio (L)
  DECLARE_DEVICE_VIEW(1DReal, wtRoadPerv)   // ELM: lun_pp%wtroad_perv — fraction of road that is pervious (L)

  // ── View factors ───────────────────────────────────────────────────

  UrbanViewFactors viewFactors; // ELM: vf_sr, vf_sw, vf_wr, vf_rw, vf_ww

  // ── Atmospheric forcing (per landunit) ─────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, forcLwDown)   // ELM: top_af%lwrad (UrbanRadiation forc_lwrad) — downwelling longwave [W/m²] (L)
  DECLARE_DEVICE_VIEW(2DReal, forcSolad)    // ELM: top_af%solad (UrbanRadiation forc_solad) — direct beam [W/m²] (L, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, forcSolai)    // ELM: top_af%solai (UrbanRadiation forc_solai) — diffuse [W/m²] (L, NUMRAD)

  // ── Per-surface radiation data (5 surface types) ───────────────────

  // One record per surface: ELM's five urban columns (and their patches),
  // indexed by landunit k. Plan B, docs/data_structures.md §7.
  UrbanSurfaceData roof;           // ELM: _roof suffix of the per-surface variables; column itype 71
  UrbanWallData    sunlitWall;     // ELM: _sunwall suffix of the per-surface variables; itype 72
  UrbanWallData    shadedWall;     // ELM: _shadewall suffix of the per-surface variables; itype 73
  UrbanSurfaceData imperviousRoad; // ELM: _improad suffix of the per-surface variables; itype 74
  UrbanSurfaceData perviousRoad;   // ELM: _perroad suffix of the per-surface variables; itype 75
  UrbanRoadSoilData imperviousRoadSoil; // road-only soil fields of the impervious road
  UrbanRoadSoilData perviousRoadSoil;   // road-only soil fields of the pervious road

  // ── Snow fraction (needed for emissivity blending) ─────────────────
  // em_effective = em_base * (1 - frac_sno) + SNOEM * frac_sno
  // Walls have no snow cover in ELM.

  DECLARE_DEVICE_VIEW(1DReal, fracSnoRoof)     // ELM: col_ws%frac_sno — for roof (L)
  DECLARE_DEVICE_VIEW(1DReal, fracSnoImproad)  // ELM: col_ws%frac_sno — for impervious road (L)
  DECLARE_DEVICE_VIEW(1DReal, fracSnoPerroad)  // ELM: col_ws%frac_sno — for pervious road (L)

  // ── UrbanAlbedo inputs ─────────────────────────────────────────────
  // Snow mass switches the urban snow albedo on (ELM: SnowAlbedo).

  DECLARE_DEVICE_VIEW(1DReal, h2osnoRoof)      // ELM: col_ws%h2osno — for roof (L) [mm]
  DECLARE_DEVICE_VIEW(1DReal, h2osnoImproad)   // ELM: col_ws%h2osno — for impervious road (L) [mm]
  DECLARE_DEVICE_VIEW(1DReal, h2osnoPerroad)   // ELM: col_ws%h2osno — for pervious road (L) [mm]
  DECLARE_DEVICE_VIEW(1DReal, coszen)          // ELM: UrbanAlbedo local coszen(l) = surfalb_vars%coszen_col(coli(l)), next-step cosine of the solar zenith angle (L)

  // ── Atmospheric forcing for fluxes (per landunit) ──────────────────

  DECLARE_DEVICE_VIEW(1DReal, forcT)     // ELM: top_as%tbot (UrbanFluxes forc_t) — air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forcTh)    // ELM: top_as%thbot (UrbanFluxes forc_th) — potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forcQ)     // ELM: top_as%qbot (UrbanFluxes forc_q) — specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forcPbot)  // ELM: top_as%pbot (UrbanFluxes forc_pbot) — surface pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forcRho)   // ELM: top_as%rhobot (UrbanFluxes forc_rho) — air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, forcU)     // ELM: top_as%ubot (UrbanFluxes forc_u) — zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forcV)     // ELM: top_as%vbot (UrbanFluxes forc_v) — meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forcHgtU)  // ELM: frictionvel_vars%forc_hgt_u_patch (UrbanFluxes forc_hgt_u) — wind measurement height [m]
  DECLARE_DEVICE_VIEW(1DReal, forcHgtT)  // ELM: frictionvel_vars%forc_hgt_t_patch (UrbanFluxes forc_hgt_t) — temperature measurement height [m]
  DECLARE_DEVICE_VIEW(1DReal, forcRain)  // ELM: top_af%rain, the cell's — rain rate [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forcSnow)  // ELM: top_af%snow, the cell's — snow rate [mm/s]

  // ── Urban geometry for fluxes ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, z0Town)          // ELM: lun_pp%z_0_town — roughness length [m]
  DECLARE_DEVICE_VIEW(1DReal, zDTown)          // ELM: lun_pp%z_d_town — displacement height [m]
  DECLARE_DEVICE_VIEW(1DReal, htRoof)          // ELM: lun_pp%ht_roof — roof height [m]
  DECLARE_DEVICE_VIEW(1DReal, wtRoof)          // ELM: lun_pp%wtlunit_roof — roof area fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, windHgtCanyon)   // ELM: urbanparams_vars%wind_hgt_canyon — canyon wind measurement height [m]
  DECLARE_DEVICE_VIEW(1DReal, thickRoof)       // ELM: urbanparams_vars%thick_roof — total roof thickness [m]
  DECLARE_DEVICE_VIEW(1DReal, thickWall)       // ELM: urbanparams_vars%thick_wall — total wall thickness [m]
  DECLARE_DEVICE_VIEW(1DI4,   nlevImproad)     // ELM: urbanparams_vars%nlev_improad — impervious road layers with tk/cv_improad [-]

  // ── Building and anthropogenic heat parameters ─────────────────────

  DECLARE_DEVICE_VIEW(1DReal, tBuildingMin)      // ELM: urbanparams_vars%t_building_min — heating set point [K]
  DECLARE_DEVICE_VIEW(1DReal, tBuildingMax)      // ELM: urbanparams_vars%t_building_max — air-conditioning set point [K]
  DECLARE_DEVICE_VIEW(1DReal, eflxTrafficFactor) // ELM: urbanparams_vars%eflx_traffic_factor — 0 unless urban_traffic [-]

  // ── Per-surface wet fractions ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, fwetRoof)        // ELM: UrbanFluxes local fwet_roof — fraction wet for roof [-]
  DECLARE_DEVICE_VIEW(1DReal, fwetImproad)     // ELM: UrbanFluxes local fwet_road_imperv — fraction wet for impervious road [-]
  DECLARE_DEVICE_VIEW(1DReal, soilalphaUPerroad) // ELM: soilstate_vars%soilalpha_u_col, pervious road — 0 when the soil column holds no liquid water [-]

  // ── Canyon air state (in/out) ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, taf)    // ELM: lun_es%taf — canyon air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, qaf)    // ELM: lun_ws%qaf — canyon air specific humidity [kg/kg]

  // ── Landunit-level flux outputs ────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, ustarUrban)  // ELM: UrbanFluxes local ustar — friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, ramu)        // ELM: UrbanFluxes local ramu — aerodynamic resistance for momentum [s/m]

  // ── Coupled path (Stage 6.7): maps, flags and landunit state ──────
  DECLARE_DEVICE_VIEW(1DI4,   urbpoi)      // ELM: lun_pp%urbpoi — 1 on every urban landunit (SoilFluxes indexes it by patch_landunit)
  DECLARE_DEVICE_VIEW(1DI4,   active)      // ELM: lun_pp%active — 0 on a 0%-weight density type: no physics runs there
  DECLARE_DEVICE_VIEW(1DI4,   natcol)      // ELMxx-only: packed natural column of the same cell (forcing source)
  DECLARE_DEVICE_VIEW(1DI4,   gridcell)    // ELM: lun_pp%gridcell — rank-local cell, 0-based
  DECLARE_DEVICE_VIEW(1DI4,   itype)       // ELM: lun_pp%itype — urban density class (TBD/HD/MD)
  DECLARE_DEVICE_VIEW(1DI4,   nlevbed)     // ELM: col_pp%nlevbed — layers to bedrock, every urban column
  DECLARE_DEVICE_VIEW(1DReal, tBuilding)   // ELM: lun_es%t_building — internal building temperature [K]
  DECLARE_DEVICE_VIEW(1DI4,   coolOn)      // ELM: SoilTemperature local cool_on
  DECLARE_DEVICE_VIEW(1DI4,   heatOn)      // ELM: SoilTemperature local heat_on
  DECLARE_DEVICE_VIEW(1DReal, eflxWasteheat)   // ELM: lun_ef%eflx_wasteheat — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflxHeatFromAc)  // ELM: lun_ef%eflx_heat_from_ac — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflxTraffic)     // ELM: lun_ef%eflx_traffic — [W/m²]

  // ── Constructor ────────────────────────────────────────────────────

  UrbanData() : numLandunits(0) {}

  explicit UrbanData(int nLandunits)
      : numLandunits(nLandunits),
        viewFactors(nLandunits),
        roof(nLandunits, NLEVURB),
        sunlitWall(nLandunits, NLEVURB),
        shadedWall(nLandunits, NLEVURB),
        imperviousRoad(nLandunits, NLEVGRND),
        perviousRoad(nLandunits, NLEVGRND),
        imperviousRoadSoil(nLandunits),
        perviousRoadSoil(nLandunits) {

    const int nBands = NUMRAD;  // VIS, NIR

    // Canyon geometry
    ALLOCATE_DEVICE_VIEW(canyonHWR,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(wtRoadPerv, Array1DReal, nLandunits)

    // Atmospheric forcing
    ALLOCATE_DEVICE_VIEW(forcLwDown, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcSolad,  Array2DReal, nLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(forcSolai,  Array2DReal, nLandunits, nBands)

    // Snow fractions
    ALLOCATE_DEVICE_VIEW(fracSnoRoof,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fracSnoImproad, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fracSnoPerroad, Array1DReal, nLandunits)

    // UrbanAlbedo inputs
    ALLOCATE_DEVICE_VIEW(h2osnoRoof,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(h2osnoImproad, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(h2osnoPerroad, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(coszen,        Array1DReal, nLandunits)

    // Atmospheric forcing for fluxes
    ALLOCATE_DEVICE_VIEW(forcT,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcTh,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcQ,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcPbot,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcRho,   Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcU,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcV,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcHgtU,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcHgtT,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcRain,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcSnow,  Array1DReal, nLandunits)

    // Urban geometry for fluxes
    ALLOCATE_DEVICE_VIEW(z0Town,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(zDTown,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(htRoof,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(wtRoof,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(windHgtCanyon, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(thickRoof,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(thickWall,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(nlevImproad,   Array1DI4,   nLandunits)

    // Building and anthropogenic heat
    ALLOCATE_DEVICE_VIEW(tBuildingMin,      Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(tBuildingMax,      Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(eflxTrafficFactor, Array1DReal, nLandunits)

    // Wet fractions
    ALLOCATE_DEVICE_VIEW(fwetRoof,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fwetImproad, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(soilalphaUPerroad, Array1DReal, nLandunits)

    // Canyon air state
    ALLOCATE_DEVICE_VIEW(taf, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(qaf, Array1DReal, nLandunits)

    // Flux outputs
    ALLOCATE_DEVICE_VIEW(ustarUrban, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(ramu,       Array1DReal, nLandunits)

    // Coupled path
    ALLOCATE_DEVICE_VIEW(urbpoi,       Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(active,       Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(natcol,       Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(gridcell,     Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW_INT(itype,    Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW_INT(nlevbed,  Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(tBuilding,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(coolOn,       Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(heatOn,       Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(eflxWasteheat,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(eflxHeatFromAc, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(eflxTraffic,    Array1DReal, nLandunits)
    // Every landunit is urban and, until the driver says otherwise, active:
    // the replay tests never set these.
    Kokkos::deep_copy(urbpoi, 1);
    Kokkos::deep_copy(active, 1);
  }
};

} // namespace ELMXX

#endif // ELMXX_URBAN_DATA_H
