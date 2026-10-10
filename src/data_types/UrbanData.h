#ifndef ELMXX_URBAN_DATA_H
#define ELMXX_URBAN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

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

  UrbanSurfaceRadData roof; // ELM: _roof suffix of the per-surface variables
  UrbanSurfaceRadData sunlitWall; // ELM: _sunwall suffix of the per-surface variables
  UrbanSurfaceRadData shadedWall; // ELM: _shadewall suffix of the per-surface variables
  UrbanSurfaceRadData imperviousRoad; // ELM: _improad suffix of the per-surface variables
  UrbanSurfaceRadData perviousRoad; // ELM: _perroad suffix of the per-surface variables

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
  // Packed urban landunit k owns urbanCol columns 5k..5k+4 (roof, sunlit
  // wall, shaded wall, impervious road, pervious road), one urbanPatch patch
  // each (p = c); colRoof..colPerroad are that map, explicit.
  DECLARE_DEVICE_VIEW(1DI4,   urbpoi)      // ELM: lun_pp%urbpoi — 1 on every urban landunit (SoilFluxes indexes it by patch_landunit)
  DECLARE_DEVICE_VIEW(1DI4,   active)      // ELM: lun_pp%active — 0 on a 0%-weight density type: no physics runs there
  DECLARE_DEVICE_VIEW(1DI4,   natcol)      // ELMxx-only: packed natural column of the same cell (forcing source)
  DECLARE_DEVICE_VIEW(1DI4,   gridcell)    // ELM: lun_pp%gridcell — rank-local cell, 0-based
  DECLARE_DEVICE_VIEW(1DI4,   colRoof)     // ELMxx-only: urbanCol column of the roof
  DECLARE_DEVICE_VIEW(1DI4,   colSunwall)  // ELMxx-only: urbanCol column of the sunlit wall
  DECLARE_DEVICE_VIEW(1DI4,   colShadewall)// ELMxx-only: urbanCol column of the shaded wall
  DECLARE_DEVICE_VIEW(1DI4,   colImproad)  // ELMxx-only: urbanCol column of the impervious road
  DECLARE_DEVICE_VIEW(1DI4,   colPerroad)  // ELMxx-only: urbanCol column of the pervious road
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
        roof(nLandunits),
        sunlitWall(nLandunits),
        shadedWall(nLandunits),
        imperviousRoad(nLandunits),
        perviousRoad(nLandunits) {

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
    ALLOCATE_DEVICE_VIEW(colRoof,      Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(colSunwall,   Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(colShadewall, Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(colImproad,   Array1DI4,   nLandunits)
    ALLOCATE_DEVICE_VIEW(colPerroad,   Array1DI4,   nLandunits)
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
