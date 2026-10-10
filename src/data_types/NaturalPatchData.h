#ifndef ELMXX_NATURAL_PATCH_DATA_H
#define ELMXX_NATURAL_PATCH_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace ELMXX {

/// Patch-level Kokkos::View storage for natural-vegetation patches.
///
/// All arrays are indexed 0:numPatches (dense, no filter indirection).
/// 1-D arrays have shape (P,); 2-D arrays have shape (P, numBands) or
/// (P, numSnowLayers).  Views are allocated and zero-initialized in the
/// constructor.
///
/// Phase 1 fields cover SurfaceRadiation inputs and outputs.
/// Additional fields will be added as later physics modules are ported.
///
/// Fortran cross-reference (ELM SurfaceRadiationMod.F90):
///   ELMxx field        → Fortran access              → Declared in
///   patch_column         veg_pp%column                  VegetationType.F90
///   forc_solad           top_af%solad                   TopounitDataType.F90
///   forc_solai           top_af%solai                   TopounitDataType.F90
///   albd                 surfalb_vars%albd_patch         SurfaceAlbedoType.F90
///   albi                 surfalb_vars%albi_patch         SurfaceAlbedoType.F90
///   fabd                 surfalb_vars%fabd_patch         SurfaceAlbedoType.F90
///   fabi                 surfalb_vars%fabi_patch         SurfaceAlbedoType.F90
///   ftdd                 surfalb_vars%ftdd_patch         SurfaceAlbedoType.F90
///   ftid                 surfalb_vars%ftid_patch         SurfaceAlbedoType.F90
///   ftii                 surfalb_vars%ftii_patch         SurfaceAlbedoType.F90
///   elai                 canopystate_vars%elai_patch     CanopyStateType.F90
///   fsun                 canopystate_vars%fsun_patch     CanopyStateType.F90
///   fsa                  solarabs_vars%fsa_patch         SolarAbsorbedType.F90
///   fsr                  solarabs_vars%fsr_patch         SolarAbsorbedType.F90
///   sabv                 solarabs_vars%sabv_patch        SolarAbsorbedType.F90
///   sabg                 solarabs_vars%sabg_patch        SolarAbsorbedType.F90
///   sabg_soil            solarabs_vars%sabg_soil_patch   SolarAbsorbedType.F90
///   sabg_snow            solarabs_vars%sabg_snow_patch   SolarAbsorbedType.F90
///   sabg_pen             solarabs_vars%sabg_pen_patch    SolarAbsorbedType.F90
///   fsa_r                solarabs_vars%fsa_r_patch       SolarAbsorbedType.F90
///   sabg_lyr             solarabs_vars%sabg_lyr_patch    SolarAbsorbedType.F90
///   parveg               local variable (→ parveg_ln)   SurfaceRadiationMod.F90
///   fsr_vis_d            surfrad_vars%fsr_vis_d_patch    SurfaceRadiationMod.F90
///   fsr_nir_d            solarabs_vars%fsr_nir_d_patch   SolarAbsorbedType.F90
///   fsds_vis_d           surfrad_vars%fsds_vis_d_patch   SurfaceRadiationMod.F90
///   fsds_nir_d           solarabs_vars%fsds_nir_d_patch  SolarAbsorbedType.F90
///   (similarly for _vis_i, _nir_i variants)
struct NaturalPatchData {

  // ── Subgrid topology ─────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DI4, patch_column)   // ELM: veg_pp%column — patch → column (0-based)

  // ── SurfaceRadiation inputs ──────────────────────────────────────────

  // Atmospheric forcing (2 bands: VIS, NIR)  [topounit_atmospheric_flux]
  // ── Root water stress (SoilMoistStressMod) ──────────────────────────
  // rootfr is static after init; smpsc/smpso are per-PFT closure and opening
  // thresholds, resolved per patch on the Fortran side so the device needs no
  // PFT-indexed table.
  DECLARE_DEVICE_VIEW(2DReal, rootfr)       // ELM: soilstate_vars%rootfr_patch — (P, NLEVGRND) root fraction
  // Leaf/stem optics, per patch (resolved from the PFT).
  DECLARE_DEVICE_VIEW(2DReal, rhol)         // ELM: veg_vp%rhol — (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, rhos) // ELM: veg_vp%rhos
  DECLARE_DEVICE_VIEW(2DReal, taul) // ELM: veg_vp%taul
  DECLARE_DEVICE_VIEW(2DReal, taus) // ELM: veg_vp%taus
  DECLARE_DEVICE_VIEW(1DReal, xl) // ELM: veg_vp%xl
  // Photosynthesis forcing statics: gridcell latitude and maximum daylength,
  // resolved per patch. Static after init.
  DECLARE_DEVICE_VIEW(1DReal, lat_rad) // ELM: grc_pp%lat
  DECLARE_DEVICE_VIEW(1DReal, max_dayl) // ELM: grc_pp%max_dayl

  // ── Satellite phenology, monthly boundary data ──────────────────────
  // Pushed ONCE from the surface dataset, resolved per patch. The device
  // interpolates in time, so only the calendar scalars cross per step.
  // A patch that phenology skips (bare ground, zero weight, non-soil) is
  // marked with phen_active = 0 rather than being special-cased on the host.
  DECLARE_DEVICE_VIEW(2DReal, monthly_lai)        // ELMxx-only: all 12 months of SatellitePhenologyMod mlai (ELM holds two); (P, 12)
  DECLARE_DEVICE_VIEW(2DReal, monthly_sai) // ELMxx-only: all 12 months of SatellitePhenologyMod msai
  DECLARE_DEVICE_VIEW(2DReal, monthly_htop) // ELMxx-only: all 12 months of SatellitePhenologyMod mhvt
  DECLARE_DEVICE_VIEW(2DReal, monthly_hbot) // ELMxx-only: all 12 months of SatellitePhenologyMod mhvb
  DECLARE_DEVICE_VIEW(1DI4,   phen_active) // ELMxx-only: 
  DECLARE_DEVICE_VIEW(1DReal, smpsc)        // ELM: veg_vp%smpsc — pftcon smpsc [mm], per patch
  DECLARE_DEVICE_VIEW(1DReal, smpso)        // ELM: veg_vp%smpso — pftcon smpso [mm], per patch

  DECLARE_DEVICE_VIEW(2DReal, forc_solad)   // ELM: top_af%solad — direct beam [W/m²]
  DECLARE_DEVICE_VIEW(2DReal, forc_solai)   // ELM: top_af%solai — diffuse [W/m²]

  // Surface / canopy albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albd)         // ELM: surfalb_vars%albd_patch — direct
  DECLARE_DEVICE_VIEW(2DReal, albi)         // ELM: surfalb_vars%albi_patch — diffuse
  DECLARE_DEVICE_VIEW(2DReal, fabd)         // ELM: surfalb_vars%fabd_patch — canopy absorbed, direct
  DECLARE_DEVICE_VIEW(2DReal, fabi)         // ELM: surfalb_vars%fabi_patch — canopy absorbed, diffuse

  // Below-canopy transmission (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, ftdd)         // ELM: surfalb_vars%ftdd_patch — direct/direct
  DECLARE_DEVICE_VIEW(2DReal, ftid)         // ELM: surfalb_vars%ftid_patch — diffuse/direct
  DECLARE_DEVICE_VIEW(2DReal, ftii)         // ELM: surfalb_vars%ftii_patch — diffuse/diffuse

  // Canopy state  [canopystate_type]
  DECLARE_DEVICE_VIEW(1DReal, elai)         // ELM: canopystate_vars%elai_patch — effective LAI

  // ── CanopyHydrology inputs ───────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, esai)             // ELM: canopystate_vars%esai_patch — effective SAI
  DECLARE_DEVICE_VIEW(1DReal, dewmx)            // ELM: canopystate_vars%dewmx_patch — max dew [mm/m²]
  DECLARE_DEVICE_VIEW(1DI4,   frac_veg_nosno)   // ELM: canopystate_vars%frac_veg_nosno_patch — veg flag
  DECLARE_DEVICE_VIEW(1DReal, h2ocan)           // ELM: veg_ws%h2ocan — canopy water [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)        // ELM: top_af%rain — rain rate [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)        // ELM: top_af%snow — snow rate [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_t)           // ELM: top_as%tbot — atm temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, wtcol)            // ELM: veg_pp%wtcol — patch weight in column [0–1]
  DECLARE_DEVICE_VIEW(1DI4,   patch_itype)      // ELM: veg_pp%itype — PFT type index

  // ── CanopyHydrology outputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_intr)       // ELM: veg_wf%qflx_prec_intr — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)       // ELM: veg_wf%qflx_prec_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd_patch) // ELM: veg_wf%qflx_rain_grnd — per-patch [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch) // ELM: veg_wf%qflx_snow_grnd — per-patch [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, fwet)                  // ELM: waterstate_vars%fwet_patch — [0–1]
  DECLARE_DEVICE_VIEW(1DReal, fdry)                  // ELM: waterstate_vars%fdry_patch — [0–1]

  // ── CanopySunShadeFractions inputs ───────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, tlai_z)               // ELM: surfalb_vars%tlai_z_patch(:,1) — LAI per layer
  DECLARE_DEVICE_VIEW(1DReal, fsun_z)               // ELM: surfalb_vars%fsun_z_patch(:,1) — sunlit frac per layer
  DECLARE_DEVICE_VIEW(1DReal, fabd_sun_z)           // ELM: surfalb_vars%fabd_sun_z_patch(:,1) — sunlit direct PAR frac
  DECLARE_DEVICE_VIEW(1DReal, fabd_sha_z)           // ELM: surfalb_vars%fabd_sha_z_patch(:,1) — shaded direct PAR frac
  DECLARE_DEVICE_VIEW(1DReal, fabi_sun_z)           // ELM: surfalb_vars%fabi_sun_z_patch(:,1) — sunlit diffuse PAR frac
  DECLARE_DEVICE_VIEW(1DReal, fabi_sha_z)           // ELM: surfalb_vars%fabi_sha_z_patch(:,1) — shaded diffuse PAR frac
  DECLARE_DEVICE_VIEW(1DI4,   nrad)                 // ELM: surfalb_vars%nrad_patch — canopy layers (0 or 1)

  // ── CanopySunShadeFractions outputs ──────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, parsun_z)             // ELM: solarabs_vars%parsun_z_patch(:,1) — absorbed PAR, sunlit [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, parsha_z)             // ELM: solarabs_vars%parsha_z_patch(:,1) — absorbed PAR, shaded [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, laisun_z)             // ELM: canopystate_vars%laisun_z_patch(:,1) — sunlit LAI per layer
  DECLARE_DEVICE_VIEW(1DReal, laisha_z)             // ELM: canopystate_vars%laisha_z_patch(:,1) — shaded LAI per layer
  DECLARE_DEVICE_VIEW(1DReal, laisun)               // ELM: canopystate_vars%laisun_patch — total sunlit LAI
  DECLARE_DEVICE_VIEW(1DReal, laisha)               // ELM: canopystate_vars%laisha_patch — total shaded LAI
  // Note: fsun (1DReal) is already declared above — overwritten by this kernel.

  // ── CanopyTemperature inputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, htop)              // ELM: canopystate_vars%htop_patch — canopy top height [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_patch)    // ELM: atm2lnd_vars%forc_hgt_grc, scattered to patch — forc_hgt from topounit, pre-scattered to patch [m]

  // ── CanopyTemperature outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, emv)               // ELM: temperature_vars%emv_patch — vegetation emissivity [-]
  DECLARE_DEVICE_VIEW(1DReal, thm)               // ELM: temperature_vars%thm_patch — intermediate pot. temp [K]
  DECLARE_DEVICE_VIEW(1DReal, z0m)               // ELM: frictionvel_vars%z0m_patch — roughness, momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0mv)              // ELM: frictionvel_vars%z0mv_patch — veg roughness, momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hv)              // ELM: frictionvel_vars%z0hv_patch — veg roughness, sens heat [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qv)              // ELM: frictionvel_vars%z0qv_patch — veg roughness, lat heat [m]
  DECLARE_DEVICE_VIEW(1DReal, displa)            // ELM: canopystate_vars%displa_patch — displacement height [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch)  // ELM: frictionvel_vars%forc_hgt_u_patch — forcing height for wind [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_t_patch)  // ELM: frictionvel_vars%forc_hgt_t_patch — forcing height for temperature [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_q_patch)  // ELM: frictionvel_vars%forc_hgt_q_patch — forcing height for humidity [m]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)       // ELM: energyflux_vars%eflx_sh_tot_patch — [W/m²] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)       // ELM: energyflux_vars%eflx_lh_tot_patch — [W/m²] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, cgrnd)             // ELM: energyflux_vars%cgrnd_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, cgrnds)            // ELM: energyflux_vars%cgrnds_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, cgrndl)            // ELM: energyflux_vars%cgrndl_patch — [W/m²/K] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)     // ELM: waterflux_vars%qflx_evap_tot_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_veg)     // ELM: waterflux_vars%qflx_evap_veg_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg)     // ELM: waterflux_vars%qflx_tran_veg_patch — [mm/s] (init 0)
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_veg)       // ELM: energyflux_vars%eflx_sh_veg_patch — [W/m²] (init 0)

  // ── CanopyFluxes inputs ────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, t_veg)             // ELM: veg_es%t_veg — leaf temperature [K] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, btran)             // ELM: energyflux_vars%btran_patch — transpiration wetness factor [-] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, dleaf)             // ELM: veg_vp%dleaf — leaf characteristic dimension [m]
  // pftcon%woody, broadcast onto the patch like dleaf. 0 = non-woody,
  // 1 = tree, 2 = shrub; SatellitePhenology branches on `>= 1`.
  DECLARE_DEVICE_VIEW(1DReal, woody)             // ELM: veg_vp%woody — lifeform flag

  // Per-iteration stomatal resistance (from photosynthesis diagnostics)
  // Shape: (P, CANOPY_FLUX_ITMAX) where CANOPY_FLUX_ITMAX = 41
  // ── Photosynthesis ──────────────────────────────────────────────
  // PFT parameters, broadcast onto the patch rather than looked up by type,
  // following the precedent dleaf set. Only these nine of the twenty-three
  // ELM reads actually vary between PFTs; the other fourteen are uniform on
  // clm_params and live in _p_ELMxx::photoUniform as scalars. The Fortran
  // reader asserts that uniformity rather than assuming it.
  DECLARE_DEVICE_VIEW(1DReal, ps_c3psn)      // ELM: veg_vp%c3psn — 1 = C3, 0 = C4
  DECLARE_DEVICE_VIEW(1DReal, ps_leafcn)     // ELM: veg_vp%leafcn — leaf C:N [gC/gN]
  DECLARE_DEVICE_VIEW(1DReal, ps_flnr)       // ELM: veg_vp%flnr — fraction of leaf N in Rubisco
  DECLARE_DEVICE_VIEW(1DReal, ps_fnitr)      // ELM: veg_vp%fnitr — foliage N limitation factor
  DECLARE_DEVICE_VIEW(1DReal, ps_slatop)     // ELM: veg_vp%slatop — specific leaf area at top [m2/gC]
  DECLARE_DEVICE_VIEW(1DReal, ps_qe)         // ELM: veg_vp%qe — quantum efficiency, C4 only
  DECLARE_DEVICE_VIEW(1DReal, ps_theta_cj)   // ELM: veg_vp%theta_cj — ac/aj co-limitation curvature
  DECLARE_DEVICE_VIEW(1DReal, ps_bbbopt)     // ELM: Photosynthesis local bbbopt — Ball-Berry intercept, unstressed
  DECLARE_DEVICE_VIEW(1DReal, ps_mbbopt)     // ELM: Photosynthesis local mbbopt — Ball-Berry slope, unstressed
  // Per-step inputs the leaf model needs that no other kernel used.
  DECLARE_DEVICE_VIEW(1DReal, dayl_factor)   // ELM: CanopyFluxes local dayl_factor — daylength scaling [0-1]
  DECLARE_DEVICE_VIEW(1DReal, t10)           // ELM: veg_es%t_a10 — 10-day mean 2 m temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, oair)          // ELM: Photosynthesis argument oair — atmospheric O2 partial pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, cair)          // ELM: Photosynthesis argument cair — atmospheric CO2 partial pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, vcmaxcintsun)  // ELM: surfalb_vars%vcmaxcintsun_patch — sunlit leaf-to-canopy vcmax scaling
  DECLARE_DEVICE_VIEW(1DReal, vcmaxcintsha)  // ELM: surfalb_vars%vcmaxcintsha_patch — shaded leaf-to-canopy vcmax scaling

  DECLARE_DEVICE_VIEW(2DReal, rssun_iter)        // ELMxx-only: sunlit stomatal resistance per N-R iteration [s/m]
  DECLARE_DEVICE_VIEW(2DReal, rssha_iter)        // ELMxx-only: shaded stomatal resistance per N-R iteration [s/m]

  // ── CanopyFluxes outputs ────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, rb1)               // ELM: frictionvel_vars%rb1_patch — leaf boundary layer resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, ustar)             // ELM: frictionvel_vars%ustar_patch — friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, obu)               // ELM: frictionvel_vars%obu_patch — Obukhov length [m]
  DECLARE_DEVICE_VIEW(1DReal, um_patch)          // ELM: frictionvel_vars%um_patch — wind incl gustiness [m/s]
  DECLARE_DEVICE_VIEW(1DReal, rssun)             // ELM: photosyns_vars%rssun_patch — converged sunlit stomatal resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, rssha)             // ELM: photosyns_vars%rssha_patch — converged shaded stomatal resistance [s/m]

  // ── BareGroundFluxes outputs (patch-level) ─────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, ram1)              // ELM: frictionvel_vars%ram1_patch — aero resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, taux)              // ELM: energyflux_vars%taux_patch — zonal wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, tauy)              // ELM: energyflux_vars%tauy_patch — merid. wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)     // ELM: energyflux_vars%eflx_sh_grnd_patch — ground SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_snow)     // ELM: energyflux_vars%eflx_sh_snow_patch — snow SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_soil)     // ELM: energyflux_vars%eflx_sh_soil_patch — soil SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_h2osfc)   // ELM: energyflux_vars%eflx_sh_h2osfc_patch — h2osfc SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)    // ELM: waterflux_vars%qflx_evap_soi_patch — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_snow)     // ELM: waterflux_vars%qflx_ev_snow_patch — snow evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil)     // ELM: waterflux_vars%qflx_ev_soil_patch — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc)   // ELM: waterflux_vars%qflx_ev_h2osfc_patch — h2osfc evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, dlrad)             // ELM: energyflux_vars%dlrad_patch — downward LW below canopy [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, ulrad)             // ELM: energyflux_vars%ulrad_patch — upward LW above surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)           // ELM: temperature_vars%t_ref2m_patch — 2-m air temp [K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_r)         // ELM: temperature_vars%t_ref2m_r_patch — rural 2-m temp [K]
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m)           // ELM: waterstate_vars%q_ref2m_patch — 2-m spec humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m)          // ELM: waterstate_vars%rh_ref2m_patch — 2-m RH [%]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m_r)        // ELM: waterstate_vars%rh_ref2m_r_patch — rural 2-m RH [%]

  // ── SurfaceRadiation outputs ─────────────────────────────────────────

  // Absorbed / reflected totals  [solarabs_type]
  DECLARE_DEVICE_VIEW(1DReal, fsa)          // ELM: solarabs_vars%fsa_patch — total absorbed [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr)          // ELM: solarabs_vars%fsr_patch — reflected [W/m²]

  // Vegetation / ground partitioning  [solarabs_type]
  DECLARE_DEVICE_VIEW(1DReal, sabv)         // ELM: solarabs_vars%sabv_patch — absorbed by veg [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg)         // ELM: solarabs_vars%sabg_patch — absorbed by ground [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg_soil)    // ELM: solarabs_vars%sabg_soil_patch — absorbed by soil [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg_snow)    // ELM: solarabs_vars%sabg_snow_patch — absorbed by snow [W/m²]
  // solarabs_vars%sabg_chk_patch — sabg recomposed with the frac_sno_eff in
  // force at ground-heat-flux time, saved for the energy balance check
  // because frac_sno may be zeroed later in the step
  // (SoilTemperatureMod.F90:1847).
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk) // ELM: solarabs_vars%sabg_chk_patch
  // BalanceCheck outputs (ELM h0: ERRSOL, ERRSEB; errlon/netrad are ELM
  // internals kept for parity with its check)
  DECLARE_DEVICE_VIEW(1DReal, errsol) // ELM: veg_ef%errsol
  DECLARE_DEVICE_VIEW(1DReal, errlon) // ELM: veg_ef%errlon
  DECLARE_DEVICE_VIEW(1DReal, errseb) // ELM: veg_ef%errseb
  DECLARE_DEVICE_VIEW(1DReal, netrad) // ELM: veg_ef%netrad
  DECLARE_DEVICE_VIEW(1DReal, sabg_pen)     // ELM: solarabs_vars%sabg_pen_patch — penetrating [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsa_r)        // ELM: solarabs_vars%fsa_r_patch — rural absorbed [W/m²]

  // Sunlit fraction  [canopystate_type]
  DECLARE_DEVICE_VIEW(1DReal, fsun)         // ELM: canopystate_vars%fsun_patch — [0–1]

  // Per-layer ground absorption (P, NLEVSNO+1)  [solarabs_type]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr)     // ELM: solarabs_vars%sabg_lyr_patch — [W/m²]

  // PAR (local in Fortran; parveg_ln saved to surfrad_type)
  DECLARE_DEVICE_VIEW(1DReal, parveg)       // ELM: SurfaceRadiation local parveg → surfrad_vars%parveg_ln_patch [W/m²]

  // Reflected / incident diagnostics  [surfrad_type / solarabs_type]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_d)    // ELM: surfrad_vars%fsr_vis_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_i)    // ELM: surfrad_vars%fsr_vis_i_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)    // ELM: solarabs_vars%fsr_nir_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)    // ELM: solarabs_vars%fsr_nir_i_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_vis_d)   // ELM: surfrad_vars%fsds_vis_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_vis_i)   // ELM: surfrad_vars%fsds_vis_i_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d)   // ELM: solarabs_vars%fsds_nir_d_patch — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i)   // ELM: solarabs_vars%fsds_nir_i_patch — [W/m²]

  // ── Patch metadata (shared kernels) ────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DI4,   patch_landunit) // ELM: veg_pp%landunit — patch → landunit (0-based)
  DECLARE_DEVICE_VIEW(1DI4,   patch_active)   // ELM: veg_pp%active — patch active flag
  DECLARE_DEVICE_VIEW(1DI4,   is_on_soil_col) // ELM: veg_pp%is_on_soil_col — patch on natural soil column
  DECLARE_DEVICE_VIEW(1DI4,   is_on_crop_col) // ELM: veg_pp%is_on_crop_col — patch on crop column

  // ── Urban flux inputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, eflx_wasteheat)    // ELM: veg_ef%eflx_wasteheat — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_heat_from_ac) // ELM: veg_ef%eflx_heat_from_ac — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_traffic)      // ELM: veg_ef%eflx_traffic — [W/m²]
  // Urban patches only (Stage 6.7: urbanPatch shares this layout).
  DECLARE_DEVICE_VIEW(1DReal, eflx_anthro)       // ELM: veg_ef%eflx_anthro — urban anthropogenic heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)         // ELM: veg_ef%eflx_gnet — urban net ground heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, dgnetdT)           // ELM: veg_ef%dgnetdT — d(eflx_gnet)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, fsa_u)             // ELM: solarabs_vars%fsa_u_patch — urban absorbed solar [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m_u)         // ELM: veg_es%t_ref2m_u — urban 2 m air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m_u)        // ELM: veg_ws%rh_ref2m_u — urban 2 m relative humidity [%]

  // ── SoilFluxes in/out ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out)    // ELM: veg_ef%eflx_lwrad_out — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net)    // ELM: veg_ef%eflx_lwrad_net — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net_u)  // ELM: veg_ef%eflx_lwrad_net_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)    // ELM: veg_wf%qflx_snwcp_liq — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)    // ELM: veg_wf%qflx_snwcp_ice — [mm/s]

  // ── SoilFluxes outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_r)     // ELM: veg_ef%eflx_sh_tot_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_u)     // ELM: veg_ef%eflx_sh_tot_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot_r)     // ELM: veg_ef%eflx_lh_tot_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot_u)     // ELM: veg_ef%eflx_lh_tot_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vege)      // ELM: veg_ef%eflx_lh_vege — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vegt)      // ELM: veg_ef%eflx_lh_vegt — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd)      // ELM: veg_ef%eflx_lh_grnd — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd)    // ELM: veg_ef%eflx_soil_grnd — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_r)  // ELM: veg_ef%eflx_soil_grnd_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_u)  // ELM: veg_ef%eflx_soil_grnd_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net_r)  // ELM: veg_ef%eflx_lwrad_net_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out_r)  // ELM: veg_ef%eflx_lwrad_out_r — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out_u)  // ELM: veg_ef%eflx_lwrad_out_u — [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_can)     // ELM: veg_wf%qflx_evap_can — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)    // ELM: veg_wf%qflx_evap_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)     // ELM: veg_wf%qflx_sub_snow — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)     // ELM: veg_wf%qflx_dew_snow — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)     // ELM: veg_wf%qflx_dew_grnd — [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, errsoi_patch)      // ELM: energyflux_vars%errsoi_patch — [W/m²]

  // ── RootWaterUpdate ───────────────────────────────────────────

  DECLARE_DEVICE_VIEW(2DReal, rootr_patch)       // ELM: soilstate_vars%rootr_patch — (P, NLEVGRND) [-]

  // ── Constructor ──────────────────────────────────────────────────────

  NaturalPatchData() = default;

  explicit NaturalPatchData(int numPatches) {
    const int nBands    = NUMRAD;            // VIS, NIR
    const int nSnowLyr  = NLEVSNO + 1;      // top layer + snow layers

    // Subgrid topology (no-init: must be set via setter before compute)
    ALLOCATE_VIEW_NO_INIT(patch_column, Array1DI4, numPatches)

    // Atmospheric forcing
    ALLOCATE_DEVICE_VIEW(forc_solad, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(forc_solai, Array2DReal, numPatches, nBands)

    // Surface / canopy albedo
    ALLOCATE_DEVICE_VIEW(albd, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(albi, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(fabd, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(fabi, Array2DReal, numPatches, nBands)

    // Below-canopy transmission
    ALLOCATE_DEVICE_VIEW(ftdd, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(ftid, Array2DReal, numPatches, nBands)
    ALLOCATE_DEVICE_VIEW(ftii, Array2DReal, numPatches, nBands)

    // Canopy state
    ALLOCATE_DEVICE_VIEW(elai, Array1DReal, numPatches)

    // CanopyHydrology inputs
    ALLOCATE_DEVICE_VIEW(esai,           Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(dewmx,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW_INT(frac_veg_nosno, Array1DI4, numPatches)
    ALLOCATE_DEVICE_VIEW(h2ocan,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_rain,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_snow,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_t,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(wtcol,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW_INT(patch_itype, Array1DI4,  numPatches)

    // CanopyHydrology outputs
    ALLOCATE_DEVICE_VIEW(qflx_prec_intr,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd_patch, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fwet,                  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fdry,                  Array1DReal, numPatches)

    // CanopySunShadeFractions inputs
    ALLOCATE_DEVICE_VIEW(tlai_z,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsun_z,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fabd_sun_z,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fabd_sha_z,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fabi_sun_z,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fabi_sha_z,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW_INT(nrad,       Array1DI4,   numPatches)

    // CanopySunShadeFractions outputs
    ALLOCATE_DEVICE_VIEW(parsun_z,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(parsha_z,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(laisun_z,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(laisha_z,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(laisun,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(laisha,         Array1DReal, numPatches)

    // CanopyTemperature inputs
    ALLOCATE_DEVICE_VIEW(htop,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_patch,    Array1DReal, numPatches)

    // CanopyTemperature outputs
    ALLOCATE_DEVICE_VIEW(emv,               Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(thm,               Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(z0m,               Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(z0mv,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(z0hv,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(z0qv,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(displa,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_t_patch,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_q_patch,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(cgrnd,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(cgrnds,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(cgrndl,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_veg,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_veg,       Array1DReal, numPatches)

    // BareGroundFluxes outputs
    ALLOCATE_DEVICE_VIEW(ram1,             Array1DReal, numPatches)

    // CanopyFluxes inputs
    ALLOCATE_DEVICE_VIEW(t_veg,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(btran,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(dleaf,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(woody,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_c3psn,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_leafcn,        Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_flnr,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_fnitr,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_slatop,        Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_qe,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_theta_cj,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_bbbopt,        Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ps_mbbopt,        Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(dayl_factor,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(t10,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(oair,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(cair,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(vcmaxcintsun,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(vcmaxcintsha,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rssun_iter,       Array2DReal, numPatches, CANOPY_FLUX_ITMAX)
    ALLOCATE_DEVICE_VIEW(rssha_iter,       Array2DReal, numPatches, CANOPY_FLUX_ITMAX)

    // CanopyFluxes outputs
    ALLOCATE_DEVICE_VIEW(rb1,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ustar,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(obu,              Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(um_patch,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rssun,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rssha,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(taux,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(tauy,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_snow,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_soil,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_h2osfc,   Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_snow,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc,   Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(dlrad,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(ulrad,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(t_ref2m,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(t_ref2m_r,        Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(q_ref2m,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rh_ref2m,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rh_ref2m_r,       Array1DReal, numPatches)

    // Outputs — absorbed / reflected
    ALLOCATE_DEVICE_VIEW(fsa,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsr,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabv,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabg,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabg_soil, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabg_chk,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(errsol,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(errlon,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(errseb,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(netrad,            Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabg_snow, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(sabg_pen,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsa_r,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsun,      Array1DReal, numPatches)

    // Layer absorption
    ALLOCATE_DEVICE_VIEW(sabg_lyr, Array2DReal, numPatches, nSnowLyr)

    // PAR
    ALLOCATE_DEVICE_VIEW(parveg, Array1DReal, numPatches)

    // Diagnostics
    ALLOCATE_DEVICE_VIEW(fsr_vis_d,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsr_vis_i,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsds_vis_d, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsds_vis_i, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i, Array1DReal, numPatches)

    // ── Patch metadata (shared kernels) ──
    ALLOCATE_DEVICE_VIEW_INT(patch_landunit, Array1DI4,   numPatches)
    ALLOCATE_DEVICE_VIEW_INT(patch_active,   Array1DI4,   numPatches)
    ALLOCATE_DEVICE_VIEW_INT(is_on_soil_col, Array1DI4,   numPatches)
    ALLOCATE_DEVICE_VIEW_INT(is_on_crop_col, Array1DI4,   numPatches)

    // ── Urban flux inputs ──
    ALLOCATE_DEVICE_VIEW(eflx_wasteheat,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_heat_from_ac, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_traffic,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_anthro,       Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_gnet,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(dgnetdT,           Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(fsa_u,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(t_ref2m_u,         Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rh_ref2m_u,        Array1DReal, numPatches)

    // ── SoilFluxes in/out ──
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_u,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice,    Array1DReal, numPatches)

    // ── SoilFluxes outputs ──
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_r,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_u,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_r,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_u,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vege,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vegt,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd,      Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_r,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_u,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_r,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_r,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_u,  Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_can,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd,    Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,     Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(errsoi_patch,      Array1DReal, numPatches)

    // ── RootWaterUpdate ──
    ALLOCATE_DEVICE_VIEW(rootr_patch,       Array2DReal, numPatches, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootfr,            Array2DReal, numPatches, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(smpsc,             Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(rhol,              Array2DReal, numPatches, NUMRAD)
    ALLOCATE_DEVICE_VIEW(rhos,              Array2DReal, numPatches, NUMRAD)
    ALLOCATE_DEVICE_VIEW(taul,              Array2DReal, numPatches, NUMRAD)
    ALLOCATE_DEVICE_VIEW(taus,              Array2DReal, numPatches, NUMRAD)
    ALLOCATE_DEVICE_VIEW(xl,                Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(lat_rad,           Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(max_dayl,          Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(monthly_lai,       Array2DReal, numPatches, 12)
    ALLOCATE_DEVICE_VIEW(monthly_sai,       Array2DReal, numPatches, 12)
    ALLOCATE_DEVICE_VIEW(monthly_htop,      Array2DReal, numPatches, 12)
    ALLOCATE_DEVICE_VIEW(monthly_hbot,      Array2DReal, numPatches, 12)
    ALLOCATE_DEVICE_VIEW_INT(phen_active,   Array1DI4,   numPatches)
    ALLOCATE_DEVICE_VIEW(smpso,             Array1DReal, numPatches)
  }
};

} // namespace ELMXX

#endif // ELMXX_NATURAL_PATCH_DATA_H
