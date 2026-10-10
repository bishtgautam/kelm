#ifndef ELMXX_NATURAL_COLUMN_DATA_H
#define ELMXX_NATURAL_COLUMN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace ELMXX {

/// Column-level Kokkos::View storage for natural-vegetation columns.
///
/// All arrays are indexed 0:numColumns (dense, no filter indirection).
/// 1-D arrays have shape (C,); 2-D arrays have shape (C, numBands) or
/// (C, numSnowLayers).  Views are allocated and zero-initialized in the
/// constructor.
///
/// Phase 1 fields cover SurfaceRadiation inputs and outputs.
/// Additional fields will be added as later physics modules are ported.
///
/// Fortran cross-reference (ELM SurfaceRadiationMod.F90):
///   ELMxx field        → Fortran access              → Declared in
///   snl                  col_pp%snl                     ColumnType.F90
///   snow_depth           col_ws%snow_depth               ColumnDataType.F90
///   frac_sno             col_ws%frac_sno                 ColumnDataType.F90
///   albgrd               surfalb_vars%albgrd_col         SurfaceAlbedoType.F90
///   albgri               surfalb_vars%albgri_col         SurfaceAlbedoType.F90
///   albsod               surfalb_vars%albsod_col         SurfaceAlbedoType.F90
///   albsoi               surfalb_vars%albsoi_col         SurfaceAlbedoType.F90
///   albsnd_hst           surfalb_vars%albsnd_hst_col     SurfaceAlbedoType.F90
///   albsni_hst           surfalb_vars%albsni_hst_col     SurfaceAlbedoType.F90
///   flx_absdv            surfalb_vars%flx_absdv_col      SurfaceAlbedoType.F90
///   flx_absdn            surfalb_vars%flx_absdn_col      SurfaceAlbedoType.F90
///   flx_absiv            surfalb_vars%flx_absiv_col      SurfaceAlbedoType.F90
///   flx_absin            surfalb_vars%flx_absin_col      SurfaceAlbedoType.F90
///   sub_surf_abs_SW      solarabs_vars%sub_surf_abs_SW_col  SolarAbsorbedType.F90
struct NaturalColumnData {

  // ── SurfaceRadiation inputs ──────────────────────────────────────────

  // Snow state
  DECLARE_DEVICE_VIEW(1DI4, snl)            // ELM: col_pp%snl — negative snow layer count
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)   // ELM: col_ws%snow_depth — [m]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno)     // ELM: col_ws%frac_sno — [0–1]
  DECLARE_DEVICE_VIEW(1DReal, coszen)       // ELM: surfalb_vars%coszen_col — cos solar zenith angle
  DECLARE_DEVICE_VIEW(1DReal, lat_rad)      // ELM: grc_pp%lat — column latitude [radians], static
  DECLARE_DEVICE_VIEW(1DReal, lon_rad)      // ELM: grc_pp%lon — column longitude [radians], static
  DECLARE_DEVICE_VIEW(1DI4,   soil_color)   // ELM: SurfaceAlbedoMod isoicol — soil colour class, 1..20

  // Ground albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albgrd)       // ELM: surfalb_vars%albgrd_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albgri)       // ELM: surfalb_vars%albgri_col — diffuse (C, 2)

  // Soil albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsod)       // ELM: surfalb_vars%albsod_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsoi)       // ELM: surfalb_vars%albsoi_col — diffuse (C, 2)

  // Snow albedo for history (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsnd_hst)   // ELM: surfalb_vars%albsnd_hst_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsni_hst)   // ELM: surfalb_vars%albsni_hst_col — diffuse (C, 2)

  // SNICAR absorption factors (C, NLEVSNO+1)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, flx_absdv)    // ELM: surfalb_vars%flx_absdv_col — direct VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absdn)    // ELM: surfalb_vars%flx_absdn_col — direct NIR
  DECLARE_DEVICE_VIEW(2DReal, flx_absiv)    // ELM: surfalb_vars%flx_absiv_col — diffuse VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absin)    // ELM: surfalb_vars%flx_absin_col — diffuse NIR

  // ── SurfaceRadiation outputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, sub_surf_abs_SW) // ELM: solarabs_vars%sub_surf_abs_SW_col

  // ── CanopyHydrology inputs ───────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, h2osno)          // ELM: col_ws%h2osno — snow water [mm] (in/out)
  // col_ws%h2osno_old — h2osno at the top of the step, the reference the snow
  // mass balance differences against. ELM takes it in elm_drv_init
  // (elm_driver.F90:1794); ELMxx takes it in BeginColWaterBalance, which is
  // the same instant because nothing between ELM's :595 and :725 touches
  // h2osno -- CanopyHydrology is the first kernel that does.
  DECLARE_DEVICE_VIEW(1DReal, h2osno_old)      // ELM: col_ws%h2osno_old — snow water at step start [mm]
  DECLARE_DEVICE_VIEW(1DReal, int_snow)        // ELM: col_ws%int_snow — integrated snowfall [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)          // ELM: col_ws%h2osfc — surface water [mm] (input)
  DECLARE_DEVICE_VIEW(1DReal, micro_sigma)     // ELM: col_pp%micro_sigma — microtopography σ [m]
  DECLARE_DEVICE_VIEW(1DReal, n_melt)          // ELM: col_pp%n_melt — SCA shape parameter
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)          // ELM: col_es%t_grnd — ground temperature [K]
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)      // ELM: col_ws%do_capsnow — cap-snow flag (0/1)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)    // ELM: col_wf%qflx_snomelt — thermal snow melt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)  // ELM: col_wf%qflx_snow_melt — snowmelt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_t_col)      // ELM: top_as%tbot — via column — atm temp [K] (for bifall)

  // ── CanopyHydrology outputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)    // ELM: col_ws%frac_sno_eff — effective snow fraction
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)     // ELM: col_ws%frac_h2osfc — surface water fraction
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)  // ELM: col_wf%qflx_rain_grnd — rain on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd)  // ELM: col_wf%qflx_snow_grnd — snow on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)   // ELM: col_wf%qflx_sub_snow — snow sublimation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)   // ELM: col_wf%qflx_dew_snow — snow dew [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)   // ELM: col_wf%qflx_dew_grnd — ground dew [mm/s]

  // ── SnowHydrology state ─────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(2DReal, frac_iceold)     // ELM: col_ws%frac_iceold — previous ice fraction (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, swe_old)         // ELM: col_ws%swe_old — start-of-step layer SWE (C, NLEVTOT) [kg/m2]
  DECLARE_DEVICE_VIEW(2DI4,   imelt)           // ELM: col_ef%imelt — melt flag (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, snw_rds)         // ELM: col_ws%snw_rds — snow grain radius (C, NLEVSNO) [µm]

  // ── Snow aerosol deposition ─────────────────────────────────────────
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
  DECLARE_DEVICE_VIEW(2DReal, forc_aer)        // ELM: atm2lnd_vars%forc_aer_grc — aerosol deposition (C, NFORCAER) [kg/m2/s]
  // Totals, carried so the tape can show the deposition actually arriving.
  // ELM h0 names.
  DECLARE_DEVICE_VIEW(1DReal, flx_bc_dep)      // ELM: aerosol_vars%flx_bc_dep_col — total BC deposition [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_oc_dep)      // ELM: aerosol_vars%flx_oc_dep_col — total OC deposition [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_dst_dep)     // ELM: aerosol_vars%flx_dst_dep_col — total dust deposition [kg/m2/s]
  /// Per-layer snow freezing rate [kg/m²/s], (C, NLEVSNO).
  ///
  /// ELM-ORDERED, unlike the `_sno` arrays beside it: slot NLEVSNO-1 is
  /// soil-adjacent. SoilTemperature produces it in the `_p1` layout and
  /// SnowAge_grain consumes it in ELM order, so both ends of its only
  /// data path speak ELM ordering and a flip would be two wasted reflections.
  DECLARE_DEVICE_VIEW(2DReal, qflx_snofrz_lyr) // ELM: col_wf%qflx_snofrz_lyr

  // Aerosol mass in snow, aerosol_vars%mss_*_col (C, NLEVSNO) [kg].
  // Carried so SnowWater/Combine/Divide can transport them; SNICAR consumes them.
  DECLARE_DEVICE_VIEW(2DReal, mss_bcphi)   // ELM: aerosol_vars%mss_bcphi_col — hydrophilic BC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_bcpho)   // ELM: aerosol_vars%mss_bcpho_col — hydrophobic BC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_ocphi)   // ELM: aerosol_vars%mss_ocphi_col — hydrophilic OC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_ocpho)   // ELM: aerosol_vars%mss_ocpho_col — hydrophobic OC mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst1)    // ELM: aerosol_vars%mss_dst1_col — dust species 1 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst2)    // ELM: aerosol_vars%mss_dst2_col — dust species 2 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst3)    // ELM: aerosol_vars%mss_dst3_col — dust species 3 mass
  DECLARE_DEVICE_VIEW(2DReal, mss_dst4)    // ELM: aerosol_vars%mss_dst4_col — dust species 4 mass

  // ── CanopyTemperature inputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc)        // ELM: col_es%t_h2osfc — surface water temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)        // ELM: col_es%t_soisno — soil/snow temperature [K] (C, NLEVTOT)
  // ── Split snow/soil state ───────────────────────────────────────────
  // One array per quantity per domain. The combined NLEVTOT views below are
  // being retired: nothing on the device kept them consistent with the _soi
  // views, so SoilTemperature's phase-change result reached SoilWater only by
  // way of a Fortran round-trip. Snow keeps ELM's ordering for now (slot
  // NLEVSNO-1 is soil-adjacent); Phase B inverts it.
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_sno)  // ELM: col_ws%h2osoi_liq — (C, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_sno)  // ELM: col_ws%h2osoi_ice — (C, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_sno)    // ELM: col_es%t_soisno — (C, NLEVSNO)
  DECLARE_DEVICE_VIEW(2DReal, dz_sno)          // ELM: col_pp%dz — (C, NLEVSNO)
  // Thickness [m] CanopyHydrology added to the top snow layer this step.
  // ELM moves dz there but not z/zi, so SoilTemperature sees the top layer
  // at last step's position; the _p1 geometry rebuild needs this to match.
  DECLARE_DEVICE_VIEW(1DReal, dz_snowf_top)    // ELM: CanopyHydrology local dz_snowf — (C)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_soi)    // ELM: col_es%t_soisno — (C, NLEVGRND)

  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)      // ELM: col_ws%h2osoi_liq — soil liquid water [kg/m²] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)      // ELM: col_ws%h2osoi_ice — soil ice water [kg/m²] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, dz)              // ELM: col_pp%dz — layer thickness [m] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_soi)  // ELM: col_ws%h2osoi_liq — hydrology soil-only liquid water [kg/m²] (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_soi)  // ELM: col_ws%h2osoi_ice — hydrology soil-only ice water [kg/m²] (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, dz_soi)          // ELM: col_pp%dz — hydrology soil-only thickness [m] (C, NLEVGRND)

  // ── SoilWater (Richards solve) ───────────────────────────────────
  // Soil-only geometry. dz_soi above is the thickness; these are the node
  // and interface depths on the same indexing. Deliberately separate from
  // z_p1/zi_p1, which carry a standing-water slot between snow and soil.
  DECLARE_DEVICE_VIEW(2DReal, zc_soi)          // ELM: col_pp%z — node depth [m] (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, zi_soi)          // ELM: col_pp%zi — interface depth [m] (C, NLEVGRND+1)
  DECLARE_DEVICE_VIEW(2DReal, hk)              // ELM: soilwater_zengdecker2009 local hk — hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, smp)             // ELM: soilwater_zengdecker2009 local smp — matric potential [mm]
  DECLARE_DEVICE_VIEW(1DI4,   jwt)             // ELM: SoilHydrologyMod local jwt — layer holding the water table
  DECLARE_DEVICE_VIEW(1DReal, qcharge)         // ELM: soilhydrology_vars%qcharge_col — aquifer recharge [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_deficit)    // ELM: col_wf%qflx_deficit — deficit to zero the column [mm]
  // Tridiagonal scratch, kept on the column so the kernel needs no allocation.
  DECLARE_DEVICE_VIEW(2DReal, sw_amx) // ELM: soilwater_zengdecker2009 local amx
  DECLARE_DEVICE_VIEW(2DReal, sw_bmx) // ELM: soilwater_zengdecker2009 local bmx
  DECLARE_DEVICE_VIEW(2DReal, sw_cmx) // ELM: soilwater_zengdecker2009 local cmx
  DECLARE_DEVICE_VIEW(2DReal, sw_rmx) // ELM: soilwater_zengdecker2009 local rmx
  DECLARE_DEVICE_VIEW(2DReal, sw_dwat) // ELM: soilwater_zengdecker2009 local dwat
  DECLARE_DEVICE_VIEW(2DReal, watsat)          // ELM: soilstate_vars%watsat_col — saturated vol water content (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, watsat_soi)      // ELM: soilstate_vars%watsat_col — hydrology soil-only porosity [-] (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, watfc)           // ELM: soilstate_vars%watfc_col — field capacity water content (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, sucsat)          // ELM: soilstate_vars%sucsat_col — saturated matric potential [mm] (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, bsw)             // ELM: soilstate_vars%bsw_col — Clapp-Hornberger "b" parameter (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(1DReal, smpmin)          // ELM: soilstate_vars%smpmin_col — minimum allowed matric potential [mm]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot_col)   // ELM: top_as%pbot — via column — pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_q_col)      // ELM: top_as%qbot — via column — humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_th_col)     // ELM: top_as%thbot — via column — pot. temperature [K]

  // ── CanopyTemperature outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, emg)             // ELM: col_es%emg — ground emissivity [-]
  DECLARE_DEVICE_VIEW(1DReal, htvp)            // ELM: col_ef%htvp — latent heat vap/sub [J/kg]
  DECLARE_DEVICE_VIEW(1DReal, zii)             // ELM: col_pp%zii — convective boundary height [m]
  DECLARE_DEVICE_VIEW(1DReal, z0mg)            // ELM: frictionvel_vars%z0mg_col — ground roughness, momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hg)            // ELM: frictionvel_vars%z0hg_col — ground roughness, sens heat [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg)            // ELM: frictionvel_vars%z0qg_col — ground roughness, lat heat [m]
  DECLARE_DEVICE_VIEW(1DReal, qg)              // ELM: col_ws%qg — ground specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_snow)         // ELM: col_ws%qg_snow — snow surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_soil)         // ELM: col_ws%qg_soil — soil surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_h2osfc)       // ELM: col_ws%qg_h2osfc — h2osfc surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, dqgdT)           // ELM: col_ws%dqgdT — d(qg)/dT [1/K]
  DECLARE_DEVICE_VIEW(1DReal, soilalpha)       // ELM: soilstate_vars%soilalpha_col — humidity reduction factor [-]
  DECLARE_DEVICE_VIEW(1DReal, soilbeta)        // ELM: soilstate_vars%soilbeta_col — evap beta factor [-]
  DECLARE_DEVICE_VIEW(2DReal, t_ssbef)         // ELM: col_es%t_ssbef — saved temperatures (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc_bef)    // ELM: col_es%t_h2osfc_bef — saved h2osfc temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, thv)             // ELM: col_es%thv — virtual potential temperature [K]

  // ── BareGroundFluxes inputs (column-level forcing) ───────────────────

  DECLARE_DEVICE_VIEW(1DReal, forc_u_col)      // ELM: top_as%ubot — via column — zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v_col)      // ELM: top_as%vbot — via column — meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_rho_col)    // ELM: top_as%rhobot — via column — air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, ugust_col)        // ELM: top_as%ugust — via column — gustiness [m/s]

  // ── CanopyFluxes column-level inputs ──────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad_col)   // ELM: top_af%lwrad — via column — downward LW radiation [W/m²]

  // ── Column metadata (Shared across SoilTemp/SoilFluxes/SRI/HD) ──

  DECLARE_DEVICE_VIEW(1DI4, col_itype)         // ELM: col_pp%itype — column type code
  DECLARE_DEVICE_VIEW(1DI4, col_is_soil)       // ELMxx-only: lun_pp%itype == istsoil, at column level; 0/1: soil column
  DECLARE_DEVICE_VIEW(1DI4, col_is_crop)       // ELMxx-only: lun_pp%itype == istcrop, at column level; 0/1: crop column
  DECLARE_DEVICE_VIEW(1DI4, col_active)        // ELM: col_pp%active — 0/1: active column
  DECLARE_DEVICE_VIEW(1DI4, lun_itype)         // ELM: lun_pp%itype — landunit type at column level
  DECLARE_DEVICE_VIEW(1DI4, lun_urbpoi)        // ELM: lun_pp%urbpoi — 0/1: urban landunit
  DECLARE_DEVICE_VIEW(1DI4, col_topounit)      // ELM: col_pp%topounit — column→topounit (0-based)
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell)      // ELM: col_pp%gridcell — column→gridcell (0-based)
  DECLARE_DEVICE_VIEW(1DI4, col_npfts)         // ELM: col_pp%npfts — patches per column
  DECLARE_DEVICE_VIEW(1DI4, col_pfti)          // ELM: col_pp%pfti — first patch index (0-based)
  DECLARE_DEVICE_VIEW(1DI4, nlevbed)           // ELM: col_pp%nlevbed — layers to bedrock

  // ── Geometry (SoilTemperature) ────────────────────────────────

  DECLARE_DEVICE_VIEW(2DReal, z)               // ELM: col_pp%z — layer midpoint depth [m] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, zi)              // ELM: col_pp%zi — interface depth [m] (C, NLEVTOT+1)
  DECLARE_DEVICE_VIEW(2DReal, z_p1)            // ELM: col_pp%z — SoilTemperature midpoint depth [m] (C, NLEVTOT_P1)
  DECLARE_DEVICE_VIEW(2DReal, zi_p1)           // ELM: col_pp%zi — SoilTemperature interface depth [m] (C, NLEVTOT_P1+1)
  DECLARE_DEVICE_VIEW(2DReal, dz_p1)           // ELM: col_pp%dz — SoilTemperature layer thickness [m] (C, NLEVTOT_P1)
  DECLARE_DEVICE_VIEW(1DReal, dz_h2osfc)       // ELM: SoilTemperature local dz_h2osfc — SSW thickness [m]

  // ── Soil thermal properties (SoilTemperature) ────────────────

  DECLARE_DEVICE_VIEW(2DReal, tkmg)            // ELM: soilstate_vars%tkmg_col — (C, NLEVGRND) mineral thermal conductivity [W/m/K]
  DECLARE_DEVICE_VIEW(2DReal, tkdry)           // ELM: soilstate_vars%tkdry_col — (C, NLEVGRND) dry thermal conductivity
  DECLARE_DEVICE_VIEW(2DReal, tksatu)          // ELM: soilstate_vars%tksatu_col — (C, NLEVGRND) saturated thermal conductivity
  DECLARE_DEVICE_VIEW(2DReal, csol)            // ELM: soilstate_vars%csol_col — (C, NLEVGRND) heat capacity of solids [J/m³/K]

  // ── Soil hydraulic properties (SurfaceRunoffInfiltration) ─────────────────

  DECLARE_DEVICE_VIEW(2DReal, hksat)           // ELM: soilstate_vars%hksat_col — (C, NLEVGRND) sat hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, wtfact)          // ELM: soilstate_vars%wtfact_col — max saturated fraction [-]
  // Topmodel drainage decay depth [m]. ELM sets hkdepth = 1/fdrain from the
  // surface dataset, falling back to fdrain = 2.5 when the file has no
  // fdrain variable (SoilHydrologyType.F90:553,602) -- which is the case for
  // every surfdata in this project's validation matrix, so ELMxx seeds 0.4 m
  // at init. If a surfdata that *does* carry fdrain is ever used, this needs
  // to be pushed from Fortran instead of defaulted.
  DECLARE_DEVICE_VIEW(1DReal, hkdepth)         // ELM: soilhydrology_vars%hkdepth_col — drainage decay depth [m]
  // BalanceCheck outputs (ELM h0: ERRH2O, DWB, ERRH2OSNO)
  DECLARE_DEVICE_VIEW(1DReal, errh2o)          // ELM: col_ws%errh2o — water conservation error [mm]
  DECLARE_DEVICE_VIEW(1DReal, dwb)             // ELM: col_wf%dwb — net change in water mass [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, wbal_inv)        // ELMxx-only: scratch: per-kernel water budget
  DECLARE_DEVICE_VIEW(1DReal, errh2osno)       // ELM: col_ws%errh2osno — snow mass conservation error [mm]
  // ELM keeps these two as locals. They are kept as views because the whole
  // point of the snow balance is to say WHICH side of it is wrong: a nonzero
  // errh2osno with sources and sinks both hidden tells you only that
  // something leaks.
  DECLARE_DEVICE_VIEW(1DReal, snow_sources)    // ELM: col_wf%snow_sources — snow mass sources [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snow_sinks)      // ELM: col_wf%snow_sinks — snow mass sinks [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, zwt)             // ELM: soilhydrology_vars%zwt_col — water table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, zwt_perched)     // ELM: soilhydrology_vars%zwt_perched_col — perched water table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, frost_table)     // ELM: soilhydrology_vars%frost_table_col — frost table depth [m]
  DECLARE_DEVICE_VIEW(1DReal, h2osfc_thresh)   // ELM: soilhydrology_vars%h2osfc_thresh_col — h2osfc threshold [mm]
  DECLARE_DEVICE_VIEW(1DReal, topo_slope)      // ELM: col_pp%topo_slope — topographic slope [degrees]
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc_act) // ELM: col_ws%frac_h2osfc_act — actual h2osfc fraction [-]

  // ── Surface boundary conditions (SoilTemperature) ────────────

  DECLARE_DEVICE_VIEW(1DReal, hs_soil)         // ELM: SoilTemperature local hs_soil — soil surface heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, hs_top_snow)     // ELM: SoilTemperature local hs_top_snow — top-snow heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, hs_h2osfc)       // ELM: SoilTemperature local hs_h2osfc — SSW heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, dhsdT)           // ELM: SoilTemperature local dhsdT — d(hs)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr_col)    // ELM: solarabs_vars%sabg_lyr_patch, p2c to column — (C, NLEVTOT) absorbed solar by layer [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_bot)        // ELM: col_ef%eflx_bot — bottom heat flux [W/m²]

  // ── Urban thermal parameters (SoilTemperature) ────────────────

  DECLARE_DEVICE_VIEW(1DReal, t_building)      // ELM: lun_es%t_building — building internal temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, thk_urban)       // ELMxx-only: urban-layer thk from SoilThermProp; (C, NLEVURB) urban conductivity [W/m/K]
  DECLARE_DEVICE_VIEW(2DReal, cv_urban)        // ELMxx-only: urban-layer cv from SoilThermProp; (C, NLEVURB) urban heat capacity [J/m²]

  // ── SoilTemperature outputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, xmf)             // ELM: col_ef%xmf — phase-change heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_building_heat) // ELM: col_ef%eflx_building_heat — urban building heat [W/m²]
  // ── Urban columns only (Stage 6.7: urbanCol shares this layout) ──────
  // Unused on natural columns. ELM keeps them on every column type.
  DECLARE_DEVICE_VIEW(1DI4,   col_landunit)     // ELM: col_pp%landunit — urban: the column's packed urban landunit (urban.*)
  DECLARE_DEVICE_VIEW(1DReal, eflx_urban_ac)    // ELM: col_ef%eflx_urban_ac — urban air conditioning flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_urban_heat)  // ELM: col_ef%eflx_urban_heat — urban heating flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, soilalpha_u)      // ELM: soilstate_vars%soilalpha_u_col — pervious-road humidity factor [-]
  DECLARE_DEVICE_VIEW(2DReal, watdry)           // ELM: soilstate_vars%watdry_col — (C, NLEVGRND) water content at wilting [v/v]
  DECLARE_DEVICE_VIEW(2DReal, watopt)           // ELM: soilstate_vars%watopt_col — (C, NLEVGRND) optimal water content [v/v]
  DECLARE_DEVICE_VIEW(2DReal, rootfr_road_perv) // ELM: soilstate_vars%rootfr_road_perv_col — (C, NLEVGRND) pervious-road root fraction
  DECLARE_DEVICE_VIEW(2DReal, rootr_road_perv)  // ELM: soilstate_vars%rootr_road_perv_col — (C, NLEVGRND) effective pervious-road root fraction
  DECLARE_DEVICE_VIEW(2DReal, fact)            // ELM: col_es%fact — (C, NLEVTOT) dt/cv factor (used by SoilFluxes)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_p1)     // ELM: col_es%t_soisno — SoilTemperature snow+SSW+soil temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_p1)   // ELM: col_ws%h2osoi_liq — SoilTemperature liquid water [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_p1)   // ELM: col_ws%h2osoi_ice — SoilTemperature ice water [kg/m²]

  // ── SoilFluxes inputs/outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, xmf_h2osfc)      // ELM: col_ef%xmf_h2osfc — surface water melt flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, c_h2osfc)        // ELM: col_es%c_h2osfc — surface water heat cap factor
  DECLARE_DEVICE_VIEW(1DReal, eflx_h2osfc_to_snow) // ELM: col_ef%eflx_h2osfc_to_snow — h2osfc→snow flux [W/m²]
  DECLARE_DEVICE_VIEW(2DReal, tssbef)          // ELM: col_es%t_ssbef — (C, NLEVTOT) previous soil/snow temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, errsoi_col)      // ELM: col_ef%errsoi — column energy balance error [W/m²]

  // ── SurfaceRunoffInfiltration flux inputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, qflx_top_soil)   // ELM: col_wf%qflx_top_soil — net water input to soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd_col) // ELM: col_wf%qflx_evap_grnd — column ground evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodc)     // ELM: col_wf%qflx_floodc — column flood flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_h2osfc) // ELM: col_wf%qflx_snow_h2osfc — snow→h2osfc flux [mm/s]
  // col_wf%qflx_prec_grnd — p2c of the patch flux, produced by CanopyHydrology.
  // Read only by the snow balance's do_capsnow branch today.
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd_col) // ELM: col_wf%qflx_prec_grnd — column ground precipitation [mm/s]
  // col_wf%qflx_h2osfc_to_ice — standing water frozen into the snow column,
  // produced by PhaseChangeH2osfc (SoilTemperatureImpl.h).
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_to_ice) // ELM: col_wf%qflx_h2osfc_to_ice — h2osfc→snow ice flux [mm/s]
  // col_wf%qflx_sl_top_soil — mass of the top snow layer handed to the soil
  // when CombineSnowLayers eliminates it (SnowHydrologyImpl.h).
  DECLARE_DEVICE_VIEW(1DReal, qflx_sl_top_soil) // ELM: col_wf%qflx_sl_top_soil — top snow layer → soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil_col) // ELM: col_wf%qflx_ev_soil — column soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc_col) // ELM: col_wf%qflx_ev_h2osfc — column h2osfc evaporation [mm/s]

  // ── SurfaceRunoffInfiltration outputs ──────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)       // ELM: col_wf%qflx_surf — surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, fsat)            // ELM: soilhydrology_vars%fsat_col — saturated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, fcov)            // ELM: soilhydrology_vars%fcov_col — fractional impermeable area [-]
  DECLARE_DEVICE_VIEW(2DReal, fracice)         // ELM: soilhydrology_vars%fracice_col — (C, NLEVGRND) frac impermeability [-]
  DECLARE_DEVICE_VIEW(2DReal, icefrac)         // ELM: soilhydrology_vars%icefrac_col — (C, NLEVGRND) ice fraction [-]
  DECLARE_DEVICE_VIEW(2DReal, eff_porosity)    // ELM: soilstate_vars%eff_porosity_col — (C, NLEVGRND) effective porosity [-]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl)       // ELM: col_wf%qflx_infl — infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_surf) // ELM: col_wf%qflx_h2osfc_surf — h2osfc surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_gross_infl_soil) // ELM: col_wf%qflx_gross_infl_soil — gross infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_gross_evap_soil) // ELM: col_wf%qflx_gross_evap_soil — gross evaporation [mm/s]

  // ── RootWaterUpdate ──────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg_col) // ELM: col_wf%qflx_tran_veg — column transpiration [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, rootr_col)       // ELM: soilstate_vars%rootr_col — (C, NLEVGRND) column root fraction
  DECLARE_DEVICE_VIEW(2DReal, qflx_rootsoi)    // ELM: col_wf%qflx_rootsoi — (C, NLEVGRND) root water exchange [mm/s]

  // ── HydrologyDrainage inputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, h2ocan_col)      // ELM: col_ws%h2ocan — column canopy water [mm]
  DECLARE_DEVICE_VIEW(1DReal, wa)              // ELM: soilhydrology_vars%wa_col — aquifer water [mm]
  DECLARE_DEVICE_VIEW(1DReal, begwb)           // ELM: col_ws%begwb — beginning-of-timestep water balance [mm]
  DECLARE_DEVICE_VIEW(1DReal, total_plant_stored_h2o) // ELM: col_ws%total_plant_stored_h2o — plant stored water [mm]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_liq_depth_intg) // ELM: col_ws%h2osoi_liq_depth_intg — depth-integrated liquid [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_ice_depth_intg) // ELM: col_ws%h2osoi_ice_depth_intg — depth-integrated ice [kg/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_in)   // ELMxx-only: drainage input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched_in) // ELMxx-only: perched drainage input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf_in)    // ELMxx-only: surface runoff input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_surf_in) // ELMxx-only: h2osfc runoff input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl_in)    // ELMxx-only: infiltration input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rsub_sat_in) // ELMxx-only: sub-surface runoff input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn_in) // ELMxx-only: land-ocean flux input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl_in)   // ELMxx-only: groundwater recharge input [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot_col) // ELM: col_wf%qflx_evap_tot — total evaporation (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice_col) // ELM: col_wf%qflx_snwcp_ice — snow capping ice (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq_col) // ELM: col_wf%qflx_snwcp_liq — snow capping liquid (column) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_irrig)      // ELM: col_wf%qflx_irrig — irrigation flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, f_surf_col)       // ELM: elm_varsur f_surf — surface flux factor

  // ── HydrologyDrainage outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)      // ELM: col_ws%h2osoi_vol — (C, NLEVGRND) volumetric water content
  DECLARE_DEVICE_VIEW(1DReal, endwb)           // ELM: col_ws%endwb — end-of-timestep water balance [mm]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)      // ELM: col_wf%qflx_drain — drainage [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched) // ELM: col_wf%qflx_drain_perched — perched drainage [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rsub_sat)   // ELM: col_wf%qflx_rsub_sat — sub-surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn)    // ELM: col_wf%qflx_lnd2ocn — land-ocean flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)      // ELM: col_wf%qflx_qrgwl — groundwater recharge [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff)     // ELM: col_wf%qflx_runoff — total runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff_u)   // ELM: col_wf%qflx_runoff_u — urban runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff_r)   // ELM: col_wf%qflx_runoff_r — rural runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice_out) // ELM: col_wf%qflx_snwcp_ice — snow capping ice output [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_frz) // ELM: col_wf%qflx_glcice_frz — glacier ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_irr_demand) // ELM: col_wf%qflx_irr_demand — irrigation demand [mm/s]

  // ── Constructor ──────────────────────────────────────────────────────

  NaturalColumnData() = default;

  explicit NaturalColumnData(int numColumns) {
    const int nBands    = NUMRAD;            // VIS, NIR
    const int nSnowLyr  = NLEVSNO + 1;      // top layer + snow layers

    // Snow state
    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, numColumns)
    ALLOCATE_DEVICE_VIEW(snow_depth, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_sno,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(coszen,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(lat_rad,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(lon_rad,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW_INT(soil_color, Array1DI4, numColumns)

    // Ground albedo
    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, numColumns, nBands)

    // Soil albedo
    ALLOCATE_DEVICE_VIEW(albsod, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsoi, Array2DReal, numColumns, nBands)

    // Snow albedo
    ALLOCATE_DEVICE_VIEW(albsnd_hst, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsni_hst, Array2DReal, numColumns, nBands)

    // SNICAR absorption
    ALLOCATE_DEVICE_VIEW(flx_absdv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absdn, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absiv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absin, Array2DReal, numColumns, nSnowLyr)

    // Outputs
    ALLOCATE_DEVICE_VIEW(sub_surf_abs_SW, Array1DReal, numColumns)

    // CanopyHydrology inputs
    ALLOCATE_DEVICE_VIEW(h2osno,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osno_old,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(int_snow,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osfc,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(micro_sigma,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(n_melt,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_grnd,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_t_col,     Array1DReal, numColumns)

    // CanopyHydrology outputs
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_iceold,    Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(swe_old,        Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW_INT(imelt,      Array2DI4,   numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(snw_rds,        Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(forc_aer,       Array2DReal, numColumns, NFORCAER)
    ALLOCATE_DEVICE_VIEW(flx_bc_dep,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(flx_oc_dep,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(flx_dst_dep,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_bcphi,      Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_bcpho,      Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocphi,      Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocpho,      Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst1,       Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst2,       Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst3,       Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst4,       Array2DReal, numColumns, NLEVSNO)

    // CanopyTemperature inputs
    ALLOCATE_DEVICE_VIEW(t_h2osfc,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_soisno,       Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,     Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,     Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz,             Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_sno, Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_sno, Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(t_soisno_sno,   Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(dz_sno,         Array2DReal, numColumns, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(dz_snowf_top,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_soisno_soi,   Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_soi, Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_soi, Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(dz_soi,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(zc_soi,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(zi_soi,         Array2DReal, numColumns, NLEVGRND + 1)
    ALLOCATE_DEVICE_VIEW(hk,             Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(smp,            Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_INT(jwt,        Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW(qcharge,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_deficit,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(sw_amx,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_bmx,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_cmx,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_rmx,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sw_dwat,        Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watsat,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watsat_soi,     Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watfc,          Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(sucsat,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(bsw,            Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(smpmin,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_pbot_col,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_q_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_th_col,    Array1DReal, numColumns)

    // CanopyTemperature outputs
    ALLOCATE_DEVICE_VIEW(emg,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(htvp,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(zii,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0mg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0hg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0qg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_snow,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_soil,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_h2osfc,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(dqgdT,          Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(soilalpha,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(soilbeta,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_ssbef,        Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_h2osfc_bef,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(thv,            Array1DReal, numColumns)

    // BareGroundFluxes inputs
    ALLOCATE_DEVICE_VIEW(forc_u_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_v_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_rho_col,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(ugust_col,      Array1DReal, numColumns)

    // CanopyFluxes column-level inputs
    ALLOCATE_DEVICE_VIEW(forc_lwrad_col, Array1DReal, numColumns)

    // ── Column metadata (shared kernels) ──
    ALLOCATE_DEVICE_VIEW_INT(col_itype,     Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_is_soil,   Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_is_crop,   Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_active,    Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(lun_itype,     Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(lun_urbpoi,    Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_topounit,  Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_gridcell,  Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_npfts,     Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(col_pfti,      Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW_INT(nlevbed,       Array1DI4,   numColumns)

    // ── Geometry (shared kernels) ──
    ALLOCATE_DEVICE_VIEW(z,               Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(zi,              Array2DReal, numColumns, NLEVTOT + 1)
    ALLOCATE_DEVICE_VIEW(z_p1,            Array2DReal, numColumns, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(zi_p1,           Array2DReal, numColumns, NLEVTOT_P1 + 1)
    ALLOCATE_DEVICE_VIEW(dz_p1,           Array2DReal, numColumns, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(dz_h2osfc,       Array1DReal, numColumns)

    // ── Soil thermal properties ──
    ALLOCATE_DEVICE_VIEW(tkmg,            Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkdry,           Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tksatu,          Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(csol,            Array2DReal, numColumns, NLEVGRND)

    // ── Soil hydraulic properties ──
    ALLOCATE_DEVICE_VIEW(hksat,           Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(wtfact,          Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(hkdepth,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(errh2o,          Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(dwb,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(wbal_inv,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(errh2osno,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(snow_sources,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(snow_sinks,      Array1DReal, numColumns)
    Kokkos::deep_copy(hkdepth, 0.4); // = 1/2.5, ELM's fdrain default
    ALLOCATE_DEVICE_VIEW(zwt,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(zwt_perched,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frost_table,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osfc_thresh,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(topo_slope,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc_act, Array1DReal, numColumns)

    // ── Surface boundary conditions ──
    ALLOCATE_DEVICE_VIEW(hs_soil,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(hs_top_snow,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(hs_h2osfc,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(dhsdT,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(sabg_lyr_col,    Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(eflx_bot,        Array1DReal, numColumns)

    // ── Urban thermal parameters ──
    ALLOCATE_DEVICE_VIEW(t_building,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(thk_urban,       Array2DReal, numColumns, NLEVURB)
    ALLOCATE_DEVICE_VIEW(cv_urban,        Array2DReal, numColumns, NLEVURB)

    // ── SoilTemperature outputs ──
    ALLOCATE_DEVICE_VIEW(xmf,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_building_heat, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(col_landunit,     Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_urban_ac,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_urban_heat,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(soilalpha_u,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(watdry,           Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watopt,           Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootfr_road_perv, Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(rootr_road_perv,  Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(fact,            Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_soisno_p1,     Array2DReal, numColumns, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_p1,   Array2DReal, numColumns, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_p1,   Array2DReal, numColumns, NLEVTOT_P1)

    // ── SoilFluxes ──
    ALLOCATE_DEVICE_VIEW(xmf_h2osfc,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(c_h2osfc,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_h2osfc_to_snow, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(tssbef,          Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(errsoi_col,      Array1DReal, numColumns)

    // ── SurfaceRunoffInfiltration flux inputs ──
    ALLOCATE_DEVICE_VIEW(qflx_top_soil,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_floodc,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_h2osfc, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_to_ice, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_sl_top_soil, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc_col, Array1DReal, numColumns)

    // ── SurfaceRunoffInfiltration outputs ──
    ALLOCATE_DEVICE_VIEW(qflx_surf,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(fsat,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(fcov,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(fracice,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(icefrac,         Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(eff_porosity,    Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(qflx_infl,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_surf, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_gross_infl_soil, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_gross_evap_soil, Array1DReal, numColumns)

    // ── RootWaterUpdate ──
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(rootr_col,       Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(qflx_rootsoi,    Array2DReal, numColumns, NLEVGRND)

    // ── HydrologyDrainage inputs ──
    ALLOCATE_DEVICE_VIEW(h2ocan_col,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(wa,              Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(begwb,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(total_plant_stored_h2o, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_drain_in,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_drain_perched_in, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_surf_in,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_surf_in, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_infl_in,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rsub_sat_in, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_lnd2ocn_in, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl_in,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq_col, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_irrig,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(f_surf_col,       Array1DReal, numColumns)

    // ── HydrologyDrainage outputs ──
    ALLOCATE_DEVICE_VIEW(h2osoi_vol,      Array2DReal, numColumns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(endwb,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_drain,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_drain_perched, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rsub_sat,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_lnd2ocn,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_u,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_r,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice_out, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_frz, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_irr_demand, Array1DReal, numColumns)
  }
};

} // namespace ELMXX

#endif // ELMXX_NATURAL_COLUMN_DATA_H
