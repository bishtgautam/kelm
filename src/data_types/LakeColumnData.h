#ifndef KELM_LAKE_COLUMN_DATA_H
#define KELM_LAKE_COLUMN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "biogeophys/FrictionVelocityData.h"

namespace KELM {

/// Persistent per-column state of the lake surface: kELM's lake landunit,
/// a peer of the natural columns and the urban surface records (plan Stage
/// 6.5, L-D1).
///
/// One column per lake landunit, packed 0:numColumns-1 in ascending Fortran
/// subgrid order. The coupled lake kernels (kELMCompute*Lake) build their
/// per-kernel *Data views from these, so every field LakeFluxes,
/// LakeTemperature and LakeHydrology share -- the snow geometry above all --
/// lives here exactly once.
///
/// LAYER CONVENTION. Unlike naturalCol, lake keeps ELM's combined snow+ground
/// index space, because that is what the validated lake kernels consume:
///   NLEVTOT arrays   slot j <-> ELM layer j - NLEVSNO + 1 (0..4 snow, 5.. ground)
///   zi (NLEVTOT+1)   slot i <-> ELM zi(i - NLEVSNO); zi(NLEVSNO) = 0 is the
///                    snow/ground interface (LakeHydrology's convention)
/// LakeTemperature indexes zi as the BOTTOM interface of layer j, one slot
/// earlier, so kELMComputeLakeTemperatureLake hands it the shifted copy
/// `zi_lt` rather than `zi` itself.
///
/// FORCING is indexed by lake column: the kernels' "topounit" and "gridcell"
/// for a lake column are the column itself. It is gathered on the device each
/// step from the lake column's cell (`cell`, by col_gridcell), the same
/// forcing every surface of the cell reads.
struct LakeColumnData {
  int numColumns = 0;

  // ── Topology (rank-local, rebuilt at init) ───────────────────────────
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell) // ELM: col_pp%gridcell — 0-based local cell
  DECLARE_DEVICE_VIEW(1DI4, col_topounit) // ELM: col_pp%topounit — lake kernels' topounit = this column

  // ── Static: lake geometry and parameters ─────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, lakedepth) // ELM: col_pp%lakedepth [m]
  DECLARE_DEVICE_VIEW(1DReal, lakefetch) // ELM: lakestate_vars%lakefetch_col [m]; <0 -> depth-based default
  DECLARE_DEVICE_VIEW(1DReal, etal)      // ELM: lakestate_vars%etal_col [1/m]; <0 -> default
  DECLARE_DEVICE_VIEW(2DReal, dz_lake)   // ELM: col_pp%dz_lake (C, NLEVLAK) [m]
  DECLARE_DEVICE_VIEW(2DReal, z_lake)    // ELM: col_pp%z_lake (C, NLEVLAK) [m]

  // ── Static: soil under the lake (ELM SoilStateType, lake block) ──────
  DECLARE_DEVICE_VIEW(2DReal, watsat) // ELM: soilstate_vars%watsat_col (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, tksatu) // ELM: soilstate_vars%tksatu_col (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, tkmg)   // ELM: soilstate_vars%tkmg_col (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, tkdry)  // ELM: soilstate_vars%tkdry_col (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, csol)   // ELM: soilstate_vars%csol_col (C, NLEVGRND)

  // ── Prognostic: lake ─────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(2DReal, t_lake)       // ELM: col_es%t_lake (C, NLEVLAK) [K]
  DECLARE_DEVICE_VIEW(2DReal, lake_icefrac) // ELM: lakestate_vars%lake_icefrac_col (C, NLEVLAK)
  DECLARE_DEVICE_VIEW(1DReal, savedtke1)    // ELM: lakestate_vars%savedtke1_col [W/m/K]
  DECLARE_DEVICE_VIEW(1DReal, ust_lake)     // ELM: lakestate_vars%ust_lake_col [m/s]
  DECLARE_DEVICE_VIEW(1DReal, z0mg)         // ELM: frictionvel_vars%z0mg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)       // ELM: col_es%t_grnd [K]

  // ── Prognostic: snow and ground (ELM combined index space) ───────────
  DECLARE_DEVICE_VIEW(1DI4,   snl)         // ELM: col_pp%snl
  DECLARE_DEVICE_VIEW(1DReal, h2osno)      // ELM: col_ws%h2osno [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)  // ELM: col_ws%snow_depth [m]
  DECLARE_DEVICE_VIEW(2DReal, dz)          // ELM: col_pp%dz (C, NLEVTOT) [m]
  DECLARE_DEVICE_VIEW(2DReal, z)           // ELM: col_pp%z (C, NLEVTOT) [m]
  DECLARE_DEVICE_VIEW(2DReal, zi)          // ELM: col_pp%zi (C, NLEVTOT+1) [m]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)    // ELM: col_es%t_soisno (C, NLEVTOT) [K]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)  // ELM: col_ws%h2osoi_liq (C, NLEVTOT) [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)  // ELM: col_ws%h2osoi_ice (C, NLEVTOT) [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, frac_iceold) // ELM: col_ws%frac_iceold (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DI4,   imelt)       // ELM: col_ef%imelt (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, snw_rds)     // ELM: col_ws%snw_rds (C, NLEVSNO) [um]
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)  // ELM: col_ws%do_capsnow
  // Aerosol in the lake snow, per species (C, NLEVSNO), ELM order.
  DECLARE_DEVICE_VIEW(2DReal, mss_bcphi) // ELM: aerosol_vars%mss_bcphi_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_bcpho) // ELM: aerosol_vars%mss_bcpho_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_ocphi) // ELM: aerosol_vars%mss_ocphi_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_ocpho) // ELM: aerosol_vars%mss_ocpho_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_dst1) // ELM: aerosol_vars%mss_dst1_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_dst2) // ELM: aerosol_vars%mss_dst2_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_dst3) // ELM: aerosol_vars%mss_dst3_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, mss_dst4) // ELM: aerosol_vars%mss_dst4_col [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, forc_aer)    // ELM: atm2lnd_vars%forc_aer_grc (C, 14) [kg/m2/s], gathered
  DECLARE_DEVICE_VIEW(1DReal, flx_bc_dep)  // ELM: aerosol_vars%flx_bc_dep_col [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_oc_dep)  // ELM: aerosol_vars%flx_oc_dep_col [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_dst_dep) // ELM: aerosol_vars%flx_dst_dep_col [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DI4,   in_snow_filter) // kELM-only: LakeHydrology's snow-filter membership (scratch)

  // ── Inter-kernel flows (column) ──────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, ks)             // ELM: lakestate_vars%ks_col
  DECLARE_DEVICE_VIEW(1DReal, ws)             // ELM: lakestate_vars%ws_col [m/s]
  DECLARE_DEVICE_VIEW(1DReal, lake_raw)       // ELM: lakestate_vars%lake_raw_col [s/m]
  DECLARE_DEVICE_VIEW(1DReal, betaprime)      // ELM: lakestate_vars%betaprime_col
  DECLARE_DEVICE_VIEW(1DReal, z0hg)           // ELM: frictionvel_vars%z0hg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg)           // ELM: frictionvel_vars%z0qg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)   // ELM: col_wf%qflx_snomelt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt) // ELM: col_wf%qflx_snow_melt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, eflx_snomelt)   // ELM: col_ef%eflx_snomelt [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snofrz)    // ELM: col_wf%qflx_snofrz [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, qflx_snofrz_lyr) // ELM: col_wf%qflx_snofrz_lyr (C, NLEVSNO) [kg/m2/s]
  DECLARE_DEVICE_VIEW(2DReal, zi_lt)          // kELM-only: zi shifted to LakeTemperature's convention (C, NLEVTOT)

  // ── Diagnostics (column) ─────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, lake_icethick)  // ELM: lakestate_vars%lake_icethick_col [m]
  DECLARE_DEVICE_VIEW(1DReal, lakeresist)     // ELM: lakestate_vars%lakeresist_col [s/m]
  DECLARE_DEVICE_VIEW(1DReal, hc_soi)         // ELM: col_es%hc_soi [MJ/m2]
  DECLARE_DEVICE_VIEW(1DReal, hc_soisno)      // ELM: col_es%hc_soisno [MJ/m2]
  DECLARE_DEVICE_VIEW(1DReal, errsoi)         // ELM: col_ef%errsoi [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)     // ELM: col_ws%h2osoi_vol (C, NLEVGRND)

  // ── Water balance and LakeHydrology outputs (column) ─────────────────
  DECLARE_DEVICE_VIEW(1DReal, begwb)                 // ELM: col_ws%begwb [mm]
  DECLARE_DEVICE_VIEW(1DReal, endwb)                 // ELM: col_ws%endwb [mm]
  DECLARE_DEVICE_VIEW(1DReal, errh2o)                // ELM: col_wf%errh2o [mm]
  DECLARE_DEVICE_VIEW(1DReal, dwb)                   // ELM: col_wf%dwb [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, h2osno_old)            // ELM: col_ws%h2osno_old [mm]
  DECLARE_DEVICE_VIEW(1DReal, errh2osno)             // ELM: col_ws%errh2osno [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_sources)          // ELM: col_wf%snow_sources [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snow_sinks)            // ELM: col_wf%snow_sinks [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_liq_depth_intg) // ELM: col_ws%h2osoi_liq_depth_intg [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_ice_depth_intg) // ELM: col_ws%h2osoi_ice_depth_intg [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)            // ELM: col_wf%qflx_qrgwl [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff)           // ELM: col_wf%qflx_runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf)             // ELM: col_wf%qflx_surf [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)            // ELM: col_wf%qflx_drain [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_top_soil)         // ELM: col_wf%qflx_top_soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sl_top_soil)      // ELM: col_wf%qflx_sl_top_soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodc)           // ELM: col_wf%qflx_floodc [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl)             // ELM: col_wf%qflx_infl [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snowice)               // ELM: col_ws%snowice [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, snowliq)               // ELM: col_ws%snowliq [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, h2osno_top)            // ELM: col_ws%h2osno_top [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)          // ELM: col_ws%frac_sno_eff
  DECLARE_DEVICE_VIEW(1DReal, snot_top)              // ELM: col_ws%snot_top [K]
  DECLARE_DEVICE_VIEW(1DReal, dTdz_top)              // ELM: col_ws%dTdz_top [K/m]
  DECLARE_DEVICE_VIEW(1DReal, snw_rds_top)           // ELM: col_ws%snw_rds_top [um]
  DECLARE_DEVICE_VIEW(1DReal, sno_liq_top)           // ELM: col_ws%sno_liq_top

  // ── Forcing, gathered per step (indexed by lake column) ──────────────
  DECLARE_DEVICE_VIEW(1DReal, forc_t)      // ELM: top_as%tbot [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_th)     // ELM: top_as%thbot [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_q)      // ELM: top_as%qbot [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot)   // ELM: top_as%pbot [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_rho)    // ELM: top_as%rhobot [kg/m3]
  DECLARE_DEVICE_VIEW(1DReal, forc_u)      // ELM: top_as%ubot [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v)      // ELM: top_as%vbot [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad)  // ELM: top_af%lwrad [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)   // ELM: top_af%rain [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)   // ELM: top_af%snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_floodg) // ELM: atm2lnd_vars%forc_flood_grc [mm/s]; 0, no flooding
  DECLARE_DEVICE_VIEW(1DReal, lat)         // ELM: grc_pp%lat [radians]
  DECLARE_DEVICE_VIEW(1DReal, coszen)      // ELM: surfalb_vars%coszen_col

  // ── Ground albedo (column, NUMRAD) ───────────────────────────────────
  DECLARE_DEVICE_VIEW(2DReal, albgrd) // ELM: surfalb_vars%albgrd_col
  DECLARE_DEVICE_VIEW(2DReal, albgri) // ELM: surfalb_vars%albgri_col
  DECLARE_DEVICE_VIEW(2DReal, albsod) // ELM: surfalb_vars%albsod_col
  DECLARE_DEVICE_VIEW(2DReal, albsoi) // ELM: surfalb_vars%albsoi_col
  DECLARE_DEVICE_VIEW(2DReal, albsnd) // ELM: surfalb_vars%albsnd_col (SNICAR, direct)
  DECLARE_DEVICE_VIEW(2DReal, albsni) // ELM: surfalb_vars%albsni_col (SNICAR, diffuse)
  // SNICAR's per-layer absorbed fraction, weighted for a lake column
  // (ELM SurfaceAlbedo, "subgridflag == 0 .or. is_lake" branch, frac_sno = 0):
  // (C, NLEVSNO+1), slot i <-> ELM layer i - NLEVSNO + 1, like sabg_lyr.
  DECLARE_DEVICE_VIEW(2DReal, flx_absdv) // ELM: surfalb_vars%flx_absdv_col
  DECLARE_DEVICE_VIEW(2DReal, flx_absdn) // ELM: surfalb_vars%flx_absdn_col
  DECLARE_DEVICE_VIEW(2DReal, flx_absiv) // ELM: surfalb_vars%flx_absiv_col
  DECLARE_DEVICE_VIEW(2DReal, flx_absin) // ELM: surfalb_vars%flx_absin_col

  // ── Formerly the lake patch (merged 2026-11-19) ──────────────────────
  // ELM puts exactly one patch, of weight 1, on each lake column, so its
  // patch-level fields live here, indexed by lake column. The ELM names
  // below still say _patch where ELM keeps the variable on the patch.
  //
  // sabg_lyr follows the lake kernels' convention: (C, NLEVSNO+1), slot i
  // <-> ELM layer i - NLEVSNO + 1, so slot NLEVSNO is the top ground layer.
  // ── Radiation in (forcing pushed per step, albedo from the albedo pass) ─
  DECLARE_DEVICE_VIEW(2DReal, forc_solad) // ELM: top_af%solad (C, NUMRAD) [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, forc_solai) // ELM: top_af%solai (C, NUMRAD) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt)   // ELM: atm2lnd_vars%forc_hgt_grc — reference height [m]
  DECLARE_DEVICE_VIEW(2DReal, albd)       // ELM: surfalb_vars%albd_patch (C, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, albi)       // ELM: surfalb_vars%albi_patch (C, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftdd)       // ELM: surfalb_vars%ftdd_patch (C, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftid)       // ELM: surfalb_vars%ftid_patch (C, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftii)       // ELM: surfalb_vars%ftii_patch (C, NUMRAD)

  // ── SurfaceRadiation outputs ─────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, sabg)       // ELM: solarabs_vars%sabg_patch [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr)   // ELM: solarabs_vars%sabg_lyr_patch (C, NLEVSNO+1) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsa)        // ELM: solarabs_vars%fsa_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr)        // ELM: surfalb_vars%fsr_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d) // ELM: solarabs_vars%fsds_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i) // ELM: solarabs_vars%fsds_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)  // ELM: solarabs_vars%fsr_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)  // ELM: solarabs_vars%fsr_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_d)  // ELM: solarabs_vars%fsr_vis_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_i)  // ELM: solarabs_vars%fsr_vis_i_patch [W/m2]

  // ── Reference heights (ELM CanopyTemperature, istdlak branch) ────────
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch) // ELM: frictionvel_vars%forc_hgt_u_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_t_patch) // ELM: frictionvel_vars%forc_hgt_t_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_q_patch) // ELM: frictionvel_vars%forc_hgt_q_patch [m]

  // ── LakeFluxes / LakeTemperature energy fluxes ───────────────────────
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)   // ELM: veg_ef%eflx_sh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)    // ELM: veg_ef%eflx_sh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd)   // ELM: veg_ef%eflx_lh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)    // ELM: veg_ef%eflx_lh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out) // ELM: veg_ef%eflx_lwrad_out [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net) // ELM: veg_ef%eflx_lwrad_net [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)      // ELM: veg_ef%eflx_gnet [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd) // ELM: veg_ef%eflx_soil_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_grnd_lake) // ELM: veg_ef%eflx_grnd_lake [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, taux)           // ELM: veg_ef%taux [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, tauy)           // ELM: veg_ef%tauy [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, ram1)           // ELM: frictionvel_vars%ram1_patch [s/m]
  DECLARE_DEVICE_VIEW(1DReal, ram1_lake)      // ELM: lakestate_vars%ram1_lake_patch [s/m]
  FrictionVelocityDiagData fvdiag;            // u10_elm, fv for the coupler export; not restarted
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)        // ELM: veg_es%t_ref2m [K]
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m)        // ELM: veg_ws%q_ref2m [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m)       // ELM: veg_ws%rh_ref2m [%]
  DECLARE_DEVICE_VIEW(1DReal, t_veg)          // ELM: veg_es%t_veg [K]
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk)       // kELM-only: LakeFluxes' sabg cross-check [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errsol)         // ELM: veg_ef%errsol [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errlon)         // ELM: veg_ef%errlon [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errseb)         // ELM: veg_ef%errseb [W/m2]

  // ── Water fluxes ─────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)        // ELM: veg_wf%qflx_evap_soi [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)        // ELM: veg_wf%qflx_evap_tot [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)       // ELM: veg_wf%qflx_prec_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch) // ELM: veg_wf%qflx_snow_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)       // ELM: veg_wf%qflx_rain_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)       // ELM: veg_wf%qflx_evap_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)        // ELM: veg_wf%qflx_sub_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)        // ELM: veg_wf%qflx_dew_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)        // ELM: veg_wf%qflx_dew_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)       // ELM: veg_wf%qflx_snwcp_ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)       // ELM: veg_wf%qflx_snwcp_liq [mm/s]

  LakeColumnData() = default;

  explicit LakeColumnData(int numColumns) : numColumns(numColumns) {
    const int nc = numColumns > 0 ? numColumns : 1;
    ALLOCATE_DEVICE_VIEW_INT(col_gridcell, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_topounit, Array1DI4, nc)

    ALLOCATE_DEVICE_VIEW(lakedepth, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lakefetch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(etal,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dz_lake,   Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(z_lake,    Array2DReal, nc, NLEVLAK)

    ALLOCATE_DEVICE_VIEW(watsat, Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tksatu, Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkmg,   Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkdry,  Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(csol,   Array2DReal, nc, NLEVGRND)

    ALLOCATE_DEVICE_VIEW(t_lake,       Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(lake_icefrac, Array2DReal, nc, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(savedtke1,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ust_lake,     Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0mg,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_grnd,       Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(h2osno,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_depth,  Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dz,          Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(z,           Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(zi,          Array2DReal, nc, NLEVTOT + 1)
    ALLOCATE_DEVICE_VIEW(t_soisno,    Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,  Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,  Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(frac_iceold, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW_INT(imelt,   Array2DI4,   nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(snw_rds,     Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(mss_bcphi, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_bcpho, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocphi, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_ocpho, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst1, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst2, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst3, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(mss_dst4, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(forc_aer, Array2DReal, nc, 14)
    ALLOCATE_DEVICE_VIEW(flx_bc_dep, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(flx_oc_dep, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(flx_dst_dep, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW_INT(in_snow_filter, Array1DI4, nc)

    ALLOCATE_DEVICE_VIEW(ks,             Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ws,             Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lake_raw,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(betaprime,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0hg,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0qg,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_snomelt,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DReal, nc, NLEVSNO)
    ALLOCATE_DEVICE_VIEW(zi_lt,          Array2DReal, nc, NLEVTOT)

    ALLOCATE_DEVICE_VIEW(lake_icethick, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lakeresist,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(hc_soi,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(hc_soisno,     Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errsoi,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_vol,    Array2DReal, nc, NLEVGRND)

    ALLOCATE_DEVICE_VIEW(begwb,                 Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(endwb,                 Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errh2o,                Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dwb,                   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osno_old, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errh2osno, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_sources, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_sinks, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl,            Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_runoff,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_surf,             Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_drain,            Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_top_soil,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_sl_top_soil,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_floodc,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_infl,             Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snowice,               Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snowliq,               Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osno_top,            Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,          Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snot_top,              Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dTdz_top,              Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snw_rds_top,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sno_liq_top,           Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW(forc_t,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_th,     Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_q,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_pbot,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rho,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_u,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_v,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_lwrad,  Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rain,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_snow,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_floodg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lat,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(coszen,      Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsod, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsoi, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsnd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsni, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(flx_absdv, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absdn, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absiv, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absin, Array2DReal, nc, NLEVSNO + 1)

    // Formerly the lake patch: one per lake column.

    ALLOCATE_DEVICE_VIEW(forc_solad, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_solai, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_hgt,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(albd,       Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albi,       Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftdd,       Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftid,       Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftii,       Array2DReal, nc, NUMRAD)

    ALLOCATE_DEVICE_VIEW(sabg,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_lyr,   Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(fsa,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d,  Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i,  Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_vis_d,  Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_vis_i,  Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_t_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_q_patch, Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd,   Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot,    Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_gnet,      Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_grnd_lake, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(taux,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(tauy,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ram1,           Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ram1_lake,      Array1DReal, nc)
    fvdiag.Allocate(nc);
    ALLOCATE_DEVICE_VIEW(t_ref2m,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(q_ref2m,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(rh_ref2m,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_veg,          Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_chk,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errsol,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errlon,         Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errseb,         Array1DReal, nc)

    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,        Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice,       Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq,       Array1DReal, nc)
  }
};

} // namespace KELM

#endif // KELM_LAKE_COLUMN_DATA_H
