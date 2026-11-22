#ifndef KELM_GLACIER_COLUMN_DATA_H
#define KELM_GLACIER_COLUMN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/ThermalLayerData.h"
#include "data_types/SnowSoilColumnData.h"
#include "biogeophys/FrictionVelocityData.h"

namespace KELM {

/// The glacier surface (glacier plan, G-D1): ELM's plain istice landunit,
/// one column per glacier landunit and one bare-ice patch per column, of
/// weight 1. The patch is merged into the column, as on the lake surface:
/// every view is indexed by packed glacier column c, and the patch-level
/// fields (fluxes, albedo, sabg_lyr, ...) are the column's.
///
/// A glacier column is a snow pack over NLEVGRND ice layers. It shares the
/// snow and layer structs (SnowSoilColumnData, ThermalLayerData), and so
/// the snow kernels, with the natural and urban surfaces, and keeps the
/// natural column's reversed snow index (slot 0 = the snow layer touching
/// the ice; SnowIndexing.h). It carries no soil hydrology: ELM keeps it out
/// of filter_hydrologyc, its soil properties are spval, and its runoff is
/// the water-balance residual qflx_qrgwl.
///
/// Field names match the natural containers', so the templated column and
/// patch kernels (BareGroundFluxesPatch, SurfaceRadiationPatch,
/// CanopyTemperatureColumnGlacier) run on this container directly.
// kELM-only: ELM keeps glacier columns in its global column arrays
struct GlacierColumnData {
  ThermalLayerData   thermal;   // ice layer temperatures and geometry, NLEVGRND layers
  SnowSoilColumnData snowsoil;  // snow, layer water, and the water fluxes on them

  // u10 and friction velocity for the coupler export; recomputed every
  // step, outside data_types/, so not restarted (as on the natural patch).
  FrictionVelocityDiagData fvdiag;

  // ── Topology (rank-local, rebuilt at init: TOPO in the restart registry) ──
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell) // ELM: col_pp%gridcell — column -> cell (0-based)
  DECLARE_DEVICE_VIEW(1DI4, col_topounit) // ELM: col_pp%topounit — column -> topounit (0-based; one per cell)
  DECLARE_DEVICE_VIEW(1DI4, col_pfti) // ELM: col_pp%pfti — first patch (the identity: one patch per column)
  DECLARE_DEVICE_VIEW(1DI4, patch_column) // ELM: veg_pp%column — patch -> column (the identity)
  DECLARE_DEVICE_VIEW(1DI4, patch_landunit) // ELM: veg_pp%landunit — patch -> landunit (the identity)

  // ── Constant column attributes, set at init ──
  DECLARE_DEVICE_VIEW(1DI4, col_active) // ELM: col_pp%active — 0/1
  DECLARE_DEVICE_VIEW(1DI4, patch_active) // ELM: veg_pp%active — 0/1 (= col_active)
  DECLARE_DEVICE_VIEW(1DI4, col_itype) // ELM: col_pp%itype — istice (3)
  DECLARE_DEVICE_VIEW(1DI4, lun_itype) // ELM: lun_pp%itype — istice (3)
  DECLARE_DEVICE_VIEW(1DI4, col_npfts) // ELM: col_pp%npfts — 1
  DECLARE_DEVICE_VIEW(1DI4, nlevbed) // ELM: col_pp%nlevbed — nlevgrnd on a glacier column
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno) // ELM: canopystate_vars%frac_veg_nosno_patch — 0 (bare ice)
  DECLARE_DEVICE_VIEW(1DReal, wtcol) // ELM: veg_pp%wtcol — 1

  // ── Forcing, gathered from the cell each step ──
  DECLARE_DEVICE_VIEW(1DReal, forc_t_col) // ELM: top_as%tbot — air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_th_col) // ELM: top_as%thbot — potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_q_col) // ELM: top_as%qbot — specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot_col) // ELM: top_as%pbot — pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_rho_col) // ELM: top_as%rhobot — air density [kg/m3]
  DECLARE_DEVICE_VIEW(1DReal, forc_u_col) // ELM: top_as%ubot — zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v_col) // ELM: top_as%vbot — meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, ugust_col) // ELM: top_as%ugust — gustiness [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad_col) // ELM: top_af%lwrad — downward longwave [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, forc_rain) // ELM: top_af%rain — rain [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow) // ELM: top_af%snow — snow [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, forc_solad) // ELM: top_af%solad — direct beam shortwave [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, forc_solai) // ELM: top_af%solai — diffuse shortwave [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt) // ELM: atm2lnd forc_hgt — reference height, pushed by the driver [m]
  DECLARE_DEVICE_VIEW(1DReal, coszen) // ELM: surfalb_vars%coszen_col — cosine of the solar zenith angle

  // ── Combined layer views (ELM order; mirrors of the split views, refreshed before use) ──
  DECLARE_DEVICE_VIEW(2DReal, t_soisno) // ELM: col_es%t_soisno [K]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq) // ELM: col_ws%h2osoi_liq [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice) // ELM: col_ws%h2osoi_ice [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, dz) // ELM: col_pp%dz [m]
  DECLARE_DEVICE_VIEW(2DReal, t_ssbef) // ELM: col_es%t_ssbef — temperatures at the start of the step [K]

  // ── SoilTemperature layout: snow, the standing-water node, ice (NLEVTOT_P1) ──
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_p1) // ELM: col_es%t_soisno, SoilTemperature layout [K]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_p1) // ELM: col_ws%h2osoi_liq, SoilTemperature layout [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_p1) // ELM: col_ws%h2osoi_ice, SoilTemperature layout [kg/m2]
  DECLARE_DEVICE_VIEW(2DReal, z_p1) // ELM: col_pp%z, SoilTemperature layout [m]
  DECLARE_DEVICE_VIEW(2DReal, zi_p1) // ELM: col_pp%zi, SoilTemperature layout [m]
  DECLARE_DEVICE_VIEW(2DReal, dz_p1) // ELM: col_pp%dz, SoilTemperature layout [m]

  // ── Surface energy state (CanopyTemperature) ──
  DECLARE_DEVICE_VIEW(1DReal, t_grnd) // ELM: col_es%t_grnd — ground temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc) // ELM: col_es%t_h2osfc — standing-water temperature (none on ice) [K]
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc_bef) // ELM: col_es%t_h2osfc_bef [K]
  DECLARE_DEVICE_VIEW(1DReal, emg) // ELM: col_es%emg — ground emissivity (0.97)
  DECLARE_DEVICE_VIEW(1DReal, htvp) // ELM: col_ef%htvp — latent heat of vaporization/sublimation [J/kg]
  DECLARE_DEVICE_VIEW(1DReal, zii) // ELM: col_pp%zii — convective boundary height [m]
  DECLARE_DEVICE_VIEW(1DReal, thv) // ELM: col_es%thv — virtual potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, z0mg) // ELM: frictionvel_vars%z0mg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hg) // ELM: frictionvel_vars%z0hg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg) // ELM: frictionvel_vars%z0qg_col [m]
  DECLARE_DEVICE_VIEW(1DReal, qg) // ELM: col_ws%qg — ground specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_snow) // ELM: col_ws%qg_snow [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_soil) // ELM: col_ws%qg_soil [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_h2osfc) // ELM: col_ws%qg_h2osfc [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, dqgdT) // ELM: col_ws%dqgdT [1/K]
  DECLARE_DEVICE_VIEW(1DReal, soilbeta) // ELM: soilstate_vars%soilbeta_col — 1 on a glacier
  DECLARE_DEVICE_VIEW(1DReal, soilalpha) // ELM: soilstate_vars%soilalpha_col — spval on a glacier
  DECLARE_DEVICE_VIEW(1DReal, h2osfc) // ELM: col_ws%h2osfc — standing water (0 on a glacier) [mm]
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc) // ELM: col_ws%frac_h2osfc — 0 on a glacier

  // ── The patch: forcing heights, roughness, turbulent fluxes (CanopyTemperature, BareGroundFluxes) ──
  DECLARE_DEVICE_VIEW(1DReal, thm) // ELM: energyflux_vars%thm_patch — intermediate potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch) // ELM: frictionvel_vars%forc_hgt_u_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_t_patch) // ELM: frictionvel_vars%forc_hgt_t_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_q_patch) // ELM: frictionvel_vars%forc_hgt_q_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, ram1) // ELM: frictionvel_vars%ram1_patch — aerodynamic resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, taux) // ELM: veg_ef%taux — zonal momentum flux [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, tauy) // ELM: veg_ef%tauy — meridional momentum flux [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd) // ELM: veg_ef%eflx_sh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot) // ELM: veg_ef%eflx_sh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_snow) // ELM: veg_ef%eflx_sh_snow [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_soil) // ELM: veg_ef%eflx_sh_soil [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_h2osfc) // ELM: veg_ef%eflx_sh_h2osfc [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_veg) // ELM: veg_ef%eflx_sh_veg — 0 (no canopy) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot) // ELM: veg_ef%eflx_lh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vege) // ELM: veg_ef%eflx_lh_vege — 0 [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_vegt) // ELM: veg_ef%eflx_lh_vegt — 0 [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd) // ELM: veg_ef%eflx_lh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd) // ELM: veg_ef%eflx_soil_grnd — ground heat flux [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out) // ELM: veg_ef%eflx_lwrad_out — emitted longwave [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net) // ELM: veg_ef%eflx_lwrad_net — net longwave [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi) // ELM: veg_wf%qflx_evap_soi [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot) // ELM: veg_wf%qflx_evap_tot [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_veg) // ELM: veg_wf%qflx_evap_veg — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg) // ELM: veg_wf%qflx_tran_veg — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_can) // ELM: veg_wf%qflx_evap_can — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_snow) // ELM: veg_wf%qflx_ev_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil) // ELM: veg_wf%qflx_ev_soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc) // ELM: veg_wf%qflx_ev_h2osfc [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd) // ELM: veg_wf%qflx_evap_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow) // ELM: veg_wf%qflx_sub_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow) // ELM: veg_wf%qflx_dew_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd) // ELM: veg_wf%qflx_dew_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq) // ELM: veg_wf%qflx_snwcp_liq — capped liquid [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice) // ELM: veg_wf%qflx_snwcp_ice — capped ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, dlrad) // ELM: veg_ef%dlrad — 0 (no canopy) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, ulrad) // ELM: veg_ef%ulrad — 0 [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, cgrnds) // ELM: veg_ef%cgrnds — d(sensible)/dT [W/m2/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrndl) // ELM: veg_ef%cgrndl — d(latent)/dT [kg/m2/s/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrnd) // ELM: veg_ef%cgrnd — d(total)/dT [W/m2/K]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m) // ELM: veg_es%t_ref2m — 2 m air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m) // ELM: veg_ws%q_ref2m — 2 m humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m) // ELM: veg_ws%rh_ref2m — 2 m relative humidity [%]
  DECLARE_DEVICE_VIEW(1DReal, errsoi_patch) // ELM: veg_ef%errsoi — patch energy error [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, h2ocan) // ELM: veg_ws%h2ocan — 0 (no canopy) [mm]

  // ── Radiation (SurfaceAlbedo, SurfaceRadiation) ──
  DECLARE_DEVICE_VIEW(2DReal, albgrd) // ELM: surfalb_vars%albgrd_col — ground albedo, direct
  DECLARE_DEVICE_VIEW(2DReal, albgri) // ELM: surfalb_vars%albgri_col — ground albedo, diffuse
  DECLARE_DEVICE_VIEW(2DReal, albsod) // ELM: surfalb_vars%albsod_col — ice albedo, direct (albice)
  DECLARE_DEVICE_VIEW(2DReal, albsoi) // ELM: surfalb_vars%albsoi_col — ice albedo, diffuse (albice)
  DECLARE_DEVICE_VIEW(2DReal, albsnd_hst) // ELM: surfalb_vars%albsnd_hst_col — snow albedo, direct
  DECLARE_DEVICE_VIEW(2DReal, albsni_hst) // ELM: surfalb_vars%albsni_hst_col — snow albedo, diffuse
  DECLARE_DEVICE_VIEW(2DReal, flx_absdv) // ELM: surfalb_vars%flx_absdv_col — SNICAR absorption, direct VIS (ELM order)
  DECLARE_DEVICE_VIEW(2DReal, flx_absdn) // ELM: surfalb_vars%flx_absdn_col — direct NIR
  DECLARE_DEVICE_VIEW(2DReal, flx_absiv) // ELM: surfalb_vars%flx_absiv_col — diffuse VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absin) // ELM: surfalb_vars%flx_absin_col — diffuse NIR
  DECLARE_DEVICE_VIEW(2DReal, albd) // ELM: surfalb_vars%albd_patch — surface albedo, direct
  DECLARE_DEVICE_VIEW(2DReal, albi) // ELM: surfalb_vars%albi_patch — surface albedo, diffuse
  DECLARE_DEVICE_VIEW(2DReal, fabd) // ELM: surfalb_vars%fabd_patch — canopy absorbed, direct (0)
  DECLARE_DEVICE_VIEW(2DReal, fabi) // ELM: surfalb_vars%fabi_patch — canopy absorbed, diffuse (0)
  DECLARE_DEVICE_VIEW(2DReal, ftdd) // ELM: surfalb_vars%ftdd_patch — transmitted direct-direct (1)
  DECLARE_DEVICE_VIEW(2DReal, ftid) // ELM: surfalb_vars%ftid_patch — transmitted direct-diffuse (0)
  DECLARE_DEVICE_VIEW(2DReal, ftii) // ELM: surfalb_vars%ftii_patch — transmitted diffuse-diffuse (1)
  DECLARE_DEVICE_VIEW(1DReal, sabg) // ELM: solarabs_vars%sabg_patch — absorbed by the ground [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sabv) // ELM: solarabs_vars%sabv_patch — absorbed by vegetation (0) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsa) // ELM: solarabs_vars%fsa_patch — absorbed [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr) // ELM: surfrad_vars%fsr_patch — reflected [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sabg_soil) // ELM: solarabs_vars%sabg_soil_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sabg_snow) // ELM: solarabs_vars%sabg_snow_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk) // ELM: SoilTemperature local sabg_chk [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr) // ELM: solarabs_vars%sabg_lyr_patch — by layer (kELM snow slots, then ice layer 1) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sabg_pen) // ELM: solarabs_vars%sabg_pen_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, parveg) // ELM: surfrad_vars%parveg_patch (0) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_vis_d) // ELM: surfrad_vars%fsds_vis_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d) // ELM: surfrad_vars%fsds_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_vis_i) // ELM: surfrad_vars%fsds_vis_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i) // ELM: surfrad_vars%fsds_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_d) // ELM: surfrad_vars%fsr_vis_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d) // ELM: surfrad_vars%fsr_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_i) // ELM: surfrad_vars%fsr_vis_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i) // ELM: surfrad_vars%fsr_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, sub_surf_abs_SW) // ELM: solarabs_vars%sub_surf_abs_SW_col

  // ── Ground heat flux and SoilTemperature ──
  DECLARE_DEVICE_VIEW(1DReal, hs_soil) // ELM: SoilTemperature local hs_soil [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, hs_top_snow) // ELM: SoilTemperature local hs_top_snow [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, hs_h2osfc) // ELM: SoilTemperature local hs_h2osfc [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, dhsdT) // ELM: SoilTemperature local dhsdT [W/m2/K]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr_col) // ELM: solarabs_vars%sabg_lyr_patch, p2c [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_bot) // ELM: col_ef%eflx_bot — bottom heat flux (0) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_tran_veg_col) // ELM: col_wf%qflx_tran_veg — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, xmf) // ELM: col_ef%xmf — phase-change heat flux [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, fact) // ELM: col_es%fact — dt/cv factor
  DECLARE_DEVICE_VIEW(1DReal, dz_h2osfc) // ELM: SoilTemperature local dz_h2osfc [m]
  DECLARE_DEVICE_VIEW(1DReal, c_h2osfc) // ELM: col_es%c_h2osfc
  DECLARE_DEVICE_VIEW(1DReal, xmf_h2osfc) // ELM: col_ef%xmf_h2osfc [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_h2osfc_to_snow) // ELM: col_ef%eflx_h2osfc_to_snow [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_to_ice) // ELM: col_wf%qflx_h2osfc_to_ice [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, qflx_snofrz_lyr) // ELM: col_wf%qflx_snofrz_lyr — ELM order [kg/m2/s]

  // ── Column water fluxes and balances ──
  DECLARE_DEVICE_VIEW(1DReal, h2ocan_col) // ELM: col_ws%h2ocan — 0 [mm]
  DECLARE_DEVICE_VIEW(1DReal, h2osno_old) // ELM: col_ws%h2osno_old — snow at the start of the step [mm]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd) // ELM: veg_wf%qflx_prec_grnd — precipitation reaching the ground [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd_col) // ELM: col_wf%qflx_prec_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_intr) // ELM: veg_wf%qflx_prec_intr — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd_patch) // ELM: veg_wf%qflx_rain_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch) // ELM: veg_wf%qflx_snow_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_h2osfc) // ELM: col_wf%qflx_snow_h2osfc — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, fwet) // ELM: canopystate_vars%fwet_patch — 0
  DECLARE_DEVICE_VIEW(1DReal, fdry) // ELM: canopystate_vars%fdry_patch — 0
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot_col) // ELM: col_wf%qflx_evap_tot [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice_col) // ELM: col_wf%qflx_snwcp_ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq_col) // ELM: col_wf%qflx_snwcp_liq [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil_col) // ELM: col_wf%qflx_ev_soil [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc_col) // ELM: col_wf%qflx_ev_h2osfc [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, errsoi_col) // ELM: col_ef%errsoi — column energy error [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, begwb) // ELM: col_ws%begwb — water at the start of the step [mm]
  DECLARE_DEVICE_VIEW(1DReal, endwb) // ELM: col_ws%endwb — water at the end of the step [mm]
  DECLARE_DEVICE_VIEW(1DReal, errh2o) // ELM: col_ws%errh2o — water balance error [mm]
  DECLARE_DEVICE_VIEW(1DReal, dwb) // ELM: col_wf%dwb — change in water mass [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, wbal_inv) // kELM-only: scratch, the water inventory (BalanceCheck)
  DECLARE_DEVICE_VIEW(1DReal, errh2osno) // ELM: col_ws%errh2osno — snow balance error [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_sources) // ELM: col_wf%snow_sources [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, snow_sinks) // ELM: col_wf%snow_sinks [mm/s]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol) // ELM: col_ws%h2osoi_vol — volumetric water [m3/m3]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_liq_depth_intg) // ELM: col_ws%h2osoi_liq_depth_intg [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, h2osoi_ice_depth_intg) // ELM: col_ws%h2osoi_ice_depth_intg [kg/m2]
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl) // ELM: col_wf%qflx_qrgwl — glacier runoff, the water-balance residual [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_runoff) // ELM: col_wf%qflx_runoff — total runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain) // ELM: col_wf%qflx_drain — 0 on a glacier [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched) // ELM: col_wf%qflx_drain_perched — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf) // ELM: col_wf%qflx_surf — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_h2osfc_surf) // ELM: col_wf%qflx_h2osfc_surf — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_infl) // ELM: col_wf%qflx_infl — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rsub_sat) // ELM: col_wf%qflx_rsub_sat — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn) // ELM: col_wf%qflx_lnd2ocn — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_irr_demand) // ELM: col_wf%qflx_irr_demand — 0 [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_frz) // ELM: col_wf%qflx_glcice_frz — 0 without CISM coupling [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_frz_diag) // ELM: col_wf%qflx_glcice_frz_diag — ice growth, h0 QICE_FRZ [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_melt_diag) // ELM: col_wf%qflx_glcice_melt_diag — ice melt, h0 QICE_MELT [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_glcice_diag) // ELM: col_wf%qflx_glcice_diag — growth - melt, h0 QICE [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, errsol) // ELM: veg_ef%errsol — solar balance error [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errlon) // ELM: veg_ef%errlon — longwave balance error [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errseb) // ELM: veg_ef%errseb — surface energy balance error [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, netrad) // ELM: veg_ef%netrad — net radiation [W/m2]

  GlacierColumnData() = default;

  explicit GlacierColumnData(int nc)
      : thermal(nc, NLEVGRND), snowsoil(nc, NLEVGRND) {
    fvdiag.Allocate(nc);

    // Topology (rank-local, rebuilt at init: TOPO in the restart registry)
    ALLOCATE_DEVICE_VIEW_INT(col_gridcell, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_topounit, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_pfti, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(patch_column, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(patch_landunit, Array1DI4, nc)

    // Constant column attributes, set at init
    ALLOCATE_DEVICE_VIEW_INT(col_active, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(patch_active, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_itype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(lun_itype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(col_npfts, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(nlevbed, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_INT(frac_veg_nosno, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW(wtcol, Array1DReal, nc)

    // Forcing, gathered from the cell each step
    ALLOCATE_DEVICE_VIEW(forc_t_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_th_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_q_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_pbot_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rho_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_u_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_v_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ugust_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_lwrad_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_rain, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_solad, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_solai, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_hgt, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(coszen, Array1DReal, nc)

    // Combined layer views (ELM order; mirrors of the split views, refreshed before use)
    ALLOCATE_DEVICE_VIEW(t_soisno, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_ssbef, Array2DReal, nc, NLEVTOT)

    // SoilTemperature layout: snow, the standing-water node, ice (NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(t_soisno_p1, Array2DReal, nc, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_p1, Array2DReal, nc, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_p1, Array2DReal, nc, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(z_p1, Array2DReal, nc, NLEVTOT_P1)
    ALLOCATE_DEVICE_VIEW(zi_p1, Array2DReal, nc, NLEVTOT_P1 + 1)
    ALLOCATE_DEVICE_VIEW(dz_p1, Array2DReal, nc, NLEVTOT_P1)

    // Surface energy state (CanopyTemperature)
    ALLOCATE_DEVICE_VIEW(t_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_h2osfc_bef, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(emg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(htvp, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(zii, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(thv, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0mg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0hg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(z0qg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qg_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qg_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qg_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dqgdT, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(soilbeta, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(soilalpha, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc, Array1DReal, nc)

    // The patch: forcing heights, roughness, turbulent fluxes (CanopyTemperature, BareGroundFluxes)
    ALLOCATE_DEVICE_VIEW(thm, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_t_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(forc_hgt_q_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ram1, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(taux, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(tauy, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_sh_veg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vege, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vegt, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_veg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_can, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_ev_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dlrad, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(ulrad, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(cgrnds, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(cgrndl, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(cgrnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(t_ref2m, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(q_ref2m, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(rh_ref2m, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errsoi_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2ocan, Array1DReal, nc)

    // Radiation (SurfaceAlbedo, SurfaceRadiation)
    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsod, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsoi, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsnd_hst, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albsni_hst, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(flx_absdv, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absdn, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absiv, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(flx_absin, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(albd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albi, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(fabd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(fabi, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftdd, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftid, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftii, Array2DReal, nc, NUMRAD)
    ALLOCATE_DEVICE_VIEW(sabg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabv, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsa, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_chk, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_lyr, Array2DReal, nc, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(sabg_pen, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(parveg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_vis_d, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_vis_i, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_vis_d, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_vis_i, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sub_surf_abs_SW, Array1DReal, nc)

    // Ground heat flux and SoilTemperature
    ALLOCATE_DEVICE_VIEW(hs_soil, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(hs_top_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(hs_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dhsdT, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(sabg_lyr_col, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(eflx_bot, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(xmf, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fact, Array2DReal, nc, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(c_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(xmf_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(eflx_h2osfc_to_snow, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_to_ice, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DReal, nc, NLEVSNO)

    // Column water fluxes and balances
    ALLOCATE_DEVICE_VIEW(h2ocan_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osno_old, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_prec_intr, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snow_h2osfc, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fwet, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(fdry, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errsoi_col, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(begwb, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(endwb, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errh2o, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(dwb, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(wbal_inv, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errh2osno, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_sources, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(snow_sinks, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_vol, Array2DReal, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_runoff, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_drain, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_drain_perched, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_surf, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_surf, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_infl, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_rsub_sat, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_lnd2ocn, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_irr_demand, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_frz, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_frz_diag, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_melt_diag, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_diag, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errsol, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errlon, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(errseb, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(netrad, Array1DReal, nc)
  }
};

} // namespace KELM

#endif // KELM_GLACIER_COLUMN_DATA_H
