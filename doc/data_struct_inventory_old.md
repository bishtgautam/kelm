# ELMxx Data Struct Field Inventory

> Auto-generated catalog of all `*Data.h` structs for building a unified IntegrationState.

## Dimension Constants (from Constants.h)

| Constant | Value | Description |
|----------|-------|-------------|
| NUMRAD | 2 | Radiation bands (VIS, NIR) |
| NLEVSNO | 5 | Max snow layers |
| NLEVSOI | 10 | Hydrologically active soil layers |
| NLEVGRND | 15 | Total soil + bedrock layers |
| NLEVTOT | 20 | Snow + soil (NLEVSNO + NLEVGRND) |
| NLEVTOT_P1 | 21 | Snow + SSW + soil (NLEVSNO + 1 + NLEVGRND) |
| NLEVLAK | 10 | Lake layers |
| NLEVURB | 5 | Urban building/road layers |
| CANOPY_FLUX_ITMAX | 41 | Max N-R iterations |

---

## 1. NaturalPatchData (patch-level)

**Constructor:** `NaturalPatchData(int numPatches)`

| Field | Type | Dim2 | Section | I/O |
|-------|------|------|---------|-----|
| patch_column | 1DI4 | — | topology | in |
| forc_solad | 2DReal | NUMRAD | SurfRad | in |
| forc_solai | 2DReal | NUMRAD | SurfRad | in |
| albd | 2DReal | NUMRAD | SurfRad | in |
| albi | 2DReal | NUMRAD | SurfRad | in |
| fabd | 2DReal | NUMRAD | SurfRad | in |
| fabi | 2DReal | NUMRAD | SurfRad | in |
| ftdd | 2DReal | NUMRAD | SurfRad | in |
| ftid | 2DReal | NUMRAD | SurfRad | in |
| ftii | 2DReal | NUMRAD | SurfRad | in |
| elai | 1DReal | — | SurfRad | in |
| esai | 1DReal | — | CanHyd | in |
| dewmx | 1DReal | — | CanHyd | in |
| frac_veg_nosno | 1DI4 | — | CanHyd | in |
| h2ocan | 1DReal | — | CanHyd | in/out |
| forc_rain | 1DReal | — | CanHyd | in |
| forc_snow | 1DReal | — | CanHyd | in |
| forc_t | 1DReal | — | CanHyd | in |
| wtcol | 1DReal | — | CanHyd | in |
| patch_itype | 1DI4 | — | CanHyd | in |
| qflx_prec_intr | 1DReal | — | CanHyd | out |
| qflx_prec_grnd | 1DReal | — | CanHyd | out |
| qflx_rain_grnd_patch | 1DReal | — | CanHyd | out |
| qflx_snow_grnd_patch | 1DReal | — | CanHyd | out |
| fwet | 1DReal | — | CanHyd | out |
| fdry | 1DReal | — | CanHyd | out |
| tlai_z | 1DReal | — | CanSunShade | in |
| fsun_z | 1DReal | — | CanSunShade | in |
| fabd_sun_z | 1DReal | — | CanSunShade | in |
| fabd_sha_z | 1DReal | — | CanSunShade | in |
| fabi_sun_z | 1DReal | — | CanSunShade | in |
| fabi_sha_z | 1DReal | — | CanSunShade | in |
| nrad | 1DI4 | — | CanSunShade | in |
| parsun_z | 1DReal | — | CanSunShade | out |
| parsha_z | 1DReal | — | CanSunShade | out |
| laisun_z | 1DReal | — | CanSunShade | out |
| laisha_z | 1DReal | — | CanSunShade | out |
| laisun | 1DReal | — | CanSunShade | out |
| laisha | 1DReal | — | CanSunShade | out |
| htop | 1DReal | — | CanTemp | in |
| forc_hgt_patch | 1DReal | — | CanTemp | in |
| emv | 1DReal | — | CanTemp | out |
| thm | 1DReal | — | CanTemp | out |
| z0m | 1DReal | — | CanTemp | out |
| z0mv | 1DReal | — | CanTemp | out |
| z0hv | 1DReal | — | CanTemp | out |
| z0qv | 1DReal | — | CanTemp | out |
| displa | 1DReal | — | CanTemp | out |
| forc_hgt_u_patch | 1DReal | — | CanTemp | out |
| forc_hgt_t_patch | 1DReal | — | CanTemp | out |
| forc_hgt_q_patch | 1DReal | — | CanTemp | out |
| eflx_sh_tot | 1DReal | — | CanTemp | out |
| eflx_lh_tot | 1DReal | — | CanTemp | out |
| cgrnd | 1DReal | — | CanTemp | out |
| cgrnds | 1DReal | — | CanTemp | out |
| cgrndl | 1DReal | — | CanTemp | out |
| qflx_evap_tot | 1DReal | — | CanTemp | out |
| qflx_evap_veg | 1DReal | — | CanTemp | out |
| qflx_tran_veg | 1DReal | — | CanTemp | out |
| eflx_sh_veg | 1DReal | — | CanTemp | out |
| t_veg | 1DReal | — | CanFlux | in/out |
| btran | 1DReal | — | CanFlux | in/out |
| dleaf | 1DReal | — | CanFlux | in |
| rssun_iter | 2DReal | CANOPY_FLUX_ITMAX | CanFlux | in |
| rssha_iter | 2DReal | CANOPY_FLUX_ITMAX | CanFlux | in |
| rb1 | 1DReal | — | CanFlux | out |
| ustar | 1DReal | — | CanFlux | out |
| obu | 1DReal | — | CanFlux | out |
| um_patch | 1DReal | — | CanFlux | out |
| rssun | 1DReal | — | CanFlux | out |
| rssha | 1DReal | — | CanFlux | out |
| ram1 | 1DReal | — | BGFlux | out |
| taux | 1DReal | — | BGFlux | out |
| tauy | 1DReal | — | BGFlux | out |
| eflx_sh_grnd | 1DReal | — | BGFlux | out |
| eflx_sh_snow | 1DReal | — | BGFlux | out |
| eflx_sh_soil | 1DReal | — | BGFlux | out |
| eflx_sh_h2osfc | 1DReal | — | BGFlux | out |
| qflx_evap_soi | 1DReal | — | BGFlux | out |
| qflx_ev_snow | 1DReal | — | BGFlux | out |
| qflx_ev_soil | 1DReal | — | BGFlux | out |
| qflx_ev_h2osfc | 1DReal | — | BGFlux | out |
| dlrad | 1DReal | — | BGFlux | out |
| ulrad | 1DReal | — | BGFlux | out |
| t_ref2m | 1DReal | — | BGFlux | out |
| t_ref2m_r | 1DReal | — | BGFlux | out |
| q_ref2m | 1DReal | — | BGFlux | out |
| rh_ref2m | 1DReal | — | BGFlux | out |
| rh_ref2m_r | 1DReal | — | BGFlux | out |
| fsa | 1DReal | — | SurfRad | out |
| fsr | 1DReal | — | SurfRad | out |
| sabv | 1DReal | — | SurfRad | out |
| sabg | 1DReal | — | SurfRad | out |
| sabg_soil | 1DReal | — | SurfRad | out |
| sabg_snow | 1DReal | — | SurfRad | out |
| sabg_pen | 1DReal | — | SurfRad | out |
| fsa_r | 1DReal | — | SurfRad | out |
| fsun | 1DReal | — | SurfRad | out |
| sabg_lyr | 2DReal | NLEVSNO+1 | SurfRad | out |
| parveg | 1DReal | — | SurfRad | out |
| fsr_vis_d | 1DReal | — | SurfRad | out |
| fsr_vis_i | 1DReal | — | SurfRad | out |
| fsr_nir_d | 1DReal | — | SurfRad | out |
| fsr_nir_i | 1DReal | — | SurfRad | out |
| fsds_vis_d | 1DReal | — | SurfRad | out |
| fsds_vis_i | 1DReal | — | SurfRad | out |
| fsds_nir_d | 1DReal | — | SurfRad | out |
| fsds_nir_i | 1DReal | — | SurfRad | out |

**Total: 107 fields**

---

## 2. NaturalColumnData (column-level)

**Constructor:** `NaturalColumnData(int numColumns)`

| Field | Type | Dim2 | Section | I/O |
|-------|------|------|---------|-----|
| snl | 1DI4 | — | SurfRad | in |
| snow_depth | 1DReal | — | SurfRad | in |
| frac_sno | 1DReal | — | SurfRad | in |
| albgrd | 2DReal | NUMRAD | SurfRad | in |
| albgri | 2DReal | NUMRAD | SurfRad | in |
| albsod | 2DReal | NUMRAD | SurfRad | in |
| albsoi | 2DReal | NUMRAD | SurfRad | in |
| albsnd_hst | 2DReal | NUMRAD | SurfRad | in |
| albsni_hst | 2DReal | NUMRAD | SurfRad | in |
| flx_absdv | 2DReal | NLEVSNO+1 | SurfRad | in |
| flx_absdn | 2DReal | NLEVSNO+1 | SurfRad | in |
| flx_absiv | 2DReal | NLEVSNO+1 | SurfRad | in |
| flx_absin | 2DReal | NLEVSNO+1 | SurfRad | in |
| sub_surf_abs_SW | 1DReal | — | SurfRad | out |
| h2osno | 1DReal | — | CanHyd | in/out |
| int_snow | 1DReal | — | CanHyd | in/out |
| h2osfc | 1DReal | — | CanHyd | in |
| micro_sigma | 1DReal | — | CanHyd | in |
| n_melt | 1DReal | — | CanHyd | in |
| t_grnd | 1DReal | — | CanHyd | in |
| do_capsnow | 1DI4 | — | CanHyd | in |
| qflx_snow_melt | 1DReal | — | CanHyd | in |
| forc_t_col | 1DReal | — | CanHyd | in |
| frac_sno_eff | 1DReal | — | CanHyd | out |
| frac_h2osfc | 1DReal | — | CanHyd | out |
| qflx_rain_grnd | 1DReal | — | CanHyd | out |
| qflx_snow_grnd | 1DReal | — | CanHyd | out |
| t_h2osfc | 1DReal | — | CanTemp | in |
| t_soisno | 2DReal | NLEVTOT | CanTemp | in |
| h2osoi_liq | 2DReal | NLEVTOT | CanTemp | in |
| h2osoi_ice | 2DReal | NLEVTOT | CanTemp | in |
| dz | 2DReal | NLEVTOT | CanTemp | in |
| watsat | 2DReal | NLEVSOI | CanTemp | in |
| watfc | 2DReal | NLEVSOI | CanTemp | in |
| sucsat | 2DReal | NLEVSOI | CanTemp | in |
| bsw | 2DReal | NLEVSOI | CanTemp | in |
| smpmin | 1DReal | — | CanTemp | in |
| forc_pbot_col | 1DReal | — | CanTemp | in |
| forc_q_col | 1DReal | — | CanTemp | in |
| forc_th_col | 1DReal | — | CanTemp | in |
| emg | 1DReal | — | CanTemp | out |
| htvp | 1DReal | — | CanTemp | out |
| zii | 1DReal | — | CanTemp | out |
| z0mg | 1DReal | — | CanTemp | out |
| z0hg | 1DReal | — | CanTemp | out |
| z0qg | 1DReal | — | CanTemp | out |
| qg | 1DReal | — | CanTemp | out |
| qg_snow | 1DReal | — | CanTemp | out |
| qg_soil | 1DReal | — | CanTemp | out |
| qg_h2osfc | 1DReal | — | CanTemp | out |
| dqgdT | 1DReal | — | CanTemp | out |
| soilalpha | 1DReal | — | CanTemp | out |
| soilbeta | 1DReal | — | CanTemp | out |
| t_ssbef | 2DReal | NLEVTOT | CanTemp | out |
| t_h2osfc_bef | 1DReal | — | CanTemp | out |
| thv | 1DReal | — | CanTemp | out |
| forc_u_col | 1DReal | — | BGFlux | in |
| forc_v_col | 1DReal | — | BGFlux | in |
| forc_rho_col | 1DReal | — | BGFlux | in |
| ugust_col | 1DReal | — | BGFlux | in |
| forc_lwrad_col | 1DReal | — | CanFlux | in |

**Total: 61 fields**

---

## 3. LakeData (LakeFluxes — col + patch + topo + gridcell)

**Constructor:** `LakeData(int nCols, int nPatches, int nTopounits, int nGridcells)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| patchColumn | 1DI4 | — | mapping | in |
| patchTopounit | 1DI4 | — | mapping | in |
| colGridcell | 1DI4 | — | mapping | in |
| snl | 1DI4 | — | col | in |
| t_grnd_in | 1DReal | — | col | in |
| lakedepth | 1DReal | — | col | in |
| lakefetch | 1DReal | — | col | in |
| savedtke1 | 1DReal | — | col | in |
| ust_lake_in | 1DReal | — | col | in |
| z0mg_col_in | 1DReal | — | col | in |
| dz | 2DReal | NLEVTOT | col | in |
| dz_lake | 2DReal | NLEVLAK | col | in |
| t_lake | 2DReal | NLEVLAK | col | in |
| t_soisno | 2DReal | NLEVTOT | col | in |
| h2osoi_liq | 2DReal | NLEVTOT | col | in |
| h2osoi_ice | 2DReal | NLEVTOT | col | in |
| sabg | 1DReal | — | patch | in |
| forc_hgt_u_patch | 1DReal | — | patch | in |
| forc_hgt_t_patch | 1DReal | — | patch | in |
| forc_hgt_q_patch | 1DReal | — | patch | in |
| fsds_nir_d | 1DReal | — | patch | in |
| fsds_nir_i | 1DReal | — | patch | in |
| fsr_nir_d | 1DReal | — | patch | in |
| fsr_nir_i | 1DReal | — | patch | in |
| sabg_lyr | 2DReal | NLEVSNO+1 | patch | in |
| forc_t | 1DReal | — | topo | in |
| forc_th | 1DReal | — | topo | in |
| forc_q | 1DReal | — | topo | in |
| forc_pbot | 1DReal | — | topo | in |
| forc_rho | 1DReal | — | topo | in |
| forc_u | 1DReal | — | topo | in |
| forc_v | 1DReal | — | topo | in |
| forc_lwrad | 1DReal | — | topo | in |
| forc_rain | 1DReal | — | topo | in |
| forc_snow | 1DReal | — | topo | in |
| lat | 1DReal | — | gridcell | in |
| t_grnd_out | 1DReal | — | col | out |
| z0mg_col_out | 1DReal | — | col | out |
| z0hg_col | 1DReal | — | col | out |
| z0qg_col | 1DReal | — | col | out |
| ust_lake_out | 1DReal | — | col | out |
| betaprime | 1DReal | — | col | out |
| ks | 1DReal | — | col | out |
| ws | 1DReal | — | col | out |
| lake_raw | 1DReal | — | col | out |
| eflx_sh_grnd | 1DReal | — | patch | out |
| eflx_sh_tot | 1DReal | — | patch | out |
| eflx_lh_grnd | 1DReal | — | patch | out |
| eflx_lh_tot | 1DReal | — | patch | out |
| eflx_lwrad_out | 1DReal | — | patch | out |
| eflx_lwrad_net | 1DReal | — | patch | out |
| eflx_gnet | 1DReal | — | patch | out |
| eflx_soil_grnd | 1DReal | — | patch | out |
| taux | 1DReal | — | patch | out |
| tauy | 1DReal | — | patch | out |
| qflx_evap_soi | 1DReal | — | patch | out |
| qflx_evap_tot | 1DReal | — | patch | out |
| qflx_prec_grnd | 1DReal | — | patch | out |
| ram1 | 1DReal | — | patch | out |
| ram1_lake | 1DReal | — | patch | out |
| t_ref2m | 1DReal | — | patch | out |
| q_ref2m | 1DReal | — | patch | out |
| rh_ref2m | 1DReal | — | patch | out |
| t_veg | 1DReal | — | patch | out |
| sabg_chk | 1DReal | — | patch | out |

**Total: 65 fields**

---

## 4. LakeTemperatureData (col + patch)

**Constructor:** `LakeTemperatureData(int nCols, int nPatches)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| patchColumn | 1DI4 | — | mapping | in |
| snl | 1DI4 | — | col | in |
| lakedepth | 1DReal | — | col | in |
| etal | 1DReal | — | col | in |
| ks | 1DReal | — | col | in |
| ws | 1DReal | — | col | in |
| lake_raw | 1DReal | — | col | in |
| t_grnd | 1DReal | — | col | in |
| h2osno_in | 1DReal | — | col | in |
| snow_depth_in | 1DReal | — | col | in |
| dz_lake | 2DReal | NLEVLAK | col | in |
| z_lake | 2DReal | NLEVLAK | col | in |
| dz | 2DReal | NLEVTOT | col | in |
| z | 2DReal | NLEVTOT | col | in |
| zi | 2DReal | NLEVTOT | col | in |
| t_lake_in | 2DReal | NLEVLAK | col | in |
| t_soisno_in | 2DReal | NLEVTOT | col | in |
| lake_icefrac_in | 2DReal | NLEVLAK | col | in |
| h2osoi_liq_in | 2DReal | NLEVTOT | col | in |
| h2osoi_ice_in | 2DReal | NLEVTOT | col | in |
| watsat | 2DReal | NLEVGRND | col | in |
| tksatu | 2DReal | NLEVGRND | col | in |
| tkmg | 2DReal | NLEVGRND | col | in |
| tkdry | 2DReal | NLEVGRND | col | in |
| csol | 2DReal | NLEVGRND | col | in |
| sabg | 1DReal | — | patch | in |
| fsds_nir_d | 1DReal | — | patch | in |
| fsds_nir_i | 1DReal | — | patch | in |
| fsr_nir_d | 1DReal | — | patch | in |
| fsr_nir_i | 1DReal | — | patch | in |
| eflx_gnet_in | 1DReal | — | patch | in |
| eflx_sh_tot_in | 1DReal | — | patch | in |
| eflx_sh_grnd_in | 1DReal | — | patch | in |
| eflx_soil_grnd_in | 1DReal | — | patch | in |
| sabg_lyr | 2DReal | NLEVSNO+1 | patch | in |
| lake_icethick | 1DReal | — | col | out |
| savedtke1 | 1DReal | — | col | out |
| betaprime | 1DReal | — | col | out |
| lakeresist | 1DReal | — | col | out |
| hc_soi | 1DReal | — | col | out |
| hc_soisno | 1DReal | — | col | out |
| errsoi | 1DReal | — | col | out |
| h2osno_out | 1DReal | — | col | out |
| snow_depth_out | 1DReal | — | col | out |
| qflx_snofrz_col | 1DReal | — | col | out |
| qflx_snomelt | 1DReal | — | col | out |
| qflx_snow_melt | 1DReal | — | col | out |
| eflx_snomelt | 1DReal | — | col | out |
| t_lake_out | 2DReal | NLEVLAK | col | out |
| t_soisno_out | 2DReal | NLEVTOT | col | out |
| lake_icefrac_out | 2DReal | NLEVLAK | col | out |
| h2osoi_liq_out | 2DReal | NLEVTOT | col | out |
| h2osoi_ice_out | 2DReal | NLEVTOT | col | out |
| frac_iceold | 2DReal | NLEVTOT | col | out |
| eflx_sh_tot_out | 1DReal | — | patch | out |
| eflx_sh_grnd_out | 1DReal | — | patch | out |
| eflx_soil_grnd_out | 1DReal | — | patch | out |
| eflx_gnet_out | 1DReal | — | patch | out |

**Total: 58 fields**

---

## 5. LakeHydrologyData (col + patch + topo + gridcell)

**Constructor:** `LakeHydrologyData(int nCols, int nPatches, int nTopounits, int nGridcells)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| patchColumn | 1DI4 | — | mapping | in |
| patchTopounit | 1DI4 | — | mapping | in |
| colTopounit | 1DI4 | — | mapping | in |
| colGridcell | 1DI4 | — | mapping | in |
| forc_rain | 1DReal | — | topo | in |
| forc_snow | 1DReal | — | topo | in |
| forc_t | 1DReal | — | topo | in |
| qflx_floodg | 1DReal | — | gridcell | in |
| snl | 1DI4 | — | col | in |
| do_capsnow | 1DI4 | — | col | in |
| h2osno | 1DReal | — | col | in |
| snow_depth | 1DReal | — | col | in |
| t_grnd | 1DReal | — | col | in |
| begwb | 1DReal | — | col | in |
| h2osoi_liq_depth_intg | 1DReal | — | col | in |
| h2osoi_ice_depth_intg | 1DReal | — | col | in |
| qflx_snomelt | 1DReal | — | col | in |
| qflx_snow_melt | 1DReal | — | col | in |
| eflx_snomelt | 1DReal | — | col | in |
| dz | 2DReal | NLEVTOT | col | in |
| z | 2DReal | NLEVTOT | col | in |
| zi | 2DReal | NLEVTOT+1 | col | in |
| h2osoi_liq | 2DReal | NLEVTOT | col | in |
| h2osoi_ice | 2DReal | NLEVTOT | col | in |
| t_soisno | 2DReal | NLEVTOT | col | in |
| frac_iceold | 2DReal | NLEVTOT | col | in |
| snw_rds | 2DReal | NLEVSNO | col | in |
| watsat | 2DReal | NLEVGRND | col | in |
| dz_lake | 2DReal | NLEVLAK | col | in |
| t_lake | 2DReal | NLEVLAK | col | in |
| lake_icefrac | 2DReal | NLEVLAK | col | in |
| imelt | 2DI4 | NLEVTOT | col | in |
| qflx_evap_soi | 1DReal | — | patch | in |
| qflx_evap_tot | 1DReal | — | patch | in |
| eflx_sh_tot | 1DReal | — | patch | in |
| eflx_sh_grnd | 1DReal | — | patch | in |
| eflx_soil_grnd | 1DReal | — | patch | in |
| eflx_gnet | 1DReal | — | patch | in |
| endwb | 1DReal | — | col | out |
| qflx_qrgwl | 1DReal | — | col | out |
| qflx_runoff | 1DReal | — | col | out |
| qflx_surf | 1DReal | — | col | out |
| qflx_drain | 1DReal | — | col | out |
| qflx_top_soil | 1DReal | — | col | out |
| qflx_sl_top_soil | 1DReal | — | col | out |
| qflx_floodc | 1DReal | — | col | out |
| qflx_infl | 1DReal | — | col | out |
| snowice | 1DReal | — | col | out |
| snowliq | 1DReal | — | col | out |
| h2osno_top | 1DReal | — | col | out |
| frac_sno_eff | 1DReal | — | col | out |
| snot_top | 1DReal | — | col | out |
| dTdz_top | 1DReal | — | col | out |
| snw_rds_top | 1DReal | — | col | out |
| sno_liq_top | 1DReal | — | col | out |
| h2osoi_vol | 2DReal | NLEVGRND | col | out |
| qflx_prec_grnd | 1DReal | — | patch | out |
| qflx_snow_grnd_patch | 1DReal | — | patch | out |
| qflx_rain_grnd | 1DReal | — | patch | out |
| qflx_evap_grnd | 1DReal | — | patch | out |
| qflx_sub_snow | 1DReal | — | patch | out |
| qflx_dew_snow | 1DReal | — | patch | out |
| qflx_dew_grnd | 1DReal | — | patch | out |
| qflx_snwcp_ice | 1DReal | — | patch | out |
| qflx_snwcp_liq | 1DReal | — | patch | out |
| eflx_grnd_lake | 1DReal | — | patch | out |

**Total: 66 fields**

---

## 6. SoilTemperatureData (column-level)

**Constructor:** `SoilTemperatureData(int nc, double dt)`

| Field | Type | Dim2 | I/O |
|-------|------|------|-----|
| dz | 2D double | NLEVTOT_P1 (21) | in |
| z | 2D double | NLEVTOT_P1 | in |
| zi | 2D double | NLEVTOT_P1+1 (22) | in |
| snl | 1D int | — | in |
| t_soisno | 2D double | NLEVTOT_P1 | in |
| h2osoi_liq | 2D double | NLEVTOT_P1 | in |
| h2osoi_ice | 2D double | NLEVTOT_P1 | in |
| t_h2osfc | 1D double | — | in |
| h2osno | 1D double | — | in |
| frac_sno_eff | 1D double | — | in |
| frac_h2osfc | 1D double | — | in |
| h2osfc | 1D double | — | in |
| dz_h2osfc | 1D double | — | in |
| watsat | 2D double | NLEVGRND | in |
| tkmg | 2D double | NLEVGRND | in |
| tkdry | 2D double | NLEVGRND | in |
| tksatu | 2D double | NLEVGRND | in |
| csol | 2D double | NLEVGRND | in |
| sucsat | 2D double | NLEVGRND | in |
| bsw | 2D double | NLEVGRND | in |
| nlevbed | 1D int | — | in |
| hs_soil | 1D double | — | in |
| hs_top_snow | 1D double | — | in |
| hs_h2osfc | 1D double | — | in |
| dhsdT | 1D double | — | in |
| sabg_lyr | 2D double | NLEVTOT_P1 | in |
| eflx_bot | 1D double | — | in |
| col_itype | 1D int | — | in |
| col_is_soil | 1D int | — | in |
| col_is_crop | 1D int | — | in |
| lun_itype | 1D int | — | in |
| t_building | 1D double | — | in |
| thk_urban | 2D double | NLEVURB | in |
| cv_urban | 2D double | NLEVURB | in |
| t_soisno_out | 2D double | NLEVTOT_P1 | out |
| t_h2osfc_out | 1D double | — | out |
| h2osoi_liq_out | 2D double | NLEVTOT_P1 | out |
| h2osoi_ice_out | 2D double | NLEVTOT_P1 | out |
| xmf | 1D double | — | out |
| t_grnd_out | 1D double | — | out |
| eflx_building_heat | 1D double | — | out |
| fact_out | 2D double | NLEVTOT_P1 | out |
| fn_out | 2D double | NLEVTOT_P1 | out |

**Total: 43 fields**

---

## 7. SoilFluxesData (col + patch + landunit)

**Constructor:** `SoilFluxesData(int nc, int np, int nlun, int nfc, int nfp, double dt)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| snl | 1D int | — | col | in |
| col_itype | 1D int | — | col | in |
| frac_sno_eff | 1D double | — | col | in |
| frac_sno | 1D double | — | col | in |
| frac_h2osfc | 1D double | — | col | in |
| h2osfc | 1D double | — | col | in |
| t_grnd | 1D double | — | col | in |
| t_h2osfc | 1D double | — | col | in |
| t_h2osfc_bef | 1D double | — | col | in |
| emg | 1D double | — | col | in |
| htvp | 1D double | — | col | in |
| xmf | 1D double | — | col | in |
| xmf_h2osfc | 1D double | — | col | in |
| c_h2osfc | 1D double | — | col | in |
| eflx_building_heat | 1D double | — | col | in |
| eflx_h2osfc_to_snow | 1D double | — | col | in |
| forc_lwrad | 1D double | — | col | in |
| do_capsnow | 1D int | — | col | in |
| col_npfts | 1D int | — | col | in |
| col_pfti | 1D int | — | col | in |
| h2osoi_ice | 2D double | NLEVTOT | col | in |
| h2osoi_liq | 2D double | NLEVTOT | col | in |
| tssbef | 2D double | NLEVTOT | col | in |
| t_soisno | 2D double | NLEVTOT | col | in |
| fact | 2D double | NLEVTOT | col | in |
| patch_column | 1D int | — | patch | in |
| patch_landunit | 1D int | — | patch | in |
| frac_veg_nosno | 1D int | — | patch | in |
| patch_active | 1D int | — | patch | in |
| is_on_soil_col | 1D int | — | patch | in |
| is_on_crop_col | 1D int | — | patch | in |
| wtcol | 1D double | — | patch | in |
| sabg_soil | 1D double | — | patch | in |
| sabg_snow | 1D double | — | patch | in |
| sabg | 1D double | — | patch | in |
| dlrad | 1D double | — | patch | in |
| ulrad | 1D double | — | patch | in |
| cgrnds | 1D double | — | patch | in |
| cgrndl | 1D double | — | patch | in |
| eflx_sh_veg | 1D double | — | patch | in |
| qflx_evap_veg | 1D double | — | patch | in |
| qflx_tran_veg | 1D double | — | patch | in |
| eflx_wasteheat | 1D double | — | patch | in |
| eflx_heat_from_ac | 1D double | — | patch | in |
| eflx_traffic | 1D double | — | patch | in |
| urbpoi | 1D int | — | landunit | in |
| filter_nolakec | 1D int | — | filter | — |
| filter_nolakep | 1D int | — | filter | — |
| eflx_sh_grnd | 1D double | — | patch | in/out |
| qflx_evap_soi | 1D double | — | patch | in/out |
| qflx_ev_snow | 1D double | — | patch | in/out |
| qflx_ev_soil | 1D double | — | patch | in/out |
| qflx_ev_h2osfc | 1D double | — | patch | in/out |
| eflx_lwrad_out | 1D double | — | patch | in/out |
| eflx_lwrad_net | 1D double | — | patch | in/out |
| eflx_lwrad_net_u | 1D double | — | patch | in/out |
| qflx_snwcp_liq | 1D double | — | patch | in/out |
| qflx_snwcp_ice | 1D double | — | patch | in/out |
| eflx_sh_tot | 1D double | — | patch | out |
| eflx_sh_tot_r | 1D double | — | patch | out |
| eflx_sh_tot_u | 1D double | — | patch | out |
| eflx_lh_tot | 1D double | — | patch | out |
| eflx_lh_tot_r | 1D double | — | patch | out |
| eflx_lh_tot_u | 1D double | — | patch | out |
| eflx_lh_vege | 1D double | — | patch | out |
| eflx_lh_vegt | 1D double | — | patch | out |
| eflx_lh_grnd | 1D double | — | patch | out |
| eflx_soil_grnd | 1D double | — | patch | out |
| eflx_soil_grnd_r | 1D double | — | patch | out |
| eflx_soil_grnd_u | 1D double | — | patch | out |
| eflx_lwrad_net_r | 1D double | — | patch | out |
| eflx_lwrad_out_r | 1D double | — | patch | out |
| eflx_lwrad_out_u | 1D double | — | patch | out |
| qflx_evap_tot | 1D double | — | patch | out |
| qflx_evap_can | 1D double | — | patch | out |
| qflx_evap_grnd | 1D double | — | patch | out |
| qflx_sub_snow | 1D double | — | patch | out |
| qflx_dew_snow | 1D double | — | patch | out |
| qflx_dew_grnd | 1D double | — | patch | out |
| errsoi_patch | 1D double | — | patch | out |
| errsoi_col | 1D double | — | col | out |
| t_grnd0 | 1D double | — | col | scratch |
| tinc | 1D double | — | col | scratch |
| egsmax | 1D double | — | col | scratch |
| topsoil_evap_tot | 1D double | — | col | scratch |
| egirat | 1D double | — | col | scratch |

**Total: 85 fields**

---

## 8. SurfRunInfilData (column-level + gridcell)

**Constructor:** `SurfRunInfilData(int nc, int ng, int nfc_h, int nfc_u, double dt)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| ctype | 1D int | — | col | in |
| col_gridcell | 1D int | — | col | in |
| snl | 1D int | — | col | in |
| nlevbed | 1D int | — | col | in |
| col_is_soil | 1D int | — | col | in |
| col_is_crop | 1D int | — | col | in |
| dz | 2D double | NLEVGRND | col | in |
| watsat | 2D double | NLEVGRND | col | in |
| hksat | 2D double | NLEVGRND | col | in |
| h2osoi_liq | 2D double | NLEVGRND | col | in |
| h2osoi_ice | 2D double | NLEVGRND | col | in |
| wtfact | 1D double | — | col | in |
| zwt | 1D double | — | col | in |
| zwt_perched | 1D double | — | col | in |
| frost_table | 1D double | — | col | in |
| h2osfc_thresh | 1D double | — | col | in |
| topo_slope | 1D double | — | col | in |
| h2osfc | 1D double | — | col | in/out |
| frac_h2osfc | 1D double | — | col | in/out |
| frac_h2osfc_act | 1D double | — | col | in/out |
| frac_sno_eff | 1D double | — | col | in |
| qflx_top_soil | 1D double | — | col | in/out |
| qflx_evap_grnd | 1D double | — | col | in |
| qflx_floodc | 1D double | — | col | in |
| qflx_snow_h2osfc | 1D double | — | col | in |
| qflx_ev_soil | 1D double | — | col | in |
| qflx_ev_h2osfc | 1D double | — | col | in |
| fover | 1D double | — | gridcell | in |
| filter_hydrologyc | 1D int | — | filter | — |
| filter_urbanc | 1D int | — | filter | — |
| qflx_surf | 1D double | — | col | out |
| fsat | 1D double | — | col | out |
| fcov | 1D double | — | col | out |
| fracice | 2D double | NLEVGRND | col | out |
| icefrac | 2D double | NLEVGRND | col | out |
| eff_porosity | 2D double | NLEVGRND | col | out |
| qflx_infl | 1D double | — | col | out |
| qflx_h2osfc_surf | 1D double | — | col | out |
| qflx_gross_infl_soil | 1D double | — | col | out |
| qflx_gross_evap_soil | 1D double | — | col | out |

**Total: 40 fields** (+ 8 config scalars)

---

## 9. HydrologyDrainageData (col + topo + gridcell)

**Constructor:** `HydrologyDrainageData(int nc, int nt, int ng, int nfc, double dt)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| ctype | 1D int | — | col | in |
| lun_itype | 1D int | — | col | in |
| lun_urbpoi | 1D int | — | col | in |
| col_is_soil | 1D int | — | col | in |
| col_is_crop | 1D int | — | col | in |
| col_active | 1D int | — | col | in |
| col_topounit | 1D int | — | col | in |
| col_gridcell | 1D int | — | col | in |
| h2ocan | 1D double | — | col | in |
| h2osno | 1D double | — | col | in |
| h2osfc | 1D double | — | col | in |
| wa | 1D double | — | col | in |
| begwb | 1D double | — | col | in |
| total_plant_stored_h2o | 1D double | — | col | in |
| h2osoi_liq_depth_intg_in | 1D double | — | col | in |
| h2osoi_ice_depth_intg_in | 1D double | — | col | in |
| dz | 2D double | NLEVGRND | col | in |
| h2osoi_liq | 2D double | NLEVGRND | col | in |
| h2osoi_ice | 2D double | NLEVGRND | col | in |
| qflx_drain_in | 1D double | — | col | in |
| qflx_drain_perched_in | 1D double | — | col | in |
| qflx_surf_in | 1D double | — | col | in |
| qflx_h2osfc_surf_in | 1D double | — | col | in |
| qflx_infl_in | 1D double | — | col | in |
| qflx_rsub_sat_in | 1D double | — | col | in |
| qflx_lnd2ocn_in | 1D double | — | col | in |
| qflx_qrgwl_in | 1D double | — | col | in |
| qflx_evap_tot | 1D double | — | col | in |
| qflx_snwcp_ice_in | 1D double | — | col | in |
| qflx_irrig | 1D double | — | col | in |
| f_surf_col | 1D double | — | col | in |
| forc_rain | 1D double | — | topo | in |
| forc_snow | 1D double | — | topo | in |
| qflx_floodg | 1D double | — | gridcell | in |
| filter_nolakec | 1D int | — | filter | — |
| h2osoi_vol | 2D double | NLEVGRND | col | out |
| endwb | 1D double | — | col | out |
| h2osoi_liq_depth_intg | 1D double | — | col | out |
| h2osoi_ice_depth_intg | 1D double | — | col | out |
| qflx_drain | 1D double | — | col | out |
| qflx_drain_perched | 1D double | — | col | out |
| qflx_surf | 1D double | — | col | out |
| qflx_h2osfc_surf | 1D double | — | col | out |
| qflx_infl | 1D double | — | col | out |
| qflx_rsub_sat | 1D double | — | col | out |
| qflx_lnd2ocn | 1D double | — | col | out |
| qflx_qrgwl | 1D double | — | col | out |
| qflx_runoff | 1D double | — | col | out |
| qflx_runoff_u | 1D double | — | col | out |
| qflx_runoff_r | 1D double | — | col | out |
| qflx_snwcp_ice | 1D double | — | col | out |
| qflx_glcice_frz | 1D double | — | col | out |
| qflx_irr_demand | 1D double | — | col | out |

**Total: 53 fields** (+ 5 scalar members)

---

## 10. RootWaterUpdateData (col + patch)

**Constructor:** `RootWaterUpdateData(int nc, int np, int nfc)`

| Field | Type | Dim2 | Level | I/O |
|-------|------|------|-------|-----|
| nlevbed | 1D int | — | col | in |
| npfts | 1D int | — | col | in |
| pfti | 1D int | — | col | in |
| rootr_patch | 2D double | NLEVGRND | patch | in |
| qflx_tran_veg_patch | 1D double | — | patch | in |
| patch_wtcol | 1D double | — | patch | in |
| patch_active | 1D int | — | patch | in |
| qflx_tran_veg_col | 1D double | — | col | in |
| filter_hydrologyc | 1D int | — | filter | — |
| rootr_col | 2D double | NLEVGRND | col | out |
| qflx_rootsoi | 2D double | NLEVGRND | col | out |

**Total: 11 fields** (+ 3 scalar members)

---

## 11. UrbanData (landunit-level)

**Constructor:** `UrbanData(int nLandunits)`

### UrbanData top-level

| Field | Type | Dim2 | I/O |
|-------|------|------|-----|
| canyonHWR | 1DReal | — | in |
| wtRoadPerv | 1DReal | — | in |
| forcLwDown | 1DReal | — | in |
| forcSolad | 2DReal | NUMRAD | in |
| forcSolai | 2DReal | NUMRAD | in |
| fracSnoRoof | 1DReal | — | in |
| fracSnoImproad | 1DReal | — | in |
| fracSnoPerroad | 1DReal | — | in |
| forcT | 1DReal | — | in |
| forcTh | 1DReal | — | in |
| forcQ | 1DReal | — | in |
| forcPbot | 1DReal | — | in |
| forcRho | 1DReal | — | in |
| forcU | 1DReal | — | in |
| forcV | 1DReal | — | in |
| forcHgtU | 1DReal | — | in |
| forcHgtT | 1DReal | — | in |
| z0Town | 1DReal | — | in |
| zDTown | 1DReal | — | in |
| htRoof | 1DReal | — | in |
| wtRoof | 1DReal | — | in |
| windHgtCanyon | 1DReal | — | in |
| fwetRoof | 1DReal | — | in |
| fwetImproad | 1DReal | — | in |
| taf | 1DReal | — | in/out |
| qaf | 1DReal | — | in/out |
| ustarUrban | 1DReal | — | out |

### UrbanViewFactors (sub-struct, per landunit)

| Field | Type | Dim2 | I/O |
|-------|------|------|-----|
| skyFromRoad | 1DReal | — | in |
| skyFromWall | 1DReal | — | in |
| wallFromRoad | 1DReal | — | in |
| roadFromWall | 1DReal | — | in |
| otherWallFromWall | 1DReal | — | in |

### UrbanSurfaceRadData (×5: roof, sunlitWall, shadedWall, imperviousRoad, perviousRoad)

| Field | Type | Dim2 | I/O |
|-------|------|------|-----|
| emissivity | 1DReal | — | in |
| temperature | 1DReal | — | in |
| sabsDir | 2DReal | NUMRAD | in |
| sabsDif | 2DReal | NUMRAD | in |
| netLongwave | 1DReal | — | out |
| upwardLongwave | 1DReal | — | out |
| sabg | 1DReal | — | out |
| fsa | 1DReal | — | out |
| fsa_u | 1DReal | — | out |
| cgrnds | 1DReal | — | out |
| cgrndl | 1DReal | — | out |
| eflxShGrnd | 1DReal | — | out |
| qflxEvapSoil | 1DReal | — | out |
| qflxTranEvap | 1DReal | — | out |

**Total: 27 top-level + 5 view-factor + 14×5 surface = 102 fields**

---

## Cross-Struct Field Overlap Analysis

The table below shows fields that appear in **2 or more** Data structs (by canonical name, ignoring `_in`/`_out`/`_col`/`_patch` suffixes).

| Field (canonical) | NatPatch | NatCol | LakeData | LakeTemp | LakeHydro | SoilTemp | SoilFlux | SurfRunInfil | HydroDrain | RootWU | Urban |
|-------------------|:--------:|:------:|:--------:|:--------:|:---------:|:--------:|:--------:|:------------:|:----------:|:------:|:-----:|
| **snl** | | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | | | |
| **t_grnd** | | ✓ | ✓ | ✓ | ✓ | ✓(out) | ✓ | | | | |
| **t_soisno** | | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | | | | |
| **h2osoi_liq** | | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | | |
| **h2osoi_ice** | | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | | |
| **dz** | | ✓ | ✓ | ✓ | ✓ | ✓ | | ✓ | ✓ | | |
| **h2osno** | | ✓ | | ✓ | ✓ | ✓ | | | ✓ | | |
| **h2osfc** | | ✓ | | | | ✓ | ✓ | ✓ | ✓ | | |
| **t_h2osfc** | | ✓ | | | | ✓ | ✓ | | | | |
| **frac_sno_eff** | | ✓ | | | ✓ | ✓ | ✓ | ✓ | | | |
| **frac_h2osfc** | | ✓ | | | | ✓ | ✓ | ✓ | | | |
| **frac_sno** | | ✓ | | | | | ✓ | | | | |
| **snow_depth** | | ✓ | | ✓ | ✓ | | | | | | |
| **watsat** | | ✓ | | ✓ | ✓ | ✓ | | ✓ | | | |
| **do_capsnow** | | ✓ | | | ✓ | | ✓ | | | | |
| **emg** | | ✓ | | | | | ✓ | | | | |
| **htvp** | | ✓ | | | | | ✓ | | | | |
| **t_h2osfc_bef** | | ✓ | | | | | ✓ | | | | |
| **sabg** | ✓ | | ✓ | ✓ | | | ✓ | | | | ✓urb |
| **sabg_lyr** | ✓ | | ✓ | ✓ | | ✓ | | | | | |
| **sabg_soil** | ✓ | | | | | | ✓ | | | | |
| **sabg_snow** | ✓ | | | | | | ✓ | | | | |
| **eflx_sh_grnd** | ✓ | | ✓ | ✓ | ✓ | | ✓ | | | | ✓urb |
| **eflx_sh_tot** | ✓ | | ✓ | ✓ | ✓ | | ✓ | | | | |
| **eflx_lh_tot** | ✓ | | ✓ | | | | ✓ | | | | |
| **eflx_soil_grnd** | | | ✓ | ✓ | ✓ | | ✓ | | | | |
| **eflx_gnet** | | | ✓ | ✓ | ✓ | | | | | | |
| **eflx_lwrad_out** | | | ✓ | | | | ✓ | | | | |
| **eflx_lwrad_net** | | | ✓ | | | | ✓ | | | | |
| **qflx_evap_soi** | ✓ | | ✓ | | ✓ | | ✓ | | | | |
| **qflx_evap_tot** | ✓ | | ✓ | | ✓ | | ✓ | | ✓ | | |
| **qflx_evap_veg** | ✓ | | | | | | ✓ | | | | |
| **qflx_tran_veg** | ✓ | | | | | | ✓ | | | ✓ | |
| **cgrnds** | ✓ | | | | | | ✓ | | | | ✓urb |
| **cgrndl** | ✓ | | | | | | ✓ | | | | ✓urb |
| **eflx_sh_veg** | ✓ | | | | | | ✓ | | | | |
| **dlrad** | ✓ | | | | | | ✓ | | | | |
| **ulrad** | ✓ | | | | | | ✓ | | | | |
| **taux** | ✓ | | ✓ | | | | | | | | |
| **tauy** | ✓ | | ✓ | | | | | | | | |
| **ram1** | ✓ | | ✓ | | | | | | | | |
| **t_ref2m** | ✓ | | ✓ | | | | | | | | |
| **q_ref2m** | ✓ | | ✓ | | | | | | | | |
| **rh_ref2m** | ✓ | | ✓ | | | | | | | | |
| **t_veg** | ✓ | | ✓ | | | | | | | | |
| **qflx_prec_grnd** | ✓ | | ✓ | | ✓ | | | | | | |
| **forc_hgt_u_patch** | ✓ | | ✓ | | | | | | | | |
| **forc_hgt_t_patch** | ✓ | | ✓ | | | | | | | | |
| **forc_hgt_q_patch** | ✓ | | ✓ | | | | | | | | |
| **fsds_nir_d** | ✓ | | ✓ | ✓ | | | | | | | |
| **fsds_nir_i** | ✓ | | ✓ | ✓ | | | | | | | |
| **fsr_nir_d** | ✓ | | ✓ | ✓ | | | | | | | |
| **fsr_nir_i** | ✓ | | ✓ | ✓ | | | | | | | |
| **wtcol** | ✓ | | | | | | ✓ | | | | |
| **frac_veg_nosno** | ✓ | | | | | | ✓ | | | | |
| **forc_rain** | ✓ | | ✓ | | ✓ | | | | ✓ | | |
| **forc_snow** | ✓ | | ✓ | | ✓ | | | | ✓ | | |
| **forc_t** | ✓ | | ✓ | | ✓ | | | | | | |
| **qflx_snow_grnd_patch** | ✓ | | | | ✓ | | | | | | |
| **qflx_rain_grnd** | | ✓ | | | ✓ | | | | | | |
| **qflx_snow_melt** | | ✓ | | ✓ | ✓ | | | | | | |
| **qflx_snomelt** | | | | ✓ | ✓ | | | | | | |
| **eflx_snomelt** | | | | ✓ | ✓ | | | | | | |
| **savedtke1** | | | ✓ | ✓ | | | | | | | |
| **betaprime** | | | ✓ | ✓ | | | | | | | |
| **ks** | | | ✓ | ✓ | | | | | | | |
| **ws** | | | ✓ | ✓ | | | | | | | |
| **lake_raw** | | | ✓ | ✓ | | | | | | | |
| **lakedepth** | | | ✓ | ✓ | | | | | | | |
| **dz_lake** | | | ✓ | ✓ | ✓ | | | | | | |
| **t_lake** | | | ✓ | ✓ | ✓ | | | | | | |
| **lake_icefrac** | | | | ✓ | ✓ | | | | | | |
| **z** | | | | ✓ | ✓ | ✓ | | | | | |
| **zi** | | | | ✓ | ✓ | ✓ | | | | | |
| **frac_iceold** | | | | ✓ | ✓ | | | | | | |
| **qflx_ev_snow** | ✓ | | | | | | ✓ | | | | |
| **qflx_ev_soil** | ✓ | | | | | | ✓ | | ✓(in) | | |
| **qflx_ev_h2osfc** | ✓ | | | | | | ✓ | | ✓(in) | | |
| **qflx_snwcp_ice** | | | | | ✓ | | ✓ | | ✓ | | |
| **qflx_snwcp_liq** | | | | | ✓ | | ✓ | | | | |
| **qflx_sub_snow** | | | | | ✓ | | ✓ | | | | |
| **qflx_dew_snow** | | | | | ✓ | | ✓ | | | | |
| **qflx_dew_grnd** | | | | | ✓ | | ✓ | | | | |
| **qflx_evap_grnd** | | | | | ✓ | | ✓ | ✓ | | | |
| **h2osoi_vol** | | | | | ✓ | | | | ✓ | | |
| **begwb** | | | | | ✓ | | | | ✓ | | |
| **endwb** | | | | | ✓ | | | | ✓ | | |
| **qflx_qrgwl** | | | | | ✓ | | | | ✓ | | |
| **qflx_runoff** | | | | | ✓ | | | | ✓ | | |
| **qflx_surf** | | | | | ✓ | | | ✓ | ✓ | | |
| **qflx_drain** | | | | | ✓ | | | | ✓ | | |
| **qflx_infl** | | | | | ✓ | | | ✓ | ✓ | | |
| **qflx_floodg** | | | | | ✓ | | | | ✓ | | |
| **qflx_h2osfc_surf** | | | | | | | | ✓ | ✓ | | |
| **col_is_soil** | | | | | | ✓ | | ✓ | ✓ | | |
| **col_is_crop** | | | | | | ✓ | | ✓ | ✓ | | |
| **col_itype** | | | | | | ✓ | ✓ | | | | |
| **lun_itype** | | | | | | ✓ | | | ✓ | | |
| **ctype** | | | | | | | | ✓ | ✓ | | |
| **nlevbed** | | | | | | ✓ | | ✓ | | ✓ | |
| **sucsat** | | ✓ | | | | ✓ | | | | | |
| **bsw** | | ✓ | | | | ✓ | | | | | |
| **tkmg** | | | | ✓ | ✓(lk) | | | | | | |
| **tkdry** | | | | ✓ | | ✓ | | | | | |
| **tksatu** | | | | ✓ | | ✓ | | | | | |
| **csol** | | | | ✓ | | ✓ | | | | | |
| **eflx_building_heat** | | | | | | ✓ | ✓ | | | | |
| **xmf** | | | | | | ✓ | ✓ | | | | |
| **forc_lwrad** | | ✓(col) | ✓(topo) | | | | ✓(col) | | | | |
| **fsa** | ✓ | | | | | | | | | | ✓urb |
| **h2osoi_liq_depth_intg** | | | | | ✓ | | | | ✓ | | |
| **h2osoi_ice_depth_intg** | | | | | ✓ | | | | ✓ | | |
| **patch_column** | ✓ | | | | | | ✓ | | | | |
| **forc_u** / **forc_u_col** | | ✓ | ✓(topo) | | | | | | | | ✓urb |
| **forc_v** / **forc_v_col** | | ✓ | ✓(topo) | | | | | | | | ✓urb |
| **forc_rho** / **forc_rho_col** | | ✓ | ✓(topo) | | | | | | | | ✓urb |

---

## Summary Statistics

| Data Struct | Level | #Fields | Constructor Args |
|-------------|-------|---------|------------------|
| NaturalPatchData | patch | 107 | numPatches |
| NaturalColumnData | column | 61 | numColumns |
| LakeData | col+patch+topo+gc | 65 | nCols, nPatches, nTopounits, nGridcells |
| LakeTemperatureData | col+patch | 58 | nCols, nPatches |
| LakeHydrologyData | col+patch+topo+gc | 66 | nCols, nPatches, nTopounits, nGridcells |
| SoilTemperatureData | column | 43 | nc, dt |
| SoilFluxesData | col+patch+lun | 85 | nc, np, nlun, nfc, nfp, dt |
| SurfRunInfilData | col+gridcell | 40 | nc, ng, nfc_h, nfc_u, dt |
| HydrologyDrainageData | col+topo+gc | 53 | nc, nt, ng, nfc, dt |
| RootWaterUpdateData | col+patch | 11 | nc, np, nfc |
| UrbanData | landunit | 102 | nLandunits |

**Grand total: ~691 field declarations across 11 structs (3 of which are sub-structs in UrbanData)**

### Top Shared Fields (appearing in 6+ structs)

1. **snl** — 7 structs
2. **h2osoi_liq** — 8 structs
3. **h2osoi_ice** — 8 structs
4. **dz** — 7 structs
5. **t_grnd** — 6 structs
6. **t_soisno** — 6 structs
7. **h2osfc** — 5 structs
8. **frac_sno_eff** — 5 structs
9. **watsat** — 5 structs
10. **h2osno** — 5 structs
11. **qflx_evap_tot** — 5 structs

### Key Observations for IntegrationState Design

1. **Core column state** (`snl`, `t_grnd`, `t_soisno`, `h2osoi_liq`, `h2osoi_ice`, `dz`, `h2osno`, `h2osfc`, `frac_sno_eff`, `frac_h2osfc`) appears across virtually all kernels — prime candidates for shared column state.

2. **Soil properties** (`watsat`, `bsw`, `sucsat`, `tkmg`, `tkdry`, `tksatu`, `csol`, `hksat`) are read-only parameters — can be in a shared SoilProperties sub-struct.

3. **Patch-level flux outputs** (`eflx_sh_grnd`, `eflx_sh_tot`, `eflx_lh_tot`, `qflx_evap_soi`, `qflx_evap_tot`, `sabg`, `taux`, `tauy`, `ram1`, etc.) are shared between natural/lake/urban paths.

4. **Geometry** (`dz`, `z`, `zi`) varies in dimension: NLEVTOT (20) for most, NLEVTOT_P1 (21) for SoilTemperature. The IntegrationState should use the larger dimension.

5. **Lake-specific** fields (`dz_lake`, `t_lake`, `lake_icefrac`, `lakedepth`, `savedtke1`, `ks`, `ws`, `lake_raw`, `betaprime`) could be in a separate LakeState sub-struct.

6. **Urban** uses an entirely different level (landunit) and camelCase naming convention, making it naturally separate.

7. **Forcing** fields (`forc_rain`, `forc_snow`, `forc_t`, `forc_u`, `forc_v`, etc.) are at topounit level in lake/hydrology structs but scattered to column/patch in natural. A unified ForceState at topounit level with mapping views is recommended.

8. **Note on type variation**: NaturalPatchData/NaturalColumnData use the `DECLARE_DEVICE_VIEW` macro (producing `Array1DReal`, `Array2DReal` = generic Real precision), while later structs (SoilFluxes, SoilTemp, HydroDrain, SurfRunInfil, RootWU) use explicit `double *` Kokkos views. Unification should standardize on one approach.
