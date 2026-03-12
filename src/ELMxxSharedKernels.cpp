/// @file ELMxxSharedKernels.cpp
/// C API implementation for shared-kernel adapters (SoilTemperature, SoilFluxes,
/// SurfRunInfil, RootWaterUpdate, HydrologyDrainage).
///
/// Each kernel has: Init, Set*, Get*, Compute functions.
/// The kernel data structs are stored directly in _p_ELMxx and
/// allocated lazily by the Init functions.

#include "ELMxx.h"
#include "private/DataTypes.h"
#include "private/ELMImpl.h"
#include "private/GetViewHelpers.h"
#include "private/SetViewHelpers.h"
#include "private/Validation.h"

// Kernel implementations
#include "private/SoilTemperatureImpl.h"
#include "private/SoilFluxesImpl.h"
#include "private/SurfRunInfilImpl.h"
#include "private/RootWaterUpdateImpl.h"
#include "private/HydrologyDrainageImpl.h"
#include "private/LakeFluxesImpl.h"
#include "private/LakeTemperatureImpl.h"
#include "private/LakeHydrologyImpl.h"

// The public opaque handle points to the internal implementation struct.
// This forward-declaration matches the one in ELMxx.cpp.
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

extern "C" {

static ELMXX::HydrologyDrainageData BuildHydrologyDrainageNaturalView(
    ELMxxType elm) {
  ELMXX::HydrologyDrainageData d;

  d.numCols = elm->numNaturalColumns;
  d.numTopounits = elm->shared.numTopounits;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterC = elm->shared.numFilterNoLakeC;
  d.dtime = elm->dtime;

  d.ctype = elm->naturalCol.col_itype;
  d.lun_itype = elm->naturalCol.lun_itype;
  d.lun_urbpoi = elm->naturalCol.lun_urbpoi;
  d.col_is_soil = elm->naturalCol.col_is_soil;
  d.col_is_crop = elm->naturalCol.col_is_crop;
  d.col_active = elm->naturalCol.col_active;
  d.col_topounit = elm->naturalCol.col_topounit;
  d.col_gridcell = elm->naturalCol.col_gridcell;

  d.h2ocan = elm->naturalCol.h2ocan_col;
  d.h2osno = elm->naturalCol.h2osno;
  d.h2osfc = elm->naturalCol.h2osfc;
  d.wa = elm->naturalCol.wa;
  d.begwb = elm->naturalCol.begwb;
  d.total_plant_stored_h2o = elm->naturalCol.total_plant_stored_h2o;

  d.dz = elm->naturalCol.dz_soi;
  d.h2osoi_liq = elm->naturalCol.h2osoi_liq_soi;
  d.h2osoi_ice = elm->naturalCol.h2osoi_ice_soi;

  d.qflx_evap_tot = elm->naturalCol.qflx_evap_tot_col;
  d.qflx_irrig = elm->naturalCol.qflx_irrig;
  d.f_surf_col = elm->naturalCol.f_surf_col;

  d.forc_rain = elm->shared.forc_rain;
  d.forc_snow = elm->shared.forc_snow;
  d.qflx_floodg = elm->shared.qflx_floodg;
  d.filter_nolakec = elm->shared.filter_nolakec;

  d.h2osoi_liq_depth_intg = elm->naturalCol.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = elm->naturalCol.h2osoi_ice_depth_intg;
  d.qflx_drain = elm->naturalCol.qflx_drain_in;
  d.qflx_drain_perched = elm->naturalCol.qflx_drain_perched_in;
  d.qflx_surf = elm->naturalCol.qflx_surf_in;
  d.qflx_h2osfc_surf = elm->naturalCol.qflx_h2osfc_surf_in;
  d.qflx_infl = elm->naturalCol.qflx_infl_in;
  d.qflx_rsub_sat = elm->naturalCol.qflx_rsub_sat_in;
  d.qflx_lnd2ocn = elm->naturalCol.qflx_lnd2ocn_in;
  d.qflx_qrgwl = elm->naturalCol.qflx_qrgwl_in;
  d.qflx_snwcp_ice = elm->naturalCol.qflx_snwcp_ice_col;

  d.h2osoi_vol = elm->naturalCol.h2osoi_vol;
  d.endwb = elm->naturalCol.endwb;
  d.qflx_runoff = elm->naturalCol.qflx_runoff;
  d.qflx_runoff_u = elm->naturalCol.qflx_runoff_u;
  d.qflx_runoff_r = elm->naturalCol.qflx_runoff_r;
  d.qflx_glcice_frz = elm->naturalCol.qflx_glcice_frz;
  d.qflx_irr_demand = elm->naturalCol.qflx_irr_demand;

  return d;
}

static ELMXX::HydrologyDrainageData BuildHydrologyDrainageUrbanView(
    ELMxxType elm) {
  ELMXX::HydrologyDrainageData d;

  d.numCols = elm->numUrbanColumns;
  d.numTopounits = elm->shared.numTopounits;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterC = elm->shared.numFilterNoLakeC;
  d.dtime = elm->dtime;

  d.ctype = elm->urbanCol.ctype;
  d.lun_itype = elm->urbanCol.lun_itype;
  d.lun_urbpoi = elm->urbanCol.lun_urbpoi;
  d.col_is_soil = elm->urbanCol.col_is_soil;
  d.col_is_crop = elm->urbanCol.col_is_crop;
  d.col_active = elm->urbanCol.col_active;
  d.col_topounit = elm->urbanCol.col_topounit;
  d.col_gridcell = elm->urbanCol.col_gridcell;

  d.h2ocan = elm->urbanCol.h2ocan;
  d.h2osno = elm->urbanCol.h2osno;
  d.h2osfc = elm->urbanCol.h2osfc;
  d.wa = elm->urbanCol.wa;
  d.begwb = elm->urbanCol.begwb;
  d.total_plant_stored_h2o = elm->urbanCol.total_plant_stored_h2o;

  d.dz = elm->urbanCol.dz_soi;
  d.h2osoi_liq = elm->urbanCol.h2osoi_liq_soi;
  d.h2osoi_ice = elm->urbanCol.h2osoi_ice_soi;

  d.qflx_evap_tot = elm->urbanCol.qflx_evap_tot;
  d.qflx_irrig = elm->urbanCol.qflx_irrig;
  d.f_surf_col = elm->urbanCol.f_surf_col;

  d.forc_rain = elm->shared.forc_rain;
  d.forc_snow = elm->shared.forc_snow;
  d.qflx_floodg = elm->shared.qflx_floodg;
  d.filter_nolakec = elm->shared.filter_nolakec;

  d.h2osoi_liq_depth_intg = elm->urbanCol.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = elm->urbanCol.h2osoi_ice_depth_intg;
  d.qflx_drain = elm->urbanCol.qflx_drain;
  d.qflx_drain_perched = elm->urbanCol.qflx_drain_perched;
  d.qflx_surf = elm->urbanCol.qflx_surf;
  d.qflx_h2osfc_surf = elm->urbanCol.qflx_h2osfc_surf;
  d.qflx_infl = elm->urbanCol.qflx_infl;
  d.qflx_rsub_sat = elm->urbanCol.qflx_rsub_sat;
  d.qflx_lnd2ocn = elm->urbanCol.qflx_lnd2ocn;
  d.qflx_qrgwl = elm->urbanCol.qflx_qrgwl;
  d.qflx_snwcp_ice = elm->urbanCol.qflx_snwcp_ice;

  d.h2osoi_vol = elm->urbanCol.h2osoi_vol;
  d.endwb = elm->urbanCol.endwb;
  d.qflx_runoff = elm->urbanCol.qflx_runoff;
  d.qflx_runoff_u = elm->urbanCol.qflx_runoff_u;
  d.qflx_runoff_r = elm->urbanCol.qflx_runoff_r;
  d.qflx_glcice_frz = elm->urbanCol.qflx_glcice_frz;
  d.qflx_irr_demand = elm->urbanCol.qflx_irr_demand;

  return d;
}

static ELMXX::SurfRunInfilData BuildSurfRunInfilNaturalView(ELMxxType elm) {
  ELMXX::SurfRunInfilData d;

  d.numCols = elm->numNaturalColumns;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterHydro = elm->shared.numFilterHydrologyC;
  d.numFilterUrban = elm->shared.numFilterUrbanC;

  d.origflag = elm->origflag;
  d.h2osfcflag = elm->h2osfcflag;
  d.e_ice = elm->e_ice;
  d.pc = elm->pc;
  d.mu = elm->mu;
  d.dtime = elm->dtime;
  d.pondmx_urban = elm->pondmx_urban;
  d.use_modified_infil = elm->use_modified_infil;

  d.ctype = elm->naturalCol.col_itype;
  d.col_gridcell = elm->naturalCol.col_gridcell;
  d.snl = elm->naturalCol.snl;
  d.nlevbed = elm->naturalCol.nlevbed;
  d.col_is_soil = elm->naturalCol.col_is_soil;
  d.col_is_crop = elm->naturalCol.col_is_crop;

  d.dz = elm->naturalCol.dz_soi;
  d.watsat = elm->naturalCol.watsat_soi;
  d.hksat = elm->naturalCol.hksat;
  d.h2osoi_liq = elm->naturalCol.h2osoi_liq_soi;
  d.h2osoi_ice = elm->naturalCol.h2osoi_ice_soi;

  d.wtfact = elm->naturalCol.wtfact;
  d.zwt = elm->naturalCol.zwt;
  d.zwt_perched = elm->naturalCol.zwt_perched;
  d.frost_table = elm->naturalCol.frost_table;
  d.h2osfc_thresh = elm->naturalCol.h2osfc_thresh;
  d.topo_slope = elm->naturalCol.topo_slope;
  d.h2osfc = elm->naturalCol.h2osfc;
  d.frac_h2osfc = elm->naturalCol.frac_h2osfc;
  d.frac_h2osfc_act = elm->naturalCol.frac_h2osfc_act;
  d.frac_sno_eff = elm->naturalCol.frac_sno_eff;

  d.qflx_top_soil = elm->naturalCol.qflx_top_soil;
  d.qflx_evap_grnd = elm->naturalCol.qflx_evap_grnd_col;
  d.qflx_floodc = elm->naturalCol.qflx_floodc;
  d.qflx_snow_h2osfc = elm->naturalCol.qflx_snow_h2osfc;
  d.qflx_ev_soil = elm->naturalCol.qflx_ev_soil_col;
  d.qflx_ev_h2osfc = elm->naturalCol.qflx_ev_h2osfc_col;

  d.fover = elm->shared.fover;
  d.filter_hydrologyc = elm->shared.filter_hydrologyc;
  d.filter_urbanc = elm->shared.filter_urbanc;

  d.qflx_surf = elm->naturalCol.qflx_surf;
  d.fsat = elm->naturalCol.fsat;
  d.fcov = elm->naturalCol.fcov;
  d.fracice = elm->naturalCol.fracice;
  d.icefrac = elm->naturalCol.icefrac;
  d.eff_porosity = elm->naturalCol.eff_porosity;
  d.qflx_infl = elm->naturalCol.qflx_infl;
  d.qflx_h2osfc_surf = elm->naturalCol.qflx_h2osfc_surf;
  d.qflx_gross_infl_soil = elm->naturalCol.qflx_gross_infl_soil;
  d.qflx_gross_evap_soil = elm->naturalCol.qflx_gross_evap_soil;

  return d;
}

static ELMXX::SurfRunInfilData BuildSurfRunInfilUrbanView(ELMxxType elm) {
  ELMXX::SurfRunInfilData d;

  d.numCols = elm->numUrbanColumns;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterHydro = elm->shared.numFilterHydrologyC;
  d.numFilterUrban = elm->shared.numFilterUrbanC;

  d.origflag = elm->origflag;
  d.h2osfcflag = elm->h2osfcflag;
  d.e_ice = elm->e_ice;
  d.pc = elm->pc;
  d.mu = elm->mu;
  d.dtime = elm->dtime;
  d.pondmx_urban = elm->pondmx_urban;
  d.use_modified_infil = elm->use_modified_infil;

  d.ctype = elm->urbanCol.ctype;
  d.col_gridcell = elm->urbanCol.col_gridcell;
  d.snl = elm->urbanCol.snl;
  d.nlevbed = elm->urbanCol.nlevbed;
  d.col_is_soil = elm->urbanCol.col_is_soil;
  d.col_is_crop = elm->urbanCol.col_is_crop;

  d.dz = elm->urbanCol.dz_soi;
  d.watsat = elm->urbanCol.watsat_soi;
  d.hksat = elm->urbanCol.hksat;
  d.h2osoi_liq = elm->urbanCol.h2osoi_liq_soi;
  d.h2osoi_ice = elm->urbanCol.h2osoi_ice_soi;

  d.wtfact = elm->urbanCol.wtfact;
  d.zwt = elm->urbanCol.zwt;
  d.zwt_perched = elm->urbanCol.zwt_perched;
  d.frost_table = elm->urbanCol.frost_table;
  d.h2osfc_thresh = elm->urbanCol.h2osfc_thresh;
  d.topo_slope = elm->urbanCol.topo_slope;
  d.h2osfc = elm->urbanCol.h2osfc;
  d.frac_h2osfc = elm->urbanCol.frac_h2osfc;
  d.frac_h2osfc_act = elm->urbanCol.frac_h2osfc_act;
  d.frac_sno_eff = elm->urbanCol.frac_sno_eff;

  d.qflx_top_soil = elm->urbanCol.qflx_top_soil;
  d.qflx_evap_grnd = elm->urbanCol.qflx_evap_grnd;
  d.qflx_floodc = elm->urbanCol.qflx_floodc;
  d.qflx_snow_h2osfc = elm->urbanCol.qflx_snow_h2osfc;
  d.qflx_ev_soil = elm->urbanCol.qflx_ev_soil;
  d.qflx_ev_h2osfc = elm->urbanCol.qflx_ev_h2osfc;

  d.fover = elm->shared.fover;
  d.filter_hydrologyc = elm->shared.filter_hydrologyc;
  d.filter_urbanc = elm->shared.filter_urbanc;

  d.qflx_surf = elm->urbanCol.qflx_surf;
  d.fsat = elm->urbanCol.fsat;
  d.fcov = elm->urbanCol.fcov;
  d.fracice = elm->urbanCol.fracice;
  d.icefrac = elm->urbanCol.icefrac;
  d.eff_porosity = elm->urbanCol.eff_porosity;
  d.qflx_infl = elm->urbanCol.qflx_infl;
  d.qflx_h2osfc_surf = elm->urbanCol.qflx_h2osfc_surf;
  d.qflx_gross_infl_soil = elm->urbanCol.qflx_gross_infl_soil;
  d.qflx_gross_evap_soil = elm->urbanCol.qflx_gross_evap_soil;

  return d;
}

static ELMXX::RootWaterUpdateData BuildRootWaterUpdateNaturalView(ELMxxType elm) {
  ELMXX::RootWaterUpdateData d;

  d.numCols = elm->numNaturalColumns;
  d.numPatches = elm->numNaturalPatches;
  d.numFilterC = elm->shared.numFilterHydrologyC;

  d.nlevbed = elm->naturalCol.nlevbed;
  d.npfts = elm->naturalCol.col_npfts;
  d.pfti = elm->naturalCol.col_pfti;

  d.rootr_patch = elm->naturalPatch.rootr_patch;
  d.qflx_tran_veg_patch = elm->naturalPatch.qflx_tran_veg;
  d.patch_wtcol = elm->naturalPatch.wtcol;
  d.patch_active = elm->naturalPatch.patch_active;

  d.qflx_tran_veg_col = elm->naturalCol.qflx_tran_veg_col;
  d.filter_hydrologyc = elm->shared.filter_hydrologyc;

  d.rootr_col = elm->naturalCol.rootr_col;
  d.qflx_rootsoi = elm->naturalCol.qflx_rootsoi;

  return d;
}

static ELMXX::SoilFluxesData BuildSoilFluxesNaturalView(ELMxxType elm) {
  ELMXX::SoilFluxesData d;

  d.numCols = elm->numNaturalColumns;
  d.numPatches = elm->numNaturalPatches;
  d.numLandunits = elm->numLandunits;
  d.numFilterC = elm->shared.numFilterNoLakeC;
  d.numFilterP = elm->shared.numFilterNoLakeP;
  d.dtime = elm->dtime;

  d.snl = elm->naturalCol.snl;
  d.col_itype = elm->naturalCol.col_itype;
  d.frac_sno_eff = elm->naturalCol.frac_sno_eff;
  d.frac_sno = elm->naturalCol.frac_sno;
  d.frac_h2osfc = elm->naturalCol.frac_h2osfc;
  d.h2osfc = elm->naturalCol.h2osfc;
  d.t_grnd = elm->naturalCol.t_grnd;
  d.t_h2osfc = elm->naturalCol.t_h2osfc;
  d.t_h2osfc_bef = elm->naturalCol.t_h2osfc_bef;
  d.emg = elm->naturalCol.emg;
  d.htvp = elm->naturalCol.htvp;
  d.xmf = elm->naturalCol.xmf;
  d.xmf_h2osfc = elm->naturalCol.xmf_h2osfc;
  d.c_h2osfc = elm->naturalCol.c_h2osfc;
  d.eflx_building_heat = elm->naturalCol.eflx_building_heat;
  d.eflx_h2osfc_to_snow = elm->naturalCol.eflx_h2osfc_to_snow;
  d.forc_lwrad = elm->naturalCol.forc_lwrad_col;
  d.do_capsnow = elm->naturalCol.do_capsnow;
  d.col_npfts = elm->naturalCol.col_npfts;
  d.col_pfti = elm->naturalCol.col_pfti;

  d.h2osoi_ice = elm->naturalCol.h2osoi_ice;
  d.h2osoi_liq = elm->naturalCol.h2osoi_liq;
  d.tssbef = elm->naturalCol.tssbef;
  d.t_soisno = elm->naturalCol.t_soisno;
  d.fact = elm->naturalCol.fact;

  d.patch_column = elm->naturalPatch.patch_column;
  d.patch_landunit = elm->naturalPatch.patch_landunit;
  d.frac_veg_nosno = elm->naturalPatch.frac_veg_nosno;
  d.patch_active = elm->naturalPatch.patch_active;
  d.is_on_soil_col = elm->naturalPatch.is_on_soil_col;
  d.is_on_crop_col = elm->naturalPatch.is_on_crop_col;
  d.wtcol = elm->naturalPatch.wtcol;
  d.sabg_soil = elm->naturalPatch.sabg_soil;
  d.sabg_snow = elm->naturalPatch.sabg_snow;
  d.sabg = elm->naturalPatch.sabg;
  d.dlrad = elm->naturalPatch.dlrad;
  d.ulrad = elm->naturalPatch.ulrad;
  d.cgrnds = elm->naturalPatch.cgrnds;
  d.cgrndl = elm->naturalPatch.cgrndl;
  d.eflx_sh_veg = elm->naturalPatch.eflx_sh_veg;
  d.qflx_evap_veg = elm->naturalPatch.qflx_evap_veg;
  d.qflx_tran_veg = elm->naturalPatch.qflx_tran_veg;
  d.eflx_wasteheat = elm->naturalPatch.eflx_wasteheat;
  d.eflx_heat_from_ac = elm->naturalPatch.eflx_heat_from_ac;
  d.eflx_traffic = elm->naturalPatch.eflx_traffic;

  d.urbpoi = elm->shared.urbpoi;
  d.filter_nolakec = elm->shared.filter_nolakec;
  d.filter_nolakep = elm->shared.filter_nolakep;

  d.eflx_sh_grnd = elm->naturalPatch.eflx_sh_grnd;
  d.qflx_evap_soi = elm->naturalPatch.qflx_evap_soi;
  d.qflx_ev_snow = elm->naturalPatch.qflx_ev_snow;
  d.qflx_ev_soil = elm->naturalPatch.qflx_ev_soil;
  d.qflx_ev_h2osfc = elm->naturalPatch.qflx_ev_h2osfc;
  d.eflx_lwrad_out = elm->naturalPatch.eflx_lwrad_out;
  d.eflx_lwrad_net = elm->naturalPatch.eflx_lwrad_net;
  d.eflx_lwrad_net_u = elm->naturalPatch.eflx_lwrad_net_u;
  d.qflx_snwcp_liq = elm->naturalPatch.qflx_snwcp_liq;
  d.qflx_snwcp_ice = elm->naturalPatch.qflx_snwcp_ice;

  d.eflx_sh_tot = elm->naturalPatch.eflx_sh_tot;
  d.eflx_sh_tot_r = elm->naturalPatch.eflx_sh_tot_r;
  d.eflx_sh_tot_u = elm->naturalPatch.eflx_sh_tot_u;
  d.eflx_lh_tot = elm->naturalPatch.eflx_lh_tot;
  d.eflx_lh_tot_r = elm->naturalPatch.eflx_lh_tot_r;
  d.eflx_lh_tot_u = elm->naturalPatch.eflx_lh_tot_u;
  d.eflx_lh_vege = elm->naturalPatch.eflx_lh_vege;
  d.eflx_lh_vegt = elm->naturalPatch.eflx_lh_vegt;
  d.eflx_lh_grnd = elm->naturalPatch.eflx_lh_grnd;
  d.eflx_soil_grnd = elm->naturalPatch.eflx_soil_grnd;
  d.eflx_soil_grnd_r = elm->naturalPatch.eflx_soil_grnd_r;
  d.eflx_soil_grnd_u = elm->naturalPatch.eflx_soil_grnd_u;
  d.eflx_lwrad_net_r = elm->naturalPatch.eflx_lwrad_net_r;
  d.eflx_lwrad_out_r = elm->naturalPatch.eflx_lwrad_out_r;
  d.eflx_lwrad_out_u = elm->naturalPatch.eflx_lwrad_out_u;
  d.qflx_evap_tot = elm->naturalPatch.qflx_evap_tot;
  d.qflx_evap_can = elm->naturalPatch.qflx_evap_can;
  d.qflx_evap_grnd = elm->naturalPatch.qflx_evap_grnd;
  d.qflx_sub_snow = elm->naturalPatch.qflx_sub_snow;
  d.qflx_dew_snow = elm->naturalPatch.qflx_dew_snow;
  d.qflx_dew_grnd = elm->naturalPatch.qflx_dew_grnd;
  d.errsoi_patch = elm->naturalPatch.errsoi_patch;

  d.errsoi_col = elm->naturalCol.errsoi_col;

  d.t_grnd0 = elm->shared.t_grnd0;
  d.tinc = elm->shared.tinc;
  d.egsmax = elm->shared.egsmax;
  d.topsoil_evap_tot = elm->shared.topsoil_evap_tot;
  d.egirat = elm->shared.egirat;

  return d;
}

static ELMXX::SoilTemperatureData BuildSoilTemperatureNaturalView(ELMxxType elm) {
  ELMXX::SoilTemperatureData d;

  d.numCols = elm->numNaturalColumns;
  d.dtime = elm->dtime;

  d.dz = elm->naturalCol.dz_p1;
  d.z = elm->naturalCol.z_p1;
  d.zi = elm->naturalCol.zi_p1;

  d.snl = elm->naturalCol.snl;
  d.t_h2osfc = elm->naturalCol.t_h2osfc;
  d.h2osno = elm->naturalCol.h2osno;
  d.frac_sno_eff = elm->naturalCol.frac_sno_eff;
  d.frac_h2osfc = elm->naturalCol.frac_h2osfc;
  d.h2osfc = elm->naturalCol.h2osfc;
  d.dz_h2osfc = elm->naturalCol.dz_h2osfc;

  d.t_soisno = elm->naturalCol.t_soisno_p1;
  d.h2osoi_liq = elm->naturalCol.h2osoi_liq_p1;
  d.h2osoi_ice = elm->naturalCol.h2osoi_ice_p1;

  d.watsat = elm->naturalCol.watsat;
  d.tkmg = elm->naturalCol.tkmg;
  d.tkdry = elm->naturalCol.tkdry;
  d.tksatu = elm->naturalCol.tksatu;
  d.csol = elm->naturalCol.csol;
  d.sucsat = elm->naturalCol.sucsat;
  d.bsw = elm->naturalCol.bsw;
  d.nlevbed = elm->naturalCol.nlevbed;

  d.hs_soil = elm->naturalCol.hs_soil;
  d.hs_top_snow = elm->naturalCol.hs_top_snow;
  d.hs_h2osfc = elm->naturalCol.hs_h2osfc;
  d.dhsdT = elm->naturalCol.dhsdT;
  d.sabg_lyr = elm->naturalCol.sabg_lyr_col;
  d.eflx_bot = elm->naturalCol.eflx_bot;

  d.col_itype = elm->naturalCol.col_itype;
  d.col_is_soil = elm->naturalCol.col_is_soil;
  d.col_is_crop = elm->naturalCol.col_is_crop;
  d.lun_itype = elm->naturalCol.lun_itype;

  d.t_building = elm->naturalCol.t_building;
  d.thk_urban = elm->naturalCol.thk_urban;
  d.cv_urban = elm->naturalCol.cv_urban;

  d.t_soisno_out = elm->naturalCol.t_soisno_p1;
  d.t_h2osfc_out = elm->naturalCol.t_h2osfc;
  d.h2osoi_liq_out = elm->naturalCol.h2osoi_liq_p1;
  d.h2osoi_ice_out = elm->naturalCol.h2osoi_ice_p1;
  d.xmf = elm->naturalCol.xmf;
  d.t_grnd_out = elm->naturalCol.t_grnd;
  d.eflx_building_heat = elm->naturalCol.eflx_building_heat;
  d.fact_out = elm->shared.fact_out;
  d.fn_out = elm->shared.fn_out;

  return d;
}

static void CollapseSoilTemperatureNaturalState(ELMxxType elm) {
  const int nc = elm->numNaturalColumns;

  Kokkos::parallel_for("CollapseSoilTemperatureNatural", nc,
      KOKKOS_LAMBDA(const int c) {
        constexpr int nlevsno = ELMXX::NLEVSNO;
        constexpr int nlevgrnd = ELMXX::NLEVGRND;
        for (int j = 0; j < nlevsno; ++j) {
          elm->naturalCol.t_soisno(c, j) = elm->naturalCol.t_soisno_p1(c, j);
          elm->naturalCol.h2osoi_liq(c, j) = elm->naturalCol.h2osoi_liq_p1(c, j);
          elm->naturalCol.h2osoi_ice(c, j) = elm->naturalCol.h2osoi_ice_p1(c, j);
          elm->naturalCol.fact(c, j) = elm->shared.fact_out(c, j);
        }

        for (int j = 0; j < nlevgrnd; ++j) {
          const int old_idx = nlevsno + j;
          const int new_idx = nlevsno + 1 + j;
          elm->naturalCol.t_soisno(c, old_idx) = elm->naturalCol.t_soisno_p1(c, new_idx);
          elm->naturalCol.h2osoi_liq(c, old_idx) = elm->naturalCol.h2osoi_liq_p1(c, new_idx);
          elm->naturalCol.h2osoi_ice(c, old_idx) = elm->naturalCol.h2osoi_ice_p1(c, new_idx);
          elm->naturalCol.fact(c, old_idx) = elm->shared.fact_out(c, new_idx);
        }
      });
  Kokkos::fence();
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SoilTemperature (ST)                                            ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitST(ELMxxType elm, int numCols, double dtime,
                  ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->soilTemp = ELMXX::SoilTemperatureData(numCols, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

// --- ST setters (1D) ---
#define ST_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->soilTemp.FIELD, values, size, status); \
}
#define ST_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->soilTemp.FIELD, values, size, status); \
}

ST_SET1D_INT(ELMxxSetST_Snl,         snl)
ST_SET1D(ELMxxSetST_T_h2osfc,        t_h2osfc)
ST_SET1D(ELMxxSetST_H2osno,          h2osno)
ST_SET1D(ELMxxSetST_FracSnoEff,      frac_sno_eff)
ST_SET1D(ELMxxSetST_FracH2osfc,      frac_h2osfc)
ST_SET1D(ELMxxSetST_H2osfc,          h2osfc)
ST_SET1D(ELMxxSetST_DzH2osfc,        dz_h2osfc)
ST_SET1D_INT(ELMxxSetST_Nlevbed,     nlevbed)
ST_SET1D(ELMxxSetST_HsSoil,          hs_soil)
ST_SET1D(ELMxxSetST_HsTopSnow,       hs_top_snow)
ST_SET1D(ELMxxSetST_HsH2osfc,        hs_h2osfc)
ST_SET1D(ELMxxSetST_DhsdT,           dhsdT)
ST_SET1D(ELMxxSetST_EflxBot,         eflx_bot)
ST_SET1D_INT(ELMxxSetST_ColItype,    col_itype)
ST_SET1D_INT(ELMxxSetST_ColIsSoil,   col_is_soil)
ST_SET1D_INT(ELMxxSetST_ColIsCrop,   col_is_crop)
ST_SET1D_INT(ELMxxSetST_LunItype,    lun_itype)
ST_SET1D(ELMxxSetST_TBuilding,       t_building)

// --- ST setters (2D) ---
ST_SET2D(ELMxxSetST_Dz,              dz)
ST_SET2D(ELMxxSetST_Z,               z)
ST_SET2D(ELMxxSetST_Zi,              zi)
ST_SET2D(ELMxxSetST_TSoisno,         t_soisno)
ST_SET2D(ELMxxSetST_H2osoiLiq,       h2osoi_liq)
ST_SET2D(ELMxxSetST_H2osoiIce,       h2osoi_ice)
ST_SET2D(ELMxxSetST_Watsat,          watsat)
ST_SET2D(ELMxxSetST_Tkmg,            tkmg)
ST_SET2D(ELMxxSetST_Tkdry,           tkdry)
ST_SET2D(ELMxxSetST_Tksatu,          tksatu)
ST_SET2D(ELMxxSetST_Csol,            csol)
ST_SET2D(ELMxxSetST_Sucsat,          sucsat)
ST_SET2D(ELMxxSetST_Bsw,             bsw)
ST_SET2D(ELMxxSetST_SabgLyr,         sabg_lyr)
ST_SET2D(ELMxxSetST_ThkUrban,        thk_urban)
ST_SET2D(ELMxxSetST_CvUrban,         cv_urban)

// --- ST getters ---
ST_GET2D(ELMxxGetST_TSoisnoOut,       t_soisno_out)
ST_GET1D(ELMxxGetST_TH2osfcOut,      t_h2osfc_out)
ST_GET2D(ELMxxGetST_H2osoiLiqOut,    h2osoi_liq_out)
ST_GET2D(ELMxxGetST_H2osoiIceOut,    h2osoi_ice_out)
ST_GET1D(ELMxxGetST_Xmf,             xmf)
ST_GET1D(ELMxxGetST_TGrndOut,        t_grnd_out)
ST_GET1D(ELMxxGetST_EflxBuildingHeat, eflx_building_heat)
ST_GET2D(ELMxxGetST_FactOut,         fact_out)
ST_GET2D(ELMxxGetST_FnOut,           fn_out)

#undef ST_SET1D_INT
#undef ST_SET1D
#undef ST_SET2D
#undef ST_GET1D
#undef ST_GET2D

void ELMxxComputeSoilTemperature(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int nc = elm->soilTemp.numCols;
    auto &d = elm->soilTemp;
    Kokkos::parallel_for("SoilTemperatureNonUrban", nc,
        KOKKOS_LAMBDA(const int c) {
          ELMXX::SoilTemperatureNonUrban(c, d);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSoilTemperatureNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns, elm->numLandunits);
    const int nc = elm->numNaturalColumns;
    auto d = BuildSoilTemperatureNaturalView(elm);
    Kokkos::parallel_for("SoilTemperatureNatural", nc,
        KOKKOS_LAMBDA(const int c) {
          ELMXX::SoilTemperatureNonUrban(c, d);
        });
    Kokkos::fence();
    CollapseSoilTemperatureNaturalState(elm);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SoilFluxes (SF)                                                 ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitSF(ELMxxType elm, int numCols, int numPatches,
                  int numLandunits, int numFilterC, int numFilterP,
                  double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, 0, numFilterC, numFilterP, 0, 0);
    elm->soilFluxes = ELMXX::SoilFluxesData(numCols, numPatches,
                        numLandunits, numFilterC, numFilterP, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define SF_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->soilFluxes.FIELD, values, length, status); \
}
#define SF_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->soilFluxes.FIELD, values, length, status); \
}
#define SF_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->soilFluxes.FIELD, values, size, status); \
}
#define SF_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->soilFluxes.FIELD, values, length, status); \
}

// Column 1D setters
SF_SET1D_INT(ELMxxSetSF_Snl,                snl)
SF_SET1D_INT(ELMxxSetSF_ColItype,           col_itype)
SF_SET1D(ELMxxSetSF_FracSnoEff,             frac_sno_eff)
SF_SET1D(ELMxxSetSF_FracSno,                frac_sno)
SF_SET1D(ELMxxSetSF_FracH2osfc,             frac_h2osfc)
SF_SET1D(ELMxxSetSF_H2osfc,                 h2osfc)
SF_SET1D(ELMxxSetSF_TGrnd,                  t_grnd)
SF_SET1D(ELMxxSetSF_TH2osfc,                t_h2osfc)
SF_SET1D(ELMxxSetSF_TH2osfcBef,             t_h2osfc_bef)
SF_SET1D(ELMxxSetSF_Emg,                    emg)
SF_SET1D(ELMxxSetSF_Htvp,                   htvp)
SF_SET1D(ELMxxSetSF_Xmf,                    xmf)
SF_SET1D(ELMxxSetSF_XmfH2osfc,              xmf_h2osfc)
SF_SET1D(ELMxxSetSF_CH2osfc,                c_h2osfc)
SF_SET1D(ELMxxSetSF_EflxBuildingHeat,        eflx_building_heat)
SF_SET1D(ELMxxSetSF_EflxH2osfcToSnow,       eflx_h2osfc_to_snow)
SF_SET1D(ELMxxSetSF_ForcLwrad,               forc_lwrad)
SF_SET1D_INT(ELMxxSetSF_DoCapsnow,          do_capsnow)
SF_SET1D_INT(ELMxxSetSF_ColNpfts,           col_npfts)
SF_SET1D_INT(ELMxxSetSF_ColPfti,            col_pfti)

// Column 2D setters
SF_SET2D(ELMxxSetSF_H2osoiIce,              h2osoi_ice)
SF_SET2D(ELMxxSetSF_H2osoiLiq,              h2osoi_liq)
SF_SET2D(ELMxxSetSF_Tssbef,                 tssbef)
SF_SET2D(ELMxxSetSF_TSoisno,                t_soisno)
SF_SET2D(ELMxxSetSF_Fact,                   fact)

// Patch 1D setters
SF_SET1D_INT(ELMxxSetSF_PatchColumn,        patch_column)
SF_SET1D_INT(ELMxxSetSF_PatchLandunit,      patch_landunit)
SF_SET1D_INT(ELMxxSetSF_FracVegNosno,       frac_veg_nosno)
SF_SET1D_INT(ELMxxSetSF_PatchActive,        patch_active)
SF_SET1D_INT(ELMxxSetSF_IsOnSoilCol,        is_on_soil_col)
SF_SET1D_INT(ELMxxSetSF_IsOnCropCol,        is_on_crop_col)
SF_SET1D(ELMxxSetSF_Wtcol,                  wtcol)
SF_SET1D(ELMxxSetSF_SabgSoil,               sabg_soil)
SF_SET1D(ELMxxSetSF_SabgSnow,               sabg_snow)
SF_SET1D(ELMxxSetSF_Sabg,                   sabg)
SF_SET1D(ELMxxSetSF_Dlrad,                  dlrad)
SF_SET1D(ELMxxSetSF_Ulrad,                  ulrad)
SF_SET1D(ELMxxSetSF_Cgrnds,                 cgrnds)
SF_SET1D(ELMxxSetSF_Cgrndl,                 cgrndl)
SF_SET1D(ELMxxSetSF_EflxShVeg,              eflx_sh_veg)
SF_SET1D(ELMxxSetSF_QflxEvapVeg,            qflx_evap_veg)
SF_SET1D(ELMxxSetSF_QflxTranVeg,            qflx_tran_veg)
SF_SET1D(ELMxxSetSF_EflxWasteheat,          eflx_wasteheat)
SF_SET1D(ELMxxSetSF_EflxHeatFromAc,         eflx_heat_from_ac)
SF_SET1D(ELMxxSetSF_EflxTraffic,            eflx_traffic)

// Landunit, filter setters
SF_SET1D_INT(ELMxxSetSF_Urbpoi,             urbpoi)

void ELMxxSetSF_FilterNolakec(ELMxxType elm, const int *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->soilFluxes.filter_nolakec, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.filter_nolakec, values, length, status);
}

void ELMxxSetSF_FilterNolakep(ELMxxType elm, const int *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->soilFluxes.filter_nolakep, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.filter_nolakep, values, length, status);
}

// Patch in/out setters
SF_SET1D(ELMxxSetSF_EflxShGrnd,             eflx_sh_grnd)
SF_SET1D(ELMxxSetSF_QflxEvapSoi,            qflx_evap_soi)
SF_SET1D(ELMxxSetSF_QflxEvSnow,             qflx_ev_snow)
SF_SET1D(ELMxxSetSF_QflxEvSoil,             qflx_ev_soil)
SF_SET1D(ELMxxSetSF_QflxEvH2osfc,           qflx_ev_h2osfc)
SF_SET1D(ELMxxSetSF_EflxLwradOut,           eflx_lwrad_out)
SF_SET1D(ELMxxSetSF_EflxLwradNet,           eflx_lwrad_net)
SF_SET1D(ELMxxSetSF_EflxLwradNetU,          eflx_lwrad_net_u)
SF_SET1D(ELMxxSetSF_QflxSnwcpLiq,           qflx_snwcp_liq)
SF_SET1D(ELMxxSetSF_QflxSnwcpIce,           qflx_snwcp_ice)

// Patch output getters
SF_GET1D(ELMxxGetSF_EflxShTot,              eflx_sh_tot)
SF_GET1D(ELMxxGetSF_EflxShTotR,             eflx_sh_tot_r)
SF_GET1D(ELMxxGetSF_EflxShTotU,             eflx_sh_tot_u)
SF_GET1D(ELMxxGetSF_EflxLhTot,              eflx_lh_tot)
SF_GET1D(ELMxxGetSF_EflxLhTotR,             eflx_lh_tot_r)
SF_GET1D(ELMxxGetSF_EflxLhTotU,             eflx_lh_tot_u)
SF_GET1D(ELMxxGetSF_EflxLhVege,             eflx_lh_vege)
SF_GET1D(ELMxxGetSF_EflxLhVegt,             eflx_lh_vegt)
SF_GET1D(ELMxxGetSF_EflxLhGrnd,             eflx_lh_grnd)
SF_GET1D(ELMxxGetSF_EflxSoilGrnd,           eflx_soil_grnd)
SF_GET1D(ELMxxGetSF_EflxSoilGrndR,          eflx_soil_grnd_r)
SF_GET1D(ELMxxGetSF_EflxSoilGrndU,          eflx_soil_grnd_u)
SF_GET1D(ELMxxGetSF_EflxLwradNetR,          eflx_lwrad_net_r)
SF_GET1D(ELMxxGetSF_EflxLwradOutR,          eflx_lwrad_out_r)
SF_GET1D(ELMxxGetSF_EflxLwradOutU,          eflx_lwrad_out_u)
SF_GET1D(ELMxxGetSF_QflxEvapTot,            qflx_evap_tot)
SF_GET1D(ELMxxGetSF_QflxEvapCan,            qflx_evap_can)
SF_GET1D(ELMxxGetSF_QflxEvapGrnd,           qflx_evap_grnd)
SF_GET1D(ELMxxGetSF_QflxSubSnow,            qflx_sub_snow)
SF_GET1D(ELMxxGetSF_QflxDewSnow,            qflx_dew_snow)
SF_GET1D(ELMxxGetSF_QflxDewGrnd,            qflx_dew_grnd)
SF_GET1D(ELMxxGetSF_ErrseiPatch,            errsoi_patch)
SF_GET1D(ELMxxGetSF_ErrseiCol,              errsoi_col)

// Patch in/out getters (updated values)
SF_GET1D(ELMxxGetSF_EflxShGrnd,             eflx_sh_grnd)
SF_GET1D(ELMxxGetSF_QflxEvapSoi,            qflx_evap_soi)
SF_GET1D(ELMxxGetSF_QflxEvSnow,             qflx_ev_snow)
SF_GET1D(ELMxxGetSF_QflxEvSoil,             qflx_ev_soil)
SF_GET1D(ELMxxGetSF_QflxEvH2osfc,           qflx_ev_h2osfc)
SF_GET1D(ELMxxGetSF_EflxLwradOut,           eflx_lwrad_out)
SF_GET1D(ELMxxGetSF_EflxLwradNet,           eflx_lwrad_net)
SF_GET1D(ELMxxGetSF_EflxLwradNetU,          eflx_lwrad_net_u)
SF_GET1D(ELMxxGetSF_QflxSnwcpLiq,           qflx_snwcp_liq)
SF_GET1D(ELMxxGetSF_QflxSnwcpIce,           qflx_snwcp_ice)

#undef SF_SET1D_INT
#undef SF_SET1D
#undef SF_SET2D
#undef SF_GET1D

void ELMxxComputeSoilFluxes(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::SoilFluxes(elm->soilFluxes);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSoilFluxesNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns, elm->numLandunits);
    auto d = BuildSoilFluxesNaturalView(elm);
    ELMXX::SoilFluxesNatural(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSoilFluxesUrban(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::SoilFluxesUrban(elm->soilFluxes);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SurfRunInfil (SRI)                                              ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitSRI(ELMxxType elm, int numCols, int numGridcells,
                   int numFilterHydro, int numFilterUrban,
                   double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, numGridcells, 0, 0, numFilterHydro,
                              numFilterUrban);
    elm->surfRunInfil = ELMXX::SurfRunInfilData(numCols, numGridcells,
                          numFilterHydro, numFilterUrban, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define SRI_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->surfRunInfil.FIELD, values, size, status); \
}
#define SRI_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->surfRunInfil.FIELD, values, size, status); \
}

// Column metadata (int)
SRI_SET1D_INT(ELMxxSetSRI_Ctype,            ctype)
SRI_SET1D_INT(ELMxxSetSRI_ColGridcell,      col_gridcell)
SRI_SET1D_INT(ELMxxSetSRI_Snl,              snl)
SRI_SET1D_INT(ELMxxSetSRI_Nlevbed,          nlevbed)
SRI_SET1D_INT(ELMxxSetSRI_ColIsSoil,        col_is_soil)
SRI_SET1D_INT(ELMxxSetSRI_ColIsCrop,        col_is_crop)

// Column 2D
SRI_SET2D(ELMxxSetSRI_Dz,                   dz)
SRI_SET2D(ELMxxSetSRI_Watsat,               watsat)
SRI_SET2D(ELMxxSetSRI_Hksat,                hksat)
SRI_SET2D(ELMxxSetSRI_H2osoiLiq,            h2osoi_liq)
SRI_SET2D(ELMxxSetSRI_H2osoiIce,            h2osoi_ice)

// Column 1D state
SRI_SET1D(ELMxxSetSRI_Wtfact,               wtfact)
SRI_SET1D(ELMxxSetSRI_Zwt,                  zwt)
SRI_SET1D(ELMxxSetSRI_ZwtPerched,           zwt_perched)
SRI_SET1D(ELMxxSetSRI_FrostTable,           frost_table)
SRI_SET1D(ELMxxSetSRI_H2osfcThresh,         h2osfc_thresh)
SRI_SET1D(ELMxxSetSRI_TopoSlope,            topo_slope)
SRI_SET1D(ELMxxSetSRI_H2osfc,               h2osfc)
SRI_SET1D(ELMxxSetSRI_FracH2osfc,           frac_h2osfc)
SRI_SET1D(ELMxxSetSRI_FracH2osfcAct,        frac_h2osfc_act)
SRI_SET1D(ELMxxSetSRI_FracSnoEff,           frac_sno_eff)

// Flux inputs
SRI_SET1D(ELMxxSetSRI_QflxTopSoil,          qflx_top_soil)
SRI_SET1D(ELMxxSetSRI_QflxEvapGrnd,         qflx_evap_grnd)
SRI_SET1D(ELMxxSetSRI_QflxFloodc,           qflx_floodc)
SRI_SET1D(ELMxxSetSRI_QflxSnowH2osfc,       qflx_snow_h2osfc)
SRI_SET1D(ELMxxSetSRI_QflxEvSoil,           qflx_ev_soil)
SRI_SET1D(ELMxxSetSRI_QflxEvH2osfc,         qflx_ev_h2osfc)

// Gridcell, filter
void ELMxxSetSRI_Fover(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->surfRunInfil.fover, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.fover, values, length, status);
}

void ELMxxSetSRI_FilterHydrologyc(ELMxxType elm, const int *values, int length,
                                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->surfRunInfil.filter_hydrologyc, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.filter_hydrologyc, values, length, status);
}

void ELMxxSetSRI_FilterUrbanc(ELMxxType elm, const int *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->surfRunInfil.filter_urbanc, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.filter_urbanc, values, length, status);
}

// Getters
SRI_GET1D(ELMxxGetSRI_QflxSurf,             qflx_surf)
SRI_GET1D(ELMxxGetSRI_Fsat,                 fsat)
SRI_GET1D(ELMxxGetSRI_Fcov,                 fcov)
SRI_GET2D(ELMxxGetSRI_Fracice,              fracice)
SRI_GET2D(ELMxxGetSRI_Icefrac,              icefrac)
SRI_GET2D(ELMxxGetSRI_EffPorosity,          eff_porosity)
SRI_GET1D(ELMxxGetSRI_QflxInfl,             qflx_infl)
SRI_GET1D(ELMxxGetSRI_QflxH2osfcSurf,       qflx_h2osfc_surf)
SRI_GET1D(ELMxxGetSRI_QflxGrossInflSoil,    qflx_gross_infl_soil)
SRI_GET1D(ELMxxGetSRI_QflxGrossEvapSoil,    qflx_gross_evap_soil)

#undef SRI_SET1D_INT
#undef SRI_SET1D
#undef SRI_SET2D
#undef SRI_GET1D
#undef SRI_GET2D

void ELMxxComputeSurfRunInfil(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::SurfRunInfil(elm->surfRunInfil);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSurfRunInfilNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildSurfRunInfilNaturalView(elm);
    ELMXX::SurfRunInfilNatural(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSurfRunInfilUrban(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (elm->numUrbanColumns <= 0) { *status = ELMXX_SUCCESS; return; }
    auto d = BuildSurfRunInfilUrbanView(elm);
    ELMXX::SurfRunInfilUrban(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  RootWaterUpdate (RWU)                                           ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitRWU(ELMxxType elm, int numCols, int numPatches,
                   int numFilterC, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || numFilterC <= 0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, 0, 0, 0, numFilterC, 0);
    elm->rootWaterUpdate = ELMXX::RootWaterUpdateData(numCols, numPatches, numFilterC);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define RWU_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->rootWaterUpdate.FIELD, values, length, status); \
}
#define RWU_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->rootWaterUpdate.FIELD, values, length, status); \
}
#define RWU_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->rootWaterUpdate.FIELD, values, size, status); \
}
#define RWU_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->rootWaterUpdate.FIELD, values, size, status); \
}

RWU_SET1D_INT(ELMxxSetRWU_Nlevbed,           nlevbed)
RWU_SET1D_INT(ELMxxSetRWU_Npfts,             npfts)
RWU_SET1D_INT(ELMxxSetRWU_Pfti,              pfti)
RWU_SET2D(ELMxxSetRWU_RootrPatch,            rootr_patch)
RWU_SET1D(ELMxxSetRWU_QflxTranVegPatch,      qflx_tran_veg_patch)
RWU_SET1D(ELMxxSetRWU_PatchWtcol,            patch_wtcol)
RWU_SET1D_INT(ELMxxSetRWU_PatchActive,       patch_active)
RWU_SET1D(ELMxxSetRWU_QflxTranVegCol,        qflx_tran_veg_col)
RWU_SET1D_INT(ELMxxSetRWU_FilterHydrologyc,  filter_hydrologyc)

RWU_GET2D(ELMxxGetRWU_RootrCol,              rootr_col)
RWU_GET2D(ELMxxGetRWU_QflxRootsoi,           qflx_rootsoi)

#undef RWU_SET1D_INT
#undef RWU_SET1D
#undef RWU_SET2D
#undef RWU_GET2D

void ELMxxComputeRootWaterUpdate(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::RootWaterUpdate(elm->rootWaterUpdate);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeRootWaterUpdateNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildRootWaterUpdateNaturalView(elm);
    ELMXX::RootWaterUpdate(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  HydrologyDrainage (HD)                                         ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitHD(ELMxxType elm, int numCols, int numTopounits,
                  int numGridcells, int numFilterC,
                  double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(numTopounits, numGridcells, numFilterC, 0, 0, 0);
    elm->hydrologyDrainage = ELMXX::HydrologyDrainageData(
        numCols, numTopounits, numGridcells, numFilterC, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define HD_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->hydrologyDrainage.FIELD, values, size, status); \
}
#define HD_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->hydrologyDrainage.FIELD, values, size, status); \
}

// Column metadata (int)
HD_SET1D_INT(ELMxxSetHD_Ctype,               ctype)
HD_SET1D_INT(ELMxxSetHD_LunItype,            lun_itype)
HD_SET1D_INT(ELMxxSetHD_LunUrbpoi,           lun_urbpoi)
HD_SET1D_INT(ELMxxSetHD_ColIsSoil,           col_is_soil)
HD_SET1D_INT(ELMxxSetHD_ColIsCrop,           col_is_crop)
HD_SET1D_INT(ELMxxSetHD_ColActive,           col_active)
HD_SET1D_INT(ELMxxSetHD_ColTopounit,         col_topounit)
HD_SET1D_INT(ELMxxSetHD_ColGridcell,         col_gridcell)

// Column state (double)
HD_SET1D(ELMxxSetHD_H2ocan,                 h2ocan)
HD_SET1D(ELMxxSetHD_H2osno,                 h2osno)
HD_SET1D(ELMxxSetHD_H2osfc,                 h2osfc)
HD_SET1D(ELMxxSetHD_Wa,                     wa)
HD_SET1D(ELMxxSetHD_Begwb,                  begwb)
HD_SET1D(ELMxxSetHD_TotalPlantStoredH2o,    total_plant_stored_h2o)
HD_SET1D(ELMxxSetHD_H2osoiLiqDepthIntg,   h2osoi_liq_depth_intg)
HD_SET1D(ELMxxSetHD_H2osoiIceDepthIntg,   h2osoi_ice_depth_intg)

// Column 2D
HD_SET2D(ELMxxSetHD_Dz,                     dz)
HD_SET2D(ELMxxSetHD_H2osoiLiq,              h2osoi_liq)
HD_SET2D(ELMxxSetHD_H2osoiIce,              h2osoi_ice)

// Flux inputs
HD_SET1D(ELMxxSetHD_QflxDrain,            qflx_drain)
HD_SET1D(ELMxxSetHD_QflxDrainPerched,     qflx_drain_perched)
HD_SET1D(ELMxxSetHD_QflxSurf,             qflx_surf)
HD_SET1D(ELMxxSetHD_QflxH2osfcSurf,       qflx_h2osfc_surf)
HD_SET1D(ELMxxSetHD_QflxInfl,             qflx_infl)
HD_SET1D(ELMxxSetHD_QflxRsubSat,          qflx_rsub_sat)
HD_SET1D(ELMxxSetHD_QflxLnd2ocn,          qflx_lnd2ocn)
HD_SET1D(ELMxxSetHD_QflxQrgwl,            qflx_qrgwl)
HD_SET1D(ELMxxSetHD_QflxEvapTot,            qflx_evap_tot)
HD_SET1D(ELMxxSetHD_QflxSnwcpIce,         qflx_snwcp_ice)
HD_SET1D(ELMxxSetHD_QflxIrrig,              qflx_irrig)
HD_SET1D(ELMxxSetHD_FSurfCol,               f_surf_col)

// Topounit, gridcell, filter
void ELMxxSetHD_ForcRain(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->hydrologyDrainage.forc_rain, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.forc_rain, values, length, status);
}

void ELMxxSetHD_ForcSnow(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->hydrologyDrainage.forc_snow, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.forc_snow, values, length, status);
}

void ELMxxSetHD_QflxFloodg(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->hydrologyDrainage.qflx_floodg, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.qflx_floodg, values, length, status);
}

void ELMxxSetHD_FilterNolakec(ELMxxType elm, const int *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->hydrologyDrainage.filter_nolakec, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->shared.filter_nolakec, values, length, status);
}

// Getters
HD_GET2D(ELMxxGetHD_H2osoiVol,              h2osoi_vol)
HD_GET1D(ELMxxGetHD_Endwb,                  endwb)
HD_GET1D(ELMxxGetHD_H2osoiLiqDepthIntg,     h2osoi_liq_depth_intg)
HD_GET1D(ELMxxGetHD_H2osoiIceDepthIntg,     h2osoi_ice_depth_intg)
HD_GET1D(ELMxxGetHD_QflxDrain,              qflx_drain)
HD_GET1D(ELMxxGetHD_QflxDrainPerched,       qflx_drain_perched)
HD_GET1D(ELMxxGetHD_QflxSurf,               qflx_surf)
HD_GET1D(ELMxxGetHD_QflxH2osfcSurf,         qflx_h2osfc_surf)
HD_GET1D(ELMxxGetHD_QflxInfl,               qflx_infl)
HD_GET1D(ELMxxGetHD_QflxRsubSat,            qflx_rsub_sat)
HD_GET1D(ELMxxGetHD_QflxLnd2ocn,            qflx_lnd2ocn)
HD_GET1D(ELMxxGetHD_QflxQrgwl,              qflx_qrgwl)
HD_GET1D(ELMxxGetHD_QflxRunoff,             qflx_runoff)
HD_GET1D(ELMxxGetHD_QflxRunoffU,            qflx_runoff_u)
HD_GET1D(ELMxxGetHD_QflxRunoffR,            qflx_runoff_r)
HD_GET1D(ELMxxGetHD_QflxSnwcpIce,           qflx_snwcp_ice)
HD_GET1D(ELMxxGetHD_QflxGlciceFrz,          qflx_glcice_frz)
HD_GET1D(ELMxxGetHD_QflxIrrDemand,          qflx_irr_demand)

#undef HD_SET1D_INT
#undef HD_SET1D
#undef HD_SET2D
#undef HD_GET1D
#undef HD_GET2D

void ELMxxComputeHydrologyDrainage(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::HydrologyDrainageCommon(elm->hydrologyDrainage);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeHydrologyDrainageNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildHydrologyDrainageNaturalView(elm);
    ELMXX::HydrologyDrainageNatural(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeHydrologyDrainageUrban(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (elm->numUrbanColumns <= 0) { *status = ELMXX_SUCCESS; return; }
    auto d = BuildHydrologyDrainageUrbanView(elm);
    ELMXX::HydrologyDrainageUrban(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeFluxes (LF)                                                ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitLF(ELMxxType elm, int numCols, int numPatches,
                  int numTopounits, int numGridcells,
                  ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeFluxes = ELMXX::LakeData(numCols, numPatches, numTopounits, numGridcells);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define LF_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}
#define LF_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}
#define LF_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->lakeFluxes.FIELD, values, size, status); \
}
#define LF_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}

// Mapping
LF_SET1D_INT(ELMxxSetLF_PatchColumn,     patchColumn)
LF_SET1D_INT(ELMxxSetLF_PatchTopounit,   patchTopounit)
LF_SET1D_INT(ELMxxSetLF_ColGridcell,     colGridcell)

// Column 1D
LF_SET1D_INT(ELMxxSetLF_Snl,             snl)
LF_SET1D(ELMxxSetLF_TGrndIn,             t_grnd_in)
LF_SET1D(ELMxxSetLF_Lakedepth,           lakedepth)
LF_SET1D(ELMxxSetLF_Lakefetch,           lakefetch)
LF_SET1D(ELMxxSetLF_Savedtke1,           savedtke1)
LF_SET1D(ELMxxSetLF_UstLakeIn,           ust_lake_in)
LF_SET1D(ELMxxSetLF_Z0mgColIn,           z0mg_col_in)

// Column 2D
LF_SET2D(ELMxxSetLF_Dz,                  dz)
LF_SET2D(ELMxxSetLF_DzLake,              dz_lake)
LF_SET2D(ELMxxSetLF_TLake,               t_lake)
LF_SET2D(ELMxxSetLF_TSoisno,             t_soisno)
LF_SET2D(ELMxxSetLF_H2osoiLiq,           h2osoi_liq)
LF_SET2D(ELMxxSetLF_H2osoiIce,           h2osoi_ice)

// Patch 1D
LF_SET1D(ELMxxSetLF_Sabg,                sabg)
LF_SET1D(ELMxxSetLF_ForcHgtUPatch,       forc_hgt_u_patch)
LF_SET1D(ELMxxSetLF_ForcHgtTPatch,       forc_hgt_t_patch)
LF_SET1D(ELMxxSetLF_ForcHgtQPatch,       forc_hgt_q_patch)
LF_SET1D(ELMxxSetLF_FsdsNirD,            fsds_nir_d)
LF_SET1D(ELMxxSetLF_FsdsNirI,            fsds_nir_i)
LF_SET1D(ELMxxSetLF_FsrNirD,             fsr_nir_d)
LF_SET1D(ELMxxSetLF_FsrNirI,             fsr_nir_i)

// Patch 2D
LF_SET2D(ELMxxSetLF_SabgLyr,             sabg_lyr)

// Topounit forcing
LF_SET1D(ELMxxSetLF_ForcT,               forc_t)
LF_SET1D(ELMxxSetLF_ForcTh,              forc_th)
LF_SET1D(ELMxxSetLF_ForcQ,               forc_q)
LF_SET1D(ELMxxSetLF_ForcPbot,            forc_pbot)
LF_SET1D(ELMxxSetLF_ForcRho,             forc_rho)
LF_SET1D(ELMxxSetLF_ForcU,               forc_u)
LF_SET1D(ELMxxSetLF_ForcV,               forc_v)
LF_SET1D(ELMxxSetLF_ForcLwrad,           forc_lwrad)
LF_SET1D(ELMxxSetLF_ForcRain,            forc_rain)
LF_SET1D(ELMxxSetLF_ForcSnow,            forc_snow)

// Gridcell
LF_SET1D(ELMxxSetLF_Lat,                 lat)

// Column outputs
LF_GET1D(ELMxxGetLF_TGrndOut,            t_grnd_out)
LF_GET1D(ELMxxGetLF_Z0mgColOut,          z0mg_col_out)
LF_GET1D(ELMxxGetLF_Z0hgCol,             z0hg_col)
LF_GET1D(ELMxxGetLF_Z0qgCol,             z0qg_col)
LF_GET1D(ELMxxGetLF_UstLakeOut,          ust_lake_out)
LF_GET1D(ELMxxGetLF_Betaprime,           betaprime)
LF_GET1D(ELMxxGetLF_Ks,                  ks)
LF_GET1D(ELMxxGetLF_Ws,                  ws)
LF_GET1D(ELMxxGetLF_LakeRaw,             lake_raw)

// Patch outputs
LF_GET1D(ELMxxGetLF_EflxShGrnd,          eflx_sh_grnd)
LF_GET1D(ELMxxGetLF_EflxShTot,           eflx_sh_tot)
LF_GET1D(ELMxxGetLF_EflxLhGrnd,          eflx_lh_grnd)
LF_GET1D(ELMxxGetLF_EflxLhTot,           eflx_lh_tot)
LF_GET1D(ELMxxGetLF_EflxLwradOut,        eflx_lwrad_out)
LF_GET1D(ELMxxGetLF_EflxLwradNet,        eflx_lwrad_net)
LF_GET1D(ELMxxGetLF_EflxGnet,            eflx_gnet)
LF_GET1D(ELMxxGetLF_EflxSoilGrnd,        eflx_soil_grnd)
LF_GET1D(ELMxxGetLF_Taux,                taux)
LF_GET1D(ELMxxGetLF_Tauy,                tauy)
LF_GET1D(ELMxxGetLF_QflxEvapSoi,         qflx_evap_soi)
LF_GET1D(ELMxxGetLF_QflxEvapTot,         qflx_evap_tot)
LF_GET1D(ELMxxGetLF_QflxPrecGrnd,        qflx_prec_grnd)
LF_GET1D(ELMxxGetLF_Ram1,                ram1)
LF_GET1D(ELMxxGetLF_Ram1Lake,            ram1_lake)
LF_GET1D(ELMxxGetLF_TRef2m,              t_ref2m)
LF_GET1D(ELMxxGetLF_QRef2m,              q_ref2m)
LF_GET1D(ELMxxGetLF_RhRef2m,             rh_ref2m)
LF_GET1D(ELMxxGetLF_TVeg,                t_veg)
LF_GET1D(ELMxxGetLF_SabgChk,             sabg_chk)

#undef LF_SET1D_INT
#undef LF_SET1D
#undef LF_SET2D
#undef LF_GET1D

void ELMxxComputeLakeFluxes(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int np = elm->lakeFluxes.numPatches;
    auto &lake = elm->lakeFluxes;
    Kokkos::parallel_for("LakeFluxes", np,
        KOKKOS_LAMBDA(const int p) {
          ELMXX::LakeFluxesPatch(p, lake);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeTemperature (LT)                                           ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitLT(ELMxxType elm, int numCols, int numPatches,
                  double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeTemperature = ELMXX::LakeTemperatureData(numCols, numPatches);
    elm->lakeTemperature.dtime = dtime;
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define LT_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->lakeTemperature.FIELD, values, size, status); \
}
#define LT_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->lakeTemperature.FIELD, values, size, status); \
}

// Mapping
LT_SET1D_INT(ELMxxSetLT_PatchColumn,     patchColumn)

// Column 1D
LT_SET1D_INT(ELMxxSetLT_Snl,             snl)
LT_SET1D(ELMxxSetLT_Lakedepth,           lakedepth)
LT_SET1D(ELMxxSetLT_Etal,                etal)
LT_SET1D(ELMxxSetLT_Ks,                  ks)
LT_SET1D(ELMxxSetLT_Ws,                  ws)
LT_SET1D(ELMxxSetLT_LakeRaw,             lake_raw)
LT_SET1D(ELMxxSetLT_TGrnd,               t_grnd)
LT_SET1D(ELMxxSetLT_H2osnoIn,            h2osno_in)
LT_SET1D(ELMxxSetLT_SnowDepthIn,         snow_depth_in)

// Column 2D
LT_SET2D(ELMxxSetLT_DzLake,              dz_lake)
LT_SET2D(ELMxxSetLT_ZLake,               z_lake)
LT_SET2D(ELMxxSetLT_Dz,                  dz)
LT_SET2D(ELMxxSetLT_Z,                   z)
LT_SET2D(ELMxxSetLT_Zi,                  zi)
LT_SET2D(ELMxxSetLT_TLakeIn,             t_lake_in)
LT_SET2D(ELMxxSetLT_TSoisnoIn,           t_soisno_in)
LT_SET2D(ELMxxSetLT_LakeIcefracIn,       lake_icefrac_in)
LT_SET2D(ELMxxSetLT_H2osoiLiqIn,         h2osoi_liq_in)
LT_SET2D(ELMxxSetLT_H2osoiIceIn,         h2osoi_ice_in)
LT_SET2D(ELMxxSetLT_Watsat,              watsat)
LT_SET2D(ELMxxSetLT_Tksatu,              tksatu)
LT_SET2D(ELMxxSetLT_Tkmg,                tkmg)
LT_SET2D(ELMxxSetLT_Tkdry,               tkdry)
LT_SET2D(ELMxxSetLT_Csol,                csol)

// Patch 1D
LT_SET1D(ELMxxSetLT_Sabg,                sabg)
LT_SET1D(ELMxxSetLT_FsdsNirD,            fsds_nir_d)
LT_SET1D(ELMxxSetLT_FsdsNirI,            fsds_nir_i)
LT_SET1D(ELMxxSetLT_FsrNirD,             fsr_nir_d)
LT_SET1D(ELMxxSetLT_FsrNirI,             fsr_nir_i)
LT_SET1D(ELMxxSetLT_EflxGnetIn,          eflx_gnet_in)
LT_SET1D(ELMxxSetLT_EflxShTotIn,         eflx_sh_tot_in)
LT_SET1D(ELMxxSetLT_EflxShGrndIn,        eflx_sh_grnd_in)
LT_SET1D(ELMxxSetLT_EflxSoilGrndIn,      eflx_soil_grnd_in)

// Patch 2D
LT_SET2D(ELMxxSetLT_SabgLyr,             sabg_lyr)

// Column 1D outputs
LT_GET1D(ELMxxGetLT_LakeIcethick,        lake_icethick)
LT_GET1D(ELMxxGetLT_Savedtke1,           savedtke1)
LT_GET1D(ELMxxGetLT_Betaprime,           betaprime)
LT_GET1D(ELMxxGetLT_Lakeresist,          lakeresist)
LT_GET1D(ELMxxGetLT_HcSoi,               hc_soi)
LT_GET1D(ELMxxGetLT_HcSoisno,            hc_soisno)
LT_GET1D(ELMxxGetLT_Errsoi,              errsoi)
LT_GET1D(ELMxxGetLT_H2osnoOut,           h2osno_out)
LT_GET1D(ELMxxGetLT_SnowDepthOut,        snow_depth_out)
LT_GET1D(ELMxxGetLT_QflxSnofrzCol,       qflx_snofrz_col)
LT_GET1D(ELMxxGetLT_QflxSnomelt,         qflx_snomelt)
LT_GET1D(ELMxxGetLT_QflxSnowMelt,        qflx_snow_melt)
LT_GET1D(ELMxxGetLT_EflxSnomelt,         eflx_snomelt)

// Column 2D outputs
LT_GET2D(ELMxxGetLT_TLakeOut,            t_lake_out)
LT_GET2D(ELMxxGetLT_TSoisnoOut,          t_soisno_out)
LT_GET2D(ELMxxGetLT_LakeIcefracOut,      lake_icefrac_out)
LT_GET2D(ELMxxGetLT_H2osoiLiqOut,        h2osoi_liq_out)
LT_GET2D(ELMxxGetLT_H2osoiIceOut,        h2osoi_ice_out)
LT_GET2D(ELMxxGetLT_FracIceold,          frac_iceold)

// Patch outputs
LT_GET1D(ELMxxGetLT_EflxShTotOut,        eflx_sh_tot_out)
LT_GET1D(ELMxxGetLT_EflxShGrndOut,       eflx_sh_grnd_out)
LT_GET1D(ELMxxGetLT_EflxSoilGrndOut,     eflx_soil_grnd_out)
LT_GET1D(ELMxxGetLT_EflxGnetOut,         eflx_gnet_out)

#undef LT_SET1D_INT
#undef LT_SET1D
#undef LT_SET2D
#undef LT_GET1D
#undef LT_GET2D

void ELMxxComputeLakeTemperature(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int nc = elm->lakeTemperature.numCols;
    auto &d = elm->lakeTemperature;
    // LakeTemperatureColumn takes (column_index, patch_index, data)
    // With 1:1 col:patch mapping (typical for lakes)
    Kokkos::parallel_for("LakeTemperature", nc,
        KOKKOS_LAMBDA(const int c) {
          const int p = d.patchColumn(c) >= 0 ? c : c; // 1:1 for lakes
          ELMXX::LakeTemperatureColumn(c, p, d);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeHydrology (LH)                                             ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void ELMxxInitLH(ELMxxType elm, int numCols, int numPatches,
                  int numTopounits, int numGridcells,
                  double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeHydrology = ELMXX::LakeHydrologyData(numCols, numPatches,
                           numTopounits, numGridcells);
    elm->lakeHydrology.dtime = dtime;
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

#define LH_SET1D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_SET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::SetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_SET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}
#define LH_SET2D_INT(FUNC, FIELD) \
void FUNC(ELMxxType elm, const int *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::SetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}
#define LH_GET1D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return; \
  ELMXX::GetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_GET2D(FUNC, FIELD) \
void FUNC(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) { \
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return; \
  ELMXX::GetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}

// Mapping
LH_SET1D_INT(ELMxxSetLH_PatchColumn,         patchColumn)
LH_SET1D_INT(ELMxxSetLH_PatchTopounit,       patchTopounit)
LH_SET1D_INT(ELMxxSetLH_ColTopounit,         colTopounit)
LH_SET1D_INT(ELMxxSetLH_ColGridcell,         colGridcell)

// Topounit forcing
LH_SET1D(ELMxxSetLH_ForcRain,                forc_rain)
LH_SET1D(ELMxxSetLH_ForcSnow,                forc_snow)
LH_SET1D(ELMxxSetLH_ForcT,                   forc_t)

// Gridcell
LH_SET1D(ELMxxSetLH_QflxFloodg,              qflx_floodg)

// Column 1D int
LH_SET1D_INT(ELMxxSetLH_Snl,                 snl)
LH_SET1D_INT(ELMxxSetLH_DoCapsnow,           do_capsnow)

// Column 1D double
LH_SET1D(ELMxxSetLH_H2osno,                  h2osno)
LH_SET1D(ELMxxSetLH_SnowDepth,               snow_depth)
LH_SET1D(ELMxxSetLH_TGrnd,                   t_grnd)
LH_SET1D(ELMxxSetLH_Begwb,                   begwb)
LH_SET1D(ELMxxSetLH_H2osoiLiqDepthIntg,      h2osoi_liq_depth_intg)
LH_SET1D(ELMxxSetLH_H2osoiIceDepthIntg,      h2osoi_ice_depth_intg)
LH_SET1D(ELMxxSetLH_QflxSnomelt,             qflx_snomelt)
LH_SET1D(ELMxxSetLH_QflxSnowMelt,            qflx_snow_melt)
LH_SET1D(ELMxxSetLH_EflxSnomelt,             eflx_snomelt)

// Column 2D double
LH_SET2D(ELMxxSetLH_Dz,                      dz)
LH_SET2D(ELMxxSetLH_Z,                       z)
LH_SET2D(ELMxxSetLH_Zi,                      zi)
LH_SET2D(ELMxxSetLH_H2osoiLiq,               h2osoi_liq)
LH_SET2D(ELMxxSetLH_H2osoiIce,               h2osoi_ice)
LH_SET2D(ELMxxSetLH_TSoisno,                 t_soisno)
LH_SET2D(ELMxxSetLH_FracIceold,              frac_iceold)
LH_SET2D(ELMxxSetLH_SnwRds,                  snw_rds)
LH_SET2D(ELMxxSetLH_Watsat,                  watsat)
LH_SET2D(ELMxxSetLH_DzLake,                  dz_lake)
LH_SET2D(ELMxxSetLH_TLake,                   t_lake)
LH_SET2D(ELMxxSetLH_LakeIcefrac,             lake_icefrac)

// Column 2D int
LH_SET2D_INT(ELMxxSetLH_Imelt,               imelt)

// Patch 1D
LH_SET1D(ELMxxSetLH_QflxEvapSoi,             qflx_evap_soi)
LH_SET1D(ELMxxSetLH_QflxEvapTot,             qflx_evap_tot)
LH_SET1D(ELMxxSetLH_EflxShTot,               eflx_sh_tot)
LH_SET1D(ELMxxSetLH_EflxShGrnd,              eflx_sh_grnd)
LH_SET1D(ELMxxSetLH_EflxSoilGrnd,            eflx_soil_grnd)
LH_SET1D(ELMxxSetLH_EflxGnet,                eflx_gnet)

// Column 1D outputs
LH_GET1D(ELMxxGetLH_Endwb,                   endwb)
LH_GET1D(ELMxxGetLH_QflxQrgwl,               qflx_qrgwl)
LH_GET1D(ELMxxGetLH_QflxRunoff,              qflx_runoff)
LH_GET1D(ELMxxGetLH_QflxSurf,                qflx_surf)
LH_GET1D(ELMxxGetLH_QflxDrain,               qflx_drain)
LH_GET1D(ELMxxGetLH_QflxTopSoil,             qflx_top_soil)
LH_GET1D(ELMxxGetLH_QflxSlTopSoil,           qflx_sl_top_soil)
LH_GET1D(ELMxxGetLH_QflxFloodc,              qflx_floodc)
LH_GET1D(ELMxxGetLH_QflxInfl,                qflx_infl)
LH_GET1D(ELMxxGetLH_Snowice,                 snowice)
LH_GET1D(ELMxxGetLH_Snowliq,                 snowliq)
LH_GET1D(ELMxxGetLH_H2osnoTop,               h2osno_top)
LH_GET1D(ELMxxGetLH_FracSnoEff,              frac_sno_eff)
LH_GET1D(ELMxxGetLH_SnotTop,                 snot_top)
LH_GET1D(ELMxxGetLH_DTdzTop,                 dTdz_top)
LH_GET1D(ELMxxGetLH_SnwRdsTop,               snw_rds_top)
LH_GET1D(ELMxxGetLH_SnoLiqTop,               sno_liq_top)

// Column 2D output
LH_GET2D(ELMxxGetLH_H2osoiVol,               h2osoi_vol)

// Patch outputs
LH_GET1D(ELMxxGetLH_QflxPrecGrnd,            qflx_prec_grnd)
LH_GET1D(ELMxxGetLH_QflxSnowGrndPatch,       qflx_snow_grnd_patch)
LH_GET1D(ELMxxGetLH_QflxRainGrnd,            qflx_rain_grnd)
LH_GET1D(ELMxxGetLH_QflxEvapGrnd,            qflx_evap_grnd)
LH_GET1D(ELMxxGetLH_QflxSubSnow,             qflx_sub_snow)
LH_GET1D(ELMxxGetLH_QflxDewSnow,             qflx_dew_snow)
LH_GET1D(ELMxxGetLH_QflxDewGrnd,             qflx_dew_grnd)
LH_GET1D(ELMxxGetLH_QflxSnwcpIce,            qflx_snwcp_ice)
LH_GET1D(ELMxxGetLH_QflxSnwcpLiq,            qflx_snwcp_liq)
LH_GET1D(ELMxxGetLH_EflxGrndLake,            eflx_grnd_lake)

#undef LH_SET1D_INT
#undef LH_SET1D
#undef LH_SET2D
#undef LH_SET2D_INT
#undef LH_GET1D
#undef LH_GET2D

void ELMxxComputeLakeHydrology(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::LakeHydrology(elm->lakeHydrology);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

} // extern "C"
