/// @file ELMxxUrban.cpp
/// The urban landunit on the coupled path (plan Stage 6.7; plan B,
/// docs/data_structures.md §7).
///
/// The urban surface is one container, `urban` (UrbanData): one record per
/// packed urban landunit, with ELM's five urban columns -- roof, sunlit
/// wall, shaded wall, impervious road, pervious road -- each with its single
/// patch, as the members urban.roof .. urban.perviousRoad. A record holds
/// what its surface physically has: `rad` (the landunit kernels' radiation
/// and flux fields), `thermal` (layers), `energy` (surface energy balance,
/// heat-solve layouts, patch fluxes), and, on the roof and both roads,
/// `snowsoil` and `water`. The roads' soil is urban.imperviousRoadSoil /
/// perviousRoadSoil.
///
/// This file is the glue ELM's driver provides: each step it gathers the
/// cell's forcing, runs the urban branch of every module in ELM's order, and
/// moves values between a record's `rad` and its column fields at the points
/// ELM's kernels exchange them. Where ELMxx has a validated kernel it runs it
/// unchanged (U-D2 a), once per surface, over the active landunits: a
/// surface's ColumnSurfaceRef (UrbanSurfaceRef) hands the builders that
/// surface's views, with column = patch = landunit. Walls skip the stages
/// that cannot act on them (precipitation, snow, runoff, infiltration, the
/// water balance); roof and impervious road skip the soil-water stages. The
/// urban branches ELMxx did not have -- CanopyHydrology, CanopyTemperature,
/// the ground heat flux, the building temperature and anthropogenic heat in
/// UrbanFluxes, urban thermal properties -- are ported here from ELM
/// (`// ELM:` on each).
///
/// Inactive landunits (0%-weight density types) take no physics: every loop
/// runs over the active filter, as ELM's do.
#include "ELMxx.h"
#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "main/SnowIndexing.h"
#include "utils/Validation.h"
#include "biogeophys/QSat.h"
#include "biogeophys/CanopyHydrologyImpl.h"
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SoilHydrologyImpl.h"
#include "biogeophys/SoilWaterMovementImpl.h"
#include "biogeophys/RootWaterUpdateImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"
#include "biogeophys/BalanceCheckImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"

#include <Kokkos_Core.hpp>
#include <vector>

struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

namespace ELMXX {

/// The C handle of a model object (every _p_ELMxx is created as one).
inline ELMxxType Handle(_p_ELMxx &e) { return static_cast<::_p_ELMxx *>(&e); }

void ComputeUrbanRadiation(_p_ELMxx &elm);
void ComputeUrbanFluxes(_p_ELMxx &elm);
void ComputeUrbanAlbedo(_p_ELMxx &elm);

namespace {

constexpr int S_ROOF = 0, S_SUNW = 1, S_SHDW = 2, S_IMPR = 3, S_PERR = 4;
constexpr int NSURF = 5;
/// The surfaces that hold snow and water (UrbanSurfaceData records).
constexpr int WET[3] = {S_ROOF, S_IMPR, S_PERR};

KOKKOS_INLINE_FUNCTION bool IsRoofOrWall(int ct) {
  return ct == ICOL_ROOF || ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL;
}

const UrbanSurfaceRadData &Rad(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.rad;
  case S_SUNW: return u.sunlitWall.rad;
  case S_SHDW: return u.shadedWall.rad;
  case S_IMPR: return u.imperviousRoad.rad;
  default:     return u.perviousRoad.rad;
  }
}
const UrbanSurfaceEnergyData &Energy(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.energy;
  case S_SUNW: return u.sunlitWall.energy;
  case S_SHDW: return u.shadedWall.energy;
  case S_IMPR: return u.imperviousRoad.energy;
  default:     return u.perviousRoad.energy;
  }
}
const ThermalLayerData &Thermal(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.thermal;
  case S_SUNW: return u.sunlitWall.thermal;
  case S_SHDW: return u.shadedWall.thermal;
  case S_IMPR: return u.imperviousRoad.thermal;
  default:     return u.perviousRoad.thermal;
  }
}
/// The road soil surface s reads: the roads' own, the stand-in elsewhere.
const UrbanRoadSoilData &RoadSoil(const _p_ELMxx &e, int s) {
  return (s == S_IMPR) ? e.urban.imperviousRoadSoil
       : (s == S_PERR) ? e.urban.perviousRoadSoil
       : e.urbanAux.noRoadSoil[s];
}

/// The roof's or a road's record (s in WET).
const UrbanSurfaceData &Wet(const UrbanData &u, int s) {
  return (s == S_ROOF) ? u.roof : (s == S_IMPR) ? u.imperviousRoad : u.perviousRoad;
}

/// Surface s as the column kernels' builders see it: its views in the
/// natural column/patch layout the validated builders read, one column and
/// one patch per landunit (c = p = k), filters over the active landunits.
/// Members the surface does not carry come from urbanAux's stand-ins: a
/// wall's snow and water (zero, snl 0, frac_sno_eff 1), the roof's and
/// walls' road soil (spval properties).
// ELMxx-only: ELM's column kernels see urban columns through filters
ColumnSurfaceRef UrbanSurfaceRef(_p_ELMxx &e, int s) {
  const auto &a = e.urbanAux;
  const auto &u = e.urban;
  const int n = e.numUrbanLandunits;
  const bool wall = (s == S_SUNW || s == S_SHDW);
  const UrbanSurfaceEnergyData &en = Energy(u, s);
  const UrbanSurfaceWaterData &wa = wall ? a.wallWater[s - 1] : Wet(u, s).water;
  const SnowSoilColumnData &ss = wall ? a.wallSnow[s - 1] : Wet(u, s).snowsoil;
  const UrbanRoadSoilData &rs = RoadSoil(e, s);
  ColumnSurfaceRef r;
  NaturalColumnData &c = r.col;
  NaturalPatchData &p = r.patch;
  c.thermal = Thermal(u, s);
  c.snowsoil = ss;
  c.t_grnd = en.t_grnd;
  c.t_h2osfc = en.t_h2osfc;
  c.t_h2osfc_bef = en.t_h2osfc_bef;
  c.emg = en.emg;
  c.htvp = en.htvp;
  c.z0mg = en.z0mg;
  c.z0hg = en.z0hg;
  c.z0qg = en.z0qg;
  c.zii = en.zii;
  c.thv = en.thv;
  c.qg = en.qg;
  c.qg_snow = en.qg_snow;
  c.qg_soil = en.qg_soil;
  c.qg_h2osfc = en.qg_h2osfc;
  c.dqgdT = en.dqgdT;
  c.t_ssbef = en.t_ssbef;
  c.t_soisno = en.t_soisno;
  c.dz = en.dz;
  c.dz_p1 = en.dz_p1;
  c.z_p1 = en.z_p1;
  c.zi_p1 = en.zi_p1;
  c.t_soisno_p1 = en.t_soisno_p1;
  c.fact = en.fact;
  c.hs_soil = en.hs_soil;
  c.hs_top_snow = en.hs_top_snow;
  c.hs_h2osfc = en.hs_h2osfc;
  c.dhsdT = en.dhsdT;
  c.sabg_lyr_col = en.sabg_lyr_col;
  c.eflx_bot = en.eflx_bot;
  c.xmf = en.xmf;
  c.eflx_building_heat = en.eflx_building_heat;
  c.errsoi_col = en.errsoi_col;
  c.albgrd = en.albgrd;
  c.albgri = en.albgri;
  c.dz_h2osfc = en.dz_h2osfc;
  c.c_h2osfc = en.c_h2osfc;
  c.xmf_h2osfc = en.xmf_h2osfc;
  c.eflx_h2osfc_to_snow = en.eflx_h2osfc_to_snow;
  c.qflx_snofrz_lyr = en.qflx_snofrz_lyr;
  c.qflx_h2osfc_to_ice = en.qflx_h2osfc_to_ice;
  c.h2osno_old = wa.h2osno_old;
  c.h2osfc = wa.h2osfc;
  c.frac_h2osfc = wa.frac_h2osfc;
  c.frac_h2osfc_act = wa.frac_h2osfc_act;
  c.h2osfc_thresh = wa.h2osfc_thresh;
  c.h2osoi_liq = wa.h2osoi_liq;
  c.h2osoi_ice = wa.h2osoi_ice;
  c.h2osoi_liq_p1 = wa.h2osoi_liq_p1;
  c.h2osoi_ice_p1 = wa.h2osoi_ice_p1;
  c.h2osoi_vol = wa.h2osoi_vol;
  c.begwb = wa.begwb;
  c.endwb = wa.endwb;
  c.errh2o = wa.errh2o;
  c.dwb = wa.dwb;
  c.wbal_inv = wa.wbal_inv;
  c.errh2osno = wa.errh2osno;
  c.snow_sources = wa.snow_sources;
  c.snow_sinks = wa.snow_sinks;
  c.h2ocan_col = wa.h2ocan_col;
  c.qflx_floodc = wa.qflx_floodc;
  c.qflx_snow_h2osfc = wa.qflx_snow_h2osfc;
  c.qflx_prec_grnd_col = wa.qflx_prec_grnd_col;
  c.qflx_ev_soil_col = wa.qflx_ev_soil_col;
  c.qflx_ev_h2osfc_col = wa.qflx_ev_h2osfc_col;
  c.qflx_surf = wa.qflx_surf;
  c.qflx_infl = wa.qflx_infl;
  c.qflx_h2osfc_surf = wa.qflx_h2osfc_surf;
  c.qflx_gross_infl_soil = wa.qflx_gross_infl_soil;
  c.qflx_gross_evap_soil = wa.qflx_gross_evap_soil;
  c.qflx_tran_veg_col = wa.qflx_tran_veg_col;
  c.qflx_evap_tot_col = wa.qflx_evap_tot_col;
  c.qflx_snwcp_ice_col = wa.qflx_snwcp_ice_col;
  c.qflx_snwcp_liq_col = wa.qflx_snwcp_liq_col;
  c.qflx_irrig = wa.qflx_irrig;
  c.f_surf_col = wa.f_surf_col;
  c.h2osoi_liq_depth_intg = wa.h2osoi_liq_depth_intg;
  c.h2osoi_ice_depth_intg = wa.h2osoi_ice_depth_intg;
  c.qflx_drain = wa.qflx_drain;
  c.qflx_drain_perched = wa.qflx_drain_perched;
  c.qflx_rsub_sat = wa.qflx_rsub_sat;
  c.qflx_lnd2ocn = wa.qflx_lnd2ocn;
  c.qflx_qrgwl = wa.qflx_qrgwl;
  c.qflx_runoff = wa.qflx_runoff;
  c.qflx_runoff_u = wa.qflx_runoff_u;
  c.qflx_runoff_r = wa.qflx_runoff_r;
  c.qflx_glcice_frz = wa.qflx_glcice_frz;
  c.qflx_irr_demand = wa.qflx_irr_demand;
  c.total_plant_stored_h2o = wa.total_plant_stored_h2o;
  c.fsat = wa.fsat;
  c.fcov = wa.fcov;
  c.watsat = rs.watsat;
  c.watsat_soi = rs.watsat_soi;
  c.bsw = rs.bsw;
  c.sucsat = rs.sucsat;
  c.hksat = rs.hksat;
  c.watfc = rs.watfc;
  c.tkmg = rs.tkmg;
  c.tkdry = rs.tkdry;
  c.tksatu = rs.tksatu;
  c.csol = rs.csol;
  c.smpmin = rs.smpmin;
  c.hkdepth = rs.hkdepth;
  c.wtfact = rs.wtfact;
  c.topo_slope = rs.topo_slope;
  c.eff_porosity = rs.eff_porosity;
  c.icefrac = rs.icefrac;
  c.fracice = rs.fracice;
  c.wa = rs.wa;
  c.zwt = rs.zwt;
  c.zwt_perched = rs.zwt_perched;
  c.frost_table = rs.frost_table;
  c.qcharge = rs.qcharge;
  c.jwt = rs.jwt;
  c.hk = rs.hk;
  c.smp = rs.smp;
  c.sw_amx = rs.sw_amx;
  c.sw_bmx = rs.sw_bmx;
  c.sw_cmx = rs.sw_cmx;
  c.sw_rmx = rs.sw_rmx;
  c.sw_dwat = rs.sw_dwat;
  c.qflx_deficit = rs.qflx_deficit;
  c.qflx_rootsoi = rs.qflx_rootsoi;
  c.rootr_col = rs.rootr_col;
  c.col_active = u.active;
  c.col_gridcell = u.gridcell;
  c.col_topounit = u.gridcell;
  c.col_itype = a.itype[s];
  c.col_pfti = a.ident;
  c.col_npfts = a.oneI;
  c.col_is_soil = a.zeroI;
  c.col_is_crop = a.zeroI;
  c.lun_itype = u.itype;
  c.lun_urbpoi = u.urbpoi;
  c.nlevbed = u.nlevbed;
  c.forc_lwrad_col = u.forcLwDown;
  c.forc_pbot_col = u.forcPbot;
  c.forc_q_col = u.forcQ;
  c.forc_rho_col = u.forcRho;
  c.forc_th_col = u.forcTh;
  c.forc_u_col = u.forcU;
  c.forc_v_col = u.forcV;
  p.albd = en.albd;
  p.albi = en.albi;
  p.cgrnd = en.cgrnd;
  p.cgrndl = en.cgrndl;
  p.cgrnds = en.cgrnds;
  p.dlrad = en.dlrad;
  p.ulrad = en.ulrad;
  p.eflx_heat_from_ac = en.eflx_heat_from_ac;
  p.eflx_wasteheat = en.eflx_wasteheat;
  p.eflx_traffic = en.eflx_traffic;
  p.eflx_lh_grnd = en.eflx_lh_grnd;
  p.eflx_lh_tot = en.eflx_lh_tot;
  p.eflx_lh_tot_r = en.eflx_lh_tot_r;
  p.eflx_lh_tot_u = en.eflx_lh_tot_u;
  p.eflx_lh_vege = en.eflx_lh_vege;
  p.eflx_lh_vegt = en.eflx_lh_vegt;
  p.eflx_lwrad_net = en.eflx_lwrad_net;
  p.eflx_lwrad_net_r = en.eflx_lwrad_net_r;
  p.eflx_lwrad_net_u = en.eflx_lwrad_net_u;
  p.eflx_lwrad_out = en.eflx_lwrad_out;
  p.eflx_lwrad_out_r = en.eflx_lwrad_out_r;
  p.eflx_lwrad_out_u = en.eflx_lwrad_out_u;
  p.eflx_sh_grnd = en.eflx_sh_grnd;
  p.eflx_sh_h2osfc = en.eflx_sh_h2osfc;
  p.eflx_sh_snow = en.eflx_sh_snow;
  p.eflx_sh_soil = en.eflx_sh_soil;
  p.eflx_sh_tot = en.eflx_sh_tot;
  p.eflx_sh_tot_r = en.eflx_sh_tot_r;
  p.eflx_sh_tot_u = en.eflx_sh_tot_u;
  p.eflx_sh_veg = en.eflx_sh_veg;
  p.eflx_soil_grnd = en.eflx_soil_grnd;
  p.eflx_soil_grnd_r = en.eflx_soil_grnd_r;
  p.eflx_soil_grnd_u = en.eflx_soil_grnd_u;
  p.errlon = en.errlon;
  p.errseb = en.errseb;
  p.errsoi_patch = en.errsoi_patch;
  p.errsol = en.errsol;
  p.fsa = en.fsa;
  p.fsr = en.fsr;
  p.fsr_nir_d = en.fsr_nir_d;
  p.fsr_nir_i = en.fsr_nir_i;
  p.fsr_vis_d = en.fsr_vis_d;
  p.fsr_vis_i = en.fsr_vis_i;
  p.netrad = en.netrad;
  p.q_ref2m = en.q_ref2m;
  p.ram1 = en.ram1;
  p.rh_ref2m = en.rh_ref2m;
  p.sabg = en.sabg;
  p.sabg_chk = en.sabg_chk;
  p.sabg_snow = en.sabg_snow;
  p.sabg_soil = en.sabg_soil;
  p.sabv = en.sabv;
  p.t_ref2m = en.t_ref2m;
  p.t_veg = en.t_veg;
  p.taux = en.taux;
  p.tauy = en.tauy;
  p.thm = en.thm;
  p.qflx_evap_soi = wa.qflx_evap_soi;
  p.qflx_tran_veg = wa.qflx_tran_veg;
  p.qflx_sub_snow = wa.qflx_sub_snow;
  p.qflx_dew_grnd = wa.qflx_dew_grnd;
  p.qflx_dew_snow = wa.qflx_dew_snow;
  p.qflx_ev_snow = wa.qflx_ev_snow;
  p.qflx_ev_soil = wa.qflx_ev_soil;
  p.qflx_ev_h2osfc = wa.qflx_ev_h2osfc;
  p.qflx_evap_grnd = wa.qflx_evap_grnd;
  p.qflx_evap_tot = wa.qflx_evap_tot;
  p.qflx_evap_veg = wa.qflx_evap_veg;
  p.qflx_evap_can = wa.qflx_evap_can;
  p.qflx_snwcp_ice = wa.qflx_snwcp_ice;
  p.qflx_snwcp_liq = wa.qflx_snwcp_liq;
  p.qflx_prec_grnd = wa.qflx_prec_grnd;
  p.qflx_prec_intr = wa.qflx_prec_intr;
  p.qflx_rain_grnd_patch = wa.qflx_rain_grnd_patch;
  p.qflx_snow_grnd_patch = wa.qflx_snow_grnd_patch;
  p.h2ocan = wa.h2ocan;
  p.fwet = wa.fwet;
  p.fdry = wa.fdry;
  p.rootr_patch = wa.rootr_patch;
  p.patch_active = u.active;
  p.patch_column = a.ident;
  p.patch_landunit = a.ident;
  p.wtcol = a.oneR;
  p.frac_veg_nosno = a.zeroI;
  p.is_on_soil_col = a.zeroI;
  p.is_on_crop_col = a.zeroI;
  p.forc_rain = u.forcRain;
  p.forc_snow = u.forcSnow;
  p.forc_solad = u.forcSolad;
  p.forc_solai = u.forcSolai;
  p.forc_hgt_t_patch = u.forcHgtT;
  r.nc = n;
  r.np = n;
  r.numLandunits = n;
  r.numFilterNoLakeC = a.numActive;
  r.numFilterNoLakeP = a.numActive;
  r.numFilterUrbanC = a.numActive;
  r.numFilterHydrologyC = (s == S_PERR) ? a.numActive : 0;  // urban hydrologyc: the pervious road
  r.filter_nolakec = a.filter_active;
  r.filter_nolakep = a.filter_active;
  r.filter_urbanc = a.filter_active;
  r.filter_hydrologyc = a.filter_active;
  r.urbpoi = u.urbpoi;
  r.t_grnd0 = a.t_grnd0;
  r.tinc = a.tinc;
  r.egsmax = a.egsmax;
  r.topsoil_evap_tot = a.topsoil_evap_tot;
  r.egirat = a.egirat;
  r.fact_out = a.fact_out;
  r.fn_out = a.fn_out;
  return r;
}

} // namespace

/// Surface s's views as history reads them (ColumnSurface.h).
ColumnSurfaceRef UrbanSurfaceViews(_p_ELMxx &e, int s) { return UrbanSurfaceRef(e, s); }
UrbanSurfaceEnergyData UrbanSurfaceEnergy(_p_ELMxx &e, int s) { return Energy(e.urban, s); }

// ═══════════════════════════════════════════════════════════════════════
// Init: filters, constant topology, stand-ins, scratch
// ═══════════════════════════════════════════════════════════════════════

/// The active landunits (ELM's filter_urbanc for each surface; the pervious
/// road's are also its urban hydrologyc), from urban.active as the driver
/// seeded it; the constant topology; the stand-ins for members a surface
/// does not carry; per-call scratch.
// ELM: filterMod :: setFilters (urban members)
void UrbanBuildFilters(_p_ELMxx &e) {
  auto &a = e.urbanAux;
  const int nl = e.numUrbanLandunits;
  const int n = nl > 0 ? nl : 1;
  auto act = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.urban.active);
  std::vector<int> all;
  for (int k = 0; k < nl; ++k)
    if (act(k) != 0) all.push_back(k);
  a.numActive = static_cast<int>(all.size());
  a.filter_active = Array1DI4("urb_filter_active", all.empty() ? 1 : all.size());
  {
    auto h = Kokkos::create_mirror_view(a.filter_active);
    for (size_t i = 0; i < all.size(); ++i) h(i) = all[i];
    Kokkos::deep_copy(a.filter_active, h);
  }
  a.ident = Array1DI4("urb_ident", n);
  {
    auto h = Kokkos::create_mirror_view(a.ident);
    for (int k = 0; k < n; ++k) h(k) = k;
    Kokkos::deep_copy(a.ident, h);
  }
  for (int s = 0; s < NSURF; ++s) {
    a.itype[s] = Array1DI4("urb_itype", n);
    Kokkos::deep_copy(a.itype[s], ICOL_ROOF + s);   // 71..75, ELM's column order
  }
  a.oneI = Array1DI4("urb_oneI", n);
  Kokkos::deep_copy(a.oneI, 1);
  a.zeroI = Array1DI4("urb_zeroI", n);
  Kokkos::deep_copy(a.zeroI, 0);
  a.oneR = Array1DReal("urb_oneR", n);
  Kokkos::deep_copy(a.oneR, 1.0);

  // A wall holds no snow and no water: zero, snl 0, and CanopyHydrology's
  // urban frac_sno_eff = 1 (the walls no longer run CanopyHydrology).
  for (int w = 0; w < 2; ++w) {
    a.wallSnow[w] = SnowSoilColumnData(n, NLEVURB);
    Kokkos::deep_copy(a.wallSnow[w].frac_sno_eff, 1.0);
    a.wallWater[w] = UrbanSurfaceWaterData(n);
  }
  // Roof and walls have no road soil: ELM's spval soil properties (the roof's
  // and walls' columns in ELM's soilstate/soilhydrology types).
  for (int i = 0; i < 3; ++i) {
    UrbanRoadSoilData r(n);
    for (auto v : {r.watsat, r.watsat_soi, r.bsw, r.sucsat, r.hksat, r.watfc, r.tkmg,
                   r.tkdry, r.tksatu, r.csol, r.watdry, r.watopt})
      Kokkos::deep_copy(v, SPVAL);
    for (auto v : {r.wa, r.zwt, r.zwt_perched, r.frost_table, r.soilalpha_u})
      Kokkos::deep_copy(v, SPVAL);
    a.noRoadSoil[i] = r;
  }

  a.t_grnd0 = Array1DR8("urb_t_grnd0", n);
  a.tinc = Array1DR8("urb_tinc", n);
  a.egsmax = Array1DR8("urb_egsmax", n);
  a.topsoil_evap_tot = Array1DR8("urb_topsoil_evap_tot", n);
  a.egirat = Array1DR8("urb_egirat", n);
  a.fact_out = Array2DR8("urb_fact_out", n, NLEVTOT_P1);
  a.fn_out = Array2DR8("urb_fn_out", n, NLEVTOT_P1);
  a.built = true;
}

// ═══════════════════════════════════════════════════════════════════════
// Top of step: forcing and the water inventory
// ═══════════════════════════════════════════════════════════════════════

/// Cell-level statics the natural column of the same cell holds
/// (surfdata- and slope-derived; ELM sets them per column, identically for
/// every column of a cell). Copied at the first urban step, because the
/// natural ones are seeded only then (elmxx_soil_kernel_init), after urban
/// init.
void UrbanCopyCellStatics(_p_ELMxx &e) {
  const int nl = e.numUrbanLandunits;
  const auto nat = e.naturalCol;
  const auto u = e.urban;
  const auto &a = e.urbanAux;
  const UrbanRoadSoilData soils[5] = {a.noRoadSoil[0], a.noRoadSoil[1], a.noRoadSoil[2],
                                      u.imperviousRoadSoil, u.perviousRoadSoil};
  for (const auto &rs : soils) {
    Kokkos::parallel_for("UrbanCellStaticsSoil", nl, KOKKOS_LAMBDA(const int k) {
      const int n = u.natcol(k);
      rs.topo_slope(k) = nat.topo_slope(n);
      rs.wtfact(k)     = nat.wtfact(n);
      rs.hkdepth(k)    = nat.hkdepth(n);
      rs.smpmin(k)     = nat.smpmin(n);
    });
  }
  for (int s = 0; s < NSURF; ++s) {
    const auto en = Energy(u, s);
    Kokkos::parallel_for("UrbanCellStaticsEnergy", nl, KOKKOS_LAMBDA(const int k) {
      en.eflx_bot(k) = 0.0;
    });
  }
  // The heat solve's _p1 slots below a roof's or wall's layers (it has
  // nlevurb of the NLEVGRND soil slots): spval, as ELM leaves them, and never
  // written (the expand/collapse run over the surface's own layers). Set at
  // the first urban step, so a run without urban physics keeps them 0; on a
  // continue run they equal the restart's.
  for (int s = 0; s < NSURF; ++s) {
    if (Thermal(u, s).nlev == NLEVGRND) continue;
    const int nlev = Thermal(u, s).nlev;
    const auto en = Energy(u, s);
    const bool wet = (s == S_ROOF);
    const auto wa = wet ? Wet(u, s).water : UrbanSurfaceWaterData();
    Kokkos::parallel_for("UrbanDeepP1", nl, KOKKOS_LAMBDA(const int k) {
      for (int j = nlev; j < NLEVGRND; ++j) {
        en.t_soisno_p1(k, NLEVSNO + 1 + j) = SPVAL;
        if (wet) {
          wa.h2osoi_liq_p1(k, NLEVSNO + 1 + j) = SPVAL;
          wa.h2osoi_ice_p1(k, NLEVSNO + 1 + j) = SPVAL;
        }
      }
    });
  }

  for (int s : WET) {
    const auto ss = Wet(u, s).snowsoil;
    const auto wa = Wet(u, s).water;
    Kokkos::parallel_for("UrbanCellStaticsWet", nl, KOKKOS_LAMBDA(const int k) {
      ss.n_melt(k) = nat.snowsoil.n_melt(u.natcol(k));
      wa.qflx_irrig(k) = 0.0;
      wa.total_plant_stored_h2o(k) = 0.0;
    });
  }
  Kokkos::fence();
}

/// The urban surface's forcing, taken on the device from the natural column
/// of the same cell, which every cell has (ELM allocates the natural
/// landunit whatever its weight). Forcing heights are ELM's urban ones,
/// forc_hgt + z_0_town + z_d_town (CanopyTemperature, urbpoi branch).
// ELM: CanopyTemperatureMod :: CanopyTemperature (forc_hgt_*_patch, urbpoi)
void UrbanGatherForcing(_p_ELMxx &e) {
  if (!e.urbanPhysicsOn) UrbanCopyCellStatics(e);
  e.urbanPhysicsOn = true;
  const auto u = e.urban;
  const auto nat = e.naturalCol;
  const auto natp = e.naturalPatch;
  Kokkos::parallel_for("UrbanGatherForcing", e.numUrbanLandunits,
      KOKKOS_LAMBDA(const int k) {
        const int nc = u.natcol(k);
        const int np = nat.col_pfti(nc);
        const double hgt = natp.forc_hgt_patch(np);
        u.forcT(k)      = nat.snowsoil.forc_t_col(nc);
        u.forcTh(k)     = nat.forc_th_col(nc);
        u.forcQ(k)      = nat.forc_q_col(nc);
        u.forcPbot(k)   = nat.forc_pbot_col(nc);
        u.forcRho(k)    = nat.forc_rho_col(nc);
        u.forcU(k)      = nat.forc_u_col(nc);
        u.forcV(k)      = nat.forc_v_col(nc);
        u.forcLwDown(k) = nat.forc_lwrad_col(nc);
        u.forcRain(k)   = natp.forc_rain(np);
        u.forcSnow(k)   = natp.forc_snow(np);
        u.forcHgtU(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        u.forcHgtT(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        for (int b = 0; b < NUMRAD; ++b) {
          u.forcSolad(k, b) = natp.forc_solad(np, b);
          u.forcSolai(k, b) = natp.forc_solai(np, b);
        }
      });
  for (int s : WET) {
    const auto ss = Wet(u, s).snowsoil;
    Kokkos::parallel_for("UrbanGatherForcingWet", e.numUrbanLandunits,
        KOKKOS_LAMBDA(const int k) {
          const int nc = u.natcol(k);
          // ELM elm_drv_init: the snow layers' ice fraction at the start of
          // the step, which compaction's non-soil melt branch reads.
          for (int sl = 0; sl < -ss.snl(k); ++sl)
            ss.frac_iceold(k, ElmSnowSlot(sl)) = ss.h2osoi_ice_sno(k, sl) /
                (ss.h2osoi_liq_sno(k, sl) + ss.h2osoi_ice_sno(k, sl));
          ss.forc_t_col(k) = nat.snowsoil.forc_t_col(nc);
          for (int a = 0; a < NFORCAER; ++a) ss.forc_aer(k, a) = nat.snowsoil.forc_aer(nc, a);
        });
  }
  Kokkos::fence();
}

/// Water inventory at the top of the step, through the same inventory the
/// natural columns use (BalanceCheckImpl), whose urban branches -- roof and
/// impervious road hold snow and their layers only, the roof over nlevurb
/// -- were already ELM's. Walls hold no water.
// ELM: BalanceCheckMod :: BeginColWaterBalance (urban branches)
void UrbanBeginWaterBalance(_p_ELMxx &e) {
  for (int s : WET) {
    auto d = BuildBalanceCheckView(Handle(e), UrbanSurfaceRef(e, s));
    BeginColWaterBalanceColumn(d);
  }
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyHydrology (roof and roads; the walls receive no precipitation)
// ═══════════════════════════════════════════════════════════════════════

/// No canopy: precipitation reaches the ground directly. The column part is
/// the natural kernel's, run with ELM's urban differences (uniform new-snow
/// depth, frac_sno_eff = 1); surface water is never held on urban columns
/// (FracH2OSfc's non-soil branch).
// ELM: CanopyHydrologyMod :: CanopyHydrology (urbpoi), FracH2OSfc (non-soil)
void UrbanCanopyHydrology(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const auto pch = r.patch;
    Kokkos::parallel_for("UrbanCanopyHydrology", a.numActive,
        KOKKOS_LAMBDA(const int f) {
          const int c = a.filter_active(f);
          const int p = col.col_pfti(c);
          const double rain = pch.forc_rain(p);
          const double snow = pch.forc_snow(p);
          const bool cap = col.snowsoil.do_capsnow(c) != 0;
          pch.h2ocan(p) = 0.0;
          pch.qflx_prec_intr(p) = 0.0;
          pch.qflx_prec_grnd(p) = rain + snow;
          pch.qflx_snow_grnd_patch(p) = cap ? 0.0 : snow;
          pch.qflx_rain_grnd_patch(p) = cap ? 0.0 : rain;
          pch.fwet(p) = 0.0;
          pch.fdry(p) = 0.0;
          // p2c, one patch of weight 1 per column
          col.snowsoil.qflx_snow_grnd(c) = pch.qflx_snow_grnd_patch(p);
          col.snowsoil.qflx_rain_grnd(c) = pch.qflx_rain_grnd_patch(p);
          col.qflx_prec_grnd_col(c) = pch.qflx_prec_grnd(p);
          col.qflx_floodc(c) = 0.0;     // no flood coupling
          CanopyHydrologyColumn(c, col.snowsoil, dtime, /*urbpoi=*/true);
          col.frac_h2osfc(c) = 0.0;
          col.frac_h2osfc_act(c) = 0.0;
        });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanRadiation (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Surface temperatures (t_grnd as the previous step left it -- ELM runs
/// UrbanRadiation before CanopyTemperature) and snow fractions into each
/// record's `rad`; the kernel; then per surface the patch outputs ELM's
/// UrbanRadiation writes, and the reflected solar SurfaceRadiation computes
/// for urban patches from UrbanAlbedo's patch albedos.
// ELM: UrbanRadiationMod :: UrbanRadiation; SurfaceRadiationMod :: SurfaceRadiation (urban fsr)
void UrbanRadiationCoupled(_p_ELMxx &e) {
  auto u = e.urban;
  const int nl = e.numUrbanLandunits;
  Kokkos::parallel_for("UrbanRadiationPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.roof.rad.temperature(k)           = u.roof.energy.t_grnd(k);
    u.sunlitWall.rad.temperature(k)     = u.sunlitWall.energy.t_grnd(k);
    u.shadedWall.rad.temperature(k)     = u.shadedWall.energy.t_grnd(k);
    u.imperviousRoad.rad.temperature(k) = u.imperviousRoad.energy.t_grnd(k);
    u.perviousRoad.rad.temperature(k)   = u.perviousRoad.energy.t_grnd(k);
    u.fracSnoRoof(k)    = u.roof.snowsoil.frac_sno(k);
    u.fracSnoImproad(k) = u.imperviousRoad.snowsoil.frac_sno(k);
    u.fracSnoPerroad(k) = u.perviousRoad.snowsoil.frac_sno(k);
  });
  Kokkos::fence();

  ComputeUrbanRadiation(e);

  for (int s = 0; s < NSURF; ++s) {
    const UrbanSurfaceRadData S = Rad(u, s);
    const UrbanSurfaceEnergyData en = Energy(u, s);
    Kokkos::parallel_for("UrbanRadiationScatter", nl, KOKKOS_LAMBDA(const int k) {
      if (u.active(k) == 0) return;
      en.eflx_lwrad_out(k)   = S.upwardLongwave(k);
      en.eflx_lwrad_net(k)   = S.netLongwave(k);
      en.eflx_lwrad_net_u(k) = S.netLongwave(k);
      en.sabg(k)  = S.sabg(k);
      en.sabv(k)  = 0.0;
      en.fsa(k)   = en.sabv(k) + en.sabg(k);
      en.fsa_u(k) = en.fsa(k);
      en.fsr_vis_d(k) = en.albd(k, 0) * u.forcSolad(k, 0);
      en.fsr_nir_d(k) = en.albd(k, 1) * u.forcSolad(k, 1);
      en.fsr_vis_i(k) = en.albi(k, 0) * u.forcSolai(k, 0);
      en.fsr_nir_i(k) = en.albi(k, 1) * u.forcSolai(k, 1);
      en.fsr(k) = en.fsr_vis_d(k) + en.fsr_nir_d(k) + en.fsr_vis_i(k) + en.fsr_nir_i(k);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyTemperature (urban branch)
// ═══════════════════════════════════════════════════════════════════════

// ELM: CanopyTemperatureMod :: CanopyTemperature (urban columns and patches)
void UrbanCanopyTemperature(_p_ELMxx &e) {
  const auto a = e.urbanAux;
  const auto u = e.urban;
  for (int s = 0; s < NSURF; ++s) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const auto pch = r.patch;
    const auto rs = RoadSoil(e, s);
    RefreshCombinedFromSplitCol(col, e.numUrbanLandunits);
    Kokkos::parallel_for("UrbanCanopyTemperature", a.numActive,
        KOKKOS_LAMBDA(const int f) {
          const int c = a.filter_active(f);
          const int ct = col.col_itype(c);
          const int snl = col.snowsoil.snl(c);

          // Saved temperatures; roof and wall layers below nlevurb do not exist.
          for (int j = 0; j < NLEVTOT; ++j) {
            const bool absent = IsRoofOrWall(ct) && j >= NLEVSNO + NLEVURB;
            col.t_ssbef(c, j) = absent ? SPVAL : col.t_soisno(c, j);
          }
          col.t_h2osfc_bef(c) = col.t_h2osfc(c);

          // Ground temperature: the snow/soil blend (frac_h2osfc is 0 here).
          const double fse = col.snowsoil.frac_sno_eff(c);
          const double fh2o = col.frac_h2osfc(c);
          const int jtop = NLEVSNO + snl;                 // ELM-ordered top layer
          const double t1 = col.t_soisno(c, NLEVSNO);
          double tg;
          if (snl < 0) {
            tg = fse * col.t_soisno(c, jtop) + (1.0 - fse - fh2o) * t1 + fh2o * col.t_h2osfc(c);
          } else {
            tg = (1.0 - fh2o) * t1 + fh2o * col.t_h2osfc(c);
          }
          col.t_grnd(c) = tg;

          // Humidity reduction per surface.
          const double fsno = col.snowsoil.frac_sno(c);
          double qred = 1.0;
          if (ct == ICOL_ROAD_PERV) {
            double hr = 0.0;
            const int nlb = col.nlevbed(c);
            for (int j = 0; j < nlb; ++j) {
              const double dzj = col.thermal.dz_soi(c, j);
              double fac = 0.0;
              if (col.thermal.t_soisno_soi(c, j) >= TFRZ) {
                const double vol_ice = Kokkos::fmin(col.watsat(c, j),
                                                    col.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE));
                const double effp = col.watsat(c, j) - vol_ice;
                const double vol_liq = Kokkos::fmin(effp, col.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O));
                fac = Kokkos::fmin(Kokkos::fmax(vol_liq - rs.watdry(c, j), 0.0) /
                                   (rs.watopt(c, j) - rs.watdry(c, j)), 1.0);
              }
              rs.rootr_road_perv(c, j) = rs.rootfr_road_perv(c, j) * fac;
              hr += rs.rootr_road_perv(c, j);
            }
            qred = (1.0 - fsno) * hr + fsno;
            if (hr > 0.0) {
              for (int j = 0; j < NLEVSOI; ++j) rs.rootr_road_perv(c, j) /= hr;
            }
            rs.soilalpha_u(c) = qred;
          } else if (ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL) {
            qred = 0.0;
            rs.soilalpha_u(c) = SPVAL;
          } else {                                        // roof, impervious road
            qred = 1.0;
            rs.soilalpha_u(c) = SPVAL;
          }

          const double pbot = col.forc_pbot_col(c);
          const double qbot = col.forc_q_col(c);
          double es, esdT, qsatg, qsatgdT;
          QSat(tg, pbot, es, esdT, qsatg, qsatgdT);
          double qg = qred * qsatg;
          double dqgdT = qred * qsatgdT;
          if (qsatg > qbot && qbot > qred * qsatg) {
            qg = qbot;
            dqgdT = 0.0;
          }
          col.qg(c) = qg;
          col.dqgdT(c) = dqgdT;
          col.qg_snow(c) = qg;
          col.qg_soil(c) = qg;
          col.qg_h2osfc(c) = qg;

          // emg: urban columns keep their cold-start surface emissivity.
          // htvp from the top layer's phase.
          const double liq_top = (snl < 0) ? col.snowsoil.h2osoi_liq_sno(c, -snl - 1) : col.snowsoil.h2osoi_liq_soi(c, 0);
          const double ice_top = (snl < 0) ? col.snowsoil.h2osoi_ice_sno(c, -snl - 1) : col.snowsoil.h2osoi_ice_soi(c, 0);
          col.htvp(c) = (liq_top <= 0.0 && ice_top > 0.0) ? HSUB : HVAP;
          col.z0mg(c) = (fsno > 0.0) ? ZSNO : ZLND;
          col.z0hg(c) = col.z0mg(c);
          col.z0qg(c) = col.z0mg(c);
          col.zii(c) = 1000.0;
          col.thv(c) = col.forc_th_col(c) * (1.0 + 0.61 * qbot);

          // Patch: flux accumulators zeroed, as for every no-lake patch.
          const int p = col.col_pfti(c);
          pch.eflx_sh_tot(p) = 0.0;
          pch.eflx_sh_tot_u(p) = 0.0;
          pch.eflx_lh_tot(p) = 0.0;
          pch.eflx_lh_tot_u(p) = 0.0;
          pch.eflx_sh_veg(p) = 0.0;
          pch.qflx_evap_tot(p) = 0.0;
          pch.qflx_evap_veg(p) = 0.0;
          pch.qflx_tran_veg(p) = 0.0;
          pch.cgrnd(p) = 0.0;
          pch.cgrnds(p) = 0.0;
          pch.cgrndl(p) = 0.0;
          pch.thm(p) = u.forcT(c) + 0.0098 * pch.forc_hgt_t_patch(p);
        });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanFluxes (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Inputs the kernel takes from the surfaces (t_grnd, qg, dqgdT as
/// CanopyTemperature left them; ELM's roof/impervious-road wet fractions;
/// the pervious road's frac_sno and soilalpha_u), the kernel, then what
/// ELM's UrbanFluxes writes beyond it: the per-patch fluxes and derivatives,
/// stress, 2 m values, the pervious road's root fractions, the building
/// temperature, and the landunit anthropogenic heat (urban_hac = 'ON':
/// air-conditioning heat, no waste heat; urban_traffic off).
// ELM: UrbanFluxesMod :: UrbanFluxes
void UrbanFluxesCoupled(_p_ELMxx &e) {
  auto u = e.urban;
  const auto a = e.urbanAux;
  const int nl = e.numUrbanLandunits;
  const double pondmx_urban = e.pondmx_urban;

  Kokkos::parallel_for("UrbanFluxesPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.roof.rad.temperature(k)           = u.roof.energy.t_grnd(k);
    u.sunlitWall.rad.temperature(k)     = u.sunlitWall.energy.t_grnd(k);
    u.shadedWall.rad.temperature(k)     = u.shadedWall.energy.t_grnd(k);
    u.imperviousRoad.rad.temperature(k) = u.imperviousRoad.energy.t_grnd(k);
    u.perviousRoad.rad.temperature(k)   = u.perviousRoad.energy.t_grnd(k);
    u.roof.rad.qg(k) = u.roof.energy.qg(k);  u.roof.rad.dqgdT(k) = u.roof.energy.dqgdT(k);
    u.imperviousRoad.rad.qg(k) = u.imperviousRoad.energy.qg(k);
    u.imperviousRoad.rad.dqgdT(k) = u.imperviousRoad.energy.dqgdT(k);
    u.perviousRoad.rad.qg(k) = u.perviousRoad.energy.qg(k);
    u.perviousRoad.rad.dqgdT(k) = u.perviousRoad.energy.dqgdT(k);
    u.sunlitWall.rad.qg(k) = u.sunlitWall.energy.qg(k);
    u.sunlitWall.rad.dqgdT(k) = u.sunlitWall.energy.dqgdT(k);
    u.shadedWall.rad.qg(k) = u.shadedWall.energy.qg(k);
    u.shadedWall.rad.dqgdT(k) = u.shadedWall.energy.dqgdT(k);
    // ELM's fwet from snow depth, else from the top layer's water against
    // pondmx_urban (ELM's literal 0.666666666666 exponent).
    for (int s = 0; s < 2; ++s) {
      const SnowSoilColumnData &ss = (s == 0) ? u.roof.snowsoil : u.imperviousRoad.snowsoil;
      double fwet;
      if (ss.snow_depth(k) > 0.0) {
        fwet = Kokkos::fmin(ss.snow_depth(k) / 0.05, 1.0);
      } else {
        fwet = Kokkos::pow(Kokkos::fmax(0.0, ss.h2osoi_liq_soi(k, 0) + ss.h2osoi_ice_soi(k, 0))
                           / pondmx_urban, 0.666666666666);
        fwet = Kokkos::fmin(fwet, 1.0);
      }
      if (s == 0) u.fwetRoof(k) = fwet; else u.fwetImproad(k) = fwet;
    }
    u.fracSnoPerroad(k) = u.perviousRoad.snowsoil.frac_sno(k);
    u.soilalphaUPerroad(k) = u.perviousRoadSoil.soilalpha_u(k);
  });
  Kokkos::fence();

  ComputeUrbanFluxes(e);

  for (int s = 0; s < NSURF; ++s) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const auto pch = r.patch;
    const UrbanSurfaceRadData S = Rad(u, s);
    const UrbanSurfaceEnergyData en = Energy(u, s);
    const auto rs = RoadSoil(e, s);
    const bool perv = (s == S_PERR);
    Kokkos::parallel_for("UrbanFluxesPost", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int k = a.filter_active(f);
      const int c = k;
      const int p = col.col_pfti(c);
      const double rho = u.forcRho(k);
      pch.ram1(p)  = u.ramu(k);
      pch.ulrad(p) = 0.0;
      pch.dlrad(p) = 0.0;
      pch.cgrnds(p) = S.cgrnds(k);
      pch.cgrndl(p) = S.cgrndl(k);
      pch.cgrnd(p)  = pch.cgrnds(p) + pch.cgrndl(p) * col.htvp(c);
      pch.taux(p) = -rho * u.forcU(k) / u.ramu(k);
      pch.tauy(p) = -rho * u.forcV(k) / u.ramu(k);
      pch.eflx_sh_grnd(p)   = S.eflxShGrnd(k);
      pch.eflx_sh_snow(p)   = 0.0;
      pch.eflx_sh_soil(p)   = 0.0;
      pch.eflx_sh_h2osfc(p) = 0.0;
      pch.eflx_sh_tot(p)    = pch.eflx_sh_grnd(p);
      pch.eflx_sh_tot_u(p)  = pch.eflx_sh_tot(p);
      pch.qflx_evap_soi(p)  = S.qflxEvapSoil(k);
      if (perv) {
        pch.qflx_tran_veg(p) = S.qflxTranEvap(k);
        pch.qflx_evap_veg(p) = pch.qflx_tran_veg(p);
      }
      for (int j = 0; j < NLEVGRND; ++j)
        pch.rootr_patch(p, j) = perv ? rs.rootr_road_perv(c, j) : 0.0;
      // 2 m values are the canyon air's.
      pch.t_ref2m(p)   = u.taf(k);
      pch.q_ref2m(p)   = u.qaf(k);
      en.t_ref2m_u(p) = u.taf(k);
      double es, esdT, qs, qsdT;
      QSat(pch.t_ref2m(p), u.forcPbot(k), es, esdT, qs, qsdT);
      pch.rh_ref2m(p)   = Kokkos::fmin(100.0, pch.q_ref2m(p) / qs * 100.0);
      en.rh_ref2m_u(p) = pch.rh_ref2m(p);
      pch.t_veg(p) = u.forcT(k);
    });
  }

  Kokkos::parallel_for("UrbanBuildingTemperature", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    // Building temperature from the inner roof and wall layers.
    const double wr = u.wtRoof(k);
    const double hwr = u.canyonHWR(k);
    const double ht = u.htRoof(k);
    const double t_roof_in = u.roof.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double t_sun_in  = u.sunlitWall.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double t_shd_in  = u.shadedWall.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double lngth_roof = (ht / hwr) * wr / (1.0 - wr);
    u.tBuilding(k) = (ht * (t_shd_in + t_sun_in) + lngth_roof * t_roof_in)
                   / (2.0 * ht + lngth_roof);

    // Anthropogenic heat, urban_hac = 'ON': air-conditioning heat from last
    // step's SoilTemperature, no waste heat; traffic off (factor 0).
    const double ac_roof = Kokkos::fabs(u.roof.energy.eflx_urban_ac(k));
    const double ac_sun  = Kokkos::fabs(u.sunlitWall.energy.eflx_urban_ac(k));
    const double ac_shd  = Kokkos::fabs(u.shadedWall.energy.eflx_urban_ac(k));
    u.eflxWasteheat(k) = 0.0;
    u.eflxHeatFromAc(k) = wr * ac_roof + (1.0 - wr) * (hwr * (ac_sun + ac_shd));
    u.eflxTraffic(k) = (1.0 - wr) * (1.0 - u.wtRoadPerv(k)) * u.eflxTrafficFactor(k);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilTemperature (every urban surface)
// ═══════════════════════════════════════════════════════════════════════

/// ELM's SoilTemperature urban path, in its order: the building temperature
/// held to its set points (which turns air conditioning or heating on); the
/// urban ground heat flux and its derivative; the urban layer thermal
/// properties; the solve (SoilTemperatureUrban, validated by replay); then
/// the air-conditioning and heating fluxes from the building heat flux.
/// Each phase runs once per surface. The walls' solve is SoilTemperatureUrban's
/// roof/wall branch, called for each wall on its own record, so a wall solver
/// with more layers can replace it there alone.
// ELM: SoilTemperatureMod :: SoilTemperature (urban), ComputeGroundHeatFluxAndDeriv (urbpoi), SoilThermProp (urban)
void UrbanSoilTemperature(_p_ELMxx &e) {
  auto u = e.urban;
  const auto a = e.urbanAux;
  const int nl = e.numUrbanLandunits;
  const double sb = SB;

  // Building temperature set points.
  Kokkos::parallel_for("UrbanBuildingSetPoints", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.coolOn(k) = 0;
    u.heatOn(k) = 0;
    if (u.tBuilding(k) > u.tBuildingMax(k)) {
      u.tBuilding(k) = u.tBuildingMax(k);
      u.coolOn(k) = 1;
    } else if (u.tBuilding(k) < u.tBuildingMin(k)) {
      u.tBuilding(k) = u.tBuildingMin(k);
      u.heatOn(k) = 1;
    }
  });
  Kokkos::fence();

  ColumnSurfaceRef refs[NSURF];
  for (int s = 0; s < NSURF; ++s) refs[s] = UrbanSurfaceRef(e, s);

  for (int s = 0; s < NSURF; ++s) RefreshCombinedFromSplitCol(refs[s].col, nl);

  for (int s = 0; s < NSURF; ++s) {
    const auto col = refs[s].col;
    const auto pch = refs[s].patch;
    const UrbanSurfaceRadData S = Rad(u, s);
    const UrbanSurfaceEnergyData en = Energy(u, s);
    Kokkos::parallel_for("UrbanGroundHeatAndThermProp", a.numActive,
        KOKKOS_LAMBDA(const int f) {
          const int c = a.filter_active(f);
          const int k = c;                  // column = landunit inside a record
          const int p = col.col_pfti(c);
          const int ct = col.col_itype(c);
          const int snl = col.snowsoil.snl(c);
          const double wr = u.wtRoof(k);

          // ── Ground heat flux: urban columns use the net longwave (urban
          //    columns exchange it with each other) and add anthropogenic heat
          //    on the roads.
          const bool road = (ct == ICOL_ROAD_PERV || ct == ICOL_ROAD_IMPERV);
          pch.eflx_wasteheat(p)    = road ? u.eflxWasteheat(k) / (1.0 - wr) : 0.0;
          pch.eflx_heat_from_ac(p) = road ? u.eflxHeatFromAc(k) / (1.0 - wr) : 0.0;
          pch.eflx_traffic(p)      = road ? u.eflxTraffic(k) / (1.0 - wr) : 0.0;
          const double htvp = col.htvp(c);
          const double gnet = pch.sabg(p) + pch.dlrad(p) - pch.eflx_lwrad_net(p)
              - (pch.eflx_sh_grnd(p) + pch.qflx_evap_soi(p) * htvp + pch.qflx_tran_veg(p) * HVAP)
              + pch.eflx_wasteheat(p) + pch.eflx_heat_from_ac(p) + pch.eflx_traffic(p);
          en.eflx_gnet(p) = gnet;
          en.eflx_anthro(p) = pch.eflx_wasteheat(p) + pch.eflx_traffic(p);
          const double tg = col.t_grnd(c);
          const double dlwrad_emit = 4.0 * col.emg(c) * sb * tg * tg * tg;
          en.dgnetdT(p) = -pch.cgrnd(p) - dlwrad_emit;
          col.hs_soil(c) = gnet;
          col.hs_top_snow(c) = gnet;
          col.hs_h2osfc(c) = gnet;
          col.dhsdT(c) = en.dgnetdT(p);
          // Absorbed solar goes to the top active layer (_p1 slots: snow
          // ELM-ordered, soil layer 1 past the standing-water node).
          for (int j = 0; j < NLEVTOT; ++j) col.sabg_lyr_col(c, j) = 0.0;
          col.sabg_lyr_col(c, (snl < 0) ? (NLEVSNO + snl) : (NLEVSNO + 1)) = pch.sabg(p);
          pch.sabg_chk(p) = pch.sabg(p);

          // ── Urban layer thermal properties for the first nlevurb layers:
          //    roof and walls prescribed; impervious road prescribed over its
          //    top nlev_improad layers; soil (Johansen, de Vries) otherwise.
          en.t_building(c) = u.tBuilding(k);
          for (int js = 0; js < NLEVURB; ++js) {
            const double dzj = col.thermal.dz_soi(c, js);
            const bool prescribed = IsRoofOrWall(ct) ||
                (ct == ICOL_ROAD_IMPERV && js < u.nlevImproad(k));
            double thk, cv;
            const double liq = col.snowsoil.h2osoi_liq_soi(c, js);
            const double ice = col.snowsoil.h2osoi_ice_soi(c, js);
            if (prescribed) {
              thk = S.tkLayer(k, js);
              cv  = S.cvLayer(k, js) * dzj;
            } else {
              const double ws = col.watsat(c, js);
              if (js + 1 > col.nlevbed(c)) {
                thk = 3.0;                                     // ELM thk_bedrock
              } else {
                const double satw = Kokkos::fmin(1.0, (liq / DENH2O + ice / DENICE) / (dzj * ws));
                if (satw > 0.1e-6) {
                  const double dke = (col.thermal.t_soisno_soi(c, js) >= TFRZ)
                                   ? Kokkos::fmax(0.0, Kokkos::log10(satw) + 1.0) : satw;
                  const double fl = (liq / (DENH2O * dzj)) /
                                    (liq / (DENH2O * dzj) + ice / (DENICE * dzj));
                  const double dksat = col.tkmg(c, js) * Kokkos::pow(TKWAT, fl * ws)
                                     * Kokkos::pow(TKICE, (1.0 - fl) * ws);
                  thk = dke * dksat + (1.0 - dke) * col.tkdry(c, js);
                } else {
                  thk = col.tkdry(c, js);
                }
              }
              cv = col.csol(c, js) * (1.0 - ws) * dzj + (ice * CPICE + liq * CPLIQ);
            }
            // Thin snow on a layerless column adds to layer 1's capacity.
            if (js == 0 && snl == 0 && col.snowsoil.h2osno(c) > 0.0) cv += CPICE * col.snowsoil.h2osno(c);
            en.thk_urban(c, js) = thk;
            en.cv_urban(c, js) = cv;
          }
          col.xmf_h2osfc(c) = 0.0;
          col.eflx_h2osfc_to_snow(c) = 0.0;
          col.qflx_h2osfc_to_ice(c) = 0.0;
          col.snowsoil.qflx_snomelt(c) = 0.0;
          col.snowsoil.qflx_snow_melt(c) = 0.0;
        });
  }
  Kokkos::fence();

  // Expand, solve, collapse one surface at a time: the solver's fact_out /
  // fn_out are per-call scratch shared by the surfaces, and the collapse
  // reads fact_out.
  for (int s = 0; s < NSURF; ++s) {
    ExpandSoilTemperatureState(refs[s]);
    auto d = BuildSoilTemperatureView(Handle(e), refs[s]);
    const UrbanSurfaceEnergyData &en = Energy(u, s);
    d.t_building = en.t_building;   // the building boundary and prescribed layers
    d.thk_urban = en.thk_urban;
    d.cv_urban = en.cv_urban;
    Kokkos::parallel_for("SoilTemperatureUrban", a.numActive, KOKKOS_LAMBDA(const int f) {
      SoilTemperatureUrban(a.filter_active(f), d);
    });
    Kokkos::fence();
    CollapseSoilTemperatureState(refs[s]);
  }

  // Air conditioning / heating from the building heat flux.
  for (int s = 0; s < NSURF; ++s) {
    const auto en = Energy(u, s);
    Kokkos::parallel_for("UrbanAcHeat", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int k = a.filter_active(f);
      const double bh = en.eflx_building_heat(k);
      en.eflx_urban_ac(k)   = (u.coolOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
      en.eflx_urban_heat(k) = (u.coolOn(k) == 0 && u.heatOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilFluxes (every urban surface)
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilFluxesMod :: SoilFluxes (urbpoi branches)
void UrbanSoilFluxes(_p_ELMxx &e) {
  const auto a = e.urbanAux;
  for (int s = 0; s < NSURF; ++s) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    RefreshCombinedFromSplitCol(r.col, e.numUrbanLandunits);
    auto d = BuildSoilFluxesView(Handle(e), r);
    SoilFluxesUrban(d);
  }
  // Column transpiration, RootWaterUpdate's driver (one patch per column).
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const auto pch = r.patch;
    Kokkos::parallel_for("UrbanTranVegCol", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int c = a.filter_active(f);
      col.qflx_tran_veg_col(c) = pch.qflx_tran_veg(col.col_pfti(c));
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyNoDrainage (roof and roads)
// ═══════════════════════════════════════════════════════════════════════

/// Snow water and the water reaching the surface (qflx_top_soil).
// ELM: SnowHydrologyMod :: SnowWater (urban columns), AerosolMod :: AerosolFluxes
void UrbanSnowWater(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const auto pch = r.patch;
    Kokkos::parallel_for("UrbanSnowWater", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int c = a.filter_active(f);
      const int p = col.col_pfti(c);
      col.snowsoil.qflx_sub_snow(c)      = pch.qflx_sub_snow(p);
      col.snowsoil.qflx_dew_snow(c)      = pch.qflx_dew_snow(p);
      col.snowsoil.qflx_dew_grnd(c)      = pch.qflx_dew_grnd(p);
      col.snowsoil.qflx_evap_grnd_col(c) = pch.qflx_evap_grnd(p);
      SnowWaterColumn(c, col.snowsoil, dtime);
      AerosolFluxesColumn(c, col.snowsoil, dtime);
    });
  }
  Kokkos::fence();
}

/// Surface runoff: saturation excess on the pervious road (hydrologyc),
/// ponding to pondmx_urban and shedding on roof and impervious road;
/// infiltration on the pervious road only.
// ELM: SoilHydrologyMod :: SurfaceRunoff, Infiltration (urban columns)
void UrbanSurfaceRunoffInfiltration(_p_ELMxx &e) {
  for (int s : WET) {
    auto d = BuildSurfaceRunoffInfiltrationView(Handle(e), UrbanSurfaceRef(e, s));
    ZeroSurfaceRunoffInfiltrationOutputs(d);
    SurfaceRunoff(d);
    SurfaceRunoffUrban(d);
    Infiltration<InfilMode::RoadPerv>(d);
    InfiltrationUrbanNonPervious(d);
  }
}

/// Root extraction and the Richards solve, pervious road only.
// ELM: SoilWaterMovementMod :: SoilWater (filter_hydrologyc, urban member)
void UrbanSoilWater(_p_ELMxx &e, double dtime) {
  const ColumnSurfaceRef s = UrbanSurfaceRef(e, S_PERR);
  if (s.numFilterHydrologyC == 0) return;
  auto r = BuildRootWaterUpdateView(Handle(e), s);
  RootWaterUpdate(r);
  auto d = BuildSoilWaterView(Handle(e), s);
  d.numFilter = s.numFilterHydrologyC;
  d.filter = s.filter_hydrologyc;
  ComputeHydraulicProperties(d);
  SetupHydrologyTridiagonal(d, dtime);
  SolveHydrologyTridiagonal(d);
  UpdateSoilWater(d, dtime);
}

/// The water table on the pervious road, then ELM's condensation renewal of
/// the top layer: pervious road and, separately, roof and impervious road,
/// snow-free columns only.
// ELM: SoilHydrologyMod :: WaterTable (urban members, condensation blocks)
void UrbanWaterTable(_p_ELMxx &e) {
  {
    const ColumnSurfaceRef s = UrbanSurfaceRef(e, S_PERR);
    if (s.numFilterHydrologyC > 0) {
      auto d = BuildSoilHydrologyView(Handle(e), s);
      WaterTableColumn(d);
    }
  }
  const auto a = e.urbanAux;
  const double dt = e.dtime;
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    Kokkos::parallel_for("UrbanCondensation", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int c = a.filter_active(f);
      const int ct = col.col_itype(c);
      if (col.snowsoil.snl(c) + 1 < 1) return;
      if (ct == ICOL_ROAD_PERV) {
        const double fh2o = col.frac_h2osfc(c);
        col.snowsoil.h2osoi_liq_soi(c, 0) += (1.0 - fh2o) * col.snowsoil.qflx_dew_grnd(c) * dt;
        col.snowsoil.h2osoi_ice_soi(c, 0) += (1.0 - fh2o) * col.snowsoil.qflx_dew_snow(c) * dt;
        if (col.snowsoil.qflx_sub_snow(c) * dt > col.snowsoil.h2osoi_ice_soi(c, 0)) {
          col.snowsoil.qflx_sub_snow(c) = col.snowsoil.h2osoi_ice_soi(c, 0) / dt;
          col.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
        } else {
          col.snowsoil.h2osoi_ice_soi(c, 0) -= (1.0 - fh2o) * col.snowsoil.qflx_sub_snow(c) * dt;
        }
      } else if (ct == ICOL_ROOF || ct == ICOL_ROAD_IMPERV) {
        col.snowsoil.h2osoi_liq_soi(c, 0) += col.snowsoil.qflx_dew_grnd(c) * dt;
        col.snowsoil.h2osoi_ice_soi(c, 0) += col.snowsoil.qflx_dew_snow(c) * dt;
        if (col.snowsoil.qflx_sub_snow(c) * dt > col.snowsoil.h2osoi_ice_soi(c, 0)) {
          col.snowsoil.qflx_sub_snow(c) = col.snowsoil.h2osoi_ice_soi(c, 0) / dt;
          col.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
        } else {
          col.snowsoil.h2osoi_ice_soi(c, 0) -= col.snowsoil.qflx_sub_snow(c) * dt;
        }
      }
    });
  }
  Kokkos::fence();
}

/// Compaction, combine, divide on the urban snow, then the tail of
/// HydrologyNoDrainage: t_grnd re-weighted from the settled layers (every
/// surface, walls included) and the volumetric water updated (roof over
/// nlevurb); then ELM's driver-level Bonan snow fraction for urban columns.
// ELM: SnowHydrologyMod :: SnowCompaction, CombineSnowLayers, DivideSnowLayers; HydrologyNoDrainage (t_grnd, h2osoi_vol); elm_driver (urban frac_sno)
void UrbanSnowLayers(_p_ELMxx &e, double dtime) {
  const auto a = e.urbanAux;
  for (int s = 0; s < NSURF; ++s) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    const auto col = r.col;
    const bool wet = (s == S_ROOF || s == S_IMPR || s == S_PERR);
    Kokkos::parallel_for("UrbanSnowLayers", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int c = a.filter_active(f);
      if (wet) {
        SnowCompactionColumn(c, col.snowsoil, dtime, /*soil=*/false);
        CombineSnowLayersColumn(c, col.snowsoil, dtime);
        DivideSnowLayersColumn(c, col.snowsoil);
      }

      const int snl = col.snowsoil.snl(c);
      const double fse = col.snowsoil.frac_sno_eff(c);
      const double fh2o = col.frac_h2osfc(c);
      const double t1 = col.thermal.t_soisno_soi(c, 0);
      if (snl < 0) {
        col.t_grnd(c) = fse * col.snowsoil.t_soisno_sno(c, -snl - 1) + (1.0 - fse - fh2o) * t1
                      + fh2o * col.t_h2osfc(c);
      } else {
        col.t_grnd(c) = (1.0 - fh2o) * t1 + fh2o * col.t_h2osfc(c);
      }
      if (!wet) return;
      const int nl = IsRoofOrWall(col.col_itype(c)) ? NLEVURB : NLEVGRND;
      for (int j = 0; j < nl; ++j) {
        const double dzj = col.thermal.dz_soi(c, j);
        col.h2osoi_vol(c, j) = col.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O)
                             + col.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE);
      }

      // ELM's driver, right after LakeHydrology (elm_driver.F90, "Fraction of
      // soil covered by snow"): urban columns take Bonan (1996),
      // frac_sno = min(snow_depth/0.05, 1). Nothing urban runs between the end
      // of HydrologyNoDrainage and that point, and the t_grnd above uses
      // frac_sno_eff (1 on urban), so it lands here unchanged.
      col.snowsoil.frac_sno(c) = Kokkos::fmin(col.snowsoil.snow_depth(c) / 0.05, 1.0);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyDrainage (roof and roads)
// ═══════════════════════════════════════════════════════════════════════

/// Drainage on the pervious road; none from roof and impervious road, whose
/// capped snow liquid becomes qflx_qrgwl; then the common pass (endwb,
/// runoff, the urban runoff split).
// ELM: SoilHydrologyMod :: Drainage (urban members); HydrologyDrainageMod :: HydrologyDrainage
void UrbanHydrologyDrainage(_p_ELMxx &e) {
  {
    const ColumnSurfaceRef s = UrbanSurfaceRef(e, S_PERR);
    if (s.numFilterHydrologyC > 0) {
      auto sh = BuildSoilHydrologyView(Handle(e), s);
      DrainageColumn(sh);
    }
  }
  const auto a = e.urbanAux;
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    if (s != S_PERR) {
      const auto col = r.col;
      Kokkos::parallel_for("UrbanNoDrainage", a.numActive, KOKKOS_LAMBDA(const int f) {
        const int c = a.filter_active(f);
        col.qflx_drain(c) = 0.0;
        col.qflx_lnd2ocn(c) = 0.0;
        col.qflx_qrgwl(c) = col.qflx_snwcp_liq_col(c);
      });
      Kokkos::fence();
    }
    auto d = BuildHydrologyDrainageView(Handle(e), r);
    HydrologyDrainageUrban(d);
  }
}

// ═══════════════════════════════════════════════════════════════════════
// BalanceCheck (urban surfaces)
// ═══════════════════════════════════════════════════════════════════════

/// Water (roof and roads): ELM's errh2o; snow: the natural snow-mass check's
/// terms (ELM's is_soil-or-urban branch). Energy (every surface): ELM's
/// urban surface balance (net longwave, anthropogenic heat); the solar and
/// longwave checks are spval over urban, as in ELM.
// ELM: BalanceCheckMod :: ColWaterBalanceCheck, BalanceCheck (urbpoi branches)
void UrbanBalanceCheck(_p_ELMxx &e) {
  const auto a = e.urbanAux;
  const auto fr = e.shared.forc_rain;
  const auto fs = e.shared.forc_snow;
  const auto fg = e.shared.qflx_floodg;
  const double dt = e.dtime;
  for (int s : WET) {
    const ColumnSurfaceRef r = UrbanSurfaceRef(e, s);
    auto d = BuildBalanceCheckView(Handle(e), r);
    ColWaterBalanceCheckColumn(d);          // snow-mass check, and errh2o below is redone
    const auto col = r.col;
    Kokkos::parallel_for("UrbanWaterBalanceCheck", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int c = a.filter_active(f);
      const int t = col.col_topounit(c);
      const int g = col.col_gridcell(c);
      const double rain = fr(t);
      const double snow = fs(t);
      col.errh2o(c) = (col.endwb(c) - col.begwb(c)) -
          (rain + snow + fg(g) - col.qflx_evap_tot_col(c) - col.qflx_surf(c) -
           col.qflx_h2osfc_surf(c) - col.qflx_qrgwl(c) - col.qflx_drain(c) -
           col.qflx_drain_perched(c) - col.qflx_snwcp_ice_col(c) - col.qflx_lnd2ocn(c)) * dt;
      col.dwb(c) = (col.endwb(c) - col.begwb(c)) / dt;
    });
  }
  for (int s = 0; s < NSURF; ++s) {
    const auto en = Energy(e.urban, s);
    Kokkos::parallel_for("UrbanEnergyBalanceCheck", a.numActive, KOKKOS_LAMBDA(const int f) {
      const int p = a.filter_active(f);
      en.errsol(p) = SPVAL;
      en.errlon(p) = SPVAL;
      en.errseb(p) = en.sabv(p) + en.sabg(p) - en.eflx_lwrad_net(p)
                   - en.eflx_sh_tot(p) - en.eflx_lh_tot(p) - en.eflx_soil_grnd(p)
                   + en.eflx_wasteheat(p) + en.eflx_heat_from_ac(p) + en.eflx_traffic(p);
      en.netrad(p) = en.fsa(p) - en.eflx_lwrad_net(p);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanAlbedo (end of step, coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Next-step albedo: coszen from the cell's natural column (the albedo
/// pass's own, L-G2), snow mass and fraction per surface; the kernel; then
/// the patch and column albedos ELM's UrbanAlbedo writes, which next step's
/// radiation reads for the reflected solar.
// ELM: UrbanAlbedoMod :: UrbanAlbedo
void UrbanSurfaceAlbedo(_p_ELMxx &e) {
  auto u = e.urban;
  const auto nat = e.naturalCol;
  const int nl = e.numUrbanLandunits;
  Kokkos::parallel_for("UrbanAlbedoPrep", nl, KOKKOS_LAMBDA(const int k) {
    if (u.active(k) == 0) return;
    u.coszen(k) = nat.coszen(u.natcol(k));
    u.h2osnoRoof(k)    = u.roof.snowsoil.h2osno(k);
    u.h2osnoImproad(k) = u.imperviousRoad.snowsoil.h2osno(k);
    u.h2osnoPerroad(k) = u.perviousRoad.snowsoil.h2osno(k);
    u.fracSnoRoof(k)    = u.roof.snowsoil.frac_sno(k);
    u.fracSnoImproad(k) = u.imperviousRoad.snowsoil.frac_sno(k);
    u.fracSnoPerroad(k) = u.perviousRoad.snowsoil.frac_sno(k);
  });
  Kokkos::fence();

  ComputeUrbanAlbedo(e);

  for (int s = 0; s < NSURF; ++s) {
    const UrbanSurfaceRadData S = Rad(u, s);
    const UrbanSurfaceEnergyData en = Energy(u, s);
    Kokkos::parallel_for("UrbanAlbedoScatter", nl, KOKKOS_LAMBDA(const int k) {
      if (u.active(k) == 0) return;
      for (int b = 0; b < NUMRAD; ++b) {
        en.albd(k, b) = S.surfAlbedoDir(k, b);
        en.albi(k, b) = S.surfAlbedoDif(k, b);
        en.albgrd(k, b) = S.grndAlbedoDir(k, b);
        en.albgri(k, b) = S.grndAlbedoDif(k, b);
      }
    });
  }
  Kokkos::fence();
}

} // namespace ELMXX

// ═══════════════════════════════════════════════════════════════════════
// C API
// ═══════════════════════════════════════════════════════════════════════

namespace {
template <class F>
void UrbanCall(ELMxxType elm, ELMxxErrorCode *status, F &&f) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  try {
    if (elm->urbanSurfaceAllocated && elm->urbanAux.built &&
        elm->numUrbanLandunits > 0) {
      f(*elm);
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}
} // namespace

extern "C" {

/// The urban surface records are allocated with the model (one per
/// landunit, ELMxxCreate); this marks them coupled. numCols/numPatches are
/// the driver's 5-per-landunit column and patch counts, checked against it.
void ELMxxAllocateUrbanSurface(ELMxxType elm, int numCols, int numPatches,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  if (numCols != 5 * elm->numUrbanLandunits || numPatches != numCols) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;   // five columns per landunit, one patch each
    return;
  }
  try {
    elm->AllocateUrbanSurface();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxUrbanBuildFilters(ELMxxType elm, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  if (!elm->urbanSurfaceAllocated) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  try {
    ELMXX::UrbanBuildFilters(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxUrbanGatherForcing(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanGatherForcing(e); });
}
void ELMxxComputeBeginWaterBalanceUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanBeginWaterBalance(e); });
}
void ELMxxComputeCanopyHydrologyUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanCanopyHydrology(e, dtime); });
}
void ELMxxComputeUrbanRadiationUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanRadiationCoupled(e); });
}
void ELMxxComputeCanopyTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanCanopyTemperature(e); });
}
void ELMxxComputeUrbanFluxesUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanFluxesCoupled(e); });
}
void ELMxxComputeSoilTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilTemperature(e); });
}
void ELMxxComputeSoilFluxesUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilFluxes(e); });
}
void ELMxxComputeSnowWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSnowWater(e, dtime); });
}
void ELMxxComputeSurfaceRunoffInfiltrationUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSurfaceRunoffInfiltration(e); });
}
void ELMxxComputeSoilWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSoilWater(e, dtime); });
}
void ELMxxComputeWaterTableUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanWaterTable(e); });
}
void ELMxxComputeSnowLayersUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [dtime](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSnowLayers(e, dtime); });
}
void ELMxxComputeHydrologyDrainageUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanHydrologyDrainage(e); });
}
void ELMxxComputeWaterBalanceCheckUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanBalanceCheck(e); });
}
void ELMxxComputeSurfaceAlbedoUrban(ELMxxType elm, ELMxxErrorCode *status) {
  UrbanCall(elm, status, [](ELMXX::_p_ELMxx &e) { ELMXX::UrbanSurfaceAlbedo(e); });
}

} // extern "C"
