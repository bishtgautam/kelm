/// @file kELMLake.cpp
/// The lake surface on the coupled path (plan Stage 6.5, L-D1).
///
/// Lake state lives in lakeCol, a peer of the natural and urban
/// containers. The three validated lake kernels are unchanged; what is new is
/// how their per-kernel *Data views are BUILT: every one is a handle onto the
/// lake surface, so a field one kernel writes is the field the next one reads.
/// That is the point of the design -- the standalone path (kELMInitLF/LT/LH +
/// kELMAllocateLakeState) gave each kernel its own copy of the snow geometry,
/// and LakeHydrology changes it in place.
///
/// Two conventions the builders must respect (LakeColumnData.h):
///   - zi: lakeCol.zi is LakeHydrology's (NLEVTOT+1, slot i <-> ELM zi(i-5)).
///     LakeTemperature reads zi(c, j) as the bottom interface of layer j, i.e.
///     ELM zi(j-4), so it gets lakeCol.zi_lt, refreshed from zi before it runs.
///   - forcing is indexed by lake column ("topounit" = "gridcell" = column).
///
/// Also here, because they act on the lake surface only:
///   kELMLakeGatherForcing            forcing from the cell's natural column
///   kELMComputeSurfaceAlbedoLake     ELM SurfaceAlbedoMod :: SoilAlbedo, lake
///                                     branch, and the non-vegetated patch path
///   kELMComputeSurfaceRadiationLake  ELM SurfaceRadiationMod :: SurfaceRadiation,
///                                     for lake patches (no canopy)
///   kELMComputeBeginWaterBalanceLake / ...WaterBalanceCheckLake
///                                     ELM BalanceCheckMod, lake columns

#include "kELM.h"
#include "main/ELMImpl.h"
#include "biogeophys/LakeFluxesImpl.h"
#include "biogeophys/LakeTemperatureImpl.h"
#include "biogeophys/LakeHydrologyImpl.h"
#include "biogeophys/SnowSnicarRTImpl.h"
#include "biogeophys/SnowSnicarAgeImpl.h"
#include "biogeophys/SurfaceAlbedoImpl.h"

#include <Kokkos_Core.hpp>

// The opaque C handle's concrete type, as every translation unit spells it.
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace {

using KELM::LakeData;
using KELM::LakeTemperatureData;
using KELM::LakeHydrologyData;
using KELM::NUMRAD;
using KELM::NLEVSNO;
using KELM::NLEVTOT;
using KELM::TFRZ;

// SurfaceAlbedoMod's ice-fraction coefficient (D. Mironov 2010). The lake
// albedos (alblak, alblakwi) are local to the albedo kernel: CUDA device
// code cannot index namespace-scope arrays.
constexpr double CALB = 95.6;                     // ELM: SurfaceAlbedoMod calb

bool Ready(::_p_kELM *elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  if (!elm->lakeSurfaceAllocated) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

// kELM-only: the per-kernel views as handles onto the lake surface.
LakeData BuildLakeFluxesLakeView(::_p_kELM *e) {
  auto &c = e->lakeCol;
  LakeData d;
  d.numCols = e->numLakeColumns;
  d.numPatches = e->numLakeColumns; // one patch per lake column
  d.numTopounits = e->numLakeColumns;
  d.numGridcells = e->numLakeColumns;
  // The kernels address patch-level fields through patch -> column. On the
  // lake surface patch k is column k, so col_topounit (the identity, set at
  // allocation) serves as that map.
  d.patchColumn = c.col_topounit;
  d.patchTopounit = c.col_topounit;
  d.colGridcell = c.col_topounit;
  d.snl = c.snl;
  d.t_grnd_in = c.t_grnd;
  d.t_grnd_out = c.t_grnd;
  d.lakedepth = c.lakedepth;
  d.lakefetch = c.lakefetch;
  d.savedtke1 = c.savedtke1;
  d.ust_lake_in = c.ust_lake;
  d.ust_lake_out = c.ust_lake;
  d.z0mg_col_in = c.z0mg;
  d.z0mg_col_out = c.z0mg;
  d.dz = c.dz;
  d.dz_lake = c.dz_lake;
  d.t_lake = c.t_lake;
  d.t_soisno = c.t_soisno;
  d.h2osoi_liq = c.h2osoi_liq;
  d.h2osoi_ice = c.h2osoi_ice;
  d.sabg = c.sabg;
  d.forc_hgt_u_patch = c.forc_hgt_u_patch;
  d.forc_hgt_t_patch = c.forc_hgt_t_patch;
  d.forc_hgt_q_patch = c.forc_hgt_q_patch;
  d.fsds_nir_d = c.fsds_nir_d;
  d.fsds_nir_i = c.fsds_nir_i;
  d.fsr_nir_d = c.fsr_nir_d;
  d.fsr_nir_i = c.fsr_nir_i;
  d.sabg_lyr = c.sabg_lyr;
  d.forc_t = c.forc_t;
  d.forc_th = c.forc_th;
  d.forc_q = c.forc_q;
  d.forc_pbot = c.forc_pbot;
  d.forc_rho = c.forc_rho;
  d.forc_u = c.forc_u;
  d.forc_v = c.forc_v;
  d.forc_lwrad = c.forc_lwrad;
  d.forc_rain = c.forc_rain;
  d.forc_snow = c.forc_snow;
  d.lat = c.lat;
  d.z0hg_col = c.z0hg;
  d.z0qg_col = c.z0qg;
  d.betaprime = c.betaprime;
  d.ks = c.ks;
  d.ws = c.ws;
  d.lake_raw = c.lake_raw;
  d.eflx_sh_grnd = c.eflx_sh_grnd;
  d.eflx_sh_tot = c.eflx_sh_tot;
  d.eflx_lh_grnd = c.eflx_lh_grnd;
  d.eflx_lh_tot = c.eflx_lh_tot;
  d.eflx_lwrad_out = c.eflx_lwrad_out;
  d.eflx_lwrad_net = c.eflx_lwrad_net;
  d.eflx_gnet = c.eflx_gnet;
  d.eflx_soil_grnd = c.eflx_soil_grnd;
  d.taux = c.taux;
  d.tauy = c.tauy;
  d.qflx_evap_soi = c.qflx_evap_soi;
  d.qflx_evap_tot = c.qflx_evap_tot;
  d.qflx_prec_grnd = c.qflx_prec_grnd;
  d.ram1 = c.ram1;
  d.ram1_lake = c.ram1_lake;
  d.u10_elm = c.fvdiag.u10_elm;
  d.fv = c.fvdiag.fv;
  d.t_ref2m = c.t_ref2m;
  d.q_ref2m = c.q_ref2m;
  d.rh_ref2m = c.rh_ref2m;
  d.t_veg = c.t_veg;
  d.sabg_chk = c.sabg_chk;
  return d;
}

LakeTemperatureData BuildLakeTemperatureLakeView(::_p_kELM *e, double dtime) {
  auto &c = e->lakeCol;
  LakeTemperatureData d;
  d.numCols = e->numLakeColumns;
  d.numPatches = e->numLakeColumns; // one patch per lake column
  d.dtime = dtime;
  // The kernels address patch-level fields through patch -> column. On the
  // lake surface patch k is column k, so col_topounit (the identity, set at
  // allocation) serves as that map.
  d.patchColumn = c.col_topounit;
  d.snl = c.snl;
  d.lakedepth = c.lakedepth;
  d.etal = c.etal;
  d.ks = c.ks;
  d.ws = c.ws;
  d.lake_raw = c.lake_raw;
  d.t_grnd = c.t_grnd;
  d.h2osno_in = c.h2osno;
  d.snow_depth_in = c.snow_depth;
  d.dz_lake = c.dz_lake;
  d.z_lake = c.z_lake;
  d.dz = c.dz;
  d.z = c.z;
  d.zi = c.zi_lt; // LakeTemperature's convention, see the file header
  d.t_lake_in = c.t_lake;
  d.t_soisno_in = c.t_soisno;
  d.lake_icefrac_in = c.lake_icefrac;
  d.h2osoi_liq_in = c.h2osoi_liq;
  d.h2osoi_ice_in = c.h2osoi_ice;
  d.watsat = c.watsat;
  d.tksatu = c.tksatu;
  d.tkmg = c.tkmg;
  d.tkdry = c.tkdry;
  d.csol = c.csol;
  d.sabg = c.sabg;
  d.fsds_nir_d = c.fsds_nir_d;
  d.fsds_nir_i = c.fsds_nir_i;
  d.fsr_nir_d = c.fsr_nir_d;
  d.fsr_nir_i = c.fsr_nir_i;
  d.eflx_gnet_in = c.eflx_gnet;
  d.eflx_sh_tot_in = c.eflx_sh_tot;
  d.eflx_sh_grnd_in = c.eflx_sh_grnd;
  d.eflx_soil_grnd_in = c.eflx_soil_grnd;
  d.sabg_lyr = c.sabg_lyr;
  d.lake_icethick = c.lake_icethick;
  d.savedtke1 = c.savedtke1;
  d.betaprime = c.betaprime;
  d.lakeresist = c.lakeresist;
  d.hc_soi = c.hc_soi;
  d.hc_soisno = c.hc_soisno;
  d.errsoi = c.errsoi;
  d.h2osno_out = c.h2osno;
  d.snow_depth_out = c.snow_depth;
  d.qflx_snofrz_col = c.qflx_snofrz;
  d.qflx_snomelt = c.qflx_snomelt;
  d.qflx_snow_melt = c.qflx_snow_melt;
  d.eflx_snomelt = c.eflx_snomelt;
  // In and out alias: LakeTemperatureColumn copies every input to locals
  // before it writes any output (checked 2026-10-04).
  d.t_lake_out = c.t_lake;
  d.t_soisno_out = c.t_soisno;
  d.lake_icefrac_out = c.lake_icefrac;
  d.h2osoi_liq_out = c.h2osoi_liq;
  d.h2osoi_ice_out = c.h2osoi_ice;
  d.frac_iceold = c.frac_iceold;
  d.imelt = c.imelt;
  d.qflx_snofrz_lyr = c.qflx_snofrz_lyr;
  d.eflx_sh_tot_out = c.eflx_sh_tot;
  d.eflx_sh_grnd_out = c.eflx_sh_grnd;
  d.eflx_soil_grnd_out = c.eflx_soil_grnd;
  d.eflx_gnet_out = c.eflx_gnet;
  return d;
}

LakeHydrologyData BuildLakeHydrologyLakeView(::_p_kELM *e, double dtime) {
  auto &c = e->lakeCol;
  LakeHydrologyData d;
  d.modal_aer = e->modalAer;
  d.numCols = e->numLakeColumns;
  d.numPatches = e->numLakeColumns; // one patch per lake column
  d.numTopounits = e->numLakeColumns;
  d.numGridcells = e->numLakeColumns;
  d.dtime = dtime;
  // The kernels address patch-level fields through patch -> column. On the
  // lake surface patch k is column k, so col_topounit (the identity, set at
  // allocation) serves as that map.
  d.patchColumn = c.col_topounit;
  d.patchTopounit = c.col_topounit;
  d.colTopounit = c.col_topounit;
  d.colGridcell = c.col_topounit;
  d.forc_rain = c.forc_rain;
  d.forc_snow = c.forc_snow;
  d.forc_t = c.forc_t;
  d.qflx_floodg = c.qflx_floodg;
  d.snl = c.snl;
  d.do_capsnow = c.do_capsnow;
  d.h2osno = c.h2osno;
  d.snow_depth = c.snow_depth;
  d.t_grnd = c.t_grnd;
  d.begwb = c.begwb;
  d.h2osoi_liq_depth_intg = c.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = c.h2osoi_ice_depth_intg;
  d.qflx_snomelt = c.qflx_snomelt;
  d.qflx_snow_melt = c.qflx_snow_melt;
  d.eflx_snomelt = c.eflx_snomelt;
  d.dz = c.dz;
  d.z = c.z;
  d.zi = c.zi;
  d.h2osoi_liq = c.h2osoi_liq;
  d.h2osoi_ice = c.h2osoi_ice;
  d.t_soisno = c.t_soisno;
  d.frac_iceold = c.frac_iceold;
  d.snw_rds = c.snw_rds;
  d.watsat = c.watsat;
  d.dz_lake = c.dz_lake;
  d.t_lake = c.t_lake;
  d.lake_icefrac = c.lake_icefrac;
  d.imelt = c.imelt;
  d.in_snow_filter = c.in_snow_filter;
  d.mss_bcphi = c.mss_bcphi;
  d.mss_bcpho = c.mss_bcpho;
  d.mss_ocphi = c.mss_ocphi;
  d.mss_ocpho = c.mss_ocpho;
  d.mss_dst1 = c.mss_dst1;
  d.mss_dst2 = c.mss_dst2;
  d.mss_dst3 = c.mss_dst3;
  d.mss_dst4 = c.mss_dst4;
  d.forc_aer = c.forc_aer;
  d.flx_bc_dep = c.flx_bc_dep;
  d.flx_oc_dep = c.flx_oc_dep;
  d.flx_dst_dep = c.flx_dst_dep;
  d.qflx_evap_soi = c.qflx_evap_soi;
  d.qflx_evap_tot = c.qflx_evap_tot;
  d.eflx_sh_tot = c.eflx_sh_tot;
  d.eflx_sh_grnd = c.eflx_sh_grnd;
  d.eflx_soil_grnd = c.eflx_soil_grnd;
  d.eflx_gnet = c.eflx_gnet;
  d.endwb = c.endwb;
  d.qflx_qrgwl = c.qflx_qrgwl;
  d.qflx_runoff = c.qflx_runoff;
  d.qflx_surf = c.qflx_surf;
  d.qflx_drain = c.qflx_drain;
  d.qflx_top_soil = c.qflx_top_soil;
  d.qflx_sl_top_soil = c.qflx_sl_top_soil;
  d.qflx_floodc = c.qflx_floodc;
  d.qflx_infl = c.qflx_infl;
  d.snowice = c.snowice;
  d.snowliq = c.snowliq;
  d.h2osno_top = c.h2osno_top;
  d.frac_sno_eff = c.frac_sno_eff;
  d.snowdp = e->lakeSnowdp;
  d.snot_top = c.snot_top;
  d.dTdz_top = c.dTdz_top;
  d.snw_rds_top = c.snw_rds_top;
  d.sno_liq_top = c.sno_liq_top;
  d.h2osoi_vol = c.h2osoi_vol;
  d.qflx_prec_grnd = c.qflx_prec_grnd;
  d.qflx_snow_grnd_patch = c.qflx_snow_grnd_patch;
  d.qflx_rain_grnd = c.qflx_rain_grnd;
  d.qflx_evap_grnd = c.qflx_evap_grnd;
  d.qflx_sub_snow = c.qflx_sub_snow;
  d.qflx_dew_snow = c.qflx_dew_snow;
  d.qflx_dew_grnd = c.qflx_dew_grnd;
  d.qflx_snwcp_ice = c.qflx_snwcp_ice;
  d.qflx_snwcp_liq = c.qflx_snwcp_liq;
  d.eflx_grnd_lake = c.eflx_grnd_lake;
  return d;
}

} // namespace

extern "C" {

void kELMAllocateLakeSurface(kELMType elm, int numCols, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  // One patch per lake column (ELM's lake landunit), so the patch-level
  // fields are lakeCol's, indexed by lake column.
  if (numCols <= 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateLakeSurface(numCols);
    auto topo = elm->lakeCol.col_topounit;
    Kokkos::parallel_for("LakeTopounitIdentity", numCols,
        KOKKOS_LAMBDA(const int c) { topo(c) = c; });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// kELM-only: the lake's per-step forcing. Thermodynamic forcing and the
// zenith angle and precipitation come from the lake column's cell (`cell`),
// and the reference
// height from lakeCol.forc_hgt, which the driver pushes. ELM
// CanopyTemperature, istdlak branch: forc_hgt_{u,t,q}_patch = forc_hgt_*(t)
// with nothing added -- LakeFluxes adds its own roughness.
void kELMLakeGatherForcing(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto lc = elm->lakeCol;
    auto cell = elm->cell;
    auto rain = elm->cell.forc_rain;
    auto snow = elm->cell.forc_snow;
    const bool have_precip = rain.size() > 0;
    Kokkos::parallel_for("LakeGatherForcing", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          const int g = lc.col_gridcell(c);
          lc.forc_t(c)     = cell.forc_t(g);
          lc.forc_th(c)    = cell.forc_th(g);
          lc.forc_q(c)     = cell.forc_q(g);
          lc.forc_pbot(c)  = cell.forc_pbot(g);
          lc.forc_rho(c)   = cell.forc_rho(g);
          lc.forc_u(c)     = cell.forc_u(g);
          lc.forc_v(c)     = cell.forc_v(g);
          lc.forc_lwrad(c) = cell.forc_lwrad(g);
          lc.lat(c)        = cell.lat_rad(g);
          lc.coszen(c)     = cell.coszen(g);
          for (int a = 0; a < 14; ++a) lc.forc_aer(c, a) = cell.forc_aer(g, a);
          lc.forc_rain(c) = have_precip ? rain(g) : 0.0;
          lc.forc_snow(c) = have_precip ? snow(g) : 0.0;
          lc.qflx_floodg(c) = 0.0;
        });
    // fineTOP: the driver pushes the coupler's shortwave per lake column, but
    // the lake must see the terrain-adjusted forcing on its cell (ELM's lake
    // SurfaceRadiation reads top_af%solad/solai after the adjustment).
    const bool finetop = elm->useFinetopRad;
    Kokkos::parallel_for("LakeForcingHeight", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          lc.forc_hgt_u_patch(c) = lc.forc_hgt(c);
          lc.forc_hgt_t_patch(c) = lc.forc_hgt(c);
          lc.forc_hgt_q_patch(c) = lc.forc_hgt(c);
          if (finetop) {
            const int g = lc.col_gridcell(c);
            for (int ib = 0; ib < NUMRAD; ++ib) {
              lc.forc_solad(c, ib) = cell.forc_solad(g, ib);
              lc.forc_solai(c, ib) = cell.forc_solai(g, ib);
            }
          }
        });
    Kokkos::fence();
    *status = have_precip ? KELM_SUCCESS : KELM_ERR_INVALID_ARGUMENT;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// kELM-only: SNICAR/SnowAge scratch for the lake columns, allocated once.
static void EnsureLakeSnicarScratch(::_p_kELM *elm) {
  if (elm->lakeSnicarScratchAllocated) return;
  const int nc = elm->numLakeColumns;
  elm->lakeSnicarDir = KELM::SnicarData(nc, KELM::FLG_SLR_DIRECT,
                                         KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->lakeSnicarDif = KELM::SnicarData(nc, KELM::FLG_SLR_DIFFUSE,
                                         KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->lakeSnowAge   = KELM::SnowAgeData(nc, elm->dtime);
  elm->lakeSnicarScratchAllocated = true;
}

// kELM-only: seed one SNICAR pass from the lake surface. Lake snow slots are
// already ELM-ordered, so nothing is reflected (unlike the natural seeding).
// albsfc is albsoi, as ELM passes for both flavours. The aerosol masses go in
// as the pack holds them, in the shared species order; SnicarAdRt drops OC
// from the radiation per DO_SNO_OC, as ELM does.
static void SeedLakeSnicar(::_p_kELM *elm, KELM::SnicarData &sd) {
  auto lc = elm->lakeCol;
  auto cell = elm->cell;
  const bool finetop = elm->useFinetopRad;
  sd.use_finetop = finetop;
  if (finetop && static_cast<int>(sd.cos_slope.extent(0)) != elm->numLakeColumns)
    sd.cos_slope = KELM::Array1DReal("lake_snicar_cos_slope", elm->numLakeColumns);
  auto cs = sd.cos_slope;
  Kokkos::parallel_for("SeedLakeSnicar", elm->numLakeColumns,
      KOKKOS_LAMBDA(const int c) {
        sd.snl(c)    = lc.snl(c);
        if (finetop) cs(c) = cell.cos_slope(lc.col_gridcell(c));
        // fineTOP: ELM passes cosinc_col to SNICAR.
        sd.coszen(c) = finetop ? cell.cosinc(lc.col_gridcell(c))
                               : cell.coszen(lc.col_gridcell(c));
        sd.h2osno(c) = lc.h2osno(c);
        for (int e = 0; e < NLEVSNO; ++e) {
          sd.h2osno_liq(c, e) = lc.h2osoi_liq(c, e);
          sd.h2osno_ice(c, e) = lc.h2osoi_ice(c, e);
          sd.snw_rds(c, e)    = lc.snw_rds(c, e);
          sd.mss_aer(c, e, 0) = lc.mss_bcphi(c, e);
          sd.mss_aer(c, e, 1) = lc.mss_bcpho(c, e);
          sd.mss_aer(c, e, 2) = lc.mss_ocphi(c, e);
          sd.mss_aer(c, e, 3) = lc.mss_ocpho(c, e);
          sd.mss_aer(c, e, 4) = lc.mss_dst1(c, e);
          sd.mss_aer(c, e, 5) = lc.mss_dst2(c, e);
          sd.mss_aer(c, e, 6) = lc.mss_dst3(c, e);
          sd.mss_aer(c, e, 7) = lc.mss_dst4(c, e);
        }
        for (int ib = 0; ib < NUMRAD; ++ib) sd.albsfc(c, ib) = lc.albsoi(c, ib);
      });
  Kokkos::fence();
}

// ELM: SurfaceAlbedoMod :: SoilAlbedo (lake branch), the SNICAR call, and
// SurfaceAlbedo's non-vegetated patch path, for lake columns.
//
// ELM's lake column keeps frac_sno = 0 under snow (no lake routine sets it;
// verified on the glc_lake20 twin's restart), so the lake GROUND albedo is the
// ice/water one even under snow, and SNICAR enters only through the per-layer
// absorption factors -- by ELM's "subgridflag == 0 .or. is_lake" branch, which
// with frac_sno = 0 is (1 - albsod) * flx_abs_snw / (1 - albsnd): the snow's
// profile, rescaled to what the ground albedo lets in. Not the natural path's
// (1 - albsnd) weighting.
void kELMComputeSurfaceAlbedoLake(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto lc = elm->lakeCol;
    auto cell = elm->cell;
    const bool use_top = elm->useTopSolarRad;
    const bool finetop = elm->useFinetopRad;
    const double jday = elm->orbJday, declin = elm->orbDeclin;
    Kokkos::parallel_for("SurfaceAlbedoLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          // Straight from the cell, not the gathered copy: the albedo pass
          // also runs at init, before any forcing gather.
          const double cz = cell.coszen(lc.col_gridcell(c));
          for (int ib = 0; ib < NUMRAD; ++ib) {
            // SurfaceAlbedo's initialization, for every column and patch.
            lc.albsod(c, ib) = 0.0;
            lc.albsoi(c, ib) = 0.0;
            lc.albgrd(c, ib) = 0.0;
            lc.albgri(c, ib) = 0.0;
            lc.albsnd(c, ib) = 0.0;
            lc.albsni(c, ib) = 0.0;
            lc.albd(c, ib) = 1.0;
            lc.albi(c, ib) = 1.0;
            lc.ftdd(c, ib) = 0.0;
            lc.ftid(c, ib) = 0.0;
            lc.ftii(c, ib) = 0.0;
          }
          for (int i = 0; i <= NLEVSNO; ++i) {
            lc.flx_absdv(c, i) = 0.0;
            lc.flx_absdn(c, i) = 0.0;
            lc.flx_absiv(c, i) = 0.0;
            lc.flx_absin(c, i) = 0.0;
          }
          // fineTOP: SoilAlbedo gets cosinc (floored at 0.1, so it runs at
          // night too); the ground combine and the patch path keep coszen.
          const double ci = finetop ? cell.cosinc(lc.col_gridcell(c)) : cz;
          if (ci <= 0.0) return;
          const double tg = lc.t_grnd(c);
          // ELM SurfaceAlbedoType. Band 0 visible, band 1 near-IR.
          constexpr double ALBLAK[NUMRAD]   = {0.60, 0.40}; // ELM: alblak (frozen lake)
          constexpr double ALBLAKWI[NUMRAD] = {0.10, 0.10}; // ELM: alblakwi (melting ice)
          for (int ib = 0; ib < NUMRAD; ++ib) {
            double sod, soi;
            // lakepuddling is .false. (LakeCon default), so the puddling
            // clause of the unfrozen test never fires.
            if (tg > TFRZ) {
              // ELM: "unfrozen lake, wetland" -- BATS open water.
              sod = 0.05 / (Kokkos::fmax(0.001, ci) + 0.15);
              soi = 0.10;
            } else if (lc.snl(c) == 0) {
              // ELM: frozen lake, crude surface frozen fraction (Mironov 2010).
              const double sicefr = 1.0 - Kokkos::exp(-CALB * (TFRZ - tg) / TFRZ);
              sod = sicefr * ALBLAK[ib] + (1.0 - sicefr) *
                    Kokkos::fmax(ALBLAKWI[ib], 0.05 / (Kokkos::fmax(0.001, ci) + 0.15));
              soi = sicefr * ALBLAK[ib] + (1.0 - sicefr) * Kokkos::fmax(ALBLAKWI[ib], 0.10);
            } else {
              sod = ALBLAK[ib];
              soi = sod;
            }
            lc.albsod(c, ib) = sod;
            lc.albsoi(c, ib) = soi;
            if (cz <= 0.0) continue;   // fineTOP night: soil albedo only
            lc.albgrd(c, ib) = sod; // frac_sno = 0 over lake, as ELM's
            lc.albgri(c, ib) = soi;
            lc.albd(c, ib) = lc.albgrd(c, ib); // non-vegetated: ftdd 1, ftid 0, ftii 1
            lc.albi(c, ib) = lc.albgri(c, ib);
            lc.ftdd(c, ib) = 1.0;
            lc.ftid(c, ib) = 0.0;
            lc.ftii(c, ib) = 1.0;
          }
          // TOP: lake patches are in ELM's non-vegetated filter, so
          // Albedo_TOP_Adjustment (is_veg = .false.) rescales them too. No
          // canopy here: fabd = fabi = 0 and stay so.
          if (use_top) {
            const int g = lc.col_gridcell(c);
            KELM::AlbedoTopFactorSet tf;
            KELM::AlbedoTopFactors(cz, cell.lat_rad(g), cell.lon_rad(g), declin, jday,
                             cell.stdev_elev(g), cell.sky_view(g),
                             cell.terrain_config(g), cell.sinsl_cosas(g),
                             cell.sinsl_sinas(g), tf);
            for (int ib = 0; ib < NUMRAD; ++ib) {
              double a = lc.albd(c, ib);
              const double fd = KELM::AlbedoTopAdjust(tf.f_dir, tf.f_rdir, a);
              lc.albd(c, ib) = a;
              lc.ftdd(c, ib) *= fd;
              lc.ftid(c, ib) *= fd;
              a = lc.albi(c, ib);
              const double fi = KELM::AlbedoTopAdjust(tf.f_dif, tf.f_rdif, a);
              lc.albi(c, ib) = a;
              lc.ftii(c, ib) *= fi;
            }
          }
        });
    Kokkos::fence();

    // SNICAR over the lake columns, after SoilAlbedo (it needs albsoi as the
    // surface under the snow). Without the optics tables, no factors: the
    // radiation pass then takes ELM's redistribution fallback.
    if (elm->snicarReady()) {
      EnsureLakeSnicarScratch(elm);
      SeedLakeSnicar(elm, elm->lakeSnicarDir);
      SeedLakeSnicar(elm, elm->lakeSnicarDif);
      KELM::SnicarAdRt(elm->lakeSnicarDir, elm->snicarOptics);
      KELM::SnicarAdRt(elm->lakeSnicarDif, elm->snicarOptics);
      auto dir = elm->lakeSnicarDir;
      auto dif = elm->lakeSnicarDif;
      Kokkos::parallel_for("HarvestLakeSnicar", elm->numLakeColumns,
          KOKKOS_LAMBDA(const int c) {
            if (!(cell.coszen(lc.col_gridcell(c)) > 0.0)) return;
            for (int ib = 0; ib < NUMRAD; ++ib) {
              lc.albsnd(c, ib) = dir.albout(c, ib);
              lc.albsni(c, ib) = dif.albout(c, ib);
            }
            for (int i = 0; i <= NLEVSNO; ++i) {
              lc.flx_absdv(c, i) = (1.0 - lc.albsod(c, 0)) * dir.flx_abs(c, i, 0) / (1.0 - dir.albout(c, 0));
              lc.flx_absdn(c, i) = (1.0 - lc.albsod(c, 1)) * dir.flx_abs(c, i, 1) / (1.0 - dir.albout(c, 1));
              lc.flx_absiv(c, i) = (1.0 - lc.albsoi(c, 0)) * dif.flx_abs(c, i, 0) / (1.0 - dif.albout(c, 0));
              lc.flx_absin(c, i) = (1.0 - lc.albsoi(c, 1)) * dif.flx_abs(c, i, 1) / (1.0 - dif.albout(c, 1));
            }
          });
      Kokkos::fence();
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: SurfaceRadiationMod :: SurfaceRadiation, for lake patches. No canopy
// (fabd = fabi = 0). Transmission is whatever the LAST albedo pass left --
// ftdd = 1, ftid = 0, ftii = 1 if the sun was up for this step, 0 if not --
// never a day/night test on the current coszen, which is the NEXT radiation
// step's sun: at sunset that test dropped the step's last daylight (lake
// SABG 0.7% low over a year, FSR exact, 2026-10-04).
// Without snow layers all of sabg goes to ground layer 1. With them, ELM's
// sequence: the SNICAR factors split it over the snow layers and ground layer
// 1; if their active-layer sum misses sabg_snow (= sabg over lake) by more
// than 1e-5 W/m2 -- always, when no SNICAR tables were given -- it falls back
// to the top two layers (0.6/0.4 or 0.75/0.25); then, over a lake, snow
// shallower than 0.1 m takes all of it in the top one or two layers.
void kELMComputeSurfaceRadiationLake(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto lc = elm->lakeCol;
    Kokkos::parallel_for("SurfaceRadiationLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          double sabg = 0.0, fsr = 0.0;
          double trd[NUMRAD], tri[NUMRAD];
          for (int ib = 0; ib < NUMRAD; ++ib) {
            trd[ib] = lc.forc_solad(c, ib) * lc.ftdd(c, ib);
            tri[ib] = lc.forc_solad(c, ib) * lc.ftid(c, ib)
                    + lc.forc_solai(c, ib) * lc.ftii(c, ib);
            sabg += trd[ib] * (1.0 - lc.albgrd(c, ib)) + tri[ib] * (1.0 - lc.albgri(c, ib));
            fsr  += lc.albd(c, ib) * lc.forc_solad(c, ib) + lc.albi(c, ib) * lc.forc_solai(c, ib);
          }
          lc.sabg(c) = sabg;
          lc.fsa(c) = sabg;
          lc.fsr(c) = fsr;
          lc.fsds_nir_d(c) = lc.forc_solad(c, 1);
          lc.fsds_nir_i(c) = lc.forc_solai(c, 1);
          lc.fsr_nir_d(c) = lc.albd(c, 1) * lc.forc_solad(c, 1);
          lc.fsr_nir_i(c) = lc.albi(c, 1) * lc.forc_solai(c, 1);
          lc.fsr_vis_d(c) = lc.albd(c, 0) * lc.forc_solad(c, 0);
          lc.fsr_vis_i(c) = lc.albi(c, 0) * lc.forc_solai(c, 0);

          // sabg_lyr slot i <-> ELM layer i - NLEVSNO + 1; ELM layer 1 is
          // slot NLEVSNO, ELM layer 0 is slot NLEVSNO - 1, the top snow
          // layer (ELM snl+1) is slot snl + NLEVSNO.
          for (int i = 0; i <= NLEVSNO; ++i) lc.sabg_lyr(c, i) = 0.0;
          const int snl = lc.snl(c);
          if (snl == 0) {
            lc.sabg_lyr(c, NLEVSNO) = sabg;
            return;
          }
          double sum = 0.0;
          for (int i = 0; i <= NLEVSNO; ++i) {
            lc.sabg_lyr(c, i) = lc.flx_absdv(c, i) * trd[0] + lc.flx_absdn(c, i) * trd[1]
                              + lc.flx_absiv(c, i) * tri[0] + lc.flx_absin(c, i) * tri[1];
            if (i >= snl + NLEVSNO) sum += lc.sabg_lyr(c, i);
          }
          if (Kokkos::fabs(sum - sabg) > 0.00001) {
            for (int i = 0; i <= NLEVSNO; ++i) lc.sabg_lyr(c, i) = 0.0;
            if (snl == -1) {
              lc.sabg_lyr(c, NLEVSNO - 1) = sabg * 0.6;
              lc.sabg_lyr(c, NLEVSNO)     = sabg * 0.4;
            } else {
              lc.sabg_lyr(c, snl + NLEVSNO)     = sabg * 0.75;
              lc.sabg_lyr(c, snl + NLEVSNO + 1) = sabg * 0.25;
            }
          }
          // ELM: shallow snow on a lake -- all of it in the top one or two layers.
          if (lc.snow_depth(c) < 0.10) {
            for (int i = 0; i <= NLEVSNO; ++i) lc.sabg_lyr(c, i) = 0.0;
            if (snl == -1) {
              lc.sabg_lyr(c, NLEVSNO - 1) = sabg;
            } else {
              lc.sabg_lyr(c, snl + NLEVSNO)     = sabg * 0.75;
              lc.sabg_lyr(c, snl + NLEVSNO + 1) = sabg * 0.25;
            }
          }
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: SnowSnicarMod :: SnowAge_grain on the lake filters (lakesnowc /
// lakenosnowc, as LakeHydrology leaves them), which ELM's driver calls right
// after LakeHydrology. frac_sno is frac_sno_eff, as ELM's SnowAge_grain reads
// (1 under lake snow). Lake slots are ELM-ordered: the slot past the pack,
// NLEVSNO, is ground layer 1. A no-op without the aging tables.
void kELMSnowAgeGrainLake(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  if (!elm->snicarReady()) { *status = KELM_SUCCESS; return; }
  try {
    EnsureLakeSnicarScratch(elm);
    auto sa = elm->lakeSnowAge;
    auto lc = elm->lakeCol;
    sa.dtime = elm->dtime;
    sa.modal_aer = elm->modalAer;
    Kokkos::parallel_for("SeedLakeSnowAge", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          sa.snl(c)            = lc.snl(c);
          sa.filt_flag(c)      = (lc.snl(c) < 0) ? 1 : 2;
          sa.do_capsnow(c)     = lc.do_capsnow(c);
          sa.frac_sno(c)       = lc.frac_sno_eff(c);
          sa.h2osno(c)         = lc.h2osno(c);
          sa.qflx_snow_grnd(c) = lc.qflx_snow_grnd_patch(c);
          sa.qflx_snwcp_ice(c) = lc.qflx_snwcp_ice(c);
          for (int e = 0; e <= NLEVSNO; ++e) {
            sa.dz(c, e)       = lc.dz(c, e);
            sa.t_soisno(c, e) = lc.t_soisno(c, e);
          }
          for (int e = 0; e < NLEVSNO; ++e) {
            sa.h2osoi_liq(c, e)      = lc.h2osoi_liq(c, e);
            sa.h2osoi_ice(c, e)      = lc.h2osoi_ice(c, e);
            sa.snw_rds(c, e)         = lc.snw_rds(c, e);
            sa.qflx_snofrz_lyr(c, e) = lc.qflx_snofrz_lyr(c, e);
          }
        });
    Kokkos::fence();
    KELM::SnowAgeGrain(sa, elm->snowAgeTables);
    Kokkos::parallel_for("HarvestLakeSnowAge", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          for (int e = 0; e < NLEVSNO; ++e) lc.snw_rds(c, e) = sa.snw_rds(c, e);
          if (lc.snl(c) < 0) {
            lc.snot_top(c)    = sa.snot_top(c);
            lc.dTdz_top(c)    = sa.dTdz_top(c);
            lc.snw_rds_top(c) = sa.snw_rds_top(c);
            lc.sno_liq_top(c) = sa.sno_liq_top(c);
          }
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeFluxesLake(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto d = BuildLakeFluxesLakeView(elm);
    // LakeFluxesPatch takes a patch index; lake patch c is lake column c.
    Kokkos::parallel_for("LakeFluxesLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) { KELM::LakeFluxesPatch(c, d); });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeTemperatureLake(kELMType elm, double dtime,
                                     kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    // Refresh LakeTemperature's zi from the shared geometry: slot j is the
    // bottom interface of layer j, ELM zi(j - NLEVSNO + 1) = lakeCol.zi(j + 1).
    auto lc = elm->lakeCol;
    Kokkos::parallel_for("LakeZiForTemperature", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          for (int j = 0; j < NLEVTOT; ++j) lc.zi_lt(c, j) = lc.zi(c, j + 1);
        });
    Kokkos::fence();
    auto d = BuildLakeTemperatureLakeView(elm, dtime);
    Kokkos::parallel_for("LakeTemperatureLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          KELM::LakeTemperatureColumn(c, c, d); // column c, its patch c
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeHydrologyLake(kELMType elm, double dtime,
                                   kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto d = BuildLakeHydrologyLakeView(elm, dtime);
    KELM::LakeHydrology(d);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: BalanceCheckMod :: BeginColWaterBalance, lake columns: begwb = h2osno.
// LakeHydrology adds the soil water to it, as ELM's does. The depth integrals
// LakeHydrology accumulates are zeroed here; ELM never resets them on lake
// columns (an unread diagnostic that grows without bound), and a persistent
// view would do the same.
void kELMComputeBeginWaterBalanceLake(kELMType elm, kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto lc = elm->lakeCol;
    Kokkos::parallel_for("BeginWaterBalanceLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          lc.begwb(c) = lc.h2osno(c);
          // ELM: elm_driver :: elm_drv_init, over every column
          lc.h2osno_old(c) = lc.h2osno(c);
          lc.do_capsnow(c) = (lc.h2osno(c) > KELM::H2OSNO_MAX) ? 1 : 0;
          lc.h2osoi_liq_depth_intg(c) = 0.0;
          lc.h2osoi_ice_depth_intg(c) = 0.0;
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: BalanceCheckMod :: ColWaterBalanceCheck, for lake columns. Terms that
// are identically zero on a lake (h2osfc, irrigation, perched drainage,
// lateral flow, ocean coupling) are omitted. Also ELM BalanceCheck's patch
// energy checks, for lake patches (not urban, no canopy: sabv = 0):
//   errsol = fsa + fsr - incoming shortwave
//   errlon = eflx_lwrad_out - eflx_lwrad_net - forc_lwrad
//   errseb = sabg_chk + forc_lwrad - eflx_lwrad_out - eflx_sh_tot
//            - eflx_lh_tot - eflx_soil_grnd
void kELMComputeWaterBalanceCheckLake(kELMType elm, double dtime,
                                       kELMErrorCode *status) {
  if (!Ready(elm, status)) return;
  try {
    auto lc = elm->lakeCol;
    Kokkos::parallel_for("WaterBalanceCheckLake", elm->numLakeColumns,
        KOKKOS_LAMBDA(const int c) {
          lc.errh2o(c) = lc.endwb(c) - lc.begwb(c)
              - (lc.forc_rain(c) + lc.forc_snow(c) + lc.qflx_floodc(c)
                 - lc.qflx_evap_tot(c) - lc.qflx_surf(c) - lc.qflx_qrgwl(c)
                 - lc.qflx_drain(c) - lc.qflx_snwcp_ice(c)) * dtime;
          lc.dwb(c) = (lc.endwb(c) - lc.begwb(c)) / dtime;
          // The snow mass, with ELM's lake sources and sinks: rain and snow on
          // the pack, or all precipitation to the capping fluxes.
          if (lc.snl(c) < 0) {
            const double fse = lc.frac_sno_eff(c);
            const double dew = lc.qflx_dew_snow(c) + lc.qflx_dew_grnd(c);
            const double evap = lc.qflx_sub_snow(c) + lc.qflx_evap_grnd(c);
            if (lc.do_capsnow(c) != 0) {
              lc.snow_sources(c) = lc.qflx_snow_grnd_patch(c) + fse * dew;
              lc.snow_sinks(c) = fse * evap
                  + (lc.qflx_snwcp_ice(c) + lc.qflx_snwcp_liq(c) - lc.qflx_prec_grnd(c))
                  + lc.qflx_snow_melt(c) + lc.qflx_sl_top_soil(c);
            } else {
              lc.snow_sources(c) = lc.qflx_snow_grnd_patch(c)
                  + fse * (lc.qflx_rain_grnd(c) + lc.qflx_dew_snow(c) + lc.qflx_dew_grnd(c));
              lc.snow_sinks(c) = fse * evap + lc.qflx_snow_melt(c) + lc.qflx_sl_top_soil(c);
            }
            lc.errh2osno(c) = (lc.h2osno(c) - lc.h2osno_old(c))
                - (lc.snow_sources(c) - lc.snow_sinks(c)) * dtime;
          } else {
            lc.snow_sources(c) = 0.0;
            lc.snow_sinks(c) = 0.0;
            lc.errh2osno(c) = 0.0;
          }
          lc.errsol(c) = lc.fsa(c) + lc.fsr(c)
              - (lc.forc_solad(c, 0) + lc.forc_solad(c, 1)
                 + lc.forc_solai(c, 0) + lc.forc_solai(c, 1));
          lc.errlon(c) = lc.eflx_lwrad_out(c) - lc.eflx_lwrad_net(c) - lc.forc_lwrad(c);
          lc.errseb(c) = lc.sabg_chk(c) + lc.forc_lwrad(c) - lc.eflx_lwrad_out(c)
              - lc.eflx_sh_tot(c) - lc.eflx_lh_tot(c) - lc.eflx_soil_grnd(c);
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

} // extern "C"
