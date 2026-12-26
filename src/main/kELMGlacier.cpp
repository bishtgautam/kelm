/// @file kELMGlacier.cpp
/// The glacier surface on the coupled path (glacier plan, G1/G2).
///
/// ELM's plain istice landunit: one column of snow over NLEVGRND ice layers
/// and one bare-ice patch, merged into `glacier` (GlacierColumnData.h). ELM
/// runs it through filter_nolakec/nolakep with the soil columns but keeps it
/// out of filter_hydrologyc, so the glacier step is the natural step without
/// soil hydrology, vegetation or phenology:
///
///   ELM driver step          kELM glacier stage           kernel
///   top of step              GatherForcing, BeginWaterBalance  BeginColWaterBalanceColumn
///   CanopyHydrology          CanopyHydrologyGlacier       CanopyHydrologyPatchGlacier,
///                                                         CanopyHydrologyColumn(glacier)
///   SurfaceRadiation         SurfaceRadiationGlacier      SurfaceRadiationPatch
///   CanopyTemperature        CanopyTemperatureGlacier     CanopyTemperatureColumnGlacier,
///                                                         CanopyTemperaturePatchGlacier
///   BareGroundFluxes         BareGroundFluxesGlacier      BareGroundFluxesPatch
///   SoilTemperature          GroundHeatFlux + SoilTemperatureGlacier
///                                                         ComputeGroundHeatFluxAndDeriv,
///                                                         SoilTemperatureNonUrban (istice
///                                                         thermal properties)
///   SoilFluxes               SoilFluxesGlacier            SoilFluxesNatural
///   SnowWater                SnowWaterGlacier             SnowWaterColumn, AerosolFluxesColumn
///   Compaction/Combine/Divide SnowLayersGlacier           (glacier = non-soil)
///   HydrologyDrainage        HydrologyDrainageGlacier     HydrologyDrainageNatural (istice:
///                                                         qflx_qrgwl = water-balance residual)
///   SnowAge_grain            SnowAgeGrainGlacier          SnowAgeGrain
///   BalanceCheck             WaterBalanceCheckGlacier     ColWaterBalanceCheckColumn
///   SurfaceAlbedo (end)      SurfaceAlbedoGlacier         albice, SNICAR, bare patch
///
/// The column kernels and their per-kernel data structs are the natural
/// surface's; the builders here fill them from the glacier container, with
/// stand-ins (glacierAux) for what a glacier column does not have: ELM's
/// spval soil properties, and zero aquifer, plant water and irrigation.
// kELM-only: ELM keeps glacier columns in its global column arrays

#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/SnowIndexing.h"
#include "biogeophys/QSat.h"
#include "biogeophys/CanopyHydrologyImpl.h"
#include "biogeophys/CanopyTemperatureImpl.h"
#include "biogeophys/BareGroundFluxesImpl.h"
#include "biogeophys/SurfaceRadiationImpl.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxImpl.h"
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"
#include "biogeophys/BalanceCheckImpl.h"
#include "biogeophys/SnowSnicarRTImpl.h"
#include "biogeophys/SnowSnicarAgeImpl.h"
#include "biogeophys/SurfaceAlbedoImpl.h"

#include <Kokkos_Core.hpp>

// The opaque C handle's concrete type, as every translation unit spells it.
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace {

using KELM::NLEVGRND;
using KELM::NLEVSNO;
using KELM::NLEVTOT;
using KELM::NUMRAD;
using KELM::ISTICE;

// Without SNICAR tables the snow albedo is the natural surface's fallback
// constant (SurfAlbCon::ALBSND_CONST / ALBSNI_CONST).
using KELM::SurfAlbCon::ALBSND_CONST;
using KELM::SurfAlbCon::ALBSNI_CONST;

bool Ready(::_p_kELM *elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  if (!elm->glacierSurfaceAllocated || elm->numGlacierColumns <= 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

template <typename F>
void Guard(::_p_kELM *elm, kELMErrorCode *status, F &&f) {
  if (!Ready(elm, status)) return;
  try {
    f();
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

// ── Layer layouts (docs/data_structures.md §3) ──────────────────────────
// The split views (snowsoil `_sno`/`_soi`, thermal) are the master copy, as
// on the natural columns. These are the natural surface's
// RefreshCombinedFromSplitCol / Expand- / CollapseSoilTemperatureState, on
// the glacier container.

void RefreshCombinedGlacier(::_p_kELM *e) {
  const auto g = e->glacier;
  Kokkos::parallel_for("GlacierRefreshCombined", e->numGlacierColumns,
      KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < NLEVSNO; ++j) {
          const int sj = KELM::ElmSnowSlot(j);
          g.t_soisno(c, j)   = g.snowsoil.t_soisno_sno(c, sj);
          g.h2osoi_liq(c, j) = g.snowsoil.h2osoi_liq_sno(c, sj);
          g.h2osoi_ice(c, j) = g.snowsoil.h2osoi_ice_sno(c, sj);
          g.dz(c, j)         = g.snowsoil.dz_sno(c, sj);
        }
        for (int j = 0; j < NLEVGRND; ++j) {
          g.t_soisno(c, NLEVSNO + j)   = g.thermal.t_soisno_soi(c, j);
          g.h2osoi_liq(c, NLEVSNO + j) = g.snowsoil.h2osoi_liq_soi(c, j);
          g.h2osoi_ice(c, NLEVSNO + j) = g.snowsoil.h2osoi_ice_soi(c, j);
          g.dz(c, NLEVSNO + j)         = g.thermal.dz_soi(c, j);
        }
      });
  Kokkos::fence();
}

void ExpandSoilTemperatureGlacier(::_p_kELM *e) {
  const auto g = e->glacier;
  Kokkos::parallel_for("GlacierExpandSoilTemperature", e->numGlacierColumns,
      KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < NLEVSNO; ++j) {
          const int sj = KELM::ElmSnowSlot(j);   // _p1 is ELM-ordered
          g.t_soisno_p1(c, j)   = g.snowsoil.t_soisno_sno(c, sj);
          g.h2osoi_liq_p1(c, j) = g.snowsoil.h2osoi_liq_sno(c, sj);
          g.h2osoi_ice_p1(c, j) = g.snowsoil.h2osoi_ice_sno(c, sj);
        }
        // The standing-water node: a glacier column has none.
        g.t_soisno_p1(c, NLEVSNO)   = g.t_h2osfc(c);
        g.h2osoi_liq_p1(c, NLEVSNO) = 0.0;
        g.h2osoi_ice_p1(c, NLEVSNO) = 0.0;
        for (int j = 0; j < NLEVGRND; ++j) {
          const int pj = NLEVSNO + 1 + j;
          g.t_soisno_p1(c, pj)   = g.thermal.t_soisno_soi(c, j);
          g.h2osoi_liq_p1(c, pj) = g.snowsoil.h2osoi_liq_soi(c, j);
          g.h2osoi_ice_p1(c, pj) = g.snowsoil.h2osoi_ice_soi(c, j);
        }
        // Snow geometry, rebuilt from the snow layers each step (the ice
        // part of z_p1/zi_p1/dz_p1 is static, seeded at init).
        g.zi_p1(c, NLEVSNO) = 0.0;
        const int nsnow = -g.snowsoil.snl(c);
        for (int s = 0; s < nsnow; ++s) {
          const int el = KELM::ElmSnowSlot(s);
          const double dzs = g.snowsoil.dz_sno(c, s);
          const double dz_geom = (s == nsnow - 1) ? dzs - g.snowsoil.dz_snowf_top(c) : dzs;
          g.dz_p1(c, el) = dzs;
          g.z_p1(c, el)  = g.zi_p1(c, el + 1) - 0.5 * dz_geom;
          g.zi_p1(c, el) = g.zi_p1(c, el + 1) - dz_geom;
        }
        g.snowsoil.dz_snowf_top(c) = 0.0;
        for (int s = nsnow; s < NLEVSNO; ++s) {
          const int el = KELM::ElmSnowSlot(s);
          g.dz_p1(c, el) = 0.0;
          g.z_p1(c, el)  = 0.0;
          g.zi_p1(c, el) = 0.0;
        }
        g.dz_p1(c, NLEVSNO) = 0.0;
        g.z_p1(c, NLEVSNO)  = 0.0;
      });
  Kokkos::fence();
}

void CollapseSoilTemperatureGlacier(::_p_kELM *e) {
  const auto g = e->glacier;
  const auto fact_out = e->glacierAux.fact_out;
  const double dtime = e->dtime;
  Kokkos::parallel_for("GlacierCollapseSoilTemperature", e->numGlacierColumns,
      KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < NLEVSNO; ++j) {
          g.t_soisno(c, j)   = g.t_soisno_p1(c, j);
          g.h2osoi_liq(c, j) = g.h2osoi_liq_p1(c, j);
          g.h2osoi_ice(c, j) = g.h2osoi_ice_p1(c, j);
          g.fact(c, j)       = fact_out(c, j);
          const int sj = KELM::ElmSnowSlot(j);
          g.snowsoil.t_soisno_sno(c, sj)   = g.t_soisno_p1(c, j);
          g.snowsoil.h2osoi_liq_sno(c, sj) = g.h2osoi_liq_p1(c, j);
          g.snowsoil.h2osoi_ice_sno(c, sj) = g.h2osoi_ice_p1(c, j);
        }
        double melt = 0.0;
        for (int j = 0; j < NLEVGRND; ++j) {
          const int pj = NLEVSNO + 1 + j;
          g.t_soisno(c, NLEVSNO + j)   = g.t_soisno_p1(c, pj);
          g.h2osoi_liq(c, NLEVSNO + j) = g.h2osoi_liq_p1(c, pj);
          g.h2osoi_ice(c, NLEVSNO + j) = g.h2osoi_ice_p1(c, pj);
          g.fact(c, NLEVSNO + j)       = fact_out(c, pj);
          g.thermal.t_soisno_soi(c, j)   = g.t_soisno_p1(c, pj);
          g.snowsoil.h2osoi_liq_soi(c, j) = g.h2osoi_liq_p1(c, pj);
          g.snowsoil.h2osoi_ice_soi(c, j) = g.h2osoi_ice_p1(c, pj);
          if (g.h2osoi_liq_p1(c, pj) > 0.0) melt += g.h2osoi_liq_p1(c, pj) / dtime;
        }
        // ELM: SoilTemperatureMod :: PhaseChange (istice) -- the diagnostic
        // ice melt is the liquid in the ice layers after the phase change,
        // counted every step it is there (h0 QICE_MELT; QICE = frz - melt).
        g.qflx_glcice_melt_diag(c) = melt;
        g.qflx_glcice_diag(c) -= melt;
      });
  Kokkos::fence();
}

// ── Builders: the natural kernels' data structs, on the glacier container ──

KELM::GroundHeatFluxData BuildGroundHeatFluxGlacierView(::_p_kELM *e) {
  const auto &g = e->glacier;
  KELM::GroundHeatFluxData d;
  d.numCols = e->numGlacierColumns;
  d.sb      = e->groundHeatFluxSb;
  // fineTOP: ELM applies the cos(slope) emission terms to every non-urban
  // column, glacier included (SoilTemperatureMod ground heat flux).
  d.use_finetop = e->useFinetopRad;
  d.cos_slope   = e->glacierAux.cos_slope;

  d.npfts      = g.col_npfts;
  d.pfti       = g.col_pfti;
  d.snl        = g.snowsoil.snl;
  d.emg        = g.emg;
  d.htvp       = g.htvp;
  d.t_grnd     = g.t_grnd;
  d.t_h2osfc   = g.t_h2osfc;
  d.forc_lwrad = g.forc_lwrad_col;
  d.t_soisno   = g.t_soisno;

  d.wtcol          = g.wtcol;
  d.frac_veg_nosno = g.frac_veg_nosno;
  d.patch_active   = g.patch_active;
  d.sabg_soil      = g.sabg_soil;
  d.sabg_snow      = g.sabg_snow;
  d.sabg_chk       = g.sabg_chk;
  d.frac_sno_eff   = g.snowsoil.frac_sno_eff;
  d.dlrad          = g.dlrad;
  d.cgrnd          = g.cgrnd;
  d.eflx_sh_soil   = g.eflx_sh_soil;
  d.eflx_sh_snow   = g.eflx_sh_snow;
  d.eflx_sh_h2osfc = g.eflx_sh_h2osfc;
  d.qflx_ev_soil   = g.qflx_ev_soil;
  d.qflx_ev_snow   = g.qflx_ev_snow;
  d.qflx_ev_h2osfc = g.qflx_ev_h2osfc;
  d.sabg_lyr       = g.sabg_lyr;

  d.hs_soil      = g.hs_soil;
  d.hs_top_snow  = g.hs_top_snow;
  d.hs_h2osfc    = g.hs_h2osfc;
  d.dhsdT        = g.dhsdT;
  d.sabg_lyr_col = g.sabg_lyr_col;

  d.t_ssbef           = g.t_ssbef;
  d.qflx_top_soil     = g.snowsoil.qflx_top_soil;
  d.qflx_rain_grnd    = g.snowsoil.qflx_rain_grnd;
  d.qflx_tran_veg     = g.qflx_tran_veg;
  d.qflx_tran_veg_col = g.qflx_tran_veg_col;
  return d;
}

KELM::SoilTemperatureData BuildSoilTemperatureGlacierView(::_p_kELM *e) {
  const auto &g = e->glacier;
  const auto &a = e->glacierAux;
  KELM::SoilTemperatureData d;
  d.numCols = e->numGlacierColumns;
  d.dtime = e->dtime;

  d.dz = g.dz_p1;
  d.z  = g.z_p1;
  d.zi = g.zi_p1;

  d.snl = g.snowsoil.snl;
  d.t_h2osfc = g.t_h2osfc;
  d.h2osno = g.snowsoil.h2osno;
  d.snow_depth = g.snowsoil.snow_depth;
  d.qflx_snofrz_lyr = g.qflx_snofrz_lyr;
  d.imelt = g.snowsoil.imelt;
  d.frac_sno_eff = g.snowsoil.frac_sno_eff;
  d.frac_h2osfc = g.frac_h2osfc;
  d.h2osfc = g.h2osfc;
  d.int_snow = g.snowsoil.int_snow;
  d.dz_h2osfc = g.dz_h2osfc;
  d.c_h2osfc = g.c_h2osfc;

  d.t_soisno = g.t_soisno_p1;
  d.h2osoi_liq = g.h2osoi_liq_p1;
  d.h2osoi_ice = g.h2osoi_ice_p1;

  // ELM's istice soil properties are spval; the istice branch of
  // SoilThermProp does not read them, nor does PhaseChange (no supercooling).
  d.watsat = a.soilSpval;
  d.tkmg   = a.soilSpval;
  d.tkdry  = a.soilSpval;
  d.tksatu = a.soilSpval;
  d.csol   = a.soilSpval;
  d.sucsat = a.soilSpval;
  d.bsw    = a.soilSpval;
  d.nlevbed = g.nlevbed;

  d.hs_soil = g.hs_soil;
  d.hs_top_snow = g.hs_top_snow;
  d.hs_h2osfc = g.hs_h2osfc;
  d.dhsdT = g.dhsdT;
  d.sabg_lyr = g.sabg_lyr_col;
  d.eflx_bot = g.eflx_bot;

  d.col_itype = g.col_itype;
  d.col_is_soil = a.zeroI;
  d.col_is_crop = a.zeroI;
  d.lun_itype = g.lun_itype;

  d.t_soisno_out = g.t_soisno_p1;
  d.t_h2osfc_out = g.t_h2osfc;
  d.h2osoi_liq_out = g.h2osoi_liq_p1;
  d.h2osoi_ice_out = g.h2osoi_ice_p1;
  d.xmf = g.xmf;
  d.xmf_h2osfc = g.xmf_h2osfc;
  d.qflx_h2osfc_to_ice = g.qflx_h2osfc_to_ice;
  d.eflx_h2osfc_to_snow = g.eflx_h2osfc_to_snow;
  d.qflx_snomelt = g.snowsoil.qflx_snomelt;
  d.qflx_snow_melt = g.snowsoil.qflx_snow_melt;
  d.t_grnd_out = g.t_grnd;
  d.fact_out = a.fact_out;
  d.fn_out = a.fn_out;
  return d;
}

KELM::SoilFluxesData BuildSoilFluxesGlacierView(::_p_kELM *e) {
  const auto &g = e->glacier;
  const auto &a = e->glacierAux;
  const int nc = e->numGlacierColumns;
  KELM::SoilFluxesData d;
  d.numCols = nc;
  d.numPatches = nc;
  d.numFilterC = nc;
  d.numFilterP = nc;
  d.dtime = e->dtime;

  d.snl = g.snowsoil.snl;
  d.col_itype = g.col_itype;
  d.frac_sno_eff = g.snowsoil.frac_sno_eff;
  d.frac_sno = g.snowsoil.frac_sno;
  d.frac_h2osfc = g.frac_h2osfc;
  d.h2osfc = g.h2osfc;
  d.t_grnd = g.t_grnd;
  d.t_h2osfc = g.t_h2osfc;
  d.t_h2osfc_bef = g.t_h2osfc_bef;
  d.emg = g.emg;
  d.htvp = g.htvp;
  d.xmf = g.xmf;
  d.xmf_h2osfc = g.xmf_h2osfc;
  d.c_h2osfc = g.c_h2osfc;
  d.eflx_h2osfc_to_snow = g.eflx_h2osfc_to_snow;
  d.forc_lwrad = g.forc_lwrad_col;
  d.do_capsnow = g.snowsoil.do_capsnow;
  d.col_npfts = g.col_npfts;
  d.col_pfti = g.col_pfti;

  d.h2osoi_ice = g.h2osoi_ice;
  d.h2osoi_liq = g.h2osoi_liq;
  d.tssbef = g.t_ssbef;
  d.t_soisno = g.t_soisno;
  d.fact = g.fact;

  d.patch_column = g.patch_column;
  d.patch_landunit = g.patch_landunit;
  d.frac_veg_nosno = g.frac_veg_nosno;
  d.patch_active = g.patch_active;
  d.is_on_soil_col = a.zeroI;
  d.is_on_crop_col = a.zeroI;
  d.wtcol = g.wtcol;
  d.sabg_soil = g.sabg_soil;
  d.sabg_snow = g.sabg_snow;
  d.sabg = g.sabg;
  d.dlrad = g.dlrad;
  d.ulrad = g.ulrad;
  d.cgrnds = g.cgrnds;
  d.cgrndl = g.cgrndl;
  d.eflx_sh_veg = g.eflx_sh_veg;
  d.qflx_evap_veg = g.qflx_evap_veg;
  d.qflx_tran_veg = g.qflx_tran_veg;

  d.filter_nolakec = a.filter;
  d.filter_nolakep = a.filter;

  d.eflx_sh_grnd = g.eflx_sh_grnd;
  d.qflx_evap_soi = g.qflx_evap_soi;
  d.qflx_ev_snow = g.qflx_ev_snow;
  d.qflx_ev_soil = g.qflx_ev_soil;
  d.qflx_ev_h2osfc = g.qflx_ev_h2osfc;
  d.eflx_lwrad_out = g.eflx_lwrad_out;
  d.eflx_lwrad_net = g.eflx_lwrad_net;
  d.qflx_snwcp_liq = g.qflx_snwcp_liq;
  d.qflx_snwcp_ice = g.qflx_snwcp_ice;

  d.eflx_sh_tot = g.eflx_sh_tot;
  d.eflx_lh_tot = g.eflx_lh_tot;
  d.eflx_lh_vege = g.eflx_lh_vege;
  d.eflx_lh_vegt = g.eflx_lh_vegt;
  d.eflx_lh_grnd = g.eflx_lh_grnd;
  d.eflx_soil_grnd = g.eflx_soil_grnd;
  d.qflx_evap_tot = g.qflx_evap_tot;
  d.qflx_evap_can = g.qflx_evap_can;
  d.qflx_snwcp_ice_col = g.qflx_snwcp_ice_col;
  d.qflx_snwcp_liq_col = g.qflx_snwcp_liq_col;
  d.qflx_evap_tot_col = g.qflx_evap_tot_col;
  d.h2ocan = g.h2ocan;
  d.h2ocan_col = g.h2ocan_col;
  d.qflx_evap_grnd = g.qflx_evap_grnd;
  d.qflx_sub_snow = g.qflx_sub_snow;
  d.qflx_dew_snow = g.qflx_dew_snow;
  d.qflx_dew_grnd = g.qflx_dew_grnd;
  d.qflx_evap_grnd_col = g.snowsoil.qflx_evap_grnd_col;
  d.qflx_sub_snow_col = g.snowsoil.qflx_sub_snow;
  d.qflx_dew_snow_col = g.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd_col = g.snowsoil.qflx_dew_grnd;
  d.qflx_ev_soil_col = g.qflx_ev_soil_col;
  d.qflx_ev_h2osfc_col = g.qflx_ev_h2osfc_col;
  d.errsoi_patch = g.errsoi_patch;
  d.errsoi_col = g.errsoi_col;

  d.t_grnd0 = a.t_grnd0;
  d.tinc = a.tinc;
  d.egsmax = a.egsmax;
  d.topsoil_evap_tot = a.topsoil_evap_tot;
  d.egirat = a.egirat;
  // fineTOP: ELM SoilFluxes divides the ground emission by cos(slope) on
  // every non-urban column, glacier included.
  d.use_finetop = e->useFinetopRad;
  d.cos_slope   = a.cos_slope;
  return d;
}

} // namespace

/// Also BalanceStop.cpp's, for the terms of its message.
KELM::BalanceCheckData BuildBalanceCheckGlacierView(::_p_kELM *e) {
  const auto &g = e->glacier;
  const auto &a = e->glacierAux;
  const int nc = e->numGlacierColumns;
  KELM::BalanceCheckData d;
  d.numCols = nc;
  d.numFilterC = nc;
  d.filter_nolakec = a.filter;
  d.ctype = g.col_itype;
  d.col_npfts = g.col_npfts;
  d.col_pfti = g.col_pfti;
  d.h2ocan = g.h2ocan;
  d.wtcol = g.wtcol;
  d.h2ocan_col = g.h2ocan_col;
  d.h2osno = g.snowsoil.h2osno;
  d.h2osfc = g.h2osfc;
  d.wa = a.zeroR;                       // no aquifer on a glacier column
  d.h2osoi_liq = g.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = g.snowsoil.h2osoi_ice_soi;
  d.total_plant_stored_h2o = a.zeroR;   // no vegetation
  d.begwb = g.begwb;

  d.numFilterP = nc;
  d.numTopounits = e->numTopounits;
  d.numGridcells = e->numGridcells;
  d.dtime = e->dtime;
  d.filter_nolakep = a.filter;
  d.col_active = g.col_active;
  d.col_topounit = g.col_topounit;
  d.col_gridcell = g.col_gridcell;
  d.patch_active = g.patch_active;
  d.patch_column = g.patch_column;

  d.endwb = g.endwb;
  d.forc_rain = e->cell.forc_rain;
  d.forc_snow = e->cell.forc_snow;
  d.qflx_floodg = e->cell.qflx_floodg;
  d.qflx_evap_tot = g.qflx_evap_tot_col;
  d.qflx_surf = g.qflx_surf;
  d.qflx_h2osfc_surf = g.qflx_h2osfc_surf;
  d.qflx_qrgwl = g.qflx_qrgwl;
  d.qflx_drain = g.qflx_drain;
  d.qflx_drain_perched = g.qflx_drain_perched;
  d.qflx_snwcp_ice = g.qflx_snwcp_ice_col;
  d.qflx_lnd2ocn = g.qflx_lnd2ocn;
  d.errh2o = g.errh2o;
  d.dwb = g.dwb;
  d.wbal_inv = g.wbal_inv;

  d.snl = g.snowsoil.snl;
  d.do_capsnow = g.snowsoil.do_capsnow;
  d.h2osno_old = g.h2osno_old;
  d.frac_sno_eff = g.snowsoil.frac_sno_eff;
  d.qflx_prec_grnd = g.qflx_prec_grnd_col;
  d.qflx_snow_grnd = g.snowsoil.qflx_snow_grnd;
  d.qflx_rain_grnd = g.snowsoil.qflx_rain_grnd;
  d.qflx_snow_h2osfc = g.qflx_snow_h2osfc;
  d.qflx_h2osfc_to_ice = g.qflx_h2osfc_to_ice;
  d.qflx_dew_snow = g.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd = g.snowsoil.qflx_dew_grnd;
  d.qflx_sub_snow = g.snowsoil.qflx_sub_snow;
  d.qflx_evap_grnd = g.snowsoil.qflx_evap_grnd_col;
  d.qflx_snow_melt = g.snowsoil.qflx_snow_melt;
  d.qflx_snwcp_liq = g.qflx_snwcp_liq_col;
  d.qflx_sl_top_soil = g.snowsoil.qflx_sl_top_soil;
  d.errh2osno = g.errh2osno;
  d.snow_sources = g.snow_sources;
  d.snow_sinks = g.snow_sinks;

  d.forc_lwrad = g.forc_lwrad_col;
  d.forc_solad = g.forc_solad;
  d.forc_solai = g.forc_solai;
  d.fsa = g.fsa;
  d.fsr = g.fsr;
  d.sabv = g.sabv;
  d.sabg_chk = g.sabg_chk;
  d.eflx_lwrad_out = g.eflx_lwrad_out;
  d.eflx_lwrad_net = g.eflx_lwrad_net;
  d.eflx_sh_tot = g.eflx_sh_tot;
  d.eflx_lh_tot = g.eflx_lh_tot;
  d.eflx_soil_grnd = g.eflx_soil_grnd;
  d.errsol = g.errsol;
  d.errlon = g.errlon;
  d.errseb = g.errseb;
  d.netrad = g.netrad;
  return d;
}

namespace {

KELM::HydrologyDrainageData BuildHydrologyDrainageGlacierView(::_p_kELM *e) {
  const auto &g = e->glacier;
  const auto &a = e->glacierAux;
  const int nc = e->numGlacierColumns;
  KELM::HydrologyDrainageData d;
  d.numCols = nc;
  d.numTopounits = e->numTopounits;
  d.numGridcells = e->numGridcells;
  d.numFilterC = nc;
  d.dtime = e->dtime;

  d.ctype = g.col_itype;
  d.lun_itype = g.lun_itype;
  d.col_is_soil = a.zeroI;
  d.col_is_crop = a.zeroI;
  d.col_active = g.col_active;
  d.col_topounit = g.col_topounit;
  d.col_gridcell = g.col_gridcell;

  d.h2ocan = g.h2ocan_col;
  d.h2osno = g.snowsoil.h2osno;
  d.h2osfc = g.h2osfc;
  d.wa = a.zeroR;
  d.begwb = g.begwb;
  d.total_plant_stored_h2o = a.zeroR;

  d.dz = g.thermal.dz_soi;
  d.h2osoi_liq = g.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = g.snowsoil.h2osoi_ice_soi;

  d.qflx_evap_tot = g.qflx_evap_tot_col;
  d.qflx_irrig = a.zeroR;
  d.f_surf_col = a.zeroR;

  d.forc_rain = e->cell.forc_rain;
  d.forc_snow = e->cell.forc_snow;
  d.qflx_floodg = e->cell.qflx_floodg;
  d.filter_nolakec = a.filter;

  d.h2osoi_liq_depth_intg = g.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = g.h2osoi_ice_depth_intg;
  d.qflx_drain = g.qflx_drain;
  d.qflx_drain_perched = g.qflx_drain_perched;
  d.qflx_surf = g.qflx_surf;
  d.qflx_h2osfc_surf = g.qflx_h2osfc_surf;
  d.qflx_infl = g.qflx_infl;
  d.qflx_rsub_sat = g.qflx_rsub_sat;
  d.qflx_lnd2ocn = g.qflx_lnd2ocn;
  d.qflx_qrgwl = g.qflx_qrgwl;
  d.qflx_snwcp_ice = g.qflx_snwcp_ice_col;

  d.h2osoi_vol = g.h2osoi_vol;
  d.endwb = g.endwb;
  d.qflx_runoff = g.qflx_runoff;
  d.qflx_glcice_frz = g.qflx_glcice_frz;
  d.qflx_irr_demand = g.qflx_irr_demand;
  return d;
}

// ── SNICAR / SnowAge scratch, sized for the glacier columns ──────────────

void EnsureGlacierSnicarScratch(::_p_kELM *e) {
  if (e->glacierSnicarScratchAllocated) return;
  const int nc = e->numGlacierColumns;
  e->glacierSnicarDir = KELM::SnicarData(nc, KELM::FLG_SLR_DIRECT,
                                         KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  e->glacierSnicarDif = KELM::SnicarData(nc, KELM::FLG_SLR_DIFFUSE,
                                         KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  e->glacierSnowAge   = KELM::SnowAgeData(nc, e->dtime);
  e->glacierSnicarScratchAllocated = true;
}

// One SNICAR pass seeded from the glacier columns, reflecting the reversed
// snow slots into ELM order, as the natural seeding does. The underlying
// surface is the ice albedo (albsoi), as ELM passes for both flavours.
void SeedGlacierSnicar(::_p_kELM *e, KELM::SnicarData &sd) {
  const auto g = e->glacier;
  const auto cell = e->cell;
  // fineTOP: ELM passes cosinc_col to SNICAR and scales the snow mass by
  // cos(slope) on every non-urban column, glacier included.
  const bool finetop = e->useFinetopRad;
  sd.use_finetop = finetop;
  sd.cos_slope   = e->glacierAux.cos_slope;
  Kokkos::parallel_for("SeedGlacierSnicar", e->numGlacierColumns,
      KOKKOS_LAMBDA(const int c) {
        sd.snl(c)    = g.snowsoil.snl(c);
        sd.coszen(c) = finetop ? cell.cosinc(g.col_gridcell(c))
                               : cell.coszen(g.col_gridcell(c));
        sd.h2osno(c) = g.snowsoil.h2osno(c);
        for (int j = 0; j < NLEVSNO; ++j) {
          const int el = KELM::ElmSnowSlot(j);
          sd.h2osno_liq(c, el) = g.snowsoil.h2osoi_liq_sno(c, j);
          sd.h2osno_ice(c, el) = g.snowsoil.h2osoi_ice_sno(c, j);
          sd.snw_rds(c, el)    = g.snowsoil.snw_rds(c, j);
          sd.mss_aer(c, el, 0) = g.snowsoil.mss_bcphi(c, j);
          sd.mss_aer(c, el, 1) = g.snowsoil.mss_bcpho(c, j);
          sd.mss_aer(c, el, 2) = g.snowsoil.mss_ocphi(c, j);
          sd.mss_aer(c, el, 3) = g.snowsoil.mss_ocpho(c, j);
          sd.mss_aer(c, el, 4) = g.snowsoil.mss_dst1(c, j);
          sd.mss_aer(c, el, 5) = g.snowsoil.mss_dst2(c, j);
          sd.mss_aer(c, el, 6) = g.snowsoil.mss_dst3(c, j);
          sd.mss_aer(c, el, 7) = g.snowsoil.mss_dst4(c, j);
        }
        for (int ib = 0; ib < NUMRAD; ++ib) sd.albsfc(c, ib) = g.albsoi(c, ib);
      });
  Kokkos::fence();
}

} // namespace

extern "C" {

void kELMAllocateGlacierSurface(kELMType elm, int numCols, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || numCols <= 0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateGlacierSurface(numCols);
    // Constant topology and attributes: one bare-ice patch of weight 1 per
    // column, ELM's istice column and landunit type, ice to nlevgrnd.
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierConstantTopology", numCols,
        KOKKOS_LAMBDA(const int c) {
          g.col_pfti(c) = c;
          g.patch_column(c) = c;
          g.patch_landunit(c) = c;
          g.col_active(c) = 1;
          g.patch_active(c) = 1;
          g.col_itype(c) = ISTICE;
          g.lun_itype(c) = ISTICE;
          g.col_npfts(c) = 1;
          g.nlevbed(c) = NLEVGRND;
          g.frac_veg_nosno(c) = 0;
          g.wtcol(c) = 1.0;
          g.t_h2osfc(c) = KELM::TFRZ;
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

int kELMNumGlacierColumns(kELMType elm) {
  return (elm && elm->glacierSurfaceAllocated) ? elm->numGlacierColumns : 0;
}

void kELMSetAlbice(kELMType elm, double vis, double nir, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->albice[0] = vis;
  elm->albice[1] = nir;
  *status = KELM_SUCCESS;
}

// kELM-only: the glacier's per-step forcing from its cell, as the natural
// and lake surfaces gather theirs. The forcing height is the cell's.
void kELMGlacierGatherForcing(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    const auto cell = elm->cell;
    Kokkos::parallel_for("GlacierGatherForcing", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          const int gc = g.col_gridcell(c);
          g.forc_t_col(c)     = cell.forc_t(gc);
          g.snowsoil.forc_t_col(c) = cell.forc_t(gc);
          g.forc_th_col(c)    = cell.forc_th(gc);
          g.forc_q_col(c)     = cell.forc_q(gc);
          g.forc_pbot_col(c)  = cell.forc_pbot(gc);
          g.forc_rho_col(c)   = cell.forc_rho(gc);
          g.forc_u_col(c)     = cell.forc_u(gc);
          g.forc_v_col(c)     = cell.forc_v(gc);
          g.ugust_col(c)      = 0.0;
          g.forc_lwrad_col(c) = cell.forc_lwrad(gc);
          g.forc_rain(c)      = cell.forc_rain(gc);
          g.forc_snow(c)      = cell.forc_snow(gc);
          g.forc_hgt(c)       = cell.forc_hgt(gc);
          g.coszen(c)         = cell.coszen(gc);
          g.snowsoil.n_melt(c) = cell.n_melt(gc);
          for (int ib = 0; ib < NUMRAD; ++ib) {
            g.forc_solad(c, ib) = cell.forc_solad(gc, ib);
            g.forc_solai(c, ib) = cell.forc_solai(gc, ib);
          }
          for (int k = 0; k < KELM::NFORCAER; ++k)
            g.snowsoil.forc_aer(c, k) = cell.forc_aer(gc, k);
        });
    Kokkos::fence();
  });
}

// ELM: BalanceCheckMod :: BeginColWaterBalance, glacier columns; also
// elm_drv_init's per-step zeroing of the glacier ice-flux diagnostic.
void kELMComputeBeginWaterBalanceGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    auto d = BuildBalanceCheckGlacierView(elm);
    KELM::BeginColWaterBalanceColumn(d);
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierStepInit", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          g.qflx_glcice_diag(c) = 0.0;   // ELM: elm_driver.F90, elm_drv_init
          // ELM elm_drv_init: the snow layers' ice fraction at the start of
          // the step, which compaction's non-soil melt branch reads.
          for (int s = 0; s < -g.snowsoil.snl(c); ++s)
            g.snowsoil.frac_iceold(c, KELM::ElmSnowSlot(s)) =
                g.snowsoil.h2osoi_ice_sno(c, s) /
                (g.snowsoil.h2osoi_liq_sno(c, s) + g.snowsoil.h2osoi_ice_sno(c, s));
        });
    Kokkos::fence();
  });
}

// ELM: CanopyHydrologyMod :: CanopyHydrology and FracH2OSfc, glacier columns.
void kELMComputeCanopyHydrologyGlacier(kELMType elm, double dtime,
                                       kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierCanopyHydrology", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          KELM::CanopyHydrologyPatchGlacier(c, g);
          KELM::CanopyHydrologyColumn(c, g.snowsoil, dtime, /*urbpoi=*/false,
                                      /*glacier=*/true);
          g.frac_h2osfc(c) = 0.0;   // FracH2OSfc: standing water on soil only
        });
    Kokkos::fence();
  });
}

// ELM: SurfaceRadiationMod :: SurfaceRadiation, the glacier patch.
void kELMComputeSurfaceRadiationGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierSurfaceRadiation", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int p) { KELM::SurfaceRadiationPatch(p, g, g); });
    Kokkos::fence();
  });
}

// ELM: CanopyTemperatureMod :: CanopyTemperature, glacier column and patch.
void kELMComputeCanopyTemperatureGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    RefreshCombinedGlacier(elm);
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierCanopyTemperature", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          for (int j = 0; j < NLEVTOT; ++j) g.t_ssbef(c, j) = g.t_soisno(c, j);
          g.t_h2osfc_bef(c) = g.t_h2osfc(c);
          KELM::CanopyTemperatureColumnGlacier(c, g);
          KELM::CanopyTemperaturePatchGlacier(c, g);
        });
    Kokkos::fence();
  });
}

// ELM: BareGroundFluxesMod :: BareGroundFluxes, the glacier patch.
void kELMComputeBareGroundFluxesGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    RefreshCombinedGlacier(elm);
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierBareGroundFluxes", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int p) {
          g.ram1(p) = 0.0; g.taux(p) = 0.0; g.tauy(p) = 0.0;
          g.eflx_sh_grnd(p) = 0.0; g.eflx_sh_tot(p) = 0.0;
          g.eflx_sh_snow(p) = 0.0; g.eflx_sh_soil(p) = 0.0; g.eflx_sh_h2osfc(p) = 0.0;
          g.qflx_evap_soi(p) = 0.0; g.qflx_evap_tot(p) = 0.0;
          g.qflx_ev_snow(p) = 0.0; g.qflx_ev_soil(p) = 0.0; g.qflx_ev_h2osfc(p) = 0.0;
          g.dlrad(p) = 0.0; g.ulrad(p) = 0.0;
          g.cgrnds(p) = 0.0; g.cgrndl(p) = 0.0; g.cgrnd(p) = 0.0;
          g.t_ref2m(p) = 0.0; g.q_ref2m(p) = 0.0; g.rh_ref2m(p) = 0.0;
          KELM::BareGroundFluxesPatch(p, g, g);
        });
    Kokkos::fence();
  });
}

// ELM: SoilTemperatureMod's surface energy balance (the ground heat flux
// and its derivative), glacier columns.
void kELMComputeGroundHeatFluxGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    RefreshCombinedGlacier(elm);
    auto d = BuildGroundHeatFluxGlacierView(elm);
    KELM::ComputeGroundHeatFluxAndDeriv(d);
    KELM::ComputePreSoilTemperature(d);
  });
}

// ELM: SoilTemperatureMod :: SoilTemperature, glacier columns (istice
// thermal properties; the ice melt diagnostic on the way out).
void kELMComputeSoilTemperatureGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    ExpandSoilTemperatureGlacier(elm);
    auto d = BuildSoilTemperatureGlacierView(elm);
    Kokkos::parallel_for("GlacierSoilTemperature", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) { KELM::SoilTemperatureNonUrban(c, d); });
    Kokkos::fence();
    CollapseSoilTemperatureGlacier(elm);
  });
}

// ELM: SoilFluxesMod :: SoilFluxes, glacier columns.
void kELMComputeSoilFluxesGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    RefreshCombinedGlacier(elm);
    auto d = BuildSoilFluxesGlacierView(elm);
    KELM::SoilFluxesNatural(d);
  });
}

// ELM: SnowHydrologyMod :: SnowWater (with AerosolFluxes), glacier columns.
// The patch fluxes are the column's (one patch of weight 1).
void kELMComputeSnowWaterGlacier(kELMType elm, double dtime, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    const bool modal_aer = elm->modalAer;
    Kokkos::parallel_for("GlacierSnowWater", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          g.snowsoil.qflx_sub_snow(c)      = g.qflx_sub_snow(c);
          g.snowsoil.qflx_dew_snow(c)      = g.qflx_dew_snow(c);
          g.snowsoil.qflx_dew_grnd(c)      = g.qflx_dew_grnd(c);
          g.snowsoil.qflx_evap_grnd_col(c) = g.qflx_evap_grnd(c);
          KELM::SnowWaterColumn(c, g.snowsoil, dtime);
          KELM::AerosolFluxesColumn(c, g.snowsoil, modal_aer, dtime);
        });
    Kokkos::fence();
  });
}

// ELM: SnowHydrologyMod :: SnowCompaction, CombineSnowLayers,
// DivideSnowLayers, glacier columns (non-soil), then the end of
// HydrologyNoDrainage: h2osoi_vol and t_grnd from the new pack.
void kELMComputeSnowLayersGlacier(kELMType elm, double dtime, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    const bool modal_aer = elm->modalAer;
    Kokkos::parallel_for("GlacierSnowLayers", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          KELM::SnowCompactionColumn(c, g.snowsoil, dtime, /*soil=*/false);
          KELM::CombineSnowLayersColumn(c, g.snowsoil, dtime, /*glacier=*/true);
          KELM::DivideSnowLayersColumn(c, g.snowsoil, modal_aer);
          KELM::AerosolMassesCappingColumn(c, g.snowsoil, g.qflx_snwcp_ice_col(c), dtime);
          const int snl = g.snowsoil.snl(c);
          const double t_ice1 = g.thermal.t_soisno_soi(c, 0);
          if (snl < 0) {
            const double fs = g.snowsoil.frac_sno_eff(c);
            g.t_grnd(c) = fs * g.snowsoil.t_soisno_sno(c, -snl - 1) + (1.0 - fs) * t_ice1;
          } else {
            g.t_grnd(c) = t_ice1;
          }
        });
    Kokkos::fence();
  });
}

// ELM: HydrologyDrainageMod :: HydrologyDrainage, glacier columns: no
// drainage or runoff from the ice, qflx_qrgwl the water-balance residual,
// and the diagnostic ice growth (h0 QICE_FRZ).
void kELMComputeHydrologyDrainageGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    Kokkos::parallel_for("GlacierZeroSoilRunoff", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          g.qflx_drain(c) = 0.0; g.qflx_drain_perched(c) = 0.0;
          g.qflx_surf(c) = 0.0; g.qflx_h2osfc_surf(c) = 0.0;
          g.qflx_infl(c) = 0.0; g.qflx_rsub_sat(c) = 0.0; g.qflx_lnd2ocn(c) = 0.0;
          g.qflx_snow_h2osfc(c) = 0.0;
          // ELM: HydrologyDrainageMod -- istice, qflx_snwcp_ice > 0
          const double frz = (g.qflx_snwcp_ice_col(c) > 0.0) ? g.qflx_snwcp_ice_col(c) : 0.0;
          g.qflx_glcice_frz_diag(c) = frz;
          g.qflx_glcice_diag(c) += frz;
        });
    Kokkos::fence();
    auto d = BuildHydrologyDrainageGlacierView(elm);
    KELM::HydrologyDrainageNatural(d);
  });
}

// ELM: BalanceCheckMod :: ColWaterBalanceCheck, glacier columns.
void kELMComputeWaterBalanceCheckGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    auto d = BuildBalanceCheckGlacierView(elm);
    KELM::ColWaterBalanceCheckColumn(d);
  });
}

// ELM: SnowSnicarMod :: SnowAge_grain, glacier columns. A no-op without
// the aging tables.
void kELMSnowAgeGrainGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    if (!elm->snicarReady()) return;
    EnsureGlacierSnicarScratch(elm);
    auto &sa = elm->glacierSnowAge;
    const auto g = elm->glacier;
    sa.dtime = elm->dtime;
    sa.modal_aer = elm->modalAer;
    Kokkos::parallel_for("SeedGlacierSnowAge", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          sa.snl(c)            = g.snowsoil.snl(c);
          sa.filt_flag(c)      = (g.snowsoil.snl(c) < 0) ? 1 : 2;
          sa.do_capsnow(c)     = g.snowsoil.do_capsnow(c);
          sa.frac_sno(c)       = g.snowsoil.frac_sno_eff(c);
          sa.h2osno(c)         = g.snowsoil.h2osno(c);
          sa.qflx_snow_grnd(c) = g.snowsoil.qflx_snow_grnd(c);
          sa.qflx_snwcp_ice(c) = g.qflx_snwcp_ice_col(c);
          for (int j = 0; j < NLEVSNO; ++j) {
            const int el = KELM::ElmSnowSlot(j);
            sa.dz(c, el)             = g.snowsoil.dz_sno(c, j);
            sa.t_soisno(c, el)       = g.snowsoil.t_soisno_sno(c, j);
            sa.h2osoi_liq(c, el)     = g.snowsoil.h2osoi_liq_sno(c, j);
            sa.h2osoi_ice(c, el)     = g.snowsoil.h2osoi_ice_sno(c, j);
            sa.snw_rds(c, el)        = g.snowsoil.snw_rds(c, j);
            sa.qflx_snofrz_lyr(c, j) = g.qflx_snofrz_lyr(c, j);
          }
          sa.dz(c, NLEVSNO)       = g.thermal.dz_soi(c, 0);
          sa.t_soisno(c, NLEVSNO) = g.thermal.t_soisno_soi(c, 0);
        });
    Kokkos::fence();
    KELM::SnowAgeGrain(sa, elm->snowAgeTables);
    Kokkos::parallel_for("HarvestGlacierSnowAge", elm->numGlacierColumns,
        KOKKOS_LAMBDA(const int c) {
          for (int j = 0; j < NLEVSNO; ++j)
            g.snowsoil.snw_rds(c, j) = sa.snw_rds(c, KELM::ElmSnowSlot(j));
        });
    Kokkos::fence();
  });
}

// ELM: SurfaceAlbedoMod :: SurfaceAlbedo for glacier columns: SoilAlbedo's
// land-ice branch (albsod = albsoi = albice), SNICAR over the ice, the
// ice/snow blend by frac_sno, and the non-vegetated patch path (the patch
// sees the ground albedo; nothing absorbed by a canopy). On an unlit column
// ELM leaves its initial values: ground albedos 0, patch albedos 1,
// transmissions 0.
void kELMComputeSurfaceAlbedoGlacier(kELMType elm, kELMErrorCode *status) {
  Guard(elm, status, [&] {
    const auto g = elm->glacier;
    const auto cell = elm->cell;
    const int nc = elm->numGlacierColumns;
    const double ai0 = elm->albice[0], ai1 = elm->albice[1];
    // ELM SoilAlbedo tests the cosinc_col it is passed (= coszen without
    // fineTOP); the ground and patch albedos below test coszen, as ELM.
    const bool finetop = elm->useFinetopRad;
    Kokkos::parallel_for("GlacierSoilAlbedo", nc, KOKKOS_LAMBDA(const int c) {
      const int gc = g.col_gridcell(c);
      const bool lit = (finetop ? cell.cosinc(gc) : cell.coszen(gc)) > 0.0;
      g.albsod(c, 0) = lit ? ai0 : 0.0;
      g.albsoi(c, 0) = lit ? ai0 : 0.0;
      g.albsod(c, 1) = lit ? ai1 : 0.0;
      g.albsoi(c, 1) = lit ? ai1 : 0.0;
    });
    Kokkos::fence();

    const bool snicar = elm->snicarReady();
    KELM::Array2DReal albsnd, albsni;
    if (snicar) {
      EnsureGlacierSnicarScratch(elm);
      SeedGlacierSnicar(elm, elm->glacierSnicarDir);
      SeedGlacierSnicar(elm, elm->glacierSnicarDif);
      KELM::SnicarAdRt(elm->glacierSnicarDir, elm->snicarOptics);
      KELM::SnicarAdRt(elm->glacierSnicarDif, elm->snicarOptics);
      const auto dir = elm->glacierSnicarDir;
      const auto dif = elm->glacierSnicarDif;
      Kokkos::parallel_for("HarvestGlacierSnicar", nc, KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j <= NLEVSNO; ++j) {
          g.flx_absdv(c, j) = dir.flx_abs(c, j, 0) * (1.0 - dir.albout(c, 0));
          g.flx_absdn(c, j) = dir.flx_abs(c, j, 1) * (1.0 - dir.albout(c, 1));
          g.flx_absiv(c, j) = dif.flx_abs(c, j, 0) * (1.0 - dif.albout(c, 0));
          g.flx_absin(c, j) = dif.flx_abs(c, j, 1) * (1.0 - dif.albout(c, 1));
        }
      });
      Kokkos::fence();
      albsnd = dir.albout;
      albsni = dif.albout;
    }

    Kokkos::parallel_for("GlacierGroundAndPatchAlbedo", nc, KOKKOS_LAMBDA(const int c) {
      const bool lit = cell.coszen(g.col_gridcell(c)) > 0.0;
      const bool snowy = lit && g.snowsoil.h2osno(c) > 0.0;
      const double fsno = g.snowsoil.frac_sno(c);
      for (int ib = 0; ib < NUMRAD; ++ib) {
        const double asnd = snicar ? albsnd(c, ib) : ALBSND_CONST;
        const double asni = snicar ? albsni(c, ib) : ALBSNI_CONST;
        g.albgrd(c, ib) = lit ? g.albsod(c, ib) * (1.0 - fsno) + asnd * fsno : 0.0;
        g.albgri(c, ib) = lit ? g.albsoi(c, ib) * (1.0 - fsno) + asni * fsno : 0.0;
        g.albsnd_hst(c, ib) = snowy ? asnd : 0.0;
        g.albsni_hst(c, ib) = snowy ? asni : 0.0;
        g.albd(c, ib) = lit ? g.albgrd(c, ib) : 1.0;
        g.albi(c, ib) = lit ? g.albgri(c, ib) : 1.0;
        g.fabd(c, ib) = 0.0;
        g.fabi(c, ib) = 0.0;
        g.ftdd(c, ib) = lit ? 1.0 : 0.0;
        g.ftid(c, ib) = 0.0;
        g.ftii(c, ib) = lit ? 1.0 : 0.0;
      }
    });
    Kokkos::fence();
  });
}

} // extern "C"
