/// @file kELMSetters.cpp
/// Implementations of persistent-state setter functions.
///
/// These set fields in naturalCol / naturalPatch / top-level _p_kELM
/// so that shared-kernel Compute functions can read from persistent state.

#include "kELM.h"
#include "main/SnowIndexing.h"
#include "main/ELMImpl.h"
#include "utils/SetViewHelpers.h"
#include "utils/GetViewHelpers.h"

// Complete the opaque handle type (same bridge as kELM.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

// =====================================================================
//  Column-level metadata (int 1D → naturalCol)
// =====================================================================

void kELMSetColItype(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_itype, v, n, s); }

void kELMSetColIsSoil(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_is_soil, v, n, s); }

void kELMSetColIsCrop(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_is_crop, v, n, s); }

void kELMSetColActive(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_active, v, n, s); }

void kELMSetLunItype(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.lun_itype, v, n, s); }


void kELMSetColTopounit(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_topounit, v, n, s); }

void kELMSetColGridcell(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_gridcell, v, n, s); }

void kELMSetColNpfts(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_npfts, v, n, s); }

void kELMSetColPfti(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.col_pfti, v, n, s); }

void kELMSetNlevbed(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.nlevbed, v, n, s); }

// =====================================================================
//  Column geometry (2D / 1D → naturalCol)
// =====================================================================

void kELMSetZ(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.z, v, sz, s); }

void kELMSetZi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.zi, v, sz, s); }

void kELMSetZP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.z_p1, v, sz, s); }

void kELMSetZiP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.zi_p1, v, sz, s); }

void kELMSetDzP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.dz_p1, v, sz, s); }

void kELMSetFracIceold(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.frac_iceold, v, sz, s); }

void kELMSetSweOld(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.swe_old, v, sz, s); }

void kELMSetImelt(kELMType elm, const int *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.imelt, v, sz, s); }

void kELMSetSnwRds(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.snw_rds, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.snw_rds, elm->numNaturalColumns);
}

// ── Snow-dimensioned state, (C, NLEVSNO) ─────────────────────────────
//
// These take ELM-ORDERED input -- slot NLEVSNO-1 soil-adjacent, the layout
// of both the restart file and the diagnostics binary -- and flip to the H7
// convention on the way in, exactly as kELMSetSnwRds does. They exist so a
// restart can seed the authoritative `_sno` state; without them only the
// NLEVTOT mirrors could be written, and the next kernel would overwrite them
// from the stale split arrays.

void kELMSetTSoisnoSno(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.t_soisno_sno, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.t_soisno_sno, elm->numNaturalColumns);
}

void kELMSetH2osoiLiqSno(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.h2osoi_liq_sno, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->numNaturalColumns);
}

void kELMSetH2osoiIceSno(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.h2osoi_ice_sno, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->numNaturalColumns);
}

void kELMSetDzSno(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.dz_sno, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.dz_sno, elm->numNaturalColumns);
}

// NOT flipped: qflx_snofrz_lyr is stored ELM-ordered, because SoilTemperature
// produces it and SnowAge_grain consumes it and both speak ELM ordering.
void kELMSetQflxSnofrzLyr(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.qflx_snofrz_lyr, v, sz, s); }

void kELMSetMssBcphi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_bcphi, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
}

void kELMSetMssBcpho(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_bcpho, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
}

void kELMSetMssOcphi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_ocphi, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
}

void kELMSetMssOcpho(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_ocpho, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
}

void kELMSetMssDst1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_dst1, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
}

void kELMSetMssDst2(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_dst2, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
}

void kELMSetMssDst3(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_dst3, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
}

void kELMSetMssDst4(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{
  KELM::SetView2D(elm->naturalCol.snowsoil.mss_dst4, v, sz, s);
  if (*s == KELM_SUCCESS)
    KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
}

void kELMSetDzSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.thermal.dz_soi, v, sz, s); }

void kELMSetDzH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.dz_h2osfc, v, n, s); }

// =====================================================================
//  Soil thermal properties (2D → naturalCol)
// =====================================================================

void kELMSetTkmg(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.tkmg, v, sz, s); }

void kELMSetTkdry(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.tkdry, v, sz, s); }

void kELMSetTksatu(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.tksatu, v, sz, s); }

void kELMSetCsol(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.csol, v, sz, s); }

// =====================================================================
//  Soil hydraulic properties
// =====================================================================

void kELMSetHksat(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.hksat, v, sz, s); }

void kELMSetWatsatSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.watsat_soi, v, sz, s); }

void kELMSetWtfact(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.wtfact, v, n, s); }

void kELMSetZwt(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.zwt, v, n, s); }

void kELMSetZwtPerched(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.zwt_perched, v, n, s); }

void kELMSetFrostTable(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.frost_table, v, n, s); }

void kELMSetH2osfcThresh(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.h2osfc_thresh, v, n, s); }

void kELMSetTopoSlope(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.topo_slope, v, n, s); }

void kELMSetFracH2osfcAct(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.frac_h2osfc_act, v, n, s); }

// =====================================================================
//  Surface boundary conditions
// =====================================================================

void kELMSetHsSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.hs_soil, v, n, s); }

void kELMSetHsTopSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.hs_top_snow, v, n, s); }

void kELMSetHsH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.hs_h2osfc, v, n, s); }

void kELMSetDhsdT(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.dhsdT, v, n, s); }

void kELMSetSabgLyrCol(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.sabg_lyr_col, v, sz, s); }

void kELMSetEflxBot(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.eflx_bot, v, n, s); }

void kELMSetH2osoiLiqSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.h2osoi_liq_soi, v, sz, s); }

void kELMSetZcSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.thermal.zc_soi, v, sz, s); }

void kELMSetZiSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.thermal.zi_soi, v, sz, s); }

void kELMSetH2osoiIceSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.snowsoil.h2osoi_ice_soi, v, sz, s); }

void kELMSetTSoisnoSoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.thermal.t_soisno_soi, v, sz, s); }

// =====================================================================
//  SoilTemperature outputs (intermediate)
// =====================================================================

void kELMSetXmf(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.xmf, v, n, s); }


void kELMSetFact(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.fact, v, sz, s); }

void kELMSetTssbef(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.t_ssbef, v, sz, s); }

void kELMSetTSoisnoP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.t_soisno_p1, v, sz, s); }

void kELMSetH2osoiLiqP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.h2osoi_liq_p1, v, sz, s); }

void kELMSetH2osoiIceP1(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.h2osoi_ice_p1, v, sz, s); }

// =====================================================================
//  SoilFluxes column-level
// =====================================================================

void kELMSetXmfH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.xmf_h2osfc, v, n, s); }

void kELMSetCH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.c_h2osfc, v, n, s); }

void kELMSetEflxH2osfcToSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.eflx_h2osfc_to_snow, v, n, s); }

void kELMSetErrseiCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.errsoi_col, v, n, s); }

// =====================================================================
//  SurfaceRunoffInfiltration flux inputs
// =====================================================================

void kELMSetQflxTopSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.snowsoil.qflx_top_soil, v, n, s); }

void kELMSetQflxEvapGrndCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.snowsoil.qflx_evap_grnd_col, v, n, s); }

void kELMSetQflxFloodc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_floodc, v, n, s); }

void kELMSetQflxSnowH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_snow_h2osfc, v, n, s); }

void kELMSetQflxEvSoilCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_ev_soil_col, v, n, s); }

void kELMSetQflxEvH2osfcCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_ev_h2osfc_col, v, n, s); }

// =====================================================================
//  SurfaceRunoffInfiltration outputs (intermediate)
// =====================================================================

void kELMSetQflxSurf(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_surf, v, n, s); }

void kELMSetFsat(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.fsat, v, n, s); }

void kELMSetFcov(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.fcov, v, n, s); }

void kELMSetFracice(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.fracice, v, sz, s); }

void kELMSetIcefrac(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.icefrac, v, sz, s); }

void kELMSetEffPorosity(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.eff_porosity, v, sz, s); }

void kELMSetQflxInfl(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_infl, v, n, s); }

void kELMSetQflxH2osfcSurf(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_h2osfc_surf, v, n, s); }

void kELMSetQflxGrossInflSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_gross_infl_soil, v, n, s); }

void kELMSetQflxGrossEvapSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_gross_evap_soil, v, n, s); }

// =====================================================================
//  RootWaterUpdate
// =====================================================================

void kELMSetQflxTranVegCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_tran_veg_col, v, n, s); }

void kELMSetRootrCol(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.rootr_col, v, sz, s); }

void kELMSetQflxRootsoi(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.qflx_rootsoi, v, sz, s); }

// =====================================================================
//  HydrologyDrainage inputs
// =====================================================================

void kELMSetH2ocanCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.h2ocan_col, v, n, s); }

void kELMSetWa(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.wa, v, n, s); }

void kELMSetBegwb(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.begwb, v, n, s); }

void kELMSetTotalPlantStoredH2o(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.total_plant_stored_h2o, v, n, s); }

void kELMSetH2osoiLiqDepthIntg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.h2osoi_liq_depth_intg, v, n, s); }

void kELMSetH2osoiIceDepthIntg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.h2osoi_ice_depth_intg, v, n, s); }

void kELMSetQflxDrainIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_drain_in, v, n, s); }

void kELMSetQflxDrainPerchedIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_drain_perched_in, v, n, s); }

void kELMSetQflxSurfIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_surf_in, v, n, s); }

void kELMSetQflxH2osfcSurfIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_h2osfc_surf_in, v, n, s); }

void kELMSetQflxInflIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_infl_in, v, n, s); }

void kELMSetQflxRsubSatIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_rsub_sat_in, v, n, s); }

void kELMSetQflxLnd2ocnIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_lnd2ocn_in, v, n, s); }

void kELMSetQflxQrgwlIn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_qrgwl_in, v, n, s); }

void kELMSetQflxEvapTotCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_evap_tot_col, v, n, s); }

void kELMSetQflxSnwcpIceCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_snwcp_ice_col, v, n, s); }

void kELMSetQflxIrrig(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_irrig, v, n, s); }

void kELMSetFSurfCol(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.f_surf_col, v, n, s); }

void kELMSetH2osoiVol(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalCol.h2osoi_vol, v, sz, s); }

// =====================================================================
//  HydrologyDrainage outputs (intermediate)
// =====================================================================

void kELMSetEndwb(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.endwb, v, n, s); }

void kELMSetQflxDrain(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_drain, v, n, s); }

void kELMSetQflxDrainPerched(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_drain_perched, v, n, s); }

void kELMSetQflxRsubSat(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_rsub_sat, v, n, s); }

void kELMSetQflxLnd2ocn(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_lnd2ocn, v, n, s); }

void kELMSetQflxQrgwl(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_qrgwl, v, n, s); }

void kELMSetQflxRunoff(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_runoff, v, n, s); }



void kELMSetQflxSnwcpIceOut(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_snwcp_ice_out, v, n, s); }

void kELMSetQflxGlciceFrz(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_glcice_frz, v, n, s); }

void kELMSetQflxIrrDemand(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.qflx_irr_demand, v, n, s); }

// =====================================================================
//  Patch-level metadata (int 1D → naturalPatch)
// =====================================================================

void kELMSetPatchLandunit(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.patch_landunit, v, n, s); }

void kELMSetPatchActive(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.patch_active, v, n, s); }

void kELMSetIsOnSoilCol(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.is_on_soil_col, v, n, s); }

void kELMSetIsOnCropCol(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.is_on_crop_col, v, n, s); }

// =====================================================================
//  Patch-level SoilFluxes in/out and outputs
// =====================================================================


void kELMSetSabgSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.sabg_soil, v, n, s); }

void kELMSetSabgSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.sabg_snow, v, n, s); }

void kELMSetSabg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.sabg, v, n, s); }

void kELMSetDlrad(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.dlrad, v, n, s); }

void kELMSetUlrad(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.ulrad, v, n, s); }

void kELMSetCgrnds(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.cgrnds, v, n, s); }

void kELMSetCgrndl(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.cgrndl, v, n, s); }

void kELMSetEflxShVeg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.eflx_sh_veg, v, n, s); }

void kELMSetQflxEvapVeg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_evap_veg, v, n, s); }



void kELMSetEflxShGrnd(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.eflx_sh_grnd, v, n, s); }

void kELMSetQflxEvapSoi(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_evap_soi, v, n, s); }

void kELMSetQflxEvapGrnd(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_evap_grnd, v, n, s); }

void kELMSetQflxSubSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_sub_snow, v, n, s); }

void kELMSetQflxDewSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_dew_snow, v, n, s); }

void kELMSetQflxDewGrnd(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_dew_grnd, v, n, s); }

void kELMSetQflxEvSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_ev_snow, v, n, s); }

void kELMSetQflxEvSoil(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_ev_soil, v, n, s); }

void kELMSetQflxEvH2osfc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_ev_h2osfc, v, n, s); }

void kELMSetEflxLwradOut(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.eflx_lwrad_out, v, n, s); }

void kELMSetEflxLwradNet(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.eflx_lwrad_net, v, n, s); }


void kELMSetQflxSnwcpLiq(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_snwcp_liq, v, n, s); }

void kELMSetQflxSnwcpIce(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.qflx_snwcp_ice, v, n, s); }

void kELMGetQflxSnwcpLiq(kELMType elm, double *v, int n, kELMErrorCode *s)
{ KELM::GetView1D(elm->naturalPatch.qflx_snwcp_liq, v, n, s); }

void kELMGetQflxSnwcpIce(kELMType elm, double *v, int n, kELMErrorCode *s)
{ KELM::GetView1D(elm->naturalPatch.qflx_snwcp_ice, v, n, s); }

void kELMSetCoszen(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.coszen, v, n, s); }

void kELMSetCellLatRad(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.lat_rad, v, n, s); }

void kELMSetCellLonRad(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.lon_rad, v, n, s); }

void kELMSetSoilColor(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalCol.soil_color, v, n, s); }

void kELMSetRhol(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.rhol, v, sz, s); }
void kELMSetRhos(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.rhos, v, sz, s); }
void kELMSetTaul(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.taul, v, sz, s); }
void kELMSetTaus(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.taus, v, sz, s); }
void kELMSetMonthlyLai(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.monthly_lai, v, sz, s); }

void kELMSetMonthlySai(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.monthly_sai, v, sz, s); }

void kELMSetMonthlyHtop(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.monthly_htop, v, sz, s); }

void kELMSetMonthlyHbot(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.monthly_hbot, v, sz, s); }

void kELMSetPhenActive(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.phen_active, v, n, s); }

void kELMSetLatRad(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.lat_rad, v, n, s); }
void kELMSetMaxDayl(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.max_dayl, v, n, s); }

void kELMSetXl(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.xl, v, n, s); }

void kELMSetRootfr(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.rootfr, v, sz, s); }

void kELMSetSmpsc(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.smpsc, v, n, s); }

void kELMSetSmpso(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->naturalPatch.smpso, v, n, s); }

void kELMSetRootStressTcStress(kELMType elm, double v, kELMErrorCode *s)
{ if (!elm || !s) { if (s) *s = KELM_ERR_INVALID_ARGUMENT; return; }
  elm->rootStressTcStress = v; *s = KELM_SUCCESS; }

void kELMSetRootrPatch(kELMType elm, const double *v, const int sz[2], kELMErrorCode *s)
{ KELM::SetView2D(elm->naturalPatch.rootr_patch, v, sz, s); }

// ── Shared-kernel metadata setters ─────────────────────────────────

void kELMInitSharedMetadata(kELMType elm,
    int numTopounits, int numGridcells,
    int numFilterNoLakeC, int numFilterNoLakeP,
    int numFilterHydrologyC,
    double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // Standalone callers that never call kELMAllocateCells get the cell
    // container here (one topounit per cell).
    if (elm->cell.numCells == 0 && numGridcells > 0) elm->AllocateCells(numGridcells);
    elm->dtime = dtime;
    elm->EnsureSharedMetadata(numTopounits, numGridcells,
                              numFilterNoLakeC, numFilterNoLakeP,
                              numFilterHydrologyC);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}


void kELMSetSharedFilterNolakec(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->shared.filter_nolakec, v, n, s); }

void kELMSetSharedFilterNolakep(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->shared.filter_nolakep, v, n, s); }

void kELMSetSharedFilterHydrologyc(kELMType elm, const int *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->shared.filter_hydrologyc, v, n, s); }


void kELMSetSharedFover(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.fover, v, n, s); }

void kELMSetSharedForcRain(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.forc_rain, v, n, s); }

void kELMSetSharedForcSnow(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.forc_snow, v, n, s); }

void kELMSetSharedQflxFloodg(kELMType elm, const double *v, int n, kELMErrorCode *s)
{ KELM::SetView1D(elm->cell.qflx_floodg, v, n, s); }
