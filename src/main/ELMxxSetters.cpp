/// @file ELMxxSetters.cpp
/// Implementations of persistent-state setter functions.
///
/// These set fields in naturalCol / naturalPatch / top-level _p_ELMxx
/// so that shared-kernel Compute functions can read from persistent state.

#include "ELMxx.h"
#include "main/SnowIndexing.h"
#include "main/ELMImpl.h"
#include "utils/SetViewHelpers.h"

// Complete the opaque handle type (same bridge as ELMxx.cpp).
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

// =====================================================================
//  Column-level metadata (int 1D → naturalCol)
// =====================================================================

void ELMxxSetColItype(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_itype, v, n, s); }

void ELMxxSetColIsSoil(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_is_soil, v, n, s); }

void ELMxxSetColIsCrop(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_is_crop, v, n, s); }

void ELMxxSetColActive(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_active, v, n, s); }

void ELMxxSetLunItype(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.lun_itype, v, n, s); }

void ELMxxSetLunUrbpoi(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.lun_urbpoi, v, n, s); }

void ELMxxSetColTopounit(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_topounit, v, n, s); }

void ELMxxSetColGridcell(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_gridcell, v, n, s); }

void ELMxxSetColNpfts(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_npfts, v, n, s); }

void ELMxxSetColPfti(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.col_pfti, v, n, s); }

void ELMxxSetNlevbed(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.nlevbed, v, n, s); }

// =====================================================================
//  Column geometry (2D / 1D → naturalCol)
// =====================================================================

void ELMxxSetZ(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.z, v, sz, s); }

void ELMxxSetZi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.zi, v, sz, s); }

void ELMxxSetZP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.z_p1, v, sz, s); }

void ELMxxSetZiP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.zi_p1, v, sz, s); }

void ELMxxSetDzP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.dz_p1, v, sz, s); }

void ELMxxSetFracIceold(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.frac_iceold, v, sz, s); }

void ELMxxSetSweOld(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.swe_old, v, sz, s); }

void ELMxxSetImelt(ELMxxType elm, const int *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.imelt, v, sz, s); }

void ELMxxSetSnwRds(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.snw_rds, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.snw_rds, elm->numNaturalColumns);
}

// ── Snow-dimensioned state, (C, NLEVSNO) ─────────────────────────────
//
// These take ELM-ORDERED input -- slot NLEVSNO-1 soil-adjacent, the layout
// of both the restart file and the diagnostics binary -- and flip to the H7
// convention on the way in, exactly as ELMxxSetSnwRds does. They exist so a
// restart can seed the authoritative `_sno` state; without them only the
// NLEVTOT mirrors could be written, and the next kernel would overwrite them
// from the stale split arrays.

void ELMxxSetTSoisnoSno(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.t_soisno_sno, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.t_soisno_sno, elm->numNaturalColumns);
}

void ELMxxSetH2osoiLiqSno(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.h2osoi_liq_sno, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->numNaturalColumns);
}

void ELMxxSetH2osoiIceSno(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.h2osoi_ice_sno, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->numNaturalColumns);
}

void ELMxxSetDzSno(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.dz_sno, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.dz_sno, elm->numNaturalColumns);
}

// NOT flipped: qflx_snofrz_lyr is stored ELM-ordered, because SoilTemperature
// produces it and SnowAge_grain consumes it and both speak ELM ordering.
void ELMxxSetQflxSnofrzLyr(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.qflx_snofrz_lyr, v, sz, s); }

void ELMxxSetMssBcphi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_bcphi, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
}

void ELMxxSetMssBcpho(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_bcpho, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
}

void ELMxxSetMssOcphi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_ocphi, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
}

void ELMxxSetMssOcpho(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_ocpho, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
}

void ELMxxSetMssDst1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_dst1, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
}

void ELMxxSetMssDst2(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_dst2, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
}

void ELMxxSetMssDst3(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_dst3, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
}

void ELMxxSetMssDst4(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{
  ELMXX::SetView2D(elm->naturalCol.snowsoil.mss_dst4, v, sz, s);
  if (*s == ELMXX_SUCCESS)
    ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
}

void ELMxxSetDzSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.thermal.dz_soi, v, sz, s); }

void ELMxxSetDzH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.dz_h2osfc, v, n, s); }

// =====================================================================
//  Soil thermal properties (2D → naturalCol)
// =====================================================================

void ELMxxSetTkmg(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.tkmg, v, sz, s); }

void ELMxxSetTkdry(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.tkdry, v, sz, s); }

void ELMxxSetTksatu(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.tksatu, v, sz, s); }

void ELMxxSetCsol(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.csol, v, sz, s); }

// =====================================================================
//  Soil hydraulic properties
// =====================================================================

void ELMxxSetHksat(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.hksat, v, sz, s); }

void ELMxxSetWatsatSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.watsat_soi, v, sz, s); }

void ELMxxSetWtfact(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.wtfact, v, n, s); }

void ELMxxSetZwt(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.zwt, v, n, s); }

void ELMxxSetZwtPerched(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.zwt_perched, v, n, s); }

void ELMxxSetFrostTable(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.frost_table, v, n, s); }

void ELMxxSetH2osfcThresh(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.h2osfc_thresh, v, n, s); }

void ELMxxSetTopoSlope(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.topo_slope, v, n, s); }

void ELMxxSetFracH2osfcAct(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.frac_h2osfc_act, v, n, s); }

// =====================================================================
//  Surface boundary conditions
// =====================================================================

void ELMxxSetHsSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.hs_soil, v, n, s); }

void ELMxxSetHsTopSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.hs_top_snow, v, n, s); }

void ELMxxSetHsH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.hs_h2osfc, v, n, s); }

void ELMxxSetDhsdT(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.dhsdT, v, n, s); }

void ELMxxSetSabgLyrCol(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.sabg_lyr_col, v, sz, s); }

void ELMxxSetEflxBot(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.eflx_bot, v, n, s); }

void ELMxxSetH2osoiLiqSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.h2osoi_liq_soi, v, sz, s); }

void ELMxxSetZcSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.thermal.zc_soi, v, sz, s); }

void ELMxxSetZiSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.thermal.zi_soi, v, sz, s); }

void ELMxxSetH2osoiIceSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.snowsoil.h2osoi_ice_soi, v, sz, s); }

void ELMxxSetTSoisnoSoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.thermal.t_soisno_soi, v, sz, s); }

// =====================================================================
//  Urban thermal
// =====================================================================

void ELMxxSetTBuilding(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.t_building, v, n, s); }

void ELMxxSetThkUrban(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.thk_urban, v, sz, s); }

void ELMxxSetCvUrban(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.cv_urban, v, sz, s); }

// =====================================================================
//  SoilTemperature outputs (intermediate)
// =====================================================================

void ELMxxSetXmf(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.xmf, v, n, s); }

void ELMxxSetEflxBuildingHeat(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.eflx_building_heat, v, n, s); }

void ELMxxSetFact(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.fact, v, sz, s); }

void ELMxxSetTssbef(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.t_ssbef, v, sz, s); }

void ELMxxSetTSoisnoP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.t_soisno_p1, v, sz, s); }

void ELMxxSetH2osoiLiqP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.h2osoi_liq_p1, v, sz, s); }

void ELMxxSetH2osoiIceP1(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.h2osoi_ice_p1, v, sz, s); }

// =====================================================================
//  SoilFluxes column-level
// =====================================================================

void ELMxxSetXmfH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.xmf_h2osfc, v, n, s); }

void ELMxxSetCH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.c_h2osfc, v, n, s); }

void ELMxxSetEflxH2osfcToSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.eflx_h2osfc_to_snow, v, n, s); }

void ELMxxSetErrseiCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.errsoi_col, v, n, s); }

// =====================================================================
//  SurfaceRunoffInfiltration flux inputs
// =====================================================================

void ELMxxSetQflxTopSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.snowsoil.qflx_top_soil, v, n, s); }

void ELMxxSetQflxEvapGrndCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.snowsoil.qflx_evap_grnd_col, v, n, s); }

void ELMxxSetQflxFloodc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_floodc, v, n, s); }

void ELMxxSetQflxSnowH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_snow_h2osfc, v, n, s); }

void ELMxxSetQflxEvSoilCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_ev_soil_col, v, n, s); }

void ELMxxSetQflxEvH2osfcCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_ev_h2osfc_col, v, n, s); }

// =====================================================================
//  SurfaceRunoffInfiltration outputs (intermediate)
// =====================================================================

void ELMxxSetQflxSurf(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_surf, v, n, s); }

void ELMxxSetFsat(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.fsat, v, n, s); }

void ELMxxSetFcov(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.fcov, v, n, s); }

void ELMxxSetFracice(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.fracice, v, sz, s); }

void ELMxxSetIcefrac(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.icefrac, v, sz, s); }

void ELMxxSetEffPorosity(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.eff_porosity, v, sz, s); }

void ELMxxSetQflxInfl(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_infl, v, n, s); }

void ELMxxSetQflxH2osfcSurf(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_h2osfc_surf, v, n, s); }

void ELMxxSetQflxGrossInflSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_gross_infl_soil, v, n, s); }

void ELMxxSetQflxGrossEvapSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_gross_evap_soil, v, n, s); }

// =====================================================================
//  RootWaterUpdate
// =====================================================================

void ELMxxSetQflxTranVegCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_tran_veg_col, v, n, s); }

void ELMxxSetRootrCol(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.rootr_col, v, sz, s); }

void ELMxxSetQflxRootsoi(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.qflx_rootsoi, v, sz, s); }

// =====================================================================
//  HydrologyDrainage inputs
// =====================================================================

void ELMxxSetH2ocanCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.h2ocan_col, v, n, s); }

void ELMxxSetWa(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.wa, v, n, s); }

void ELMxxSetBegwb(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.begwb, v, n, s); }

void ELMxxSetTotalPlantStoredH2o(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.total_plant_stored_h2o, v, n, s); }

void ELMxxSetH2osoiLiqDepthIntg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.h2osoi_liq_depth_intg, v, n, s); }

void ELMxxSetH2osoiIceDepthIntg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.h2osoi_ice_depth_intg, v, n, s); }

void ELMxxSetQflxDrainIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_drain_in, v, n, s); }

void ELMxxSetQflxDrainPerchedIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_drain_perched_in, v, n, s); }

void ELMxxSetQflxSurfIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_surf_in, v, n, s); }

void ELMxxSetQflxH2osfcSurfIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_h2osfc_surf_in, v, n, s); }

void ELMxxSetQflxInflIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_infl_in, v, n, s); }

void ELMxxSetQflxRsubSatIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_rsub_sat_in, v, n, s); }

void ELMxxSetQflxLnd2ocnIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_lnd2ocn_in, v, n, s); }

void ELMxxSetQflxQrgwlIn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_qrgwl_in, v, n, s); }

void ELMxxSetQflxEvapTotCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_evap_tot_col, v, n, s); }

void ELMxxSetQflxSnwcpIceCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_snwcp_ice_col, v, n, s); }

void ELMxxSetQflxIrrig(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_irrig, v, n, s); }

void ELMxxSetFSurfCol(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.f_surf_col, v, n, s); }

void ELMxxSetH2osoiVol(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalCol.h2osoi_vol, v, sz, s); }

// =====================================================================
//  HydrologyDrainage outputs (intermediate)
// =====================================================================

void ELMxxSetEndwb(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.endwb, v, n, s); }

void ELMxxSetQflxDrain(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_drain, v, n, s); }

void ELMxxSetQflxDrainPerched(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_drain_perched, v, n, s); }

void ELMxxSetQflxRsubSat(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_rsub_sat, v, n, s); }

void ELMxxSetQflxLnd2ocn(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_lnd2ocn, v, n, s); }

void ELMxxSetQflxQrgwl(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_qrgwl, v, n, s); }

void ELMxxSetQflxRunoff(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_runoff, v, n, s); }

void ELMxxSetQflxRunoffU(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_runoff_u, v, n, s); }

void ELMxxSetQflxRunoffR(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_runoff_r, v, n, s); }

void ELMxxSetQflxSnwcpIceOut(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_snwcp_ice_out, v, n, s); }

void ELMxxSetQflxGlciceFrz(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_glcice_frz, v, n, s); }

void ELMxxSetQflxIrrDemand(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.qflx_irr_demand, v, n, s); }

// =====================================================================
//  Patch-level metadata (int 1D → naturalPatch)
// =====================================================================

void ELMxxSetPatchLandunit(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.patch_landunit, v, n, s); }

void ELMxxSetPatchActive(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.patch_active, v, n, s); }

void ELMxxSetIsOnSoilCol(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.is_on_soil_col, v, n, s); }

void ELMxxSetIsOnCropCol(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.is_on_crop_col, v, n, s); }

// =====================================================================
//  Patch-level SoilFluxes in/out and outputs
// =====================================================================

void ELMxxSetEflxWasteheat(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_wasteheat, v, n, s); }

void ELMxxSetSabgSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.sabg_soil, v, n, s); }

void ELMxxSetSabgSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.sabg_snow, v, n, s); }

void ELMxxSetSabg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.sabg, v, n, s); }

void ELMxxSetDlrad(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.dlrad, v, n, s); }

void ELMxxSetUlrad(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.ulrad, v, n, s); }

void ELMxxSetCgrnds(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.cgrnds, v, n, s); }

void ELMxxSetCgrndl(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.cgrndl, v, n, s); }

void ELMxxSetEflxShVeg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_sh_veg, v, n, s); }

void ELMxxSetQflxEvapVeg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_evap_veg, v, n, s); }

void ELMxxSetEflxHeatFromAc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_heat_from_ac, v, n, s); }

void ELMxxSetEflxTraffic(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_traffic, v, n, s); }

void ELMxxSetEflxShGrnd(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_sh_grnd, v, n, s); }

void ELMxxSetQflxEvapSoi(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_evap_soi, v, n, s); }

void ELMxxSetQflxEvapGrnd(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_evap_grnd, v, n, s); }

void ELMxxSetQflxSubSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_sub_snow, v, n, s); }

void ELMxxSetQflxDewSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_dew_snow, v, n, s); }

void ELMxxSetQflxDewGrnd(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_dew_grnd, v, n, s); }

void ELMxxSetQflxEvSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_ev_snow, v, n, s); }

void ELMxxSetQflxEvSoil(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_ev_soil, v, n, s); }

void ELMxxSetQflxEvH2osfc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_ev_h2osfc, v, n, s); }

void ELMxxSetEflxLwradOut(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_lwrad_out, v, n, s); }

void ELMxxSetEflxLwradNet(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_lwrad_net, v, n, s); }

void ELMxxSetEflxLwradNetU(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.eflx_lwrad_net_u, v, n, s); }

void ELMxxSetQflxSnwcpLiq(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_snwcp_liq, v, n, s); }

void ELMxxSetQflxSnwcpIce(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.qflx_snwcp_ice, v, n, s); }

void ELMxxSetCoszen(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.coszen, v, n, s); }

void ELMxxSetColLatRad(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.lat_rad, v, n, s); }

void ELMxxSetColLonRad(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.lon_rad, v, n, s); }

void ELMxxSetSoilColor(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalCol.soil_color, v, n, s); }

void ELMxxSetRhol(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.rhol, v, sz, s); }
void ELMxxSetRhos(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.rhos, v, sz, s); }
void ELMxxSetTaul(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.taul, v, sz, s); }
void ELMxxSetTaus(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.taus, v, sz, s); }
void ELMxxSetMonthlyLai(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.monthly_lai, v, sz, s); }

void ELMxxSetMonthlySai(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.monthly_sai, v, sz, s); }

void ELMxxSetMonthlyHtop(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.monthly_htop, v, sz, s); }

void ELMxxSetMonthlyHbot(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.monthly_hbot, v, sz, s); }

void ELMxxSetPhenActive(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.phen_active, v, n, s); }

void ELMxxSetLatRad(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.lat_rad, v, n, s); }
void ELMxxSetMaxDayl(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.max_dayl, v, n, s); }

void ELMxxSetXl(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.xl, v, n, s); }

void ELMxxSetRootfr(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.rootfr, v, sz, s); }

void ELMxxSetSmpsc(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.smpsc, v, n, s); }

void ELMxxSetSmpso(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->naturalPatch.smpso, v, n, s); }

void ELMxxSetRootStressTcStress(ELMxxType elm, double v, ELMxxErrorCode *s)
{ if (!elm || !s) { if (s) *s = ELMXX_ERR_INVALID_ARGUMENT; return; }
  elm->rootStressTcStress = v; *s = ELMXX_SUCCESS; }

void ELMxxSetRootrPatch(ELMxxType elm, const double *v, const int sz[2], ELMxxErrorCode *s)
{ ELMXX::SetView2D(elm->naturalPatch.rootr_patch, v, sz, s); }

// ── Shared-kernel metadata setters ─────────────────────────────────

void ELMxxInitSharedMetadata(ELMxxType elm,
    int numTopounits, int numGridcells,
    int numFilterNoLakeC, int numFilterNoLakeP,
    int numFilterHydrologyC, int numFilterUrbanC,
    double dtime, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->dtime = dtime;
    elm->EnsureSharedMetadata(numTopounits, numGridcells,
                              numFilterNoLakeC, numFilterNoLakeP,
                              numFilterHydrologyC, numFilterUrbanC);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxSetSharedUrbpoi(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s) {
  elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns, n);
  ELMXX::SetView1D(elm->shared.urbpoi, v, n, s);
}

void ELMxxSetSharedFilterNolakec(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.filter_nolakec, v, n, s); }

void ELMxxSetSharedFilterNolakep(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.filter_nolakep, v, n, s); }

void ELMxxSetSharedFilterHydrologyc(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.filter_hydrologyc, v, n, s); }

void ELMxxSetSharedFilterUrbanc(ELMxxType elm, const int *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.filter_urbanc, v, n, s); }

void ELMxxSetSharedFover(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.fover, v, n, s); }

void ELMxxSetSharedForcRain(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.forc_rain, v, n, s); }

void ELMxxSetSharedForcSnow(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.forc_snow, v, n, s); }

void ELMxxSetSharedQflxFloodg(ELMxxType elm, const double *v, int n, ELMxxErrorCode *s)
{ ELMXX::SetView1D(elm->shared.qflx_floodg, v, n, s); }
