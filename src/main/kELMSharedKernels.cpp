/// @file kELMSharedKernels.cpp
/// C API implementation for shared-kernel adapters (SoilTemperature, SoilFluxes,
/// SurfaceRunoffInfiltration, RootWaterUpdate, HydrologyDrainage).
///
/// Each kernel has: Init, Set*, Get*, Compute functions.
/// The kernel data structs are stored directly in _p_kELM and
/// allocated lazily by the Init functions.

#include "kELM.h"
#include "utils/DataTypes.h"
#include "main/ELMImpl.h"
#include "utils/GetViewHelpers.h"
#include "utils/SetViewHelpers.h"
#include "utils/Validation.h"

// Kernel implementations (legacy unified Compute functions)
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SoilHydrologyImpl.h"
#include "biogeophys/RootWaterUpdateImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"

// The public opaque handle points to the internal implementation struct.
// This forward-declaration matches the one in kELM.cpp.
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

extern "C" {

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SoilTemperature (ST)                                            ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitST(kELMType elm, int numCols, double dtime,
                  kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->soilTemp = KELM::SoilTemperatureData(numCols, dtime);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// --- ST setters (1D) ---
#define ST_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->soilTemp.FIELD, values, size, status); \
}
#define ST_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->soilTemp.FIELD, values, length, status); \
}
#define ST_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->soilTemp.FIELD, values, size, status); \
}

ST_SET1D_INT(kELMSetST_Snl,         snl)
ST_SET1D(kELMSetST_T_h2osfc,        t_h2osfc)
ST_SET1D(kELMSetST_H2osno,          h2osno)
ST_SET1D(kELMSetST_FracSnoEff,      frac_sno_eff)
ST_SET1D(kELMSetST_FracH2osfc,      frac_h2osfc)
ST_SET1D(kELMSetST_H2osfc,          h2osfc)
ST_SET1D(kELMSetST_DzH2osfc,        dz_h2osfc)
ST_SET1D_INT(kELMSetST_Nlevbed,     nlevbed)
ST_SET1D(kELMSetST_HsSoil,          hs_soil)
ST_SET1D(kELMSetST_HsTopSnow,       hs_top_snow)
ST_SET1D(kELMSetST_HsH2osfc,        hs_h2osfc)
ST_SET1D(kELMSetST_DhsdT,           dhsdT)
ST_SET1D(kELMSetST_EflxBot,         eflx_bot)
ST_SET1D_INT(kELMSetST_ColItype,    col_itype)
ST_SET1D_INT(kELMSetST_ColIsSoil,   col_is_soil)
ST_SET1D_INT(kELMSetST_ColIsCrop,   col_is_crop)
ST_SET1D_INT(kELMSetST_LunItype,    lun_itype)

// --- ST setters (2D) ---
ST_SET2D(kELMSetST_Dz,              dz)
ST_SET2D(kELMSetST_Z,               z)
ST_SET2D(kELMSetST_Zi,              zi)
ST_SET2D(kELMSetST_TSoisno,         t_soisno)
ST_SET2D(kELMSetST_H2osoiLiq,       h2osoi_liq)
ST_SET2D(kELMSetST_H2osoiIce,       h2osoi_ice)
ST_SET2D(kELMSetST_Watsat,          watsat)
ST_SET2D(kELMSetST_Tkmg,            tkmg)
ST_SET2D(kELMSetST_Tkdry,           tkdry)
ST_SET2D(kELMSetST_Tksatu,          tksatu)
ST_SET2D(kELMSetST_Csol,            csol)
ST_SET2D(kELMSetST_Sucsat,          sucsat)
ST_SET2D(kELMSetST_Bsw,             bsw)
ST_SET2D(kELMSetST_SabgLyr,         sabg_lyr)

// --- ST getters ---
ST_GET2D(kELMGetST_TSoisnoOut,       t_soisno_out)
ST_GET1D(kELMGetST_TH2osfcOut,      t_h2osfc_out)
ST_GET2D(kELMGetST_H2osoiLiqOut,    h2osoi_liq_out)
ST_GET2D(kELMGetST_H2osoiIceOut,    h2osoi_ice_out)
ST_GET1D(kELMGetST_Xmf,             xmf)
ST_GET1D(kELMGetST_TGrndOut,        t_grnd_out)
ST_GET1D(kELMGetST_EflxBuildingHeat, eflx_building_heat)
ST_GET2D(kELMGetST_FactOut,         fact_out)
ST_GET2D(kELMGetST_FnOut,           fn_out)

#undef ST_SET1D_INT
#undef ST_SET1D
#undef ST_SET2D
#undef ST_GET1D
#undef ST_GET2D

void kELMComputeSoilTemperature(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int nc = elm->soilTemp.numCols;
    auto &d = elm->soilTemp;
    Kokkos::parallel_for("SoilTemperatureNonUrban", nc,
        KOKKOS_LAMBDA(const int c) {
          KELM::SoilTemperatureNonUrban(c, d);
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SoilFluxes (SF)                                                 ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitSF(kELMType elm, int numCols, int numPatches,
                  int numLandunits, int numFilterC, int numFilterP,
                  double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, 0, numFilterC, numFilterP, 0);
    elm->soilFluxes = KELM::SoilFluxesData(numCols, numPatches,
                        numLandunits, numFilterC, numFilterP, dtime);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define SF_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->soilFluxes.FIELD, values, length, status); \
}
#define SF_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->soilFluxes.FIELD, values, length, status); \
}
#define SF_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->soilFluxes.FIELD, values, size, status); \
}
#define SF_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->soilFluxes.FIELD, values, length, status); \
}

// Column 1D setters
SF_SET1D_INT(kELMSetSF_Snl,                snl)
SF_SET1D_INT(kELMSetSF_ColItype,           col_itype)
SF_SET1D(kELMSetSF_FracSnoEff,             frac_sno_eff)
SF_SET1D(kELMSetSF_FracSno,                frac_sno)
SF_SET1D(kELMSetSF_FracH2osfc,             frac_h2osfc)
SF_SET1D(kELMSetSF_H2osfc,                 h2osfc)
SF_SET1D(kELMSetSF_TGrnd,                  t_grnd)
SF_SET1D(kELMSetSF_TH2osfc,                t_h2osfc)
SF_SET1D(kELMSetSF_TH2osfcBef,             t_h2osfc_bef)
SF_SET1D(kELMSetSF_Emg,                    emg)
SF_SET1D(kELMSetSF_Htvp,                   htvp)
SF_SET1D(kELMSetSF_Xmf,                    xmf)
SF_SET1D(kELMSetSF_XmfH2osfc,              xmf_h2osfc)
SF_SET1D(kELMSetSF_CH2osfc,                c_h2osfc)
SF_SET1D(kELMSetSF_EflxBuildingHeat,        eflx_building_heat)
SF_SET1D(kELMSetSF_EflxH2osfcToSnow,       eflx_h2osfc_to_snow)
SF_SET1D(kELMSetSF_ForcLwrad,               forc_lwrad)
SF_SET1D_INT(kELMSetSF_DoCapsnow,          do_capsnow)
SF_SET1D_INT(kELMSetSF_ColNpfts,           col_npfts)
SF_SET1D_INT(kELMSetSF_ColPfti,            col_pfti)

// Column 2D setters
SF_SET2D(kELMSetSF_H2osoiIce,              h2osoi_ice)
SF_SET2D(kELMSetSF_H2osoiLiq,              h2osoi_liq)
SF_SET2D(kELMSetSF_Tssbef,                 tssbef)
SF_SET2D(kELMSetSF_TSoisno,                t_soisno)
SF_SET2D(kELMSetSF_Fact,                   fact)

// Patch 1D setters
SF_SET1D_INT(kELMSetSF_PatchColumn,        patch_column)
SF_SET1D_INT(kELMSetSF_PatchLandunit,      patch_landunit)
SF_SET1D_INT(kELMSetSF_FracVegNosno,       frac_veg_nosno)
SF_SET1D_INT(kELMSetSF_PatchActive,        patch_active)
SF_SET1D_INT(kELMSetSF_IsOnSoilCol,        is_on_soil_col)
SF_SET1D_INT(kELMSetSF_IsOnCropCol,        is_on_crop_col)
SF_SET1D(kELMSetSF_Wtcol,                  wtcol)
SF_SET1D(kELMSetSF_SabgSoil,               sabg_soil)
SF_SET1D(kELMSetSF_SabgSnow,               sabg_snow)
SF_SET1D(kELMSetSF_Sabg,                   sabg)
SF_SET1D(kELMSetSF_Dlrad,                  dlrad)
SF_SET1D(kELMSetSF_Ulrad,                  ulrad)
SF_SET1D(kELMSetSF_Cgrnds,                 cgrnds)
SF_SET1D(kELMSetSF_Cgrndl,                 cgrndl)
SF_SET1D(kELMSetSF_EflxShVeg,              eflx_sh_veg)
SF_SET1D(kELMSetSF_QflxEvapVeg,            qflx_evap_veg)
SF_SET1D(kELMSetSF_QflxTranVeg,            qflx_tran_veg)
SF_SET1D(kELMSetSF_EflxWasteheat,          eflx_wasteheat)
SF_SET1D(kELMSetSF_EflxHeatFromAc,         eflx_heat_from_ac)
SF_SET1D(kELMSetSF_EflxTraffic,            eflx_traffic)

// Landunit, filter setters
SF_SET1D_INT(kELMSetSF_Urbpoi,             urbpoi)

void kELMSetSF_FilterNolakec(kELMType elm, const int *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->soilFluxes.filter_nolakec, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->shared.filter_nolakec, values, length, status);
}

void kELMSetSF_FilterNolakep(kELMType elm, const int *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->soilFluxes.filter_nolakep, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->shared.filter_nolakep, values, length, status);
}

// Patch in/out setters
SF_SET1D(kELMSetSF_EflxShGrnd,             eflx_sh_grnd)
SF_SET1D(kELMSetSF_QflxEvapSoi,            qflx_evap_soi)
SF_SET1D(kELMSetSF_QflxEvSnow,             qflx_ev_snow)
SF_SET1D(kELMSetSF_QflxEvSoil,             qflx_ev_soil)
SF_SET1D(kELMSetSF_QflxEvH2osfc,           qflx_ev_h2osfc)
SF_SET1D(kELMSetSF_EflxLwradOut,           eflx_lwrad_out)
SF_SET1D(kELMSetSF_EflxLwradNet,           eflx_lwrad_net)
SF_SET1D(kELMSetSF_EflxLwradNetU,          eflx_lwrad_net_u)
SF_SET1D(kELMSetSF_QflxSnwcpLiq,           qflx_snwcp_liq)
SF_SET1D(kELMSetSF_QflxSnwcpIce,           qflx_snwcp_ice)

// Patch output getters
SF_GET1D(kELMGetSF_EflxShTot,              eflx_sh_tot)
SF_GET1D(kELMGetSF_EflxShTotR,             eflx_sh_tot_r)
SF_GET1D(kELMGetSF_EflxShTotU,             eflx_sh_tot_u)
SF_GET1D(kELMGetSF_EflxLhTot,              eflx_lh_tot)
SF_GET1D(kELMGetSF_EflxLhTotR,             eflx_lh_tot_r)
SF_GET1D(kELMGetSF_EflxLhTotU,             eflx_lh_tot_u)
SF_GET1D(kELMGetSF_EflxLhVege,             eflx_lh_vege)
SF_GET1D(kELMGetSF_EflxLhVegt,             eflx_lh_vegt)
SF_GET1D(kELMGetSF_EflxLhGrnd,             eflx_lh_grnd)
SF_GET1D(kELMGetSF_EflxSoilGrnd,           eflx_soil_grnd)
SF_GET1D(kELMGetSF_EflxSoilGrndR,          eflx_soil_grnd_r)
SF_GET1D(kELMGetSF_EflxSoilGrndU,          eflx_soil_grnd_u)
SF_GET1D(kELMGetSF_EflxLwradNetR,          eflx_lwrad_net_r)
SF_GET1D(kELMGetSF_EflxLwradOutR,          eflx_lwrad_out_r)
SF_GET1D(kELMGetSF_EflxLwradOutU,          eflx_lwrad_out_u)
SF_GET1D(kELMGetSF_QflxEvapTot,            qflx_evap_tot)
SF_GET1D(kELMGetSF_QflxEvapCan,            qflx_evap_can)
SF_GET1D(kELMGetSF_QflxEvapGrnd,           qflx_evap_grnd)
SF_GET1D(kELMGetSF_QflxSubSnow,            qflx_sub_snow)
SF_GET1D(kELMGetSF_QflxDewSnow,            qflx_dew_snow)
SF_GET1D(kELMGetSF_QflxDewGrnd,            qflx_dew_grnd)
SF_GET1D(kELMGetSF_ErrseiPatch,            errsoi_patch)
SF_GET1D(kELMGetSF_ErrseiCol,              errsoi_col)

// Patch in/out getters (updated values)
SF_GET1D(kELMGetSF_EflxShGrnd,             eflx_sh_grnd)
SF_GET1D(kELMGetSF_QflxEvapSoi,            qflx_evap_soi)
SF_GET1D(kELMGetSF_QflxEvSnow,             qflx_ev_snow)
SF_GET1D(kELMGetSF_QflxEvSoil,             qflx_ev_soil)
SF_GET1D(kELMGetSF_QflxEvH2osfc,           qflx_ev_h2osfc)
SF_GET1D(kELMGetSF_EflxLwradOut,           eflx_lwrad_out)
SF_GET1D(kELMGetSF_EflxLwradNet,           eflx_lwrad_net)
SF_GET1D(kELMGetSF_EflxLwradNetU,          eflx_lwrad_net_u)
SF_GET1D(kELMGetSF_QflxSnwcpLiq,           qflx_snwcp_liq)
SF_GET1D(kELMGetSF_QflxSnwcpIce,           qflx_snwcp_ice)

#undef SF_SET1D_INT
#undef SF_SET1D
#undef SF_SET2D
#undef SF_GET1D

void kELMComputeSoilFluxes(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::SoilFluxes(elm->soilFluxes);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  SurfaceRunoffInfiltration (SRI)                                              ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitSRI(kELMType elm, int numCols, int numGridcells,
                   int numFilterHydro, int numFilterUrban,
                   double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, numGridcells, 0, 0, numFilterHydro);
    elm->surfRunInfil = KELM::SurfaceRunoffInfiltrationData(numCols, numGridcells,
                          numFilterHydro, numFilterUrban, dtime);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define SRI_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->surfRunInfil.FIELD, values, size, status); \
}
#define SRI_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->surfRunInfil.FIELD, values, length, status); \
}
#define SRI_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->surfRunInfil.FIELD, values, size, status); \
}

// Column metadata (int)
SRI_SET1D_INT(kELMSetSRI_Ctype,            ctype)
SRI_SET1D_INT(kELMSetSRI_ColGridcell,      col_gridcell)
SRI_SET1D_INT(kELMSetSRI_Snl,              snl)
SRI_SET1D_INT(kELMSetSRI_Nlevbed,          nlevbed)
SRI_SET1D_INT(kELMSetSRI_ColIsSoil,        col_is_soil)
SRI_SET1D_INT(kELMSetSRI_ColIsCrop,        col_is_crop)

// Column 2D
SRI_SET2D(kELMSetSRI_Dz,                   dz)
SRI_SET2D(kELMSetSRI_Watsat,               watsat)
SRI_SET2D(kELMSetSRI_Hksat,                hksat)
SRI_SET2D(kELMSetSRI_H2osoiLiq,            h2osoi_liq)
SRI_SET2D(kELMSetSRI_H2osoiIce,            h2osoi_ice)

// Column 1D state
SRI_SET1D(kELMSetSRI_Wtfact,               wtfact)
SRI_SET1D(kELMSetSRI_Zwt,                  zwt)
SRI_SET1D(kELMSetSRI_ZwtPerched,           zwt_perched)
SRI_SET1D(kELMSetSRI_FrostTable,           frost_table)
SRI_SET1D(kELMSetSRI_H2osfcThresh,         h2osfc_thresh)
SRI_SET1D(kELMSetSRI_TopoSlope,            topo_slope)
SRI_SET1D(kELMSetSRI_H2osfc,               h2osfc)
SRI_SET1D(kELMSetSRI_FracH2osfc,           frac_h2osfc)
SRI_SET1D(kELMSetSRI_FracH2osfcAct,        frac_h2osfc_act)
SRI_SET1D(kELMSetSRI_FracSnoEff,           frac_sno_eff)

// Flux inputs
SRI_SET1D(kELMSetSRI_QflxTopSoil,          qflx_top_soil)
SRI_SET1D(kELMSetSRI_QflxEvapGrnd,         qflx_evap_grnd)
SRI_SET1D(kELMSetSRI_QflxFloodc,           qflx_floodc)
SRI_SET1D(kELMSetSRI_QflxSnowH2osfc,       qflx_snow_h2osfc)
SRI_SET1D(kELMSetSRI_QflxEvSoil,           qflx_ev_soil)
SRI_SET1D(kELMSetSRI_QflxEvH2osfc,         qflx_ev_h2osfc)

// Gridcell, filter
void kELMSetSRI_Fover(kELMType elm, const double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->surfRunInfil.fover, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->cell.fover, values, length, status);
}

void kELMSetSRI_FilterHydrologyc(kELMType elm, const int *values, int length,
                                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->surfRunInfil.filter_hydrologyc, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->shared.filter_hydrologyc, values, length, status);
}

void kELMSetSRI_FilterUrbanc(kELMType elm, const int *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->surfRunInfil.filter_urbanc, values, length, status);
}

// Getters
SRI_GET1D(kELMGetSRI_QflxSurf,             qflx_surf)
SRI_GET1D(kELMGetSRI_Fsat,                 fsat)
SRI_GET1D(kELMGetSRI_Fcov,                 fcov)
SRI_GET2D(kELMGetSRI_Fracice,              fracice)
SRI_GET2D(kELMGetSRI_Icefrac,              icefrac)
SRI_GET2D(kELMGetSRI_EffPorosity,          eff_porosity)
SRI_GET1D(kELMGetSRI_QflxInfl,             qflx_infl)
SRI_GET1D(kELMGetSRI_QflxH2osfcSurf,       qflx_h2osfc_surf)
SRI_GET1D(kELMGetSRI_QflxGrossInflSoil,    qflx_gross_infl_soil)
SRI_GET1D(kELMGetSRI_QflxGrossEvapSoil,    qflx_gross_evap_soil)

#undef SRI_SET1D_INT
#undef SRI_SET1D
#undef SRI_SET2D
#undef SRI_GET1D
#undef SRI_GET2D

void kELMComputeSurfaceRunoffInfiltrationMixed(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::SurfaceRunoffInfiltrationMixed(elm->surfRunInfil);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  RootWaterUpdate (RWU)                                           ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitRWU(kELMType elm, int numCols, int numPatches,
                   int numFilterC, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || numFilterC <= 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(0, 0, 0, 0, numFilterC);
    elm->rootWaterUpdate = KELM::RootWaterUpdateData(numCols, numPatches, numFilterC);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define RWU_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->rootWaterUpdate.FIELD, values, length, status); \
}
#define RWU_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->rootWaterUpdate.FIELD, values, length, status); \
}
#define RWU_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->rootWaterUpdate.FIELD, values, size, status); \
}
#define RWU_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->rootWaterUpdate.FIELD, values, size, status); \
}

RWU_SET1D_INT(kELMSetRWU_Nlevbed,           nlevbed)
RWU_SET1D_INT(kELMSetRWU_Npfts,             npfts)
RWU_SET1D_INT(kELMSetRWU_Pfti,              pfti)
RWU_SET2D(kELMSetRWU_RootrPatch,            rootr_patch)
RWU_SET1D(kELMSetRWU_QflxTranVegPatch,      qflx_tran_veg_patch)
RWU_SET1D(kELMSetRWU_PatchWtcol,            patch_wtcol)
RWU_SET1D_INT(kELMSetRWU_PatchActive,       patch_active)
RWU_SET1D(kELMSetRWU_QflxTranVegCol,        qflx_tran_veg_col)
RWU_SET1D_INT(kELMSetRWU_FilterHydrologyc,  filter_hydrologyc)

RWU_GET2D(kELMGetRWU_RootrCol,              rootr_col)
RWU_GET2D(kELMGetRWU_QflxRootsoi,           qflx_rootsoi)

#undef RWU_SET1D_INT
#undef RWU_SET1D
#undef RWU_SET2D
#undef RWU_GET2D

void kELMComputeRootWaterUpdate(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::RootWaterUpdate(elm->rootWaterUpdate);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  HydrologyDrainage (HD)                                         ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitHD(kELMType elm, int numCols, int numTopounits,
                  int numGridcells, int numFilterC,
                  double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->EnsureSharedMetadata(numTopounits, numGridcells, numFilterC, 0, 0);
    elm->hydrologyDrainage = KELM::HydrologyDrainageData(
        numCols, numTopounits, numGridcells, numFilterC, dtime);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define HD_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->hydrologyDrainage.FIELD, values, size, status); \
}
#define HD_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->hydrologyDrainage.FIELD, values, length, status); \
}
#define HD_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->hydrologyDrainage.FIELD, values, size, status); \
}

// Column metadata (int)
HD_SET1D_INT(kELMSetHD_Ctype,               ctype)
HD_SET1D_INT(kELMSetHD_LunItype,            lun_itype)
HD_SET1D_INT(kELMSetHD_LunUrbpoi,           lun_urbpoi)
HD_SET1D_INT(kELMSetHD_ColIsSoil,           col_is_soil)
HD_SET1D_INT(kELMSetHD_ColIsCrop,           col_is_crop)
HD_SET1D_INT(kELMSetHD_ColActive,           col_active)
HD_SET1D_INT(kELMSetHD_ColTopounit,         col_topounit)
HD_SET1D_INT(kELMSetHD_ColGridcell,         col_gridcell)

// Column state (double)
HD_SET1D(kELMSetHD_H2ocan,                 h2ocan)
HD_SET1D(kELMSetHD_H2osno,                 h2osno)
HD_SET1D(kELMSetHD_H2osfc,                 h2osfc)
HD_SET1D(kELMSetHD_Wa,                     wa)
HD_SET1D(kELMSetHD_Begwb,                  begwb)
HD_SET1D(kELMSetHD_TotalPlantStoredH2o,    total_plant_stored_h2o)
HD_SET1D(kELMSetHD_H2osoiLiqDepthIntg,   h2osoi_liq_depth_intg)
HD_SET1D(kELMSetHD_H2osoiIceDepthIntg,   h2osoi_ice_depth_intg)

// Column 2D
HD_SET2D(kELMSetHD_Dz,                     dz)
HD_SET2D(kELMSetHD_H2osoiLiq,              h2osoi_liq)
HD_SET2D(kELMSetHD_H2osoiIce,              h2osoi_ice)

// Flux inputs
HD_SET1D(kELMSetHD_QflxDrain,            qflx_drain)
HD_SET1D(kELMSetHD_QflxDrainPerched,     qflx_drain_perched)
HD_SET1D(kELMSetHD_QflxSurf,             qflx_surf)
HD_SET1D(kELMSetHD_QflxH2osfcSurf,       qflx_h2osfc_surf)
HD_SET1D(kELMSetHD_QflxInfl,             qflx_infl)
HD_SET1D(kELMSetHD_QflxRsubSat,          qflx_rsub_sat)
HD_SET1D(kELMSetHD_QflxLnd2ocn,          qflx_lnd2ocn)
HD_SET1D(kELMSetHD_QflxQrgwl,            qflx_qrgwl)
HD_SET1D(kELMSetHD_QflxEvapTot,            qflx_evap_tot)
HD_SET1D(kELMSetHD_QflxSnwcpIce,         qflx_snwcp_ice)
HD_SET1D(kELMSetHD_QflxIrrig,              qflx_irrig)
HD_SET1D(kELMSetHD_FSurfCol,               f_surf_col)

// Topounit, gridcell, filter
void kELMSetHD_ForcRain(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->hydrologyDrainage.forc_rain, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->cell.forc_rain, values, length, status);
}

void kELMSetHD_ForcSnow(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->hydrologyDrainage.forc_snow, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->cell.forc_snow, values, length, status);
}

void kELMSetHD_QflxFloodg(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->hydrologyDrainage.qflx_floodg, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->cell.qflx_floodg, values, length, status);
}

void kELMSetHD_FilterNolakec(kELMType elm, const int *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->hydrologyDrainage.filter_nolakec, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->shared.filter_nolakec, values, length, status);
}

// Getters
HD_GET2D(kELMGetHD_H2osoiVol,              h2osoi_vol)
HD_GET1D(kELMGetHD_Endwb,                  endwb)
HD_GET1D(kELMGetHD_H2osoiLiqDepthIntg,     h2osoi_liq_depth_intg)
HD_GET1D(kELMGetHD_H2osoiIceDepthIntg,     h2osoi_ice_depth_intg)
HD_GET1D(kELMGetHD_QflxDrain,              qflx_drain)
HD_GET1D(kELMGetHD_QflxDrainPerched,       qflx_drain_perched)
HD_GET1D(kELMGetHD_QflxSurf,               qflx_surf)
HD_GET1D(kELMGetHD_QflxH2osfcSurf,         qflx_h2osfc_surf)
HD_GET1D(kELMGetHD_QflxInfl,               qflx_infl)
HD_GET1D(kELMGetHD_QflxRsubSat,            qflx_rsub_sat)
HD_GET1D(kELMGetHD_QflxLnd2ocn,            qflx_lnd2ocn)
HD_GET1D(kELMGetHD_QflxQrgwl,              qflx_qrgwl)
HD_GET1D(kELMGetHD_QflxRunoff,             qflx_runoff)
HD_GET1D(kELMGetHD_QflxRunoffU,            qflx_runoff_u)
HD_GET1D(kELMGetHD_QflxRunoffR,            qflx_runoff_r)
HD_GET1D(kELMGetHD_QflxSnwcpIce,           qflx_snwcp_ice)
HD_GET1D(kELMGetHD_QflxGlciceFrz,          qflx_glcice_frz)
HD_GET1D(kELMGetHD_QflxIrrDemand,          qflx_irr_demand)

#undef HD_SET1D_INT
#undef HD_SET1D
#undef HD_SET2D
#undef HD_GET1D
#undef HD_GET2D

void kELMComputeHydrologyDrainage(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::HydrologyDrainageCommon(elm->hydrologyDrainage);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeFluxes (LF)                                                ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitLF(kELMType elm, int numCols, int numPatches,
                  int numTopounits, int numGridcells,
                  kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeFluxes = KELM::LakeData(numCols, numPatches, numTopounits, numGridcells);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define LF_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}
#define LF_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}
#define LF_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->lakeFluxes.FIELD, values, size, status); \
}
#define LF_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->lakeFluxes.FIELD, values, length, status); \
}

// Mapping
LF_SET1D_INT(kELMSetLF_PatchColumn,     patchColumn)
LF_SET1D_INT(kELMSetLF_PatchTopounit,   patchTopounit)
LF_SET1D_INT(kELMSetLF_ColGridcell,     colGridcell)

// Column 1D
LF_SET1D_INT(kELMSetLF_Snl,             snl)
LF_SET1D(kELMSetLF_TGrndIn,             t_grnd_in)
LF_SET1D(kELMSetLF_Lakedepth,           lakedepth)
LF_SET1D(kELMSetLF_Lakefetch,           lakefetch)
LF_SET1D(kELMSetLF_Savedtke1,           savedtke1)
LF_SET1D(kELMSetLF_UstLakeIn,           ust_lake_in)
LF_SET1D(kELMSetLF_Z0mgColIn,           z0mg_col_in)

// Column 2D
LF_SET2D(kELMSetLF_Dz,                  dz)
LF_SET2D(kELMSetLF_DzLake,              dz_lake)
LF_SET2D(kELMSetLF_TLake,               t_lake)
LF_SET2D(kELMSetLF_TSoisno,             t_soisno)
LF_SET2D(kELMSetLF_H2osoiLiq,           h2osoi_liq)
LF_SET2D(kELMSetLF_H2osoiIce,           h2osoi_ice)

// Patch 1D
LF_SET1D(kELMSetLF_Sabg,                sabg)
LF_SET1D(kELMSetLF_ForcHgtUPatch,       forc_hgt_u_patch)
LF_SET1D(kELMSetLF_ForcHgtTPatch,       forc_hgt_t_patch)
LF_SET1D(kELMSetLF_ForcHgtQPatch,       forc_hgt_q_patch)
LF_SET1D(kELMSetLF_FsdsNirD,            fsds_nir_d)
LF_SET1D(kELMSetLF_FsdsNirI,            fsds_nir_i)
LF_SET1D(kELMSetLF_FsrNirD,             fsr_nir_d)
LF_SET1D(kELMSetLF_FsrNirI,             fsr_nir_i)

// Patch 2D
LF_SET2D(kELMSetLF_SabgLyr,             sabg_lyr)

// Topounit forcing
LF_SET1D(kELMSetLF_ForcT,               forc_t)
LF_SET1D(kELMSetLF_ForcTh,              forc_th)
LF_SET1D(kELMSetLF_ForcQ,               forc_q)
LF_SET1D(kELMSetLF_ForcPbot,            forc_pbot)
LF_SET1D(kELMSetLF_ForcRho,             forc_rho)
LF_SET1D(kELMSetLF_ForcU,               forc_u)
LF_SET1D(kELMSetLF_ForcV,               forc_v)
LF_SET1D(kELMSetLF_ForcLwrad,           forc_lwrad)
LF_SET1D(kELMSetLF_ForcRain,            forc_rain)
LF_SET1D(kELMSetLF_ForcSnow,            forc_snow)

// Gridcell
LF_SET1D(kELMSetLF_Lat,                 lat)

// Column outputs
LF_GET1D(kELMGetLF_TGrndOut,            t_grnd_out)
LF_GET1D(kELMGetLF_Z0mgColOut,          z0mg_col_out)
LF_GET1D(kELMGetLF_Z0hgCol,             z0hg_col)
LF_GET1D(kELMGetLF_Z0qgCol,             z0qg_col)
LF_GET1D(kELMGetLF_UstLakeOut,          ust_lake_out)
LF_GET1D(kELMGetLF_Betaprime,           betaprime)
LF_GET1D(kELMGetLF_Ks,                  ks)
LF_GET1D(kELMGetLF_Ws,                  ws)
LF_GET1D(kELMGetLF_LakeRaw,             lake_raw)

// Patch outputs
LF_GET1D(kELMGetLF_EflxShGrnd,          eflx_sh_grnd)
LF_GET1D(kELMGetLF_EflxShTot,           eflx_sh_tot)
LF_GET1D(kELMGetLF_EflxLhGrnd,          eflx_lh_grnd)
LF_GET1D(kELMGetLF_EflxLhTot,           eflx_lh_tot)
LF_GET1D(kELMGetLF_EflxLwradOut,        eflx_lwrad_out)
LF_GET1D(kELMGetLF_EflxLwradNet,        eflx_lwrad_net)
LF_GET1D(kELMGetLF_EflxGnet,            eflx_gnet)
LF_GET1D(kELMGetLF_EflxSoilGrnd,        eflx_soil_grnd)
LF_GET1D(kELMGetLF_Taux,                taux)
LF_GET1D(kELMGetLF_Tauy,                tauy)
LF_GET1D(kELMGetLF_QflxEvapSoi,         qflx_evap_soi)
LF_GET1D(kELMGetLF_QflxEvapTot,         qflx_evap_tot)
LF_GET1D(kELMGetLF_QflxPrecGrnd,        qflx_prec_grnd)
LF_GET1D(kELMGetLF_Ram1,                ram1)
LF_GET1D(kELMGetLF_Ram1Lake,            ram1_lake)
LF_GET1D(kELMGetLF_TRef2m,              t_ref2m)
LF_GET1D(kELMGetLF_QRef2m,              q_ref2m)
LF_GET1D(kELMGetLF_RhRef2m,             rh_ref2m)
LF_GET1D(kELMGetLF_TVeg,                t_veg)
LF_GET1D(kELMGetLF_SabgChk,             sabg_chk)

#undef LF_SET1D_INT
#undef LF_SET1D
#undef LF_SET2D
#undef LF_GET1D

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeTemperature (LT)                                           ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitLT(kELMType elm, int numCols, int numPatches,
                  double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeTemperature = KELM::LakeTemperatureData(numCols, numPatches);
    elm->lakeTemperature.dtime = dtime;
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define LT_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->lakeTemperature.FIELD, values, size, status); \
}
#define LT_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->lakeTemperature.FIELD, values, length, status); \
}
#define LT_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->lakeTemperature.FIELD, values, size, status); \
}

// Mapping
LT_SET1D_INT(kELMSetLT_PatchColumn,     patchColumn)

// Column 1D
LT_SET1D_INT(kELMSetLT_Snl,             snl)
LT_SET1D(kELMSetLT_Lakedepth,           lakedepth)
LT_SET1D(kELMSetLT_Etal,                etal)
LT_SET1D(kELMSetLT_Ks,                  ks)
LT_SET1D(kELMSetLT_Ws,                  ws)
LT_SET1D(kELMSetLT_LakeRaw,             lake_raw)
LT_SET1D(kELMSetLT_TGrnd,               t_grnd)
LT_SET1D(kELMSetLT_H2osnoIn,            h2osno_in)
LT_SET1D(kELMSetLT_SnowDepthIn,         snow_depth_in)

// Column 2D
LT_SET2D(kELMSetLT_DzLake,              dz_lake)
LT_SET2D(kELMSetLT_ZLake,               z_lake)
LT_SET2D(kELMSetLT_Dz,                  dz)
LT_SET2D(kELMSetLT_Z,                   z)
LT_SET2D(kELMSetLT_Zi,                  zi)
LT_SET2D(kELMSetLT_TLakeIn,             t_lake_in)
LT_SET2D(kELMSetLT_TSoisnoIn,           t_soisno_in)
LT_SET2D(kELMSetLT_LakeIcefracIn,       lake_icefrac_in)
LT_SET2D(kELMSetLT_H2osoiLiqIn,         h2osoi_liq_in)
LT_SET2D(kELMSetLT_H2osoiIceIn,         h2osoi_ice_in)
LT_SET2D(kELMSetLT_Watsat,              watsat)
LT_SET2D(kELMSetLT_Tksatu,              tksatu)
LT_SET2D(kELMSetLT_Tkmg,                tkmg)
LT_SET2D(kELMSetLT_Tkdry,               tkdry)
LT_SET2D(kELMSetLT_Csol,                csol)

// Patch 1D
LT_SET1D(kELMSetLT_Sabg,                sabg)
LT_SET1D(kELMSetLT_FsdsNirD,            fsds_nir_d)
LT_SET1D(kELMSetLT_FsdsNirI,            fsds_nir_i)
LT_SET1D(kELMSetLT_FsrNirD,             fsr_nir_d)
LT_SET1D(kELMSetLT_FsrNirI,             fsr_nir_i)
LT_SET1D(kELMSetLT_EflxGnetIn,          eflx_gnet_in)
LT_SET1D(kELMSetLT_EflxShTotIn,         eflx_sh_tot_in)
LT_SET1D(kELMSetLT_EflxShGrndIn,        eflx_sh_grnd_in)
LT_SET1D(kELMSetLT_EflxSoilGrndIn,      eflx_soil_grnd_in)

// Patch 2D
LT_SET2D(kELMSetLT_SabgLyr,             sabg_lyr)

// Column 1D outputs
LT_GET1D(kELMGetLT_LakeIcethick,        lake_icethick)
LT_GET1D(kELMGetLT_Savedtke1,           savedtke1)
LT_GET1D(kELMGetLT_Betaprime,           betaprime)
LT_GET1D(kELMGetLT_Lakeresist,          lakeresist)
LT_GET1D(kELMGetLT_HcSoi,               hc_soi)
LT_GET1D(kELMGetLT_HcSoisno,            hc_soisno)
LT_GET1D(kELMGetLT_Errsoi,              errsoi)
LT_GET1D(kELMGetLT_H2osnoOut,           h2osno_out)
LT_GET1D(kELMGetLT_SnowDepthOut,        snow_depth_out)
LT_GET1D(kELMGetLT_QflxSnofrzCol,       qflx_snofrz_col)
LT_GET1D(kELMGetLT_QflxSnomelt,         qflx_snomelt)
LT_GET1D(kELMGetLT_QflxSnowMelt,        qflx_snow_melt)
LT_GET1D(kELMGetLT_EflxSnomelt,         eflx_snomelt)

// Column 2D outputs
LT_GET2D(kELMGetLT_TLakeOut,            t_lake_out)
LT_GET2D(kELMGetLT_TSoisnoOut,          t_soisno_out)
LT_GET2D(kELMGetLT_LakeIcefracOut,      lake_icefrac_out)
LT_GET2D(kELMGetLT_H2osoiLiqOut,        h2osoi_liq_out)
LT_GET2D(kELMGetLT_H2osoiIceOut,        h2osoi_ice_out)
LT_GET2D(kELMGetLT_FracIceold,          frac_iceold)

// Patch outputs
LT_GET1D(kELMGetLT_EflxShTotOut,        eflx_sh_tot_out)
LT_GET1D(kELMGetLT_EflxShGrndOut,       eflx_sh_grnd_out)
LT_GET1D(kELMGetLT_EflxSoilGrndOut,     eflx_soil_grnd_out)
LT_GET1D(kELMGetLT_EflxGnetOut,         eflx_gnet_out)

#undef LT_SET1D_INT
#undef LT_SET1D
#undef LT_SET2D
#undef LT_GET1D
#undef LT_GET2D

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  LakeHydrology (LH)                                             ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

void kELMInitLH(kELMType elm, int numCols, int numPatches,
                  int numTopounits, int numGridcells,
                  double dtime, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numCols <= 0 || numPatches <= 0 || dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->lakeHydrology = KELM::LakeHydrologyData(numCols, numPatches,
                           numTopounits, numGridcells);
    elm->lakeHydrology.dtime = dtime;
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

#define LH_SET1D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_SET1D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::SetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_SET2D(FUNC, FIELD) \
void FUNC(kELMType elm, const double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}
#define LH_SET2D_INT(FUNC, FIELD) \
void FUNC(kELMType elm, const int *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::SetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}
#define LH_GET1D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, int length, kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithData(elm, values, status)) return; \
  KELM::GetView1D(elm->lakeHydrology.FIELD, values, length, status); \
}
#define LH_GET2D(FUNC, FIELD) \
void FUNC(kELMType elm, double *values, const int size[2], kELMErrorCode *status) { \
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return; \
  KELM::GetView2D(elm->lakeHydrology.FIELD, values, size, status); \
}

// Mapping
LH_SET1D_INT(kELMSetLH_PatchColumn,         patchColumn)
LH_SET1D_INT(kELMSetLH_PatchTopounit,       patchTopounit)
LH_SET1D_INT(kELMSetLH_ColTopounit,         colTopounit)
LH_SET1D_INT(kELMSetLH_ColGridcell,         colGridcell)

// Topounit forcing
LH_SET1D(kELMSetLH_ForcRain,                forc_rain)
LH_SET1D(kELMSetLH_ForcSnow,                forc_snow)
LH_SET1D(kELMSetLH_ForcT,                   forc_t)

// Gridcell
LH_SET1D(kELMSetLH_QflxFloodg,              qflx_floodg)

// Column 1D int
LH_SET1D_INT(kELMSetLH_Snl,                 snl)
LH_SET1D_INT(kELMSetLH_DoCapsnow,           do_capsnow)

// Column 1D double
LH_SET1D(kELMSetLH_H2osno,                  h2osno)
LH_SET1D(kELMSetLH_SnowDepth,               snow_depth)
LH_SET1D(kELMSetLH_TGrnd,                   t_grnd)
LH_SET1D(kELMSetLH_Begwb,                   begwb)
LH_SET1D(kELMSetLH_H2osoiLiqDepthIntg,      h2osoi_liq_depth_intg)
LH_SET1D(kELMSetLH_H2osoiIceDepthIntg,      h2osoi_ice_depth_intg)
LH_SET1D(kELMSetLH_QflxSnomelt,             qflx_snomelt)
LH_SET1D(kELMSetLH_QflxSnowMelt,            qflx_snow_melt)
LH_SET1D(kELMSetLH_EflxSnomelt,             eflx_snomelt)

// Column 2D double
LH_SET2D(kELMSetLH_Dz,                      dz)
LH_SET2D(kELMSetLH_Z,                       z)
LH_SET2D(kELMSetLH_Zi,                      zi)
LH_SET2D(kELMSetLH_H2osoiLiq,               h2osoi_liq)
LH_SET2D(kELMSetLH_H2osoiIce,               h2osoi_ice)
LH_SET2D(kELMSetLH_TSoisno,                 t_soisno)
LH_SET2D(kELMSetLH_FracIceold,              frac_iceold)
LH_SET2D(kELMSetLH_SnwRds,                  snw_rds)
LH_SET2D(kELMSetLH_Watsat,                  watsat)
LH_SET2D(kELMSetLH_DzLake,                  dz_lake)
LH_SET2D(kELMSetLH_TLake,                   t_lake)
LH_SET2D(kELMSetLH_LakeIcefrac,             lake_icefrac)

// Column 2D int
LH_SET2D_INT(kELMSetLH_Imelt,               imelt)

// Patch 1D
LH_SET1D(kELMSetLH_QflxEvapSoi,             qflx_evap_soi)
LH_SET1D(kELMSetLH_QflxEvapTot,             qflx_evap_tot)
LH_SET1D(kELMSetLH_EflxShTot,               eflx_sh_tot)
LH_SET1D(kELMSetLH_EflxShGrnd,              eflx_sh_grnd)
LH_SET1D(kELMSetLH_EflxSoilGrnd,            eflx_soil_grnd)
LH_SET1D(kELMSetLH_EflxGnet,                eflx_gnet)

// Column 1D outputs
LH_GET1D(kELMGetLH_Endwb,                   endwb)
LH_GET1D(kELMGetLH_QflxQrgwl,               qflx_qrgwl)
LH_GET1D(kELMGetLH_QflxRunoff,              qflx_runoff)
LH_GET1D(kELMGetLH_QflxSurf,                qflx_surf)
LH_GET1D(kELMGetLH_QflxDrain,               qflx_drain)
LH_GET1D(kELMGetLH_QflxTopSoil,             qflx_top_soil)
LH_GET1D(kELMGetLH_QflxSlTopSoil,           qflx_sl_top_soil)
LH_GET1D(kELMGetLH_QflxFloodc,              qflx_floodc)
LH_GET1D(kELMGetLH_QflxInfl,                qflx_infl)
LH_GET1D(kELMGetLH_Snowice,                 snowice)
LH_GET1D(kELMGetLH_Snowliq,                 snowliq)
LH_GET1D(kELMGetLH_H2osnoTop,               h2osno_top)
LH_GET1D(kELMGetLH_FracSnoEff,              frac_sno_eff)
LH_GET1D(kELMGetLH_SnotTop,                 snot_top)
LH_GET1D(kELMGetLH_DTdzTop,                 dTdz_top)
LH_GET1D(kELMGetLH_SnwRdsTop,               snw_rds_top)
LH_GET1D(kELMGetLH_SnoLiqTop,               sno_liq_top)

// Column 2D output
LH_GET2D(kELMGetLH_H2osoiVol,               h2osoi_vol)

// Patch outputs
LH_GET1D(kELMGetLH_QflxPrecGrnd,            qflx_prec_grnd)
LH_GET1D(kELMGetLH_QflxSnowGrndPatch,       qflx_snow_grnd_patch)
LH_GET1D(kELMGetLH_QflxRainGrnd,            qflx_rain_grnd)
LH_GET1D(kELMGetLH_QflxEvapGrnd,            qflx_evap_grnd)
LH_GET1D(kELMGetLH_QflxSubSnow,             qflx_sub_snow)
LH_GET1D(kELMGetLH_QflxDewSnow,             qflx_dew_snow)
LH_GET1D(kELMGetLH_QflxDewGrnd,             qflx_dew_grnd)
LH_GET1D(kELMGetLH_QflxSnwcpIce,            qflx_snwcp_ice)
LH_GET1D(kELMGetLH_QflxSnwcpLiq,            qflx_snwcp_liq)
LH_GET1D(kELMGetLH_EflxGrndLake,            eflx_grnd_lake)

#undef LH_SET1D_INT
#undef LH_SET1D
#undef LH_SET2D
#undef LH_SET2D_INT
#undef LH_GET1D
#undef LH_GET2D

} // extern "C"
