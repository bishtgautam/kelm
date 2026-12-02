#ifndef KELM_DUST_DATA_H
#define KELM_DUST_DATA_H

/// @file DUSTData.h
/// Dust emission and turbulent dry deposition state (ELM DUSTMod).
///
/// kELM-only layout: every view here is a per-step diagnostic that ELM
/// never restarts (dust_type has no restart fields), so these containers
/// live outside data_types/ and the restart registry generator does not see
/// them -- like FrictionVelocityDiagData. ELM keeps flx_mss_vrt_dst and
/// vlc_trb as (patch, ndst) arrays with 1-D copies for history; kELM keeps
/// only the 1-D per-bin views, which history and the coupler export read.

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

constexpr int NDST        = 4;   // ELM: elm_varpar ndst — dust size bins
constexpr int DST_SRC_NBR = 3;   // ELM: elm_varpar dst_src_nbr — source size distributions
constexpr int SZ_NBR      = 200; // ELM: elm_varpar sz_nbr — sub-bins of a transport bin

/// DUSTMod's module variables, set once by InitDustVars and the scheme the
/// driver chose. A plain struct, captured by value in the kernels.
struct DustConstants {
  double ovr_src_snk_mss[DST_SRC_NBR][NDST] = {}; // ELM: DUSTMod ovr_src_snk_mss — source/sink overlap mass fractions
  double dmt_vwr[NDST] = {};  // ELM: DUSTMod dmt_vwr — mass-weighted mean diameter [m]
  double stk_crc[NDST] = {};  // ELM: DUSTMod stk_crc — correction to Stokes settling velocity [-]
  double tmp1 = 0.0;          // ELM: DUSTMod tmp1 — saltation factor
  double dns_aer = 0.0;       // ELM: DUSTMod dns_aer — aerosol density [kg/m3]
  int dust_emis_scheme = 1;   // ELM: shr_dust_mod dust_emis_scheme — 1 Zender, 2 Kok et al. (2014)
};

/// Natural-surface dust state: DustEmission's outputs on every natural
/// patch, DustDryDep's, and the two clay statics on the natural column.
struct DustNaturalData {
  DECLARE_DEVICE_VIEW(1DReal, lnd_frc_mbl)          // ELM: dust_vars%lnd_frc_mbl_patch — land fraction for dust mobilization [-]
  DECLARE_DEVICE_VIEW(1DReal, flx_mss_vrt_dst1)     // ELM: dust_vars%flx_mss_vrt_dst_patch(:,1) — surface dust emission, bin 1 [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, flx_mss_vrt_dst2)     // ELM: dust_vars%flx_mss_vrt_dst_patch(:,2)
  DECLARE_DEVICE_VIEW(1DReal, flx_mss_vrt_dst3)     // ELM: dust_vars%flx_mss_vrt_dst_patch(:,3)
  DECLARE_DEVICE_VIEW(1DReal, flx_mss_vrt_dst4)     // ELM: dust_vars%flx_mss_vrt_dst_patch(:,4)
  DECLARE_DEVICE_VIEW(1DReal, flx_mss_vrt_dst_tot)  // ELM: dust_vars%flx_mss_vrt_dst_tot_patch — total dust emission [kg/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb1)             // ELM: dust_vars%vlc_trb_1_patch — turbulent deposition velocity, bin 1 [m/s]
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb2)             // ELM: dust_vars%vlc_trb_2_patch
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb3)             // ELM: dust_vars%vlc_trb_3_patch
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb4)             // ELM: dust_vars%vlc_trb_4_patch
  DECLARE_DEVICE_VIEW(1DReal, gwc_thr)              // ELM: soilstate_vars%gwc_thr_col — threshold gravimetric soil moisture [kg/kg] (column)
  DECLARE_DEVICE_VIEW(1DReal, mss_frc_cly_vld)      // ELM: soilstate_vars%mss_frc_cly_vld_col — clay mass fraction, capped at 0.20 [-] (column)

  DustNaturalData() = default;
  DustNaturalData(int nPatches, int nCols) {
    ALLOCATE_DEVICE_VIEW(lnd_frc_mbl, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(flx_mss_vrt_dst1, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(flx_mss_vrt_dst2, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(flx_mss_vrt_dst3, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(flx_mss_vrt_dst4, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(flx_mss_vrt_dst_tot, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(vlc_trb1, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(vlc_trb2, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(vlc_trb3, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(vlc_trb4, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(gwc_thr, Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(mss_frc_cly_vld, Array1DReal, nCols)
  }
};

/// DustDryDep's outputs on a surface other than natural (glacier, lake: one
/// patch per column; urban: one value per landunit, the same on its five
/// patches, since ELM's fv and ram1 are landunit values there).
struct DustDryDepData {
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb1)  // ELM: dust_vars%vlc_trb_1_patch — turbulent deposition velocity, bin 1 [m/s]
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb2)  // ELM: dust_vars%vlc_trb_2_patch
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb3)  // ELM: dust_vars%vlc_trb_3_patch
  DECLARE_DEVICE_VIEW(1DReal, vlc_trb4)  // ELM: dust_vars%vlc_trb_4_patch

  DustDryDepData() = default;
  explicit DustDryDepData(int n) {
    ALLOCATE_DEVICE_VIEW(vlc_trb1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(vlc_trb2, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(vlc_trb3, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(vlc_trb4, Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_DUST_DATA_H
