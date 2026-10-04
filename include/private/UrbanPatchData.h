#ifndef ELMXX_URBAN_PATCH_DATA_H
#define ELMXX_URBAN_PATCH_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// Persistent per-patch state for urban patches participating in shared
/// natural/urban kernels.
///
/// This starts with the SoilFluxes-style patch state needed by a common
/// natural/urban patch interface. Additional fields can be added as more shared
/// kernels move onto persistent surface-specific storage.
struct UrbanPatchData {
  int numPatches = 0;
  int numLandunits = 0;

  DECLARE_DEVICE_VIEW(1DI4, patch_column) // ELM: veg_pp%column
  DECLARE_DEVICE_VIEW(1DI4, patch_landunit) // ELM: veg_pp%landunit
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno) // ELM: canopystate_vars%frac_veg_nosno_patch
  DECLARE_DEVICE_VIEW(1DI4, patch_active) // ELM: veg_pp%active
  DECLARE_DEVICE_VIEW(1DI4, is_on_soil_col) // ELM: veg_pp%is_on_soil_col
  DECLARE_DEVICE_VIEW(1DI4, is_on_crop_col) // ELM: veg_pp%is_on_crop_col
  DECLARE_DEVICE_VIEW(1DI4, urbpoi) // ELM: lun_pp%urbpoi

  DECLARE_DEVICE_VIEW(1DR8, wtcol) // ELM: veg_pp%wtcol
  DECLARE_DEVICE_VIEW(1DR8, sabg_soil) // ELM: solarabs_vars%sabg_soil_patch
  DECLARE_DEVICE_VIEW(1DR8, sabg_snow) // ELM: solarabs_vars%sabg_snow_patch
  DECLARE_DEVICE_VIEW(1DR8, sabg) // ELM: solarabs_vars%sabg_patch, one urban column per surface
  DECLARE_DEVICE_VIEW(1DR8, dlrad) // ELM: veg_ef%dlrad
  DECLARE_DEVICE_VIEW(1DR8, ulrad) // ELM: veg_ef%ulrad
  DECLARE_DEVICE_VIEW(1DR8, cgrnds) // ELM: veg_ef%cgrnds, one urban column per surface
  DECLARE_DEVICE_VIEW(1DR8, cgrndl) // ELM: veg_ef%cgrndl, one urban column per surface
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_veg) // ELM: veg_ef%eflx_sh_veg
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_veg) // ELM: veg_wf%qflx_evap_veg
  DECLARE_DEVICE_VIEW(1DR8, qflx_tran_veg) // ELM: veg_wf%qflx_tran_veg
  DECLARE_DEVICE_VIEW(1DR8, eflx_wasteheat) // ELM: veg_ef%eflx_wasteheat
  DECLARE_DEVICE_VIEW(1DR8, eflx_heat_from_ac) // ELM: veg_ef%eflx_heat_from_ac
  DECLARE_DEVICE_VIEW(1DR8, eflx_traffic) // ELM: veg_ef%eflx_traffic

  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_grnd) // ELM: veg_ef%eflx_sh_grnd
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_soi) // ELM: veg_wf%qflx_evap_soi
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_snow) // ELM: veg_wf%qflx_ev_snow
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_soil) // ELM: veg_wf%qflx_ev_soil
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_h2osfc) // ELM: veg_wf%qflx_ev_h2osfc
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out) // ELM: veg_ef%eflx_lwrad_out
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net) // ELM: veg_ef%eflx_lwrad_net
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net_u) // ELM: veg_ef%eflx_lwrad_net_u
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_liq) // ELM: veg_wf%qflx_snwcp_liq
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice) // ELM: veg_wf%qflx_snwcp_ice

  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot) // ELM: veg_ef%eflx_sh_tot
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot_r) // ELM: veg_ef%eflx_sh_tot_r
  DECLARE_DEVICE_VIEW(1DR8, eflx_sh_tot_u) // ELM: veg_ef%eflx_sh_tot_u
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot) // ELM: veg_ef%eflx_lh_tot
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot_r) // ELM: veg_ef%eflx_lh_tot_r
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_tot_u) // ELM: veg_ef%eflx_lh_tot_u
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_vege) // ELM: veg_ef%eflx_lh_vege
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_vegt) // ELM: veg_ef%eflx_lh_vegt
  DECLARE_DEVICE_VIEW(1DR8, eflx_lh_grnd) // ELM: veg_ef%eflx_lh_grnd
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd) // ELM: veg_ef%eflx_soil_grnd
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd_r) // ELM: veg_ef%eflx_soil_grnd_r
  DECLARE_DEVICE_VIEW(1DR8, eflx_soil_grnd_u) // ELM: veg_ef%eflx_soil_grnd_u
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_net_r) // ELM: veg_ef%eflx_lwrad_net_r
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out_r) // ELM: veg_ef%eflx_lwrad_out_r
  DECLARE_DEVICE_VIEW(1DR8, eflx_lwrad_out_u) // ELM: veg_ef%eflx_lwrad_out_u
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_tot) // ELM: veg_wf%qflx_evap_tot
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_can) // ELM: veg_wf%qflx_evap_can
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_grnd) // ELM: veg_wf%qflx_evap_grnd
  DECLARE_DEVICE_VIEW(1DR8, qflx_sub_snow) // ELM: veg_wf%qflx_sub_snow
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_snow) // ELM: veg_wf%qflx_dew_snow
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_grnd) // ELM: veg_wf%qflx_dew_grnd
  DECLARE_DEVICE_VIEW(1DR8, errsoi_patch) // ELM: veg_ef%errsoi

  UrbanPatchData() = default;

  UrbanPatchData(int num_patches, int num_landunits)
      : numPatches(num_patches), numLandunits(num_landunits) {
    if (num_patches <= 0) return;

    ALLOCATE_DEVICE_VIEW(patch_column, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(patch_landunit, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(frac_veg_nosno, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(patch_active, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(is_on_soil_col, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(is_on_crop_col, Array1DI4, num_patches)
    ALLOCATE_DEVICE_VIEW(wtcol, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(sabg_soil, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(sabg_snow, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(sabg, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(dlrad, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(ulrad, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(cgrnds, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(cgrndl, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_veg, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_veg, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_tran_veg, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_wasteheat, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_heat_from_ac, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_traffic, Array1DR8, num_patches)

    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_snow, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_u, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice, Array1DR8, num_patches)

    ALLOCATE_DEVICE_VIEW(eflx_sh_tot, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_r, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_u, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_r, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot_u, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vege, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_vegt, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_r, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_u, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net_r, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_r, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out_u, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_can, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd, Array1DR8, num_patches)
    ALLOCATE_DEVICE_VIEW(errsoi_patch, Array1DR8, num_patches)

    if (num_landunits > 0)
      ALLOCATE_DEVICE_VIEW(urbpoi, Array1DI4, num_landunits)
  }
};

} // namespace ELMXX

#endif // ELMXX_URBAN_PATCH_DATA_H
