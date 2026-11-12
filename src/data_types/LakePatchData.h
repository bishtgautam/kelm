#ifndef KELM_LAKE_PATCH_DATA_H
#define KELM_LAKE_PATCH_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "biogeophys/FrictionVelocityData.h"

namespace KELM {

/// Persistent per-patch state of the lake surface (plan Stage 6.5, L-D1).
/// ELM puts exactly one patch on a lake column, so patch k sits on lake
/// column patch_column(k); the map is kept explicit rather than assumed.
///
/// sabg_lyr follows the lake kernels' convention: (P, NLEVSNO+1), slot i <->
/// ELM layer i - NLEVSNO + 1, so slot NLEVSNO is the top ground layer.
struct LakePatchData {
  int numPatches = 0;

  // ── Topology (rank-local, rebuilt at init) ───────────────────────────
  DECLARE_DEVICE_VIEW(1DI4, patch_column) // ELM: veg_pp%column — packed lake column

  // ── Radiation in (forcing pushed per step, albedo from the albedo pass) ─
  DECLARE_DEVICE_VIEW(2DReal, forc_solad) // ELM: top_af%solad (P, NUMRAD) [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, forc_solai) // ELM: top_af%solai (P, NUMRAD) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt)   // ELM: atm2lnd_vars%forc_hgt_grc — reference height [m]
  DECLARE_DEVICE_VIEW(2DReal, albd)       // ELM: surfalb_vars%albd_patch (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, albi)       // ELM: surfalb_vars%albi_patch (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftdd)       // ELM: surfalb_vars%ftdd_patch (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftid)       // ELM: surfalb_vars%ftid_patch (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, ftii)       // ELM: surfalb_vars%ftii_patch (P, NUMRAD)

  // ── SurfaceRadiation outputs ─────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, sabg)       // ELM: solarabs_vars%sabg_patch [W/m2]
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr)   // ELM: solarabs_vars%sabg_lyr_patch (P, NLEVSNO+1) [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsa)        // ELM: solarabs_vars%fsa_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr)        // ELM: surfalb_vars%fsr_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d) // ELM: solarabs_vars%fsds_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i) // ELM: solarabs_vars%fsds_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)  // ELM: solarabs_vars%fsr_nir_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)  // ELM: solarabs_vars%fsr_nir_i_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_d)  // ELM: solarabs_vars%fsr_vis_d_patch [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, fsr_vis_i)  // ELM: solarabs_vars%fsr_vis_i_patch [W/m2]

  // ── Reference heights (ELM CanopyTemperature, istdlak branch) ────────
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch) // ELM: frictionvel_vars%forc_hgt_u_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_t_patch) // ELM: frictionvel_vars%forc_hgt_t_patch [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_q_patch) // ELM: frictionvel_vars%forc_hgt_q_patch [m]

  // ── LakeFluxes / LakeTemperature energy fluxes ───────────────────────
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)   // ELM: veg_ef%eflx_sh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)    // ELM: veg_ef%eflx_sh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd)   // ELM: veg_ef%eflx_lh_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)    // ELM: veg_ef%eflx_lh_tot [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out) // ELM: veg_ef%eflx_lwrad_out [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net) // ELM: veg_ef%eflx_lwrad_net [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)      // ELM: veg_ef%eflx_gnet [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd) // ELM: veg_ef%eflx_soil_grnd [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, eflx_grnd_lake) // ELM: veg_ef%eflx_grnd_lake [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, taux)           // ELM: veg_ef%taux [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, tauy)           // ELM: veg_ef%tauy [kg/m/s2]
  DECLARE_DEVICE_VIEW(1DReal, ram1)           // ELM: frictionvel_vars%ram1_patch [s/m]
  DECLARE_DEVICE_VIEW(1DReal, ram1_lake)      // ELM: lakestate_vars%ram1_lake_patch [s/m]
  FrictionVelocityDiagData fvdiag;            // u10_elm, fv for the coupler export; not restarted
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)        // ELM: veg_es%t_ref2m [K]
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m)        // ELM: veg_ws%q_ref2m [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m)       // ELM: veg_ws%rh_ref2m [%]
  DECLARE_DEVICE_VIEW(1DReal, t_veg)          // ELM: veg_es%t_veg [K]
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk)       // kELM-only: LakeFluxes' sabg cross-check [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errsol)         // ELM: veg_ef%errsol [W/m2]
  DECLARE_DEVICE_VIEW(1DReal, errseb)         // ELM: veg_ef%errseb [W/m2]

  // ── Water fluxes ─────────────────────────────────────────────────────
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)        // ELM: veg_wf%qflx_evap_soi [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)        // ELM: veg_wf%qflx_evap_tot [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd)       // ELM: veg_wf%qflx_prec_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd_patch) // ELM: veg_wf%qflx_snow_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)       // ELM: veg_wf%qflx_rain_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_grnd)       // ELM: veg_wf%qflx_evap_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)        // ELM: veg_wf%qflx_sub_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)        // ELM: veg_wf%qflx_dew_snow [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)        // ELM: veg_wf%qflx_dew_grnd [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)       // ELM: veg_wf%qflx_snwcp_ice [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)       // ELM: veg_wf%qflx_snwcp_liq [mm/s]

  LakePatchData() = default;

  explicit LakePatchData(int numPatches) : numPatches(numPatches) {
    const int np = numPatches > 0 ? numPatches : 1;
    ALLOCATE_DEVICE_VIEW_INT(patch_column, Array1DI4, np)

    ALLOCATE_DEVICE_VIEW(forc_solad, Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_solai, Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(forc_hgt,   Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(albd,       Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(albi,       Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftdd,       Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftid,       Array2DReal, np, NUMRAD)
    ALLOCATE_DEVICE_VIEW(ftii,       Array2DReal, np, NUMRAD)

    ALLOCATE_DEVICE_VIEW(sabg,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(sabg_lyr,   Array2DReal, np, NLEVSNO + 1)
    ALLOCATE_DEVICE_VIEW(fsa,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsr,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d,  Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i,  Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsr_vis_d,  Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(fsr_vis_i,  Array1DReal, np)

    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(forc_hgt_t_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(forc_hgt_q_patch, Array1DReal, np)

    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,   Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,    Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd,   Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot,    Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_gnet,      Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(eflx_grnd_lake, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(taux,           Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(tauy,           Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(ram1,           Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(ram1_lake,      Array1DReal, np)
    fvdiag.Allocate(np);
    ALLOCATE_DEVICE_VIEW(t_ref2m,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(q_ref2m,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(rh_ref2m,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(t_veg,          Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(sabg_chk,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(errsol,         Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(errseb,         Array1DReal, np)

    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd_patch, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_sub_snow,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_dew_snow,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_dew_grnd,        Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice,       Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_liq,       Array1DReal, np)
  }
};

} // namespace KELM

#endif // KELM_LAKE_PATCH_DATA_H
