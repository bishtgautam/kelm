#ifndef ELMXX_LAKE_PERSISTENT_DATA_H
#define ELMXX_LAKE_PERSISTENT_DATA_H

/// @file LakePersistentData.h
/// Persistent lake state owned by ELMImpl.
///
/// The three lake kernels (LakeFluxes, LakeTemperature, LakeHydrology) used to
/// keep independent copies of every prognostic and inter-kernel-flow field.
/// The driver captured outputs to host buffers and re-set them each timestep
/// ("replay mode").  This struct replaces that pattern:
///
///   - Prognostic fields (t_lake, t_soisno, h2osoi_liq/ice, lake_icefrac,
///     h2osno, snow_depth, t_grnd, snl, frac_iceold) live here as single Views.
///     Kernel Data structs alias them directly; output writes update the same
///     memory, so state persists automatically across timesteps.
///
///   - Inter-kernel flow fields (ks/ws/lake_raw from LakeFluxes into
///     LakeTemperature; qflx_snomelt/snow_melt/eflx_snomelt and patch fluxes
///     from LakeTemperature into LakeHydrology) also live here as View aliases,
///     avoiding host capture-and-reset.
///
/// Layout:
///   Column arrays  — indexed 0..numCols-1
///   Patch arrays   — indexed 0..numPatches-1

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

struct LakePersistentData {
  int numCols    = 0;
  int numPatches = 0;

  // ── Prognostic column state ────────────────────────────────────────────
  // Set once at t=0 via setupLakeInitialState(); evolved freely thereafter.

  DECLARE_DEVICE_VIEW(1DI4,   snl)          // ELM: col_pp%snl — snow layer count (≤ 0)
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)       // ELM: col_es%t_grnd — ground surface temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, h2osno)       // ELM: col_ws%h2osno — snow water equivalent [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)   // ELM: col_ws%snow_depth — snow depth [m]
  DECLARE_DEVICE_VIEW(1DReal, savedtke1)    // ELM: lakestate_vars%savedtke1_col — TKE top lake layer (LF output→input) [m²/s²]
  DECLARE_DEVICE_VIEW(1DReal, ust_lake)     // ELM: lakestate_vars%ust_lake_col — lake friction velocity (LF output→input) [m/s]

  DECLARE_DEVICE_VIEW(2DReal, t_lake)       // ELM: col_es%t_lake — (numCols, NLEVLAK) [K]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)     // ELM: col_es%t_soisno — (numCols, NLEVTOT) [K]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)   // ELM: col_ws%h2osoi_liq — (numCols, NLEVTOT) [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)   // ELM: col_ws%h2osoi_ice — (numCols, NLEVTOT) [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, lake_icefrac) // ELM: lakestate_vars%lake_icefrac_col — (numCols, NLEVLAK) [-]
  DECLARE_DEVICE_VIEW(2DReal, frac_iceold)  // ELM: col_ws%frac_iceold — (numCols, NLEVTOT) [-]

  // ── Inter-kernel flow: LakeFluxes → LakeTemperature (column) ──────────

  DECLARE_DEVICE_VIEW(1DReal, ks)           // ELM: lakestate_vars%ks_col — thermal diffusivity coefficient
  DECLARE_DEVICE_VIEW(1DReal, ws)           // ELM: lakestate_vars%ws_col — surface friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, lake_raw)     // ELM: lakestate_vars%lake_raw_col — aerodynamic resistance [s/m]

  // ── Inter-kernel flow: LakeFluxes → LakeTemperature/LakeHydrology (patch)

  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)       // ELM: veg_ef%eflx_gnet — net ground heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)     // ELM: veg_ef%eflx_sh_tot — total sensible heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)    // ELM: veg_ef%eflx_sh_grnd — ground sensible heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd)  // ELM: col_ef%eflx_soil_grnd — soil/lake ground heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)   // ELM: col_wf%qflx_evap_soi — soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)   // ELM: col_wf%qflx_evap_tot — total evaporation [mm/s]

  // ── Inter-kernel flow: LakeTemperature → LakeHydrology (column) ───────

  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)    // ELM: col_wf%qflx_snomelt — snow melt flux [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)  // ELM: col_wf%qflx_snow_melt — snow melt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, eflx_snomelt)    // ELM: col_ef%eflx_snomelt — snow melt energy [W/m²]

  // ── Constructors ──────────────────────────────────────────────────────

  LakePersistentData() = default;

  explicit LakePersistentData(int nCols, int nPatches)
      : numCols(nCols), numPatches(nPatches) {
    // Prognostic column state
    ALLOCATE_DEVICE_VIEW_INT(snl,         Array1DI4,   nCols)
    ALLOCATE_DEVICE_VIEW(t_grnd,          Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(h2osno,          Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(snow_depth,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(savedtke1,       Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ust_lake,        Array1DReal, nCols)

    ALLOCATE_DEVICE_VIEW(t_lake,          Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(t_soisno,        Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,      Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,      Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(lake_icefrac,    Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(frac_iceold,     Array2DReal, nCols, NLEVTOT)

    // LakeFluxes → LakeTemperature column flow
    ALLOCATE_DEVICE_VIEW(ks,              Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ws,              Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lake_raw,        Array1DReal, nCols)

    // LakeFluxes → LakeTemperature/LakeHydrology patch flow
    ALLOCATE_DEVICE_VIEW(eflx_gnet,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,     Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,    Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd,  Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,   Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,   Array1DReal, nPatches)

    // LakeTemperature → LakeHydrology column flow
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt,  Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(eflx_snomelt,    Array1DReal, nCols)
  }
};

} // namespace ELMXX

#endif // ELMXX_LAKE_PERSISTENT_DATA_H
