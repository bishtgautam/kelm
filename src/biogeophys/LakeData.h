#ifndef KELM_LAKE_DATA_H
#define KELM_LAKE_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// Data structure holding all Kokkos views for the LakeFluxes kernel.
///
/// Layout:
///   - Column-level 1D arrays: indexed by lake column (0:numCols)
///   - Column-level 2D arrays: (numCols, NLEVTOT) or (numCols, NLEVLAK)
///   - Patch-level 1D arrays: indexed by lake patch (0:numPatches)
///   - Patch-level 2D arrays: (numPatches, NLEVSNO+1)
///   - Forcing arrays: indexed by topounit (0:numTopounits)
///   - Gridcell arrays: indexed by gridcell (0:numGridcells)
///   - Mapping arrays: patch→column, patch→topounit, column→gridcell
///
/// Fortran cross-reference (LakeFluxesMod.F90):
///   kELM field       → Fortran variable
///   snl                 col%snl(c)
///   t_grnd              ces%t_grnd(c)
///   lakedepth           cps%lakedepth(c)
///   lakefetch           cps%lakefetch(c)
///   savedtke1           cps%savedtke1(c)
///   ust_lake            cps%ust_lake(c)
///   z0mg_col_in         cps%z0mg_col(c)
struct LakeData {
  int numCols = 0;
  int numPatches = 0;
  int numTopounits = 0;
  int numGridcells = 0;

  // ── Mapping arrays (0-based C++ indices) ──
  DECLARE_DEVICE_VIEW(1DI4, patchColumn)     // patch → column
  DECLARE_DEVICE_VIEW(1DI4, patchTopounit)   // patch → topounit (for forcing)
  DECLARE_DEVICE_VIEW(1DI4, colGridcell)     // column → gridcell

  // ── Column-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DI4,   snl)           // snow layer count (≤ 0)
  DECLARE_DEVICE_VIEW(1DReal, t_grnd_in)     // ground temperature at input [K]
  DECLARE_DEVICE_VIEW(1DReal, lakedepth)     // lake depth [m]
  DECLARE_DEVICE_VIEW(1DReal, lakefetch)     // lake fetch [m] (<0 → fallback)
  DECLARE_DEVICE_VIEW(1DReal, savedtke1)     // saved TKE for top lake layer
  DECLARE_DEVICE_VIEW(1DReal, ust_lake_in)   // input friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, z0mg_col_in)   // input roughness length [m]

  // ── Column-level inputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, dz)            // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, dz_lake)       // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, t_lake)        // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)      // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)    // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)    // (numCols, NLEVTOT)

  // ── Patch-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, sabg)           // absorbed shortwave [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_u_patch) // obs height for wind [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_t_patch) // obs height for temp [m]
  DECLARE_DEVICE_VIEW(1DReal, forc_hgt_q_patch) // obs height for humidity [m]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d)     // NIR direct downward [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i)     // NIR diffuse downward [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)      // NIR direct reflected [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)      // NIR diffuse reflected [W/m²]

  // ── Patch-level inputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr)       // (numPatches, NLEVSNO+1)

  // ── Forcing (topounit-level) ──
  DECLARE_DEVICE_VIEW(1DReal, forc_t)         // atmospheric temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_th)        // potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forc_q)         // specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot)      // surface pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_rho)       // air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, forc_u)         // u-wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v)         // v-wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_lwrad)     // downward longwave [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, forc_rain)      // rainfall rate [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_snow)      // snowfall rate [mm/s]

  // ── Gridcell-level ──
  DECLARE_DEVICE_VIEW(1DReal, lat)            // latitude [radians]

  // ── Column-level outputs ──
  DECLARE_DEVICE_VIEW(1DReal, t_grnd_out)     // updated ground temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, z0mg_col_out)   // roughness length momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hg_col)       // roughness length heat [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg_col)       // roughness length moisture [m]
  DECLARE_DEVICE_VIEW(1DReal, ust_lake_out)   // updated friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, betaprime)      // absorption fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, ks)             // thermal diffusivity coeff
  DECLARE_DEVICE_VIEW(1DReal, ws)             // surface friction velocity coeff
  DECLARE_DEVICE_VIEW(1DReal, lake_raw)       // raw aerodynamic resistance [s/m]

  // ── Patch-level outputs ──
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)   // sensible heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot)    // total sensible heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_grnd)   // latent heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lh_tot)    // total latent heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_out) // emitted longwave [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_lwrad_net) // net longwave [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet)      // net ground heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd) // soil/lake ground heat [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, taux)           // x-momentum flux [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, tauy)           // y-momentum flux [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)  // soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot)  // total evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_prec_grnd) // ground precipitation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, ram1)           // aerodynamic resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, ram1_lake)      // lake-specific aero resist [s/m]
  DECLARE_DEVICE_VIEW(1DReal, u10_elm)        // ELM: frictionvel_vars%u10_elm_patch [m/s]
  DECLARE_DEVICE_VIEW(1DReal, fv)             // ELM: frictionvel_vars%fv_patch [m/s]
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m)        // 2-m reference temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, q_ref2m)        // 2-m reference humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, rh_ref2m)       // 2-m relative humidity [%]
  DECLARE_DEVICE_VIEW(1DReal, t_veg)          // vegetation temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, sabg_chk)       // sabg diagnostic check [W/m²]

  // ── Constructors ──

  LakeData() = default;

  explicit LakeData(int nCols, int nPatches, int nTopounits, int nGridcells)
      : numCols(nCols), numPatches(nPatches), numTopounits(nTopounits),
        numGridcells(nGridcells) {
    const int nLevTot = NLEVTOT;
    const int nLevLak = NLEVLAK;
    const int nLevSnoP1 = NLEVSNO + 1;

    // Mapping
    ALLOCATE_DEVICE_VIEW_INT(patchColumn,   Array1DI4, nPatches)
    ALLOCATE_DEVICE_VIEW_INT(patchTopounit, Array1DI4, nPatches)
    ALLOCATE_DEVICE_VIEW_INT(colGridcell,   Array1DI4, nCols)

    // Column-level inputs 1D
    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, nCols)
    ALLOCATE_DEVICE_VIEW(t_grnd_in,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lakedepth,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lakefetch,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(savedtke1,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ust_lake_in,  Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(z0mg_col_in,  Array1DReal, nCols)

    // Column-level inputs 2D
    ALLOCATE_DEVICE_VIEW(dz,          Array2DReal, nCols, nLevTot)
    ALLOCATE_DEVICE_VIEW(dz_lake,     Array2DReal, nCols, nLevLak)
    ALLOCATE_DEVICE_VIEW(t_lake,      Array2DReal, nCols, nLevLak)
    ALLOCATE_DEVICE_VIEW(t_soisno,    Array2DReal, nCols, nLevTot)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,  Array2DReal, nCols, nLevTot)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,  Array2DReal, nCols, nLevTot)

    // Patch-level inputs 1D
    ALLOCATE_DEVICE_VIEW(sabg,             Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_u_patch, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_t_patch, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(forc_hgt_q_patch, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i,        Array1DReal, nPatches)

    // Patch-level inputs 2D
    ALLOCATE_DEVICE_VIEW(sabg_lyr, Array2DReal, nPatches, nLevSnoP1)

    // Forcing (topounit-level)
    ALLOCATE_DEVICE_VIEW(forc_t,      Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_th,     Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_q,      Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_pbot,   Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_rho,    Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_u,      Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_v,      Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_lwrad,  Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_rain,   Array1DReal, nTopounits)
    ALLOCATE_DEVICE_VIEW(forc_snow,   Array1DReal, nTopounits)

    // Gridcell-level
    ALLOCATE_DEVICE_VIEW(lat, Array1DReal, nGridcells)

    // Column-level outputs
    ALLOCATE_DEVICE_VIEW(t_grnd_out,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(z0mg_col_out,  Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(z0hg_col,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(z0qg_col,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ust_lake_out,  Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(betaprime,     Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ks,            Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ws,            Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lake_raw,      Array1DReal, nCols)

    // Patch-level outputs
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,   Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot,    Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_grnd,   Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lh_tot,    Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_out, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_lwrad_net, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_gnet,      Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(taux,           Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(tauy,           Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,  Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot,  Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(qflx_prec_grnd, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(ram1,           Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(ram1_lake,      Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(u10_elm,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fv,             Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(t_ref2m,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(q_ref2m,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(rh_ref2m,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(t_veg,          Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(sabg_chk,       Array1DReal, nPatches)
  }
};

} // namespace KELM

#endif // KELM_LAKE_DATA_H
