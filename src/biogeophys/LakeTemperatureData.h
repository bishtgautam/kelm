#ifndef ELMXX_LAKE_TEMPERATURE_DATA_H
#define ELMXX_LAKE_TEMPERATURE_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace ELMXX {

/// Data structure for the LakeTemperature kernel.
///
/// Holds Kokkos views for the combined snow–lake–soil temperature solve.
/// Index convention:
///   - Column 2D arrays with NLEVTOT  dim: indices 0..4 snow, 5..19 soil
///   - Column 2D arrays with NLEVLAK dim: indices 0..9 lake layers
///   - Column 2D arrays with NLEVGRND dim: indices 0..14 soil properties
///   - Patch 2D sabg_lyr: (numPatches, NLEVSNO+1)
///
/// Fortran cross-reference (LakeTemperatureMod.F90):
///   dz_lake    → cps%dz_lake(c,j)
///   z_lake     → cps%z_lake(c,j)
///   etal       → cps%etal(c)          (extinction coeff; <0 → fallback)
///   ks         → cps%ks(c)            (from LakeFluxes)
///   ws         → cps%ws(c)            (from LakeFluxes)
///   lake_raw   → cps%lake_raw(c)      (from LakeFluxes)
struct LakeTemperatureData {
  int numCols = 0;
  int numPatches = 0;
  double dtime = 1800.0; // timestep [s]

  // ── Mapping (0-based C++ indices) ──
  DECLARE_DEVICE_VIEW(1DI4, patchColumn) // patch → column

  // ── Column-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DI4, snl)           // snow layer count (≤ 0)
  DECLARE_DEVICE_VIEW(1DReal, lakedepth)   // lake depth [m]
  DECLARE_DEVICE_VIEW(1DReal, etal)        // extinction coefficient [1/m]
  DECLARE_DEVICE_VIEW(1DReal, ks)          // eddy-diffusivity decay coeff
  DECLARE_DEVICE_VIEW(1DReal, ws)          // surface friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, lake_raw)    // aerodynamic resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)      // ground surface temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, h2osno_in)   // snow water equivalent [mm]
  DECLARE_DEVICE_VIEW(1DReal, snow_depth_in) // snow depth [m]

  // ── Column-level inputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, dz_lake)        // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, z_lake)         // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, dz)             // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, z)              // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, zi)             // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, t_lake_in)      // (numCols, NLEVLAK) [K]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_in)    // (numCols, NLEVTOT) [K]
  DECLARE_DEVICE_VIEW(2DReal, lake_icefrac_in)// (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_in)  // (numCols, NLEVTOT) [kg/m²]
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_in)  // (numCols, NLEVTOT) [kg/m²]

  // ── Soil properties (numCols, NLEVGRND) ──
  DECLARE_DEVICE_VIEW(2DReal, watsat)
  DECLARE_DEVICE_VIEW(2DReal, tksatu)
  DECLARE_DEVICE_VIEW(2DReal, tkmg)
  DECLARE_DEVICE_VIEW(2DReal, tkdry)
  DECLARE_DEVICE_VIEW(2DReal, csol)

  // ── Patch-level inputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, sabg)            // absorbed ground solar [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_d)
  DECLARE_DEVICE_VIEW(1DReal, fsds_nir_i)
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_d)
  DECLARE_DEVICE_VIEW(1DReal, fsr_nir_i)
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet_in)   // net ground heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_in)
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd_in)
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_in)

  // ── Patch-level inputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, sabg_lyr) // (numPatches, NLEVSNO+1)

  // ── Column-level outputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, lake_icethick)
  DECLARE_DEVICE_VIEW(1DReal, savedtke1)
  DECLARE_DEVICE_VIEW(1DReal, betaprime)
  DECLARE_DEVICE_VIEW(1DReal, lakeresist)
  DECLARE_DEVICE_VIEW(1DReal, hc_soi)
  DECLARE_DEVICE_VIEW(1DReal, hc_soisno)
  DECLARE_DEVICE_VIEW(1DReal, errsoi)
  DECLARE_DEVICE_VIEW(1DReal, h2osno_out)
  DECLARE_DEVICE_VIEW(1DReal, snow_depth_out)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snofrz_col)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snomelt)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)
  DECLARE_DEVICE_VIEW(1DReal, eflx_snomelt)

  // ── Column-level outputs (2D) ──
  DECLARE_DEVICE_VIEW(2DReal, t_lake_out)       // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno_out)     // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, lake_icefrac_out) // (numCols, NLEVLAK)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq_out)   // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice_out)   // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, frac_iceold)      // (numCols, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DI4,   imelt)            // ELM: col_ef%imelt (numCols, NLEVTOT); snow slots written
  DECLARE_DEVICE_VIEW(2DReal, qflx_snofrz_lyr)  // ELM: col_wf%qflx_snofrz_lyr (numCols, NLEVSNO), ELM order

  // ── Patch-level outputs (1D) ──
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_out)
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd_out)
  DECLARE_DEVICE_VIEW(1DReal, eflx_soil_grnd_out)
  DECLARE_DEVICE_VIEW(1DReal, eflx_gnet_out)

  // ── Constructors ──
  LakeTemperatureData() = default;

  explicit LakeTemperatureData(int nCols, int nPatches)
      : numCols(nCols), numPatches(nPatches) {
    // Mapping
    ALLOCATE_DEVICE_VIEW_INT(patchColumn, Array1DI4, nPatches)

    // Column 1D inputs
    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, nCols)
    ALLOCATE_DEVICE_VIEW(lakedepth,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(etal,         Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ks,           Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(ws,           Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lake_raw,     Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(t_grnd,       Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(h2osno_in,    Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(snow_depth_in,Array1DReal, nCols)

    // Column 2D inputs
    ALLOCATE_DEVICE_VIEW(dz_lake,       Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(z_lake,        Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(dz,            Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(z,             Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(zi,            Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_lake_in,     Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(t_soisno_in,   Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(lake_icefrac_in,Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_in, Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_in, Array2DReal, nCols, NLEVTOT)

    // Soil properties
    ALLOCATE_DEVICE_VIEW(watsat, Array2DReal, nCols, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tksatu, Array2DReal, nCols, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkmg,   Array2DReal, nCols, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(tkdry,  Array2DReal, nCols, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(csol,   Array2DReal, nCols, NLEVGRND)

    // Patch 1D inputs
    ALLOCATE_DEVICE_VIEW(sabg,             Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_d,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsds_nir_i,       Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_d,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(fsr_nir_i,        Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_gnet_in,     Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_in,   Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd_in,  Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_in,Array1DReal, nPatches)
    const int nLevSnoP1 = NLEVSNO + 1;
    ALLOCATE_DEVICE_VIEW(sabg_lyr, Array2DReal, nPatches, nLevSnoP1)

    // Column 1D outputs
    ALLOCATE_DEVICE_VIEW(lake_icethick,  Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(savedtke1,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(betaprime,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(lakeresist,     Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(hc_soi,         Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(hc_soisno,      Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(errsoi,         Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(h2osno_out,     Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(snow_depth_out, Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_col,Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(qflx_snomelt,   Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, nCols)
    ALLOCATE_DEVICE_VIEW(eflx_snomelt,   Array1DReal, nCols)

    // Column 2D outputs
    ALLOCATE_DEVICE_VIEW(t_lake_out,      Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(t_soisno_out,    Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(lake_icefrac_out,Array2DReal, nCols, NLEVLAK)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_out,  Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_out,  Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(frac_iceold,     Array2DReal, nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW_INT(imelt,       Array2DI4,   nCols, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(qflx_snofrz_lyr, Array2DReal, nCols, NLEVSNO)

    // Patch 1D outputs
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_out,    Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd_out,   Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_soil_grnd_out, Array1DReal, nPatches)
    ALLOCATE_DEVICE_VIEW(eflx_gnet_out,      Array1DReal, nPatches)
  }
};

} // namespace ELMXX

#endif // ELMXX_LAKE_TEMPERATURE_DATA_H
