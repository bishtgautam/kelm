#ifndef ELMXX_NATURAL_COLUMN_DATA_H
#define ELMXX_NATURAL_COLUMN_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// Column-level Kokkos::View storage for natural-vegetation columns.
///
/// All arrays are indexed 0:numColumns (dense, no filter indirection).
/// 1-D arrays have shape (C,); 2-D arrays have shape (C, numBands) or
/// (C, numSnowLayers).  Views are allocated and zero-initialized in the
/// constructor.
///
/// Phase 1 fields cover SurfaceRadiation inputs and outputs.
/// Additional fields will be added as later physics modules are ported.
///
/// Fortran cross-reference (ELM SurfaceRadiationMod.F90):
///   ELMxx field        → Fortran access              → Declared in
///   snl                  col_pp%snl                     ColumnType.F90
///   snow_depth           col_ws%snow_depth               ColumnDataType.F90
///   frac_sno             col_ws%frac_sno                 ColumnDataType.F90
///   albgrd               surfalb_vars%albgrd_col         SurfaceAlbedoType.F90
///   albgri               surfalb_vars%albgri_col         SurfaceAlbedoType.F90
///   albsod               surfalb_vars%albsod_col         SurfaceAlbedoType.F90
///   albsoi               surfalb_vars%albsoi_col         SurfaceAlbedoType.F90
///   albsnd_hst           surfalb_vars%albsnd_hst_col     SurfaceAlbedoType.F90
///   albsni_hst           surfalb_vars%albsni_hst_col     SurfaceAlbedoType.F90
///   flx_absdv            surfalb_vars%flx_absdv_col      SurfaceAlbedoType.F90
///   flx_absdn            surfalb_vars%flx_absdn_col      SurfaceAlbedoType.F90
///   flx_absiv            surfalb_vars%flx_absiv_col      SurfaceAlbedoType.F90
///   flx_absin            surfalb_vars%flx_absin_col      SurfaceAlbedoType.F90
///   sub_surf_abs_SW      solarabs_vars%sub_surf_abs_SW_col  SolarAbsorbedType.F90
struct NaturalColumnData {

  // ── SurfaceRadiation inputs ──────────────────────────────────────────

  // Snow state
  DECLARE_DEVICE_VIEW(1DI4, snl)            // col_pp%snl — negative snow layer count
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)   // col_ws%snow_depth — [m]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno)     // col_ws%frac_sno — [0–1]

  // Ground albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albgrd)       // surfalb_vars%albgrd_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albgri)       // surfalb_vars%albgri_col — diffuse (C, 2)

  // Soil albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsod)       // surfalb_vars%albsod_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsoi)       // surfalb_vars%albsoi_col — diffuse (C, 2)

  // Snow albedo for history (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsnd_hst)   // surfalb_vars%albsnd_hst_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsni_hst)   // surfalb_vars%albsni_hst_col — diffuse (C, 2)

  // SNICAR absorption factors (C, NLEVSNO+1)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, flx_absdv)    // surfalb_vars%flx_absdv_col — direct VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absdn)    // surfalb_vars%flx_absdn_col — direct NIR
  DECLARE_DEVICE_VIEW(2DReal, flx_absiv)    // surfalb_vars%flx_absiv_col — diffuse VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absin)    // surfalb_vars%flx_absin_col — diffuse NIR

  // ── SurfaceRadiation outputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, sub_surf_abs_SW) // solarabs_vars%sub_surf_abs_SW_col

  // ── CanopyHydrology inputs ───────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, h2osno)          // col_ws%h2osno — snow water [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, int_snow)        // col_ws%int_snow — integrated snowfall [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)          // col_ws%h2osfc — surface water [mm] (input)
  DECLARE_DEVICE_VIEW(1DReal, micro_sigma)     // col_pp%micro_sigma — microtopography σ [m]
  DECLARE_DEVICE_VIEW(1DReal, n_melt)          // col_pp%n_melt — SCA shape parameter
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)          // col_es%t_grnd — ground temperature [K]
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)      // col_ws%do_capsnow — cap-snow flag (0/1)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)  // col_wf%qflx_snow_melt — snowmelt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_t_col)      // top_as%tbot via column — atm temp [K] (for bifall)

  // ── CanopyHydrology outputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)    // col_ws%frac_sno_eff — effective snow fraction
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)     // col_ws%frac_h2osfc — surface water fraction
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)  // col_wf%qflx_rain_grnd — rain on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd)  // col_wf%qflx_snow_grnd — snow on ground (col) [mm/s]

  // ── Constructor ──────────────────────────────────────────────────────

  NaturalColumnData() = default;

  explicit NaturalColumnData(int numColumns) {
    const int nBands    = NUMRAD;            // VIS, NIR
    const int nSnowLyr  = NLEVSNO + 1;      // top layer + snow layers

    // Snow state
    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, numColumns)
    ALLOCATE_DEVICE_VIEW(snow_depth, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_sno,   Array1DReal, numColumns)

    // Ground albedo
    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, numColumns, nBands)

    // Soil albedo
    ALLOCATE_DEVICE_VIEW(albsod, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsoi, Array2DReal, numColumns, nBands)

    // Snow albedo
    ALLOCATE_DEVICE_VIEW(albsnd_hst, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsni_hst, Array2DReal, numColumns, nBands)

    // SNICAR absorption
    ALLOCATE_DEVICE_VIEW(flx_absdv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absdn, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absiv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absin, Array2DReal, numColumns, nSnowLyr)

    // Outputs
    ALLOCATE_DEVICE_VIEW(sub_surf_abs_SW, Array1DReal, numColumns)

    // CanopyHydrology inputs
    ALLOCATE_DEVICE_VIEW(h2osno,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(int_snow,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osfc,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(micro_sigma,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(n_melt,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_grnd,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_t_col,     Array1DReal, numColumns)

    // CanopyHydrology outputs
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd, Array1DReal, numColumns)
  }
};

} // namespace ELMXX

#endif // ELMXX_NATURAL_COLUMN_DATA_H
