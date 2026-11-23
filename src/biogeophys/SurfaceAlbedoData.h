/// @file SurfaceAlbedoData.h
/// View-aliasing struct for SurfaceAlbedo (SoilAlbedo + Sellers two-stream).
#ifndef KELM_SURFACE_ALBEDO_DATA_H
#define KELM_SURFACE_ALBEDO_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

struct SurfaceAlbedoData {
  int numCols = 0;
  int numPatches = 0;
  /// When false the ground combine uses the cold-start 0.6 snow albedo, which
  /// is what a run without SNICAR tables gets.
  bool use_snicar = false;

  // -- column inputs --
  DECLARE_DEVICE_VIEW(1DReal, coszen);
  DECLARE_DEVICE_VIEW(1DI4,   soil_color);     // ELM colour class, 1..20
  /// use_surfdata_soil_albedo: SoilAlbedo takes each column's own saturated
  /// and dry albedo (C, NUMRAD) in place of the colour-class table, and the
  /// colour no longer gates the soil and ground albedo (ELM: albsat_col,
  /// albdry_col, which SoilAlbedo uses for every soil column).
  bool use_surfdata_soil_albedo = false;
  DECLARE_DEVICE_VIEW(2DReal, albsat_col);
  DECLARE_DEVICE_VIEW(2DReal, albdry_col);
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol);     // (C, NLEVGRND); layer 1 used
  DECLARE_DEVICE_VIEW(1DReal, frac_sno);
  /// Bulk snow water equivalent [mm]. Only ELM's albsnd_hst/albsni_hst rule
  /// needs it here: those are set to the snow albedo where the sun is up AND
  /// there is snow, and to zero otherwise (SurfaceAlbedoMod.F90:747-753).
  DECLARE_DEVICE_VIEW(1DReal, h2osno);

  // -- patch inputs --
  DECLARE_DEVICE_VIEW(1DI4,   patch_column);
  DECLARE_DEVICE_VIEW(1DReal, elai);
  DECLARE_DEVICE_VIEW(1DReal, esai);
  DECLARE_DEVICE_VIEW(1DReal, t_veg);
  DECLARE_DEVICE_VIEW(1DReal, fwet);
  // Leaf/stem optics, resolved per patch from the PFT so the device carries no
  // PFT-indexed table -- same approach as smpsc/smpso in RootStress.
  DECLARE_DEVICE_VIEW(2DReal, rhol);           // (P, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, rhos);
  DECLARE_DEVICE_VIEW(2DReal, taul);
  DECLARE_DEVICE_VIEW(2DReal, taus);
  DECLARE_DEVICE_VIEW(1DReal, xl);

  // -- column outputs --
  DECLARE_DEVICE_VIEW(2DReal, albsod);
  DECLARE_DEVICE_VIEW(2DReal, albsoi);
  DECLARE_DEVICE_VIEW(2DReal, albgrd);
  DECLARE_DEVICE_VIEW(2DReal, albgri);

  /// SNICAR snow albedo, (C, NUMRAD), direct and diffuse. Valid only when
  /// use_snicar is true; otherwise the ground combine uses the 0.6 constant.
  DECLARE_DEVICE_VIEW(2DReal, albsnd);
  DECLARE_DEVICE_VIEW(2DReal, albsni);

  /// The SNOW-ONLY albedos SurfaceRadiation uses to build sabg_snow --
  /// ELM's albsnd_hst/albsni_hst. These are NOT the same as albgrd/albgri,
  /// which are the snow/soil weighted ground albedo, and the difference is
  /// not small on a snowy column: SNICAR gives ~0.97 visible where the
  /// weighted ground albedo is ~0.83. Nothing in kELM wrote them until
  /// 2026-09-03 -- they sat at the 0.6 cold-start constant all run, which
  /// made sabg_snow nearly 3x ELM's and melted the 1x1_glc snowpack out from
  /// the inside in January (G24).
  DECLARE_DEVICE_VIEW(2DReal, albsnd_hst);
  DECLARE_DEVICE_VIEW(2DReal, albsni_hst);

  // -- patch outputs --
  DECLARE_DEVICE_VIEW(2DReal, albd);
  DECLARE_DEVICE_VIEW(2DReal, albi);
  DECLARE_DEVICE_VIEW(2DReal, fabd);
  DECLARE_DEVICE_VIEW(2DReal, fabi);
  DECLARE_DEVICE_VIEW(2DReal, ftdd);
  DECLARE_DEVICE_VIEW(2DReal, ftid);
  DECLARE_DEVICE_VIEW(2DReal, ftii);
  DECLARE_DEVICE_VIEW(1DI4,   nrad);
  DECLARE_DEVICE_VIEW(1DReal, tlai_z);
  DECLARE_DEVICE_VIEW(1DReal, fsun_z);
  DECLARE_DEVICE_VIEW(1DReal, fabd_sun_z);
  DECLARE_DEVICE_VIEW(1DReal, fabi_sun_z);
  DECLARE_DEVICE_VIEW(1DReal, fabd_sha_z);
  DECLARE_DEVICE_VIEW(1DReal, fabi_sha_z);
  DECLARE_DEVICE_VIEW(1DReal, vcmaxcintsun);
  DECLARE_DEVICE_VIEW(1DReal, vcmaxcintsha);

  // -- TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad) --
  // Read only when use_top is true. jday and declin are the next radiation
  // step's (ELM: nextsw_cday, declinp1); the cell views are indexed through
  // col_gridcell.
  bool use_top = false;
  double jday = 0.0;
  double declin = 0.0;
  DECLARE_DEVICE_VIEW(1DI4,   col_gridcell);
  DECLARE_DEVICE_VIEW(1DReal, lat_rad);
  DECLARE_DEVICE_VIEW(1DReal, lon_rad);
  DECLARE_DEVICE_VIEW(1DReal, stdev_elev);
  DECLARE_DEVICE_VIEW(1DReal, sky_view);
  DECLARE_DEVICE_VIEW(1DReal, terrain_config);
  DECLARE_DEVICE_VIEW(1DReal, sinsl_cosas);
  DECLARE_DEVICE_VIEW(1DReal, sinsl_sinas);

  // -- fineTOP (ELM: use_finetop_rad) --
  // cosinc is the cos(incidence) SoilAlbedo, SNICAR and TwoStream use in
  // place of coszen (ELM passes cosinc_col/cosinc_patch); with fineTOP off
  // the builder points it at coszen itself. cos_slope scales the canopy's
  // leaf and stem area to the slope (ELM: elaislope/esaislope).
  bool use_finetop = false;
  DECLARE_DEVICE_VIEW(1DReal, cosinc);      // (C)
  DECLARE_DEVICE_VIEW(1DReal, cos_slope);   // (C), read only when use_finetop
};

} // namespace KELM

#endif // KELM_SURFACE_ALBEDO_DATA_H
