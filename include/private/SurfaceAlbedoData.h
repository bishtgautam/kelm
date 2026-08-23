/// @file SurfaceAlbedoData.h
/// View-aliasing struct for SurfaceAlbedo (SoilAlbedo + Sellers two-stream).
#ifndef ELMXX_SURFACE_ALBEDO_DATA_H
#define ELMXX_SURFACE_ALBEDO_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

struct SurfaceAlbedoData {
  int numCols = 0;
  int numPatches = 0;
  /// When false the ground combine uses the cold-start 0.6 snow albedo, which
  /// is what a run without SNICAR tables gets.
  bool use_snicar = false;

  // -- column inputs --
  DECLARE_DEVICE_VIEW(1DReal, coszen);
  DECLARE_DEVICE_VIEW(1DI4,   soil_color);     // ELM colour class, 1..20
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol);     // (C, NLEVGRND); layer 1 used
  DECLARE_DEVICE_VIEW(1DReal, frac_sno);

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
};

} // namespace ELMXX

#endif // ELMXX_SURFACE_ALBEDO_DATA_H
