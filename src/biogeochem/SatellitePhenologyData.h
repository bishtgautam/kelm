/// @file SatellitePhenologyData.h
/// View-aliasing struct for satellite phenology.
#ifndef ELMXX_SATELLITE_PHENOLOGY_DATA_H
#define ELMXX_SATELLITE_PHENOLOGY_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

struct PhenologyData {
  int numPatches = 0;
  int first_month = 0;    ///< 0-based
  int second_month = 0;
  double wt_first = 0.0;
  double wt_second = 0.0;

  DECLARE_DEVICE_VIEW(2DReal, monthly_lai);
  DECLARE_DEVICE_VIEW(2DReal, monthly_sai);
  DECLARE_DEVICE_VIEW(2DReal, monthly_htop);
  DECLARE_DEVICE_VIEW(2DReal, monthly_hbot);
  DECLARE_DEVICE_VIEW(1DI4,   phen_active);

  // Snow burial (SatellitePhenologyMod.F90:374-390). frac_sno is the BULK
  // fraction, not frac_sno_eff -- ELM's associate binds col_ws%frac_sno.
  DECLARE_DEVICE_VIEW(1DI4,   patch_column);
  DECLARE_DEVICE_VIEW(1DReal, woody);
  DECLARE_DEVICE_VIEW(1DReal, snow_depth);
  DECLARE_DEVICE_VIEW(1DReal, frac_sno);

  DECLARE_DEVICE_VIEW(1DReal, elai);
  DECLARE_DEVICE_VIEW(1DReal, esai);
  DECLARE_DEVICE_VIEW(1DReal, htop);
  // Optional: the interpolated TLAI/TSAI before snow burial (history only).
  DECLARE_DEVICE_VIEW(1DReal, tlai);
  DECLARE_DEVICE_VIEW(1DReal, tsai);
  DECLARE_DEVICE_VIEW(1DI4,   frac_veg_nosno);
};

} // namespace ELMXX

#endif // ELMXX_SATELLITE_PHENOLOGY_DATA_H
