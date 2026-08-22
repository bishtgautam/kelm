/// @file ForcingDerivedData.h
/// View-aliasing struct for quantities derived from the atmospheric forcing.
#ifndef ELMXX_FORCING_DERIVED_DATA_H
#define ELMXX_FORCING_DERIVED_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

struct ForcingDerivedData {
  int numColumns = 0;
  double jday = 0.0;      // Julian calendar day, 1.xx to 365.xx (nextsw_cday)
  double declin = 0.0;    // solar declination [radians]
  bool compute_rho = true;

  DECLARE_DEVICE_VIEW(1DReal, forc_t);      // in
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot);   // in
  DECLARE_DEVICE_VIEW(1DReal, forc_q);      // in
  DECLARE_DEVICE_VIEW(1DReal, lat_rad);     // in, static
  DECLARE_DEVICE_VIEW(1DReal, lon_rad);     // in, static

  DECLARE_DEVICE_VIEW(1DReal, forc_rho);    // out
  DECLARE_DEVICE_VIEW(1DReal, coszen);      // out
};

} // namespace ELMXX

#endif // ELMXX_FORCING_DERIVED_DATA_H
