/// @file PhotosynForcingData.h
/// View-aliasing struct for the photosynthesis forcing terms.
#ifndef KELM_PHOTOSYN_FORCING_DATA_H
#define KELM_PHOTOSYN_FORCING_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

struct PhotosynForcingData {
  int numPatches = 0;
  int nstep = 0;
  int t10_period = 0;
  double declin = 0.0;
  double co2_ppmv = 0.0;       // every cell's CO2, unless co2_per_cell
  bool co2_per_cell = false;   // CO2 from co2_cell, by the column's gridcell

  DECLARE_DEVICE_VIEW(1DI4,   patch_column);
  DECLARE_DEVICE_VIEW(1DReal, lat_rad);
  DECLARE_DEVICE_VIEW(1DReal, max_dayl);
  DECLARE_DEVICE_VIEW(1DReal, t_ref2m);
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot);   // per COLUMN
  DECLARE_DEVICE_VIEW(1DI4,   col_gridcell); // ELM: col_pp%gridcell — per COLUMN; read with co2_per_cell only
  DECLARE_DEVICE_VIEW(1DReal, co2_cell);     // ELM: x2l Sa_co2diag (co2_ppmv_val) — per CELL [ppmv]; read with co2_per_cell only

  DECLARE_DEVICE_VIEW(1DReal, t10);         // in/out: running mean
  DECLARE_DEVICE_VIEW(1DReal, dayl_factor);
  DECLARE_DEVICE_VIEW(1DReal, oair);
  DECLARE_DEVICE_VIEW(1DReal, cair);
};

} // namespace KELM

#endif // KELM_PHOTOSYN_FORCING_DATA_H
