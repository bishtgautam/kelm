#ifndef KELM_DYN_CROP_DATA_H
#define KELM_DYN_CROP_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// @file DynCropData.h
/// Transient crop areas (ELM dyncropFileMod): the column weights in force.
/// Restarted: the natural landunit's weight depends on the path at roundoff,
/// and the step after a restart needs the weights before its change.
/// The *_hist sums over the open history record are restarted with it.
/// Allocated with the first kELMSetDynPftSlices of a crop run.
struct DynCropData {
  DECLARE_DEVICE_VIEW(1DReal, wt_nat)  // ELM: col_pp%wtgcell of the natural column
  DECLARE_DEVICE_VIEW(1DReal, wt_crop) // ELM: col_pp%wtgcell of a crop column

  // Sums over the record's steps, for the mean PCT_LANDUNIT and PCT_CFT.
  DECLARE_DEVICE_VIEW(1DReal, wt_nat_hist)  // ELM: subgrid_weights_diagnostics%pct_landunit, soil
  DECLARE_DEVICE_VIEW(1DReal, wt_crop_hist) // ELM: subgrid_weights_diagnostics%pct_landunit, crop: one column's part
  DECLARE_DEVICE_VIEW(1DReal, wtlunit_hist) // ELM: subgrid_weights_diagnostics%pct_cft

  DynCropData() = default;
  DynCropData(int numNat, int numCrop) {
    ALLOCATE_DEVICE_VIEW(wt_nat, Array1DReal, numNat)
    ALLOCATE_DEVICE_VIEW(wt_crop, Array1DReal, numCrop)
    ALLOCATE_DEVICE_VIEW(wt_nat_hist, Array1DReal, numNat)
    ALLOCATE_DEVICE_VIEW(wt_crop_hist, Array1DReal, numCrop)
    ALLOCATE_DEVICE_VIEW(wtlunit_hist, Array1DReal, numCrop)
  }
};

} // namespace KELM

#endif // KELM_DYN_CROP_DATA_H
