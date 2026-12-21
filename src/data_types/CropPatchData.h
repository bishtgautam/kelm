#ifndef KELM_CROP_PATCH_DATA_H
#define KELM_CROP_PATCH_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// The crop-only patch container (crop plan CP-9): members ELM has only on
/// crop patches, indexed by crop patch, the same index as cropPatch.
/// Natural patches never carry them. Allocated with the crop surface
/// (kELMAllocateCrop); empty otherwise, so the restart writer and reader
/// skip it. The irrigation members come first (crop plan C6); CropType, the
/// cnstate crop fields and the grain pools follow with C7-C9.
// kELM-only: ELM keeps these on every patch (veg_wf, crop_vars), zero off crop
struct CropPatchData {
  // -- irrigation (C6): one-way, ELM's tw_irr = .false. The fluxes it
  // produces are on every patch in ELM (veg_wf, zero off crop), so they live
  // in NaturalPatchData; only the state and the per-patch inputs are here.
  DECLARE_DEVICE_VIEW(1DI4, irrigated)           // ELM: pftvarcon irrigated(veg_pp%itype), 0/1
  DECLARE_DEVICE_VIEW(1DI4, irrig_tz_offset)     // ELM: CanopyFluxes local nint(grc_pp%londeg/degpsec) [s]
  DECLARE_DEVICE_VIEW(1DI4, n_irrig_steps_left)  // ELM: veg_wf%n_irrig_steps_left — steps left to irrigate today
  DECLARE_DEVICE_VIEW(1DReal, irrig_rate)        // ELM: veg_wf%irrig_rate — current irrigation rate [mm/s]

  CropPatchData() = default;
  explicit CropPatchData(int n) {
    ALLOCATE_DEVICE_VIEW_INT(irrigated, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(irrig_tz_offset, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(n_irrig_steps_left, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW(irrig_rate, Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_CROP_PATCH_DATA_H
