#ifndef KELM_DYN_PFT_DATA_H
#define KELM_DYN_PFT_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// @file DynPftData.h
/// Transient land use on the natural patches (ELM dyn_subgrid): the two
/// yearly weight slices, the water flux of a weight change, and copies of
/// what an inactive patch must keep. Allocated by the first
/// kELMSetDynPftSlices; without it every view is empty and nothing changes.
struct DynPftData {
  // Weights on the column of the years bracketing the date, as fractions.
  DECLARE_DEVICE_VIEW(1DReal, wt_lower) // ELM: dynpftFileMod wtpatch%data_at_tlower
  DECLARE_DEVICE_VIEW(1DReal, wt_upper) // ELM: dynpftFileMod wtpatch%data_at_tupper
  // Sum of the weights over the history interval's steps (PCT_NAT_PFT mean).
  DECLARE_DEVICE_VIEW(1DReal, wtcol_hist) // kELM-only: ELM averages the field through histFileMod

  // The canopy water a column gains by the step's weight change [mm/s], and
  // the runoff history reports: total runoff less that gain [mm/s].
  DECLARE_DEVICE_VIEW(1DReal, qflx_liq_dynbal) // ELM: grc_wf%qflx_liq_dynbal, per natural column
  DECLARE_DEVICE_VIEW(1DReal, qflx_rofliq)     // ELM: lnd2atm_vars%qflx_rofliq_grc, per natural column

  // ELM's filters skip an inactive patch, so its state stands still. kELM's
  // kernels run on every patch: these copies, taken at the start of the step,
  // are put back before SurfaceAlbedo (which ELM does run on inactive patches).
  DECLARE_DEVICE_VIEW(1DReal, keep_elai)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_esai)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_tlai)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_tsai)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_htop)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_h2ocan)  // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_fwet)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_fsun)    // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_t_veg)   // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_t_ref2m) // kELM-only:
  DECLARE_DEVICE_VIEW(1DI4, keep_frac_veg_nosno) // kELM-only:

  DynPftData() = default;

  DynPftData(int numColumns, int numPatches) {
    ALLOCATE_DEVICE_VIEW(wt_lower, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(wt_upper, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(wtcol_hist, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(qflx_liq_dynbal, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rofliq, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(keep_elai, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_esai, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_tlai, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_tsai, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_htop, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_h2ocan, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_fwet, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_fsun, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_t_veg, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW(keep_t_ref2m, Array1DReal, numPatches)
    ALLOCATE_DEVICE_VIEW_INT(keep_frac_veg_nosno, Array1DI4, numPatches)
  }
};

} // namespace KELM

#endif // KELM_DYN_PFT_DATA_H
