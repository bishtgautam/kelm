#ifndef KELM_PHOTOSYNTHESIS_CN_DATA_H
#define KELM_PHOTOSYNTHESIS_CN_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// The converged leaf photosynthesis and maintenance respiration of each
/// canopy half, from CanopyFluxes' last Photosynthesis calls: what BGC's
/// GPP (psn*_to_cpool) and leaf respiration read in the same step (B7a).
///
/// kELM-only: outside data_types/, so the restart registry generator does
/// not see it. ELM zeroes psn every step (photosyns_vars_TimeStepInit) and
/// CanopyFluxes sets psn and lmr on vegetated patches before BGC reads
/// them. A leafless patch keeps an old lmr, which BGC multiplies by its
/// zero laisun/laisha, so nothing that matters carries across a step. Allocated only in BGC mode (kELMAllocateBgc); empty in SP, and
/// then CanopyFluxes writes nothing. Indexed by natural patch.
struct PhotosynthesisCNData {
  DECLARE_DEVICE_VIEW(1DReal, psnsun)  // ELM: photosyns_vars%psnsun_patch — sunlit leaf photosynthesis [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, psnsha)  // ELM: photosyns_vars%psnsha_patch — shaded leaf photosynthesis [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, lmrsun)  // ELM: photosyns_vars%lmrsun_patch — sunlit leaf maintenance respiration [umol CO2/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, lmrsha)  // ELM: photosyns_vars%lmrsha_patch — shaded leaf maintenance respiration [umol CO2/m2/s]

  void Allocate(int n) {
    ALLOCATE_DEVICE_VIEW(psnsun, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(psnsha, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(lmrsun, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(lmrsha, Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_PHOTOSYNTHESIS_CN_DATA_H
