#ifndef KELM_CH4_CONDUCTANCE_DATA_H
#define KELM_CH4_CONDUCTANCE_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// The ground-to-air tracer conductance the CH4 model reads (B7a), set by
/// BareGroundFluxes (1/raw) or CanopyFluxes (1/(raw_above+raw_below), at the
/// converged iteration) on the natural patches they run.
///
/// kELM-only: outside data_types/, so not restarted. ELM does not restart
/// it either: the flux kernels set it each step before CH4 reads it.
/// Allocated only in BGC mode (kELMAllocateBgc); empty in SP, and then the
/// flux kernels write nothing. Indexed by natural patch.
struct CH4ConductanceData {
  DECLARE_DEVICE_VIEW(1DReal, grnd_ch4_cond)  // ELM: ch4_vars%grnd_ch4_cond_patch — tracer conductance for boundary layer [m/s]

  void Allocate(int n) { ALLOCATE_DEVICE_VIEW(grnd_ch4_cond, Array1DReal, n) }
};

} // namespace KELM

#endif // KELM_CH4_CONDUCTANCE_DATA_H
