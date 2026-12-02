#ifndef KELM_FRICTION_VELOCITY_DATA_H
#define KELM_FRICTION_VELOCITY_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// FrictionVelocity outputs kept for the coupler export (Lnd2Atm.cpp) and,
/// u10 and fv, for the dust model (DUST.cpp).
///
/// kELM-only: a container of its own, outside data_types/, so the restart
/// registry generator (tools/gen_restart_registry.py) does not see it and
/// these views are neither written nor read. Each step's flux kernels set
/// them before anything reads them; a continue run's first export comes
/// from the export table its restart carries (rst:lnd2atm), not from here.
/// Indexed by patch (natural, lake) or by urban landunit (urban: ELM's
/// landunit_index form, one value for every patch of the landunit).
struct FrictionVelocityDiagData {
  DECLARE_DEVICE_VIEW(1DReal, u10_elm)  // ELM: frictionvel_vars%u10_elm_patch — 10-m wind, gustiness removed [m/s]
  DECLARE_DEVICE_VIEW(1DReal, fv)       // ELM: frictionvel_vars%fv_patch — friction velocity [m/s]
  DECLARE_DEVICE_VIEW(1DReal, u10)      // ELM: frictionvel_vars%u10_patch — 10-m wind for the dust model [m/s]

  void Allocate(int n) {
    ALLOCATE_DEVICE_VIEW(u10_elm, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(fv, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(u10, Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_FRICTION_VELOCITY_DATA_H
