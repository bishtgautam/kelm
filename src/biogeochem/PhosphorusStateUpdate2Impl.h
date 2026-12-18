#ifndef KELM_PHOSPHORUS_STATE_UPDATE2_IMPL_H
#define KELM_PHOSPHORUS_STATE_UPDATE2_IMPL_H

/// @file PhosphorusStateUpdate2Impl.h
/// Phosphorus state update from gap mortality (ELM PhosphorusStateUpdate2Mod),
/// kELM BGC plan B4 group (f), on the shared kernels of
/// CarbonStateUpdate2Impl.h. PhosphorusStateUpdate2h is not ported (see there).

#include "biogeochem/CarbonStateUpdate2Impl.h"

namespace KELM {

// ELM: PhosphorusStateUpdate2Mod :: PhosphorusStateUpdate2 (the patch loop)
KOKKOS_INLINE_FUNCTION
void PhosphorusStateUpdate2Patch(int p, const BgcPatchData &pat, double dt) {
  StateUpdate2Element(p, dt, pat.ps.base, pat.pf.base);
  pat.ps.nutrient.retrans(p) = pat.ps.nutrient.retrans(p) - pat.pf.nutrient.m_retrans_to_litter(p) * dt;
}

}  // namespace KELM

#endif
