#ifndef KELM_NITROGEN_STATE_UPDATE2_IMPL_H
#define KELM_NITROGEN_STATE_UPDATE2_IMPL_H

/// @file NitrogenStateUpdate2Impl.h
/// Nitrogen state update from gap mortality (ELM NitrogenStateUpdate2Mod),
/// kELM BGC plan B4 group (f), on the shared kernels of
/// CarbonStateUpdate2Impl.h. NitrogenStateUpdate2h is not ported (see there).

#include "biogeochem/CarbonStateUpdate2Impl.h"

namespace KELM {

// ELM: NitrogenStateUpdate2Mod :: NitrogenStateUpdate2 (the patch loop)
KOKKOS_INLINE_FUNCTION
void NitrogenStateUpdate2Patch(int p, const BgcPatchData &pat, double dt) {
  StateUpdate2Element(p, dt, pat.ns.base, pat.nf.base);
  pat.ns.nutrient.retrans(p) = pat.ns.nutrient.retrans(p) - pat.nf.nutrient.m_retrans_to_litter(p) * dt;
}

}  // namespace KELM

#endif
