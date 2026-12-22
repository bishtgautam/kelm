#ifndef KELM_PHOSPHORUS_STATE_UPDATE1_IMPL_H
#define KELM_PHOSPHORUS_STATE_UPDATE1_IMPL_H

/// @file PhosphorusStateUpdate1Impl.h
/// Phosphorus state update (ELM PhosphorusStateUpdate1Mod), kELM BGC plan
/// B4 group (d). Its statements are the N ones on P members, so it calls the
/// shared kernels of NitrogenStateUpdate1Impl.h. Unlike N, the only soil
/// mineral P change here is the crops' fertilizer. No FATES, no BeTR, nu_com = 'RD',
/// NFIX_PTASE_plant and forest_fert_exp off.

#include "biogeochem/NitrogenStateUpdate1Impl.h"

namespace KELM {

// ELM: PhosphorusStateUpdate1Mod :: PhosphorusStateUpdate1 (the column loops)
KOKKOS_INLINE_FUNCTION
void PhosphorusStateUpdate1Column(int c, const BgcColumnData &col, const DecompCascadeCon &con, int nlevdecomp,
                                  int ntrans, double dt, bool crop, const CropColumnData &cc) {
  for (int j = 0; j < nlevdecomp; ++j) LitterSourceSinkUpdate1(c, j, col.pf.base, dt);
  if (crop)
    for (int j = 0; j < nlevdecomp; ++j)
      col.ps.solutionp_vr(c, j) = col.ps.solutionp_vr(c, j) + cc.fert_p_to_sminp(c) * dt * col.cnstate.ndep_prof(c, j);
  NutrientSourceSinkUpdate1(c, col.pf.base, col.pf.nutrient, con, nlevdecomp, ntrans, dt);
}

// ELM: PhosphorusStateUpdate1Mod :: PhosphorusStateUpdate1 (the patch loop)
KOKKOS_INLINE_FUNCTION
void PhosphorusStateUpdate1Patch(int p, const BgcPatchData &pat, bool woody, double dt, bool iscft,
                                 const CropPatchData &cr) {
  VegNutrientStateUpdate1(p, woody, dt, pat.ps.base, pat.ps.nutrient, pat.pf.base, pat.pf.nutrient, iscft,
                          cr.ps.base, cr.pf.base, cr.pf.nutrient);
}

}  // namespace KELM

#endif
