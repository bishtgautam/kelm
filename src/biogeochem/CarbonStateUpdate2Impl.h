#ifndef KELM_CARBON_STATE_UPDATE2_IMPL_H
#define KELM_CARBON_STATE_UPDATE2_IMPL_H

/// @file CarbonStateUpdate2Impl.h
/// State update from gap mortality (ELM CarbonStateUpdate2Mod), kELM BGC
/// plan B4 group (f). The column and plant statements are the same for C, N
/// and P on the element base structs (R6a), so the shared kernels live here
/// and Nitrogen/PhosphorusStateUpdate2Impl.h call them; N and P differ from
/// C only by retrans in place of growth respiration storage.
///
/// CarbonStateUpdate2h and its twins are not ported: they apply only the
/// harvest fluxes, which CNHarvest alone sets, and the supported
/// configuration has no harvest, so every one is 0 and the update is the
/// identity (x - 0*dt == x).

#include "biogeochem/CarbonStateUpdate1Impl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: elm_varpar i_cwd (4), as a 0-based pool slot
constexpr int I_CWD = 3;

/// Gap mortality litter onto one element's decomposing pools of column c.
// kELM-only: the column loop ELM repeats in Carbon/Nitrogen/PhosphorusStateUpdate2
KOKKOS_INLINE_FUNCTION
void StateUpdate2Column(int c, int nlevdecomp, double dt, const ColElementState &s, const ColElementFlux &f) {
  for (int j = 0; j < nlevdecomp; ++j) {
    s.decomp_pools_vr(c, j, I_MET_LIT) = s.decomp_pools_vr(c, j, I_MET_LIT) + f.gap_mortality_to_litr_met(c, j) * dt;
    s.decomp_pools_vr(c, j, I_CEL_LIT) = s.decomp_pools_vr(c, j, I_CEL_LIT) + f.gap_mortality_to_litr_cel(c, j) * dt;
    s.decomp_pools_vr(c, j, I_LIG_LIT) = s.decomp_pools_vr(c, j, I_LIG_LIT) + f.gap_mortality_to_litr_lig(c, j) * dt;
    s.decomp_pools_vr(c, j, I_CWD) = s.decomp_pools_vr(c, j, I_CWD) + f.gap_mortality_to_cwd(c, j) * dt;
  }
}

/// Gap mortality out of one element's plant pools.
// kELM-only: the patch loop ELM repeats in Carbon/Nitrogen/PhosphorusStateUpdate2
KOKKOS_INLINE_FUNCTION
void StateUpdate2Element(int p, double dt, const VegElementState &s, const VegElementFlux &f) {
  s.leaf(p) = s.leaf(p) - f.m_leaf_to_litter(p) * dt;
  s.froot(p) = s.froot(p) - f.m_froot_to_litter(p) * dt;
  s.livestem(p) = s.livestem(p) - f.m_livestem_to_litter(p) * dt;
  s.deadstem(p) = s.deadstem(p) - f.m_deadstem_to_litter(p) * dt;
  s.livecroot(p) = s.livecroot(p) - f.m_livecroot_to_litter(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - f.m_deadcroot_to_litter(p) * dt;
  s.pool(p) = s.pool(p) - f.m_pool_to_litter(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - f.m_leaf_storage_to_litter(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - f.m_froot_storage_to_litter(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - f.m_livestem_storage_to_litter(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - f.m_deadstem_storage_to_litter(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - f.m_livecroot_storage_to_litter(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - f.m_deadcroot_storage_to_litter(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - f.m_leaf_xfer_to_litter(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - f.m_froot_xfer_to_litter(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - f.m_livestem_xfer_to_litter(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - f.m_deadstem_xfer_to_litter(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - f.m_livecroot_xfer_to_litter(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - f.m_deadcroot_xfer_to_litter(p) * dt;
}

// ELM: CarbonStateUpdate2Mod :: CarbonStateUpdate2 (the patch loop)
KOKKOS_INLINE_FUNCTION
void CarbonStateUpdate2Patch(int p, const BgcPatchData &pat, double dt) {
  StateUpdate2Element(p, dt, pat.cs.base, pat.cf.base);
  pat.cs.gresp_storage(p) = pat.cs.gresp_storage(p) - pat.cf.m_gresp_storage_to_litter(p) * dt;
  pat.cs.gresp_xfer(p) = pat.cs.gresp_xfer(p) - pat.cf.m_gresp_xfer_to_litter(p) * dt;
}

}  // namespace KELM

#endif
