#ifndef KELM_CARBON_STATE_UPDATE3_IMPL_H
#define KELM_CARBON_STATE_UPDATE3_IMPL_H

/// @file CarbonStateUpdate3Impl.h
/// Carbon state update from fire (ELM CarbonStateUpdate3Mod), kELM BGC
/// plan B4 group (g). No erosion (ero_ccycle is .false.). The column part
/// is the same for C, N and P (R6a) and NitrogenStateUpdate3 and
/// PhosphorusStateUpdate3 will reuse it; their plant part subtracts the
/// fluxes in another order (every flux to fire first, then every flux to
/// litter), so it is not shared with C's.

#include "biogeochem/CarbonStateUpdate1Impl.h"
#include "biogeochem/CarbonStateUpdate2Impl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Fire litter onto, and burned pools out of, one element's decomposing pools.
// kELM-only: the column loops ELM repeats in Carbon/Nitrogen/PhosphorusStateUpdate3
KOKKOS_INLINE_FUNCTION
void StateUpdate3Column(int c, int nlevdecomp, double dt, const ColElementState &s, const ColElementFlux &f) {
  for (int j = 0; j < nlevdecomp; ++j) {
    s.decomp_pools_vr(c, j, I_CWD) = s.decomp_pools_vr(c, j, I_CWD) + f.fire_mortality_to_cwd(c, j) * dt;
    s.decomp_pools_vr(c, j, I_MET_LIT) = s.decomp_pools_vr(c, j, I_MET_LIT) + f.m_to_litr_met_fire(c, j) * dt;
    s.decomp_pools_vr(c, j, I_CEL_LIT) = s.decomp_pools_vr(c, j, I_CEL_LIT) + f.m_to_litr_cel_fire(c, j) * dt;
    s.decomp_pools_vr(c, j, I_LIG_LIT) = s.decomp_pools_vr(c, j, I_LIG_LIT) + f.m_to_litr_lig_fire(c, j) * dt;
  }
  for (int l = 0; l < DECOMP_CN_NPOOLS; ++l)
    for (int j = 0; j < nlevdecomp; ++j)
      s.decomp_pools_vr(c, j, l) = s.decomp_pools_vr(c, j, l) - f.m_decomp_pools_to_fire_vr(c, j, l) * dt;
}

// ELM: CarbonStateUpdate3Mod :: CarbonStateUpdate3 (the patch loop)
KOKKOS_INLINE_FUNCTION
void CarbonStateUpdate3Patch(int p, const BgcPatchData &pat, double dt) {
  const VegElementState &s = pat.cs.base;
  const VegElementFlux &v = pat.cf.base;
  s.leaf(p) = s.leaf(p) - v.m_leaf_to_fire(p) * dt;
  s.leaf(p) = s.leaf(p) - v.m_leaf_to_litter_fire(p) * dt;
  s.froot(p) = s.froot(p) - v.m_froot_to_fire(p) * dt;
  s.froot(p) = s.froot(p) - v.m_froot_to_litter_fire(p) * dt;
  s.livestem(p) = s.livestem(p) - v.m_livestem_to_fire(p) * dt;
  s.livestem(p) = s.livestem(p) - v.m_livestem_to_litter_fire(p) * dt;
  s.deadstem(p) = s.deadstem(p) - v.m_deadstem_to_fire(p) * dt;
  s.deadstem(p) = s.deadstem(p) - v.m_deadstem_to_litter_fire(p) * dt;
  s.livecroot(p) = s.livecroot(p) - v.m_livecroot_to_fire(p) * dt;
  s.livecroot(p) = s.livecroot(p) - v.m_livecroot_to_litter_fire(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - v.m_deadcroot_to_fire(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - v.m_deadcroot_to_litter_fire(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - v.m_leaf_storage_to_fire(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - v.m_leaf_storage_to_litter_fire(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - v.m_froot_storage_to_fire(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - v.m_froot_storage_to_litter_fire(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - v.m_livestem_storage_to_fire(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - v.m_livestem_storage_to_litter_fire(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - v.m_deadstem_storage_to_fire(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - v.m_deadstem_storage_to_litter_fire(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - v.m_livecroot_storage_to_fire(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - v.m_livecroot_storage_to_litter_fire(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - v.m_deadcroot_storage_to_fire(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - v.m_deadcroot_storage_to_litter_fire(p) * dt;
  pat.cs.gresp_storage(p) = pat.cs.gresp_storage(p) - pat.cf.m_gresp_storage_to_fire(p) * dt;
  pat.cs.gresp_storage(p) = pat.cs.gresp_storage(p) - pat.cf.m_gresp_storage_to_litter_fire(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - v.m_leaf_xfer_to_fire(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - v.m_leaf_xfer_to_litter_fire(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - v.m_froot_xfer_to_fire(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - v.m_froot_xfer_to_litter_fire(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - v.m_livestem_xfer_to_fire(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - v.m_livestem_xfer_to_litter_fire(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - v.m_deadstem_xfer_to_fire(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - v.m_deadstem_xfer_to_litter_fire(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - v.m_livecroot_xfer_to_fire(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - v.m_livecroot_xfer_to_litter_fire(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - v.m_deadcroot_xfer_to_fire(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - v.m_deadcroot_xfer_to_litter_fire(p) * dt;
  pat.cs.gresp_xfer(p) = pat.cs.gresp_xfer(p) - pat.cf.m_gresp_xfer_to_fire(p) * dt;
  pat.cs.gresp_xfer(p) = pat.cs.gresp_xfer(p) - pat.cf.m_gresp_xfer_to_litter_fire(p) * dt;
  s.pool(p) = s.pool(p) - v.m_pool_to_fire(p) * dt;
  s.pool(p) = s.pool(p) - v.m_pool_to_litter_fire(p) * dt;
}

}  // namespace KELM

#endif
