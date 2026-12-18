#ifndef KELM_NITROGEN_STATE_UPDATE3_IMPL_H
#define KELM_NITROGEN_STATE_UPDATE3_IMPL_H

/// @file NitrogenStateUpdate3Impl.h
/// Nitrogen state update from leaching and fire (ELM
/// NitrogenStateUpdate3Mod), kELM BGC plan B4 group (h). No erosion
/// (ero_ccycle is .false.), no PFLOTRAN. ELM subtracts every plant flux to
/// fire before every flux to litter; each pool sees only its own two
/// fluxes, in the same order as carbon's, so the plant part shares
/// NutrientStateUpdate3Patch with phosphorus.

#include "biogeochem/CarbonStateUpdate3Impl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Fire out of one nutrient's plant pools (N or P).
// kELM-only: the patch loop of Nitrogen/PhosphorusStateUpdate3
KOKKOS_INLINE_FUNCTION
void NutrientStateUpdate3Patch(int p, double dt, const VegElementState &s, const VegElementFlux &v,
                               const VegNutrientState &ns, const VegNutrientFlux &nf) {
  s.leaf(p) = s.leaf(p) - v.m_leaf_to_fire(p) * dt;
  s.froot(p) = s.froot(p) - v.m_froot_to_fire(p) * dt;
  s.livestem(p) = s.livestem(p) - v.m_livestem_to_fire(p) * dt;
  s.deadstem(p) = s.deadstem(p) - v.m_deadstem_to_fire(p) * dt;
  s.livecroot(p) = s.livecroot(p) - v.m_livecroot_to_fire(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - v.m_deadcroot_to_fire(p) * dt;
  s.leaf(p) = s.leaf(p) - v.m_leaf_to_litter_fire(p) * dt;
  s.froot(p) = s.froot(p) - v.m_froot_to_litter_fire(p) * dt;
  s.livestem(p) = s.livestem(p) - v.m_livestem_to_litter_fire(p) * dt;
  s.deadstem(p) = s.deadstem(p) - v.m_deadstem_to_litter_fire(p) * dt;
  s.livecroot(p) = s.livecroot(p) - v.m_livecroot_to_litter_fire(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - v.m_deadcroot_to_litter_fire(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - v.m_leaf_storage_to_fire(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - v.m_froot_storage_to_fire(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - v.m_livestem_storage_to_fire(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - v.m_deadstem_storage_to_fire(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - v.m_livecroot_storage_to_fire(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - v.m_deadcroot_storage_to_fire(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - v.m_leaf_storage_to_litter_fire(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - v.m_froot_storage_to_litter_fire(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - v.m_livestem_storage_to_litter_fire(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - v.m_deadstem_storage_to_litter_fire(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - v.m_livecroot_storage_to_litter_fire(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - v.m_deadcroot_storage_to_litter_fire(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - v.m_leaf_xfer_to_fire(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - v.m_froot_xfer_to_fire(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - v.m_livestem_xfer_to_fire(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - v.m_deadstem_xfer_to_fire(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - v.m_livecroot_xfer_to_fire(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - v.m_deadcroot_xfer_to_fire(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - v.m_leaf_xfer_to_litter_fire(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - v.m_froot_xfer_to_litter_fire(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - v.m_livestem_xfer_to_litter_fire(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - v.m_deadstem_xfer_to_litter_fire(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - v.m_livecroot_xfer_to_litter_fire(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - v.m_deadcroot_xfer_to_litter_fire(p) * dt;
  ns.retrans(p) = ns.retrans(p) - nf.m_retrans_to_fire(p) * dt;
  ns.retrans(p) = ns.retrans(p) - nf.m_retrans_to_litter_fire(p) * dt;
  s.pool(p) = s.pool(p) - v.m_pool_to_fire(p) * dt;
  s.pool(p) = s.pool(p) - v.m_pool_to_litter_fire(p) * dt;
}

/// Leaching and runoff out of soil NO3, then fire (StateUpdate3Column).
// ELM: NitrogenStateUpdate3Mod :: NitrogenStateUpdate3 (the column loops)
KOKKOS_INLINE_FUNCTION
void NitrogenStateUpdate3Column(int c, int nlevdecomp, double dt, const ColNitrogenState &ns,
                                const ColNitrogenFlux &nf) {
  for (int j = 0; j < nlevdecomp; ++j) {
    ns.smin_no3_vr(c, j) =
        Kokkos::fmax(ns.smin_no3_vr(c, j) - (nf.smin_no3_leached_vr(c, j) + nf.smin_no3_runoff_vr(c, j)) * dt, 0.0);
    ns.sminn_vr(c, j) = ns.smin_no3_vr(c, j) + ns.smin_nh4_vr(c, j);
  }
  StateUpdate3Column(c, nlevdecomp, dt, ns.base, nf.base);
}

}  // namespace KELM

#endif
