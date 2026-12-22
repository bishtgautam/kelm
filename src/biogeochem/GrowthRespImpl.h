#ifndef KELM_GROWTH_RESP_IMPL_H
#define KELM_GROWTH_RESP_IMPL_H

/// @file GrowthRespImpl.h
/// Growth respiration (ELM GrowthRespMod) and the root respiration sum
/// that follows it (ELM VegetationDataType :: veg_cf_summary_rr), kELM BGC
/// plan B4 group (d); the crop branch is crop plan C8's.

#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// iscft: a prognostic crop patch; cr (written only then) its crop members.
/// ELM's transfer_grain_gr is always 0 and has no member.
// ELM: GrowthRespMod :: GrowthResp
KOKKOS_INLINE_FUNCTION
void GrowthRespPatch(int p, const VegCarbonFlux &cf, bool woody, double grperc, double grpnow, bool iscft,
                     const CropCarbonFlux &cr) {
  const VegElementFlux &b = cf.base;
  if (iscft) {
    cf.cpool_livestem_gr(p) = b.pool_to_livestem(p) * grperc;
    cf.cpool_livestem_storage_gr(p) = b.pool_to_livestem_storage(p) * grperc * grpnow;
    cf.transfer_livestem_gr(p) = b.livestem_xfer_to_livestem(p) * grperc * (1.0 - grpnow);
    cr.cpool_grain_gr(p) = cr.base.pool_to_grain(p) * grperc;
    cr.cpool_grain_storage_gr(p) = cr.base.pool_to_grain_storage(p) * grperc * grpnow;
  }
  cf.cpool_leaf_gr(p) = b.pool_to_leaf(p) * grperc;
  cf.cpool_leaf_storage_gr(p) = b.pool_to_leaf_storage(p) * grperc * grpnow;
  cf.transfer_leaf_gr(p) = b.leaf_xfer_to_leaf(p) * grperc * (1.0 - grpnow);
  cf.cpool_froot_gr(p) = b.pool_to_froot(p) * grperc;
  cf.cpool_froot_storage_gr(p) = b.pool_to_froot_storage(p) * grperc * grpnow;
  cf.transfer_froot_gr(p) = b.froot_xfer_to_froot(p) * grperc * (1.0 - grpnow);
  if (woody) {
    cf.cpool_livestem_gr(p) = b.pool_to_livestem(p) * grperc;
    cf.cpool_livestem_storage_gr(p) = b.pool_to_livestem_storage(p) * grperc * grpnow;
    cf.transfer_livestem_gr(p) = b.livestem_xfer_to_livestem(p) * grperc * (1.0 - grpnow);
    cf.cpool_deadstem_gr(p) = b.pool_to_deadstem(p) * grperc;
    cf.cpool_deadstem_storage_gr(p) = b.pool_to_deadstem_storage(p) * grperc * grpnow;
    cf.transfer_deadstem_gr(p) = b.deadstem_xfer_to_deadstem(p) * grperc * (1.0 - grpnow);
    cf.cpool_livecroot_gr(p) = b.pool_to_livecroot(p) * grperc;
    cf.cpool_livecroot_storage_gr(p) = b.pool_to_livecroot_storage(p) * grperc * grpnow;
    cf.transfer_livecroot_gr(p) = b.livecroot_xfer_to_livecroot(p) * grperc * (1.0 - grpnow);
    cf.cpool_deadcroot_gr(p) = b.pool_to_deadcroot(p) * grperc;
    cf.cpool_deadcroot_storage_gr(p) = b.pool_to_deadcroot_storage(p) * grperc * grpnow;
    cf.transfer_deadcroot_gr(p) = b.deadcroot_xfer_to_deadcroot(p) * grperc * (1.0 - grpnow);
  }
}

/// Root respiration of one patch, summed in ELM's order.
// ELM: VegetationDataType :: veg_cf_summary_rr (the patch loop)
KOKKOS_INLINE_FUNCTION
void VegCfSummaryRrPatch(int p, const VegCarbonFlux &cf) {
  cf.rr(p) = cf.froot_mr(p) + cf.cpool_froot_gr(p) + cf.cpool_livecroot_gr(p) + cf.cpool_deadcroot_gr(p) +
             cf.transfer_froot_gr(p) + cf.transfer_livecroot_gr(p) + cf.transfer_deadcroot_gr(p) +
             cf.cpool_froot_storage_gr(p) + cf.cpool_livecroot_storage_gr(p) + cf.cpool_deadcroot_storage_gr(p);
}

}  // namespace KELM

#endif
