#ifndef KELM_VEGETATION_DATA_TYPE_IMPL_H
#define KELM_VEGETATION_DATA_TYPE_IMPL_H

/// @file VegetationDataTypeImpl.h
/// Summary routines of ELM's VegetationDataType that BGC calls mid-step,
/// kELM BGC plan B4 group (g).

#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// No crop: the grain terms (crop_prog and iscft) are never added.
// ELM: VegetationDataType :: veg_cf_summary_for_ch4 (the patch loop)
KOKKOS_INLINE_FUNCTION
void VegCfSummaryForCh4Patch(int p, const VegCarbonFlux &cf) {
  const VegElementFlux &v = cf.base;
  cf.agnpp(p) = v.pool_to_leaf(p) + v.leaf_xfer_to_leaf(p) + v.pool_to_livestem(p) + v.livestem_xfer_to_livestem(p) +
                v.pool_to_deadstem(p) + v.deadstem_xfer_to_deadstem(p);
  cf.bgnpp(p) = v.pool_to_froot(p) + v.froot_xfer_to_froot(p) + v.pool_to_livecroot(p) +
                v.livecroot_xfer_to_livecroot(p) + v.pool_to_deadcroot(p) + v.deadcroot_xfer_to_deadcroot(p);
  cf.agwdnpp(p) =
      v.pool_to_livestem(p) + v.livestem_xfer_to_livestem(p) + v.pool_to_deadstem(p) + v.deadstem_xfer_to_deadstem(p);
}

}  // namespace KELM

#endif
