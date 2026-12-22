#ifndef KELM_CROP_HARVEST_POOLS_IMPL_H
#define KELM_CROP_HARVEST_POOLS_IMPL_H

/// @file CropHarvestPoolsImpl.h
/// Decay of the crop product pool (ELM CropHarvestPoolsMod), kELM BGC plan
/// B4 group (f). ELM calls it whatever use_crop is; with no crop the pool
/// stays at its initial value less this decay.

#include "data_types/BgcElementData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Decay of the 1-year crop product pool of one element (literal as above).
// ELM: CropHarvestPoolsMod :: CropHarvestPools (per element)
KOKKOS_INLINE_FUNCTION
void CropHarvestPoolsColumn(int c, double dt, const ColElementState &s, const ColElementFlux &f) {
  const double kprod1 = static_cast<double>(7.2e-9f);
  f.prod1_loss(c) = s.prod1(c) * kprod1;
  s.prod1(c) = s.prod1(c) - f.prod1_loss(c) * dt;
}

/// The crop surface: the column's harvest flux enters the pool, in ELM's
/// one expression (prod1 + hrv*dt - loss*dt).
// ELM: CropHarvestPoolsMod :: CropHarvestPools (per element, with hrv_crop*_to_prod1*)
KOKKOS_INLINE_FUNCTION
void CropHarvestPoolsColumn(int c, double dt, const ColElementState &s, const ColElementFlux &f,
                            double hrv_crop_to_prod1) {
  const double kprod1 = static_cast<double>(7.2e-9f);
  f.prod1_loss(c) = s.prod1(c) * kprod1;
  s.prod1(c) = s.prod1(c) + hrv_crop_to_prod1 * dt - f.prod1_loss(c) * dt;
}

}  // namespace KELM

#endif
