#ifndef KELM_WOOD_PRODUCTS_IMPL_H
#define KELM_WOOD_PRODUCTS_IMPL_H

/// @file WoodProductsImpl.h
/// Decay of the wood product pools (ELM WoodProductsMod), kELM BGC plan B4
/// group (f).

#include "data_types/BgcElementData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Decay of the 10- and 100-year wood product pools of one element. ELM's
/// rate literals have no _r8 kind (single precision, then widened). The
/// harvest gains are CNHarvest's, 0 without harvest (prod + 0 == prod).
// ELM: WoodProductsMod :: WoodProducts (per element)
KOKKOS_INLINE_FUNCTION
void WoodProductsColumn(int c, double dt, const ColElementState &s, const ColElementFlux &f, double hrv_to_prod10 = 0.0,
                        double hrv_to_prod100 = 0.0) {
  const double kprod10 = static_cast<double>(7.2e-9f);
  const double kprod100 = static_cast<double>(7.2e-10f);
  f.prod10_loss(c) = s.prod10(c) * kprod10;
  f.prod100_loss(c) = s.prod100(c) * kprod100;
  s.prod10(c) = s.prod10(c) + hrv_to_prod10 * dt;
  s.prod100(c) = s.prod100(c) + hrv_to_prod100 * dt;
  s.prod10(c) = s.prod10(c) - f.prod10_loss(c) * dt;
  s.prod100(c) = s.prod100(c) - f.prod100_loss(c) * dt;
}

}  // namespace KELM

#endif
