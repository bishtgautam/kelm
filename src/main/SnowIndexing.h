/// @file SnowIndexing.h
/// The snow layer index convention, in one place (H7).
///
/// Slot 0 is the SOIL-ADJACENT snow layer (ELM's j = 0); slot |snl|-1 is the
/// top layer (ELM's j = snl+1). Active slots are the contiguous range
/// 0 .. |snl|-1, so "inactive" is simply slot >= |snl| -- there is no sliding
/// window, and no live slot sitting at an offset that varies with snl.
///
///   ELM index j (snl+1 .. 0)  ->  slot -j
///   top slot                  =   -snl - 1
///   toward the soil           =   DECREASING slot
///   toward the surface        =   INCREASING slot
///
/// ELM itself, the diagnostics binary and the _p1 solver layout all use the
/// opposite order, so every crossing of that boundary reflects: the split
/// fan-out/gather, the SoilTemperature expand/collapse, and the setters and
/// getters for the snow-dimensioned arrays.
///
/// z, zi, imelt and swe_old are NLEVTOT arrays shared with the soil column, so
/// they stay in ELM order; index their snow half through ElmSnowSlot().
#ifndef KELM_SNOW_INDEXING_H
#define KELM_SNOW_INDEXING_H

#include "main/Constants.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Snow slot -> the matching index in an ELM-ordered array, and back again
/// (the map is its own inverse).
KOKKOS_INLINE_FUNCTION constexpr int ElmSnowSlot(const int s) {
  return NLEVSNO - 1 - s;
}

/// Reverse the snow layers of a snow-dimensioned (C, NLEVSNO) view in place,
/// converting between ELM's ordering and this one.
// kELM-only: reverses snow-layer order between ELM (top first) and kELM (soil-adjacent first)
template <class ViewT>
inline void FlipSnowLayers(ViewT v, const int numColumns) {
  Kokkos::parallel_for("FlipSnowLayers", numColumns, KOKKOS_LAMBDA(const int c) {
    for (int j = 0; j < NLEVSNO / 2; ++j) {
      const auto tmp = v(c, j);
      v(c, j) = v(c, NLEVSNO - 1 - j);
      v(c, NLEVSNO - 1 - j) = tmp;
    }
  });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_SNOW_INDEXING_H
