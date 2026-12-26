#ifndef KELM_DYN_COLUMN_STATE_UPDATER_IMPL_H
#define KELM_DYN_COLUMN_STATE_UPDATER_IMPL_H

#include <Kokkos_Core.hpp>

namespace KELM {

/// @file dynColumnStateUpdaterImpl.h
/// Conserve one column-level state when a cell's column areas change: the
/// shrinking columns' loss, at their unchanged density, spreads evenly over
/// the area the growing columns gain. The n columns are the cell's; wt_old(k)
/// and wt_new(k) are their weights on it and var(k) a reference to the state.
// ELM: dynColumnStateUpdaterMod :: update_column_state (via update_column_state_no_special_handling)
template <class Old, class New, class Var>
KOKKOS_INLINE_FUNCTION void UpdateColumnState(int n, const Old &wt_old, const New &wt_new, const Var &var) {
  double total_area_lost = 0.0, total_loss = 0.0;
  for (int k = 0; k < n; ++k) {
    const double area_gained = wt_new(k) - wt_old(k);
    if (area_gained < 0.0) {
      const double area_lost = -1.0 * area_gained;
      total_area_lost = total_area_lost + area_lost;
      total_loss = total_loss + area_lost * var(k);
    }
  }
  const double gain_per_unit_area = total_area_lost > 0.0 ? total_loss / total_area_lost : 0.0;
  for (int k = 0; k < n; ++k) {
    const double area_gained = wt_new(k) - wt_old(k);
    if (area_gained > 0.0) {
      const double mass_gained = area_gained * gain_per_unit_area;
      var(k) = (wt_old(k) * var(k) + mass_gained) / wt_new(k);
    }
  }
}

} // namespace KELM

#endif // KELM_DYN_COLUMN_STATE_UPDATER_IMPL_H
