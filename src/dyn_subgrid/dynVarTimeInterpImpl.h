#ifndef KELM_DYN_VAR_TIME_INTERP_IMPL_H
#define KELM_DYN_VAR_TIME_INTERP_IMPL_H

/// @file dynVarTimeInterpImpl.h
/// Linear interpolation in time between two yearly slices.

#include <Kokkos_Core.hpp>

namespace KELM {

/// Position in the year of the clock reading month/day/tod, in [0, 1); the
/// 365-day calendar. The quotients are formed in the time manager's order,
/// so the weights carry its rounding.
// ELM: elm_time_manager :: get_curr_yearfrac (ESMF_TimeGet dayOfYear_r8)
inline double CurrYearFrac(int month, int day, int tod) {
  static const int before[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334};
  const long seconds = 86400L * (before[month - 1] + day) + tod;
  const double cday = static_cast<double>(seconds) / 86400.0;
  return (cday - 1.0) / 365.0;
}

/// The value between the slices `lower` (weight wt1) and `upper`.
// ELM: dynVarTimeInterpMod :: get_current_data
KOKKOS_INLINE_FUNCTION
double InterpSlices(double lower, double upper, double wt1) {
  return upper + wt1 * (lower - upper);
}

} // namespace KELM

#endif // KELM_DYN_VAR_TIME_INTERP_IMPL_H
