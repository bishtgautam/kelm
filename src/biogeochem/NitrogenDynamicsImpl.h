#ifndef KELM_NITROGEN_DYNAMICS_IMPL_H
#define KELM_NITROGEN_DYNAMICS_IMPL_H

/// @file NitrogenDynamicsImpl.h
/// Nitrogen deposition and free-living fixation (ELM NitrogenDynamicsMod) (kELM BGC plan, B4 group (a)). Scalar
/// KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by test_bgc_val
/// (boundaries bgc_s0 -> bgc_s1).

#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Nitrogen deposition onto one column (every column, not only soil).
// ELM: NitrogenDynamicsMod :: NitrogenDeposition
KOKKOS_INLINE_FUNCTION
double NitrogenDepositionColumn(double forc_ndep) { return forc_ndep; }

/// Free-living N fixation of one soil column, from annual NPP (Cleveland et
/// al. 1999). nfix_timeconst in (0, 500) selects the lagged-NPP form, which
/// is 0 until lag_npp is first set (spval); otherwise annsum_npp is used.
/// ELM's evapotranspiration form (do_et_bnf) is hard-wired off.
// ELM: NitrogenDynamicsMod :: NitrogenFixation
KOKKOS_INLINE_FUNCTION
double NitrogenFixationColumn(double nfix_timeconst, double dayspyr, double lag_npp,
                              double annsum_npp) {
  constexpr double test_mult = 1.0;
  double t;
  if (nfix_timeconst > 0.0 && nfix_timeconst < 500.0) {
    if (lag_npp != SPVAL) {
      t = test_mult * (1.8 * (1.0 - Kokkos::exp(-0.003 * lag_npp * (SECSPDAY * dayspyr)))) /
          (SECSPDAY * dayspyr);
      return Kokkos::fmax(0.0, t);
    }
    return 0.0;
  }
  t = test_mult * (1.8 * (1.0 - Kokkos::exp(-0.003 * annsum_npp))) / (SECSPDAY * dayspyr);
  return Kokkos::fmax(0.0, t);
}

}  // namespace KELM

#endif
