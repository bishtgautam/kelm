/// @file PhenologyImpl.h
/// Satellite phenology: interpolate the monthly LAI/SAI/height fields in time.
///
/// Ported from elmxx_update_phenology. The monthly fields come from the surface
/// dataset and are pushed ONCE; only the calendar scalars cross per step, so
/// this replaces a per-step push of interpolated leaf area with a per-step
/// kernel launch over resident data.
///
/// ELM zeroes exposed area below 0.05 rather than carrying a sliver of canopy,
/// and frac_veg_nosno is decided on the zeroed values -- both are done here so
/// the host no longer derives them.
#ifndef ELMXX_PHENOLOGY_IMPL_H
#define ELMXX_PHENOLOGY_IMPL_H

#include "private/Constants.h"
#include "private/PhenologyData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

inline void ComputePhenology(const PhenologyData &d) {
  const int m1 = d.first_month;      // 0-based
  const int m2 = d.second_month;
  const double w1 = d.wt_first;
  const double w2 = d.wt_second;

  Kokkos::parallel_for(
      "Phenology", d.numPatches, KOKKOS_LAMBDA(const int p) {
        if (!d.phen_active(p)) {
          d.elai(p) = 0.0; d.esai(p) = 0.0;
          d.htop(p) = 0.0;
          d.frac_veg_nosno(p) = 0;
          return;
        }
        double lai = w1 * d.monthly_lai(p, m1) + w2 * d.monthly_lai(p, m2);
        double sai = w1 * d.monthly_sai(p, m1) + w2 * d.monthly_sai(p, m2);
        const double ht = w1 * d.monthly_htop(p, m1) + w2 * d.monthly_htop(p, m2);

        // ELM SatellitePhenologyMod: below 0.05 there is no exposed canopy.
        if (lai < 0.05) lai = 0.0;
        if (sai < 0.05) sai = 0.0;

        d.elai(p) = lai;
        d.esai(p) = sai;
        d.htop(p) = ht;
        d.frac_veg_nosno(p) = (lai + sai >= 0.05) ? 1 : 0;
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_PHENOLOGY_IMPL_H
