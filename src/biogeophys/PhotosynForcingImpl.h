/// @file PhotosynForcingImpl.h
/// Photosynthesis forcing terms: the 10-day running mean reference temperature,
/// the daylength factor, and the O2/CO2 partial pressures.
///
/// Ported from kelm_photosyn_update in kelmPhotosynMod.F90, which this
/// replaces. vcmaxcint is NOT here -- SurfaceAlbedo produces it, and now does
/// so on the device, which is what let this move.
#ifndef KELM_PHOTOSYN_FORCING_IMPL_H
#define KELM_PHOTOSYN_FORCING_IMPL_H

#include "main/Constants.h"
#include "biogeophys/PhotosynForcingData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace PhotoForcCon {
  constexpr double SECS_PER_RADIAN = 13750.9871;  ///< ELM elm_varcon
  constexpr double O2_MOLAR        = 0.209;       ///< O2 molar fraction
  constexpr double LAT_EPSILON     = 10.0 * 2.220446049250313e-16;
}

/// ELM daylength: hours of daylight at this latitude and declination.
// ELM: DaylengthMod :: daylength
KOKKOS_INLINE_FUNCTION
double Daylength(double lat, double decl) {
  using namespace PhotoForcCon;
  constexpr double pole = 1.5707963267948966;     // pi/2
  const double offset_pole = pole - LAT_EPSILON;
  const double my_lat = Kokkos::fmin(offset_pole, Kokkos::fmax(-offset_pole, lat));
  double temp = -(Kokkos::sin(my_lat) * Kokkos::sin(decl))
              / (Kokkos::cos(my_lat) * Kokkos::cos(decl));
  temp = Kokkos::fmin(1.0, Kokkos::fmax(-1.0, temp));
  return 2.0 * SECS_PER_RADIAN * Kokkos::acos(temp);
}

// kELM-only: photosynthesis forcing terms (t10, daylength factor, O2/CO2 partial pressures) that ELM sets at several call sites
inline void ComputePhotosynForcing(const PhotosynForcingData &d) {
  using namespace PhotoForcCon;
  const double decl = d.declin;
  const double co2_all = d.co2_ppmv;
  const bool co2_per_cell = d.co2_per_cell;
  // ELM's running mean: val = ((accper-1)*val + field)/accper, accper =
  // min(nstep, period). ELM updates at the END of each step from nstep 1 on
  // (elm_driver: if (nstep > 0)); this runs at the START of the next step,
  // where t_ref2m is still the previous step's. So step n applies the update of
  // step n-1, and steps 0 and 1 use the initial value: nstep 0's t_ref2m never
  // enters the mean.
  const int prev = d.nstep - 1;
  const bool update = prev >= 1;
  const double acc = static_cast<double>((prev < d.t10_period) ? prev : d.t10_period);

  Kokkos::parallel_for(
      "PhotosynForcing", d.numPatches, KOKKOS_LAMBDA(const int p) {
        if (update) d.t10(p) = ((acc - 1.0) * d.t10(p) + d.t_ref2m(p)) / acc;

        const double dayl = Daylength(d.lat_rad(p), decl);
        const double mx = d.max_dayl(p);
        d.dayl_factor(p) =
            Kokkos::fmin(1.0, Kokkos::fmax(0.01, (dayl * dayl) / (mx * mx)));

        const int c = d.patch_column(p);
        if (c < 0) return;
        const double pbot = d.forc_pbot(c);
        d.oair(p) = O2_MOLAR * pbot;
        // ELM: lnd_import, pco2bot = co2_ppmv_val * 1e-6 * pbot
        const double co2 = co2_per_cell ? d.co2_cell(d.col_gridcell(c)) : co2_all;
        d.cair(p) = co2 * 1.0e-6 * pbot;
      });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_PHOTOSYN_FORCING_IMPL_H
