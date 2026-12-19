/// @file test_photosyn_forcing.cpp
/// The 10-day running mean of 2 m temperature against ELM's accumulator
/// (accumulMod 'runmean', updated at the end of every step from nstep 1 on).

#include "biogeophys/PhotosynForcingImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

namespace {

constexpr double T_INIT = 293.15;

double Tref(int nstep) { return nstep == 0 ? 250.0 : 300.0 + std::sin(0.7 * nstep); }

TEST(PhotosynForcing, T10MatchesElmAccumulator) {
  constexpr int PERIOD = 5;
  KELM::PhotosynForcingData d;
  d.numPatches = 1;
  d.t10_period = PERIOD;
  d.declin = 0.1;
  d.co2_ppmv = 284.7;
  d.patch_column = decltype(d.patch_column)("patch_column", 1);
  d.lat_rad = decltype(d.lat_rad)("lat_rad", 1);
  d.max_dayl = decltype(d.max_dayl)("max_dayl", 1);
  d.t_ref2m = decltype(d.t_ref2m)("t_ref2m", 1);
  d.forc_pbot = decltype(d.forc_pbot)("forc_pbot", 1);
  d.t10 = decltype(d.t10)("t10", 1);
  d.dayl_factor = decltype(d.dayl_factor)("dayl_factor", 1);
  d.oair = decltype(d.oair)("oair", 1);
  d.cair = decltype(d.cair)("cair", 1);
  Kokkos::deep_copy(d.max_dayl, 43200.0);
  Kokkos::deep_copy(d.forc_pbot, 1.0e5);
  Kokkos::deep_copy(d.t10, T_INIT);

  double elm = T_INIT;
  for (int n = 0; n < 4 * PERIOD; ++n) {
    d.nstep = n;
    KELM::ComputePhotosynForcing(d);
    const auto t10 = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d.t10);
    EXPECT_DOUBLE_EQ(t10(0), elm) << "nstep " << n;
    // The step's own t_ref2m, then ELM's end-of-step update.
    Kokkos::deep_copy(d.t_ref2m, Tref(n));
    if (n > 0) {
      const int accper = std::min(n, PERIOD);
      elm = ((accper - 1) * elm + Tref(n)) / accper;
    }
  }
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
