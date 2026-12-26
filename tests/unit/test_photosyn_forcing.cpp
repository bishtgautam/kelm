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

// ELM's lnd_import: pco2bot = co2_ppmv_val*1e-6*pbot, co2_ppmv_val the
// namelist's (constant) or the gridcell's Sa_co2diag (diagnostic).
TEST(PhotosynForcing, Co2ConstantOrPerCell) {
  constexpr int NP = 3, NC = 2;
  KELM::PhotosynForcingData d;
  d.numPatches = NP;
  d.t10_period = 1;
  d.co2_ppmv = 284.7;
  d.patch_column = decltype(d.patch_column)("patch_column", NP);
  d.lat_rad = decltype(d.lat_rad)("lat_rad", NP);
  d.max_dayl = decltype(d.max_dayl)("max_dayl", NP);
  d.t_ref2m = decltype(d.t_ref2m)("t_ref2m", NP);
  d.forc_pbot = decltype(d.forc_pbot)("forc_pbot", NC);
  d.col_gridcell = decltype(d.col_gridcell)("col_gridcell", NC);
  d.co2_cell = decltype(d.co2_cell)("co2_cell", NC);
  d.t10 = decltype(d.t10)("t10", NP);
  d.dayl_factor = decltype(d.dayl_factor)("dayl_factor", NP);
  d.oair = decltype(d.oair)("oair", NP);
  d.cair = decltype(d.cair)("cair", NP);
  Kokkos::deep_copy(d.max_dayl, 43200.0);

  // Patches 0,1 on column 1, patch 2 on column 0; column c is on cell 1-c.
  auto pc = Kokkos::create_mirror_view(d.patch_column);
  pc(0) = 1; pc(1) = 1; pc(2) = 0;
  Kokkos::deep_copy(d.patch_column, pc);
  auto cg = Kokkos::create_mirror_view(d.col_gridcell);
  cg(0) = 1; cg(1) = 0;
  Kokkos::deep_copy(d.col_gridcell, cg);
  const double pbot[NC] = {1.0e5, 8.7e4}, co2[NC] = {311.25, 368.5};
  auto pb = Kokkos::create_mirror_view(d.forc_pbot);
  auto cc = Kokkos::create_mirror_view(d.co2_cell);
  for (int i = 0; i < NC; ++i) { pb(i) = pbot[i]; cc(i) = co2[i]; }
  Kokkos::deep_copy(d.forc_pbot, pb);
  Kokkos::deep_copy(d.co2_cell, cc);

  for (const bool per_cell : {false, true}) {
    d.co2_per_cell = per_cell;
    KELM::ComputePhotosynForcing(d);
    const auto cair = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d.cair);
    for (int p = 0; p < NP; ++p) {
      const int c = pc(p);
      const double ppmv = per_cell ? co2[cg(c)] : 284.7;
      EXPECT_EQ(cair(p), ppmv * 1.0e-6 * pbot[c]) << "patch " << p << " per_cell " << per_cell;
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
