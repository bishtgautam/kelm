/// @file test_balance_prereq.cpp
/// Tests for BeginColWaterBalance (BalanceCheckImpl.h), the prerequisite for
/// ELM's water balance check.
///
/// Two things are worth proving rather than assuming:
///   1. begwb is the *full* inventory -- canopy + snow + surface water +
///      aquifer + every soil layer's ice and liquid. A term silently missing
///      from it reappears later as a phantom imbalance, which is precisely
///      the failure mode a balance check exists to rule out, so a test that
///      only checked "begwb is finite and positive" would be worthless.
///   2. The patch->column reduction for h2ocan is wtcol-weighted and drops
///      zero-weight patches *before* the multiply. kELM carries patches with
///      wtcol == 0 holding junk values, and 0 * NaN is NaN, so testing the
///      weight after the multiply would poison the column.
///
/// The kernel's data struct is built directly rather than through the C API,
/// following test_hydrodrain_val: the C API has no public way to size the
/// shared filter views, and driving the kernel by hand keeps the arithmetic
/// under test rather than the plumbing.
///
/// Values are deliberately distinct and non-round so a dropped or
/// double-counted term cannot coincidentally still add up.

#include <biogeophys/BalanceCheckImpl.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

namespace {

constexpr int NC = 2;
constexpr int NP = 4;
constexpr int NL = KELM::NLEVGRND;

constexpr double kH2osno = 41.0;
constexpr double kH2osfc = 7.75;
constexpr double kWa = 213.5;
constexpr double kLiq0 = 12.25;
constexpr double kIce0 = 3.5;

/// Column 0 holds patches {0,1} at weights {0.25, 0.75}; column 1 holds
/// patches {2,3} at {1.0, 0.0}, and patch 3's canopy load is NaN.
constexpr double kH2ocanCol0 = 0.25 * 0.4 + 0.75 * 0.8;
constexpr double kH2ocanCol1 = 1.5;

/// Everything allocated and seeded, so each test can perturb one term and
/// re-run the kernel.
struct Fixture {
  KELM::BalanceCheckData d;
  KELM::Array1DReal h2ocan, h2ocan_col, h2osno, h2osno_old, h2osfc, wa, tps,
      begwb, wtcol;
  KELM::Array2DReal liq, ice;
  KELM::Array1DI4 filter, ctype, npfts, pfti, capsnow;

  Fixture() {
    h2ocan = KELM::Array1DReal("h2ocan", NP);
    wtcol = KELM::Array1DReal("wtcol", NP);
    h2ocan_col = KELM::Array1DReal("h2ocan_col", NC);
    h2osno = KELM::Array1DReal("h2osno", NC);
    h2osno_old = KELM::Array1DReal("h2osno_old", NC);
    h2osfc = KELM::Array1DReal("h2osfc", NC);
    wa = KELM::Array1DReal("wa", NC);
    tps = KELM::Array1DReal("tps", NC);
    begwb = KELM::Array1DReal("begwb", NC);
    liq = KELM::Array2DReal("liq", NC, NL);
    ice = KELM::Array2DReal("ice", NC, NL);
    filter = KELM::Array1DI4("filter", NC);
    ctype = KELM::Array1DI4("ctype", NC);
    npfts = KELM::Array1DI4("npfts", NC);
    pfti = KELM::Array1DI4("pfti", NC);
    capsnow = KELM::Array1DI4("do_capsnow", NC);

    auto h_h2ocan = Kokkos::create_mirror_view(h2ocan);
    auto h_wtcol = Kokkos::create_mirror_view(wtcol);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double can[NP] = {0.4, 0.8, 1.5, nan};
    const double wts[NP] = {0.25, 0.75, 1.0, 0.0};
    for (int p = 0; p < NP; ++p) {
      h_h2ocan(p) = can[p];
      h_wtcol(p) = wts[p];
    }
    Kokkos::deep_copy(h2ocan, h_h2ocan);
    Kokkos::deep_copy(wtcol, h_wtcol);

    auto h_filter = Kokkos::create_mirror_view(filter);
    auto h_ctype = Kokkos::create_mirror_view(ctype);
    auto h_npfts = Kokkos::create_mirror_view(npfts);
    auto h_pfti = Kokkos::create_mirror_view(pfti);
    for (int c = 0; c < NC; ++c) {
      h_filter(c) = c;
      h_ctype(c) = 1; // soil: not any of the urban column types
      h_npfts(c) = 2;
      h_pfti(c) = 2 * c;
    }
    Kokkos::deep_copy(filter, h_filter);
    Kokkos::deep_copy(ctype, h_ctype);
    Kokkos::deep_copy(npfts, h_npfts);
    Kokkos::deep_copy(pfti, h_pfti);

    Kokkos::deep_copy(h2osno, kH2osno);
    // Deliberately not kH2osno: BeginColWaterBalance must overwrite it.
    Kokkos::deep_copy(h2osno_old, -1.0);
    Kokkos::deep_copy(h2osfc, kH2osfc);
    Kokkos::deep_copy(wa, kWa);
    Kokkos::deep_copy(tps, 0.0);
    Kokkos::deep_copy(begwb, 0.0);
    Kokkos::deep_copy(liq, 0.0);
    Kokkos::deep_copy(ice, 0.0);

    // Layer 0 only; every deeper layer stays zero so the expected total is
    // exact rather than "plus whatever was already there".
    SetLayer(liq, 0, kLiq0);
    SetLayer(ice, 0, kIce0);

    d.numCols = NC;
    d.numFilterC = NC;
    d.filter_nolakec = filter;
    d.ctype = ctype;
    d.col_npfts = npfts;
    d.col_pfti = pfti;
    d.h2ocan = h2ocan;
    d.wtcol = wtcol;
    d.h2ocan_col = h2ocan_col;
    d.h2osno = h2osno;
    d.h2osno_old = h2osno_old;
    d.h2osfc = h2osfc;
    d.wa = wa;
    d.h2osoi_liq = liq;
    d.h2osoi_ice = ice;
    d.total_plant_stored_h2o = tps;
    d.begwb = begwb;
    d.do_capsnow = capsnow;
  }

  static void SetLayer(KELM::Array2DReal v, int j, double val) {
    auto h = Kokkos::create_mirror_view(v);
    Kokkos::deep_copy(h, v);
    for (int c = 0; c < NC; ++c) h(c, j) = val;
    Kokkos::deep_copy(v, h);
  }

  static void Fill(KELM::Array1DReal v, double val) {
    Kokkos::deep_copy(v, val);
  }

  /// Run the kernel and return one column field on the host.
  std::vector<double> Run(KELM::Array1DReal out) {
    KELM::BeginColWaterBalanceColumn(d);
    auto h = Kokkos::create_mirror_view(out);
    Kokkos::deep_copy(h, out);
    return {h(0), h(1)};
  }
};

TEST(BalancePrereq, H2osnoOldIsCapturedAtTheSameInstantAsBegwb) {
  Fixture f;
  const auto got = f.Run(f.h2osno_old);

  // The snow balance differences h2osno against this. It has to be taken
  // before any kernel moves snow, which is why it lives here and not in the
  // check itself -- by then CanopyHydrology has already added the snowfall.
  EXPECT_DOUBLE_EQ(got[0], kH2osno);
  EXPECT_DOUBLE_EQ(got[1], kH2osno);
}

// ELM's elm_drv_init decides the step's snow capping at the same instant:
// capped only when the pack is over h2osno_max (1000 mm).
TEST(BalancePrereq, CappingIsDecidedFromTheStepStartSnow) {
  Fixture f;
  auto h = Kokkos::create_mirror_view(f.h2osno);
  h(0) = 1000.0;      // at the cap: not capped (ELM tests >)
  h(1) = 1000.0021;   // over it
  Kokkos::deep_copy(f.h2osno, h);
  KELM::BeginColWaterBalanceColumn(f.d);
  auto cap = Kokkos::create_mirror_view(f.capsnow);
  Kokkos::deep_copy(cap, f.capsnow);
  EXPECT_EQ(cap(0), 0);
  EXPECT_EQ(cap(1), 1);
}

TEST(BalancePrereq, H2ocanColIsWtcolWeightedAndDropsZeroWeightPatches) {
  Fixture f;
  const auto got = f.Run(f.h2ocan_col);

  EXPECT_DOUBLE_EQ(got[0], kH2ocanCol0);
  // Column 1's zero-weight patch holds a NaN; excluding it before the
  // multiply is the only reason this is finite.
  EXPECT_DOUBLE_EQ(got[1], kH2ocanCol1);
  EXPECT_FALSE(std::isnan(got[1]));
}

TEST(BalancePrereq, BegwbIsTheCompleteInventory) {
  Fixture f;
  const auto got = f.Run(f.begwb);

  const double soil = kLiq0 + kIce0;
  const double expect0 = kH2ocanCol0 + kH2osno + kH2osfc + kWa + soil;
  const double expect1 = kH2ocanCol1 + kH2osno + kH2osfc + kWa + soil;

  EXPECT_NEAR(got[0], expect0, 1.0e-12);
  EXPECT_NEAR(got[1], expect1, 1.0e-12);

  // Negative controls: each value below is what begwb would be if a term were
  // dropped or double-counted. None may match.
  EXPECT_NE(got[0], expect0 - kWa);         // aquifer forgotten
  EXPECT_NE(got[0], expect0 - kH2osfc);     // surface water forgotten
  EXPECT_NE(got[0], expect0 - soil);        // soil column forgotten
  EXPECT_NE(got[0], expect0 - kH2ocanCol0); // canopy forgotten
  EXPECT_NE(got[0], expect0 + soil);        // soil counted twice
}

TEST(BalancePrereq, EachTermMovesBegwbByExactlyItsOwnDelta) {
  Fixture f;
  const auto before = f.Run(f.begwb);

  // Perturb one term at a time: begwb must move by exactly the delta. A
  // forgotten term gives zero movement, a double-counted one gives 2x.
  const double d_wa = 100.0;
  Fixture::Fill(f.wa, kWa + d_wa);
  const auto after_wa = f.Run(f.begwb);
  EXPECT_NEAR(after_wa[0] - before[0], d_wa, 1.0e-10);

  const double d_sno = 5.5;
  Fixture::Fill(f.h2osno, kH2osno + d_sno);
  const auto after_sno = f.Run(f.begwb);
  EXPECT_NEAR(after_sno[0] - after_wa[0], d_sno, 1.0e-10);

  // The bottom soil layer, the term most easily lost to an off-by-one in the
  // layer loop.
  const double d_deep = 9.125;
  Fixture::SetLayer(f.liq, NL - 1, d_deep);
  const auto after_deep = f.Run(f.begwb);
  EXPECT_NEAR(after_deep[0] - after_sno[0], d_deep, 1.0e-10);

  // And the canopy, which arrives via the p2c rather than as a column field.
  const double d_can = 2.0;
  {
    auto h = Kokkos::create_mirror_view(f.h2ocan);
    Kokkos::deep_copy(h, f.h2ocan);
    h(0) += d_can / 0.25; // weighted by 0.25, so begwb moves by d_can
    Kokkos::deep_copy(f.h2ocan, h);
  }
  const auto after_can = f.Run(f.begwb);
  EXPECT_NEAR(after_can[0] - after_deep[0], d_can, 1.0e-10);
}

} // namespace

// Kokkos must be live for the device kernels these tests drive.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
