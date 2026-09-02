/// @file test_history.cpp
/// Tests for the minimal monthly history-output registry (History.cpp,
/// HistData.h). Two parts:
///
///   1. Combine(): a pure-logic test of all four AvgFlag branches, straight
///      against the private header (matches the existing precedent of
///      test_monin_obukhov.cpp including a private header directly).
///   2. End-to-end through the public C API: register (done inside
///      ELMxxCreate) -> activate -> accumulate -> normalize -> get -> reset,
///      covering both HistLevel::COL and HistLevel::PATCH_TO_COL, the
///      wtcol(p) > 0.0-before-multiply exclusion (a NaN on a zero-weight
///      patch must not poison its column), unknown/duplicate activation
///      errors, and reset-clears-for-the-next-interval.
///
/// See plans/active/2026_08_23_elmxx_history_output_plan.md, "Explicit
/// tests to add".

#include <ELMxx.h>
#include <private/HistData.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <vector>

// ── Part 1: Combine() branch coverage ──────────────────────────────────

TEST(HistoryCombine, Avg) {
  ELMXX::Real hbuf = 0.0;
  ELMXX::Combine(hbuf, 3.0, ELMXX::AvgFlag::AVG, 0);
  ELMXX::Combine(hbuf, 5.0, ELMXX::AvgFlag::AVG, 1);
  EXPECT_DOUBLE_EQ(hbuf, 8.0);
}

TEST(HistoryCombine, Inst) {
  ELMXX::Real hbuf = 0.0;
  ELMXX::Combine(hbuf, 3.0, ELMXX::AvgFlag::INST, 0);
  ELMXX::Combine(hbuf, 5.0, ELMXX::AvgFlag::INST, 1);
  EXPECT_DOUBLE_EQ(hbuf, 5.0); // overwrite, not accumulate
}

TEST(HistoryCombine, Max) {
  ELMXX::Real hbuf = 0.0;
  ELMXX::Combine(hbuf, 3.0, ELMXX::AvgFlag::MAX, 0);
  ELMXX::Combine(hbuf, -1.0, ELMXX::AvgFlag::MAX, 1); // must not lower it
  ELMXX::Combine(hbuf, 7.0, ELMXX::AvgFlag::MAX, 2);
  EXPECT_DOUBLE_EQ(hbuf, 7.0);
}

TEST(HistoryCombine, Min) {
  ELMXX::Real hbuf = 100.0; // stale value from a prior, already-reset interval
  ELMXX::Combine(hbuf, 3.0, ELMXX::AvgFlag::MIN, 0); // nacs==0: overwrite, not min()
  ELMXX::Combine(hbuf, 7.0, ELMXX::AvgFlag::MIN, 1);
  ELMXX::Combine(hbuf, -2.0, ELMXX::AvgFlag::MIN, 2);
  EXPECT_DOUBLE_EQ(hbuf, -2.0);
}

// ── Part 2: end-to-end through the public C API ────────────────────────
//
// 2 columns / 4 patches. Column 0: patches {0,1}, wtcol {0.5, 0.5}.
// Column 1: patches {2,3}, wtcol {1.0, 0.0} -- patch 3 carries a NaN
// source value to confirm the zero-weight patch is excluded before the
// multiply, not after.

class HistoryTest : public ::testing::Test {
protected:
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  static constexpr int NC = 2;
  static constexpr int NP = 4;

  void SetUp() override {
    ELMxxCreate(NC, NP, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    int patch_column[NP] = {0, 0, 1, 1};
    ELMxxSetPatchColumn(elm, patch_column, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    int col_npfts[NC] = {2, 2};
    int col_pfti[NC] = {0, 2};
    ELMxxSetColNpfts(elm, col_npfts, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetColPfti(elm, col_pfti, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    double wtcol[NP] = {0.5, 0.5, 1.0, 0.0};
    ELMxxSetWtcol(elm, wtcol, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    int patch_active[NP] = {1, 1, 1, 1};
    ELMxxSetPatchActive(elm, patch_active, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // COL-level source data.
    double t_grnd[NC] = {300.0, 310.0};
    ELMxxSetTGrnd(elm, t_grnd, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    double h2osno[NC] = {5.0, 15.0};
    ELMxxSetH2osno(elm, h2osno, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    double qflx_surf[NC] = {1.0, 2.0};
    ELMxxSetQflxSurf(elm, qflx_surf, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    double qflx_drain[NC] = {0.5, 1.5};
    ELMxxSetQflxDrain(elm, qflx_drain, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // SNOWDP's two factors (see the product test below).
    double snow_depth[NC] = {1.0, 2.0};
    ELMxxSetSnowDepth(elm, snow_depth, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    double frac_sno_eff[NC] = {0.2, 0.5};
    ELMxxSetFracSnoEff(elm, frac_sno_eff, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // PATCH_TO_COL source data: patch 3 (zero weight) is NaN on purpose.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double t_veg[NP] = {290.0, 292.0, 305.0, nan};
    ELMxxSetTVeg(elm, t_veg, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void TearDown() override {
    ELMxxDestroy(&elm, &ierr);
  }
};

TEST_F(HistoryTest, ActivateDefaultsActivatesEveryLiveTier1Field) {
  ELMxxHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  // 38 fields registered, of which QDRAI and QDRAI_PERCH are deliberately
  // default-off: ELM's Drainage() is not ported, so their source Views are
  // never written on the coupled path. See RegisterAllHistoryFields.
  EXPECT_EQ(ELMxxHistoryActiveCount(elm, &ierr), 36);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
}

TEST_F(HistoryTest, DrainageFieldsAreRegisteredButNotDefaultActive) {
  ELMxxHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // Not active, so reading them fails ...
  double v[NC];
  ELMxxHistoryGetField(elm, "QDRAI", v, NC, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT);
  ELMxxHistoryGetField(elm, "QDRAI_PERCH", v, NC, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT);

  // ... but they are registered, so opting in by name still works.
  ELMxxHistoryActivate(elm, "QDRAI", &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryActivate(elm, "QDRAI_PERCH", &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
}

TEST_F(HistoryTest, ActivateUnknownNameFails) {
  ELMxxHistoryActivate(elm, "NOT_A_FIELD", &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT);
}

TEST_F(HistoryTest, ActivateDuplicateFails) {
  ELMxxHistoryActivate(elm, "TG", &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryActivate(elm, "TG", &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT);
}

TEST_F(HistoryTest, ColAndPatchToColAccumulateAndNormalize) {
  ELMxxHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  // QDRAI is not default-active; opt in so the COL path is still covered by
  // the setter-driven value this fixture supplies.
  ELMxxHistoryActivate(elm, "QDRAI", &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // Two identical steps: an AVG field's normalized mean should equal the
  // (constant) per-step value.
  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  ELMxxHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double tg[NC];
  ELMxxHistoryGetField(elm, "TG", tg, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(tg[0], 300.0);
  EXPECT_DOUBLE_EQ(tg[1], 310.0);

  double h2osno[NC];
  ELMxxHistoryGetField(elm, "H2OSNO", h2osno, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(h2osno[0], 5.0);
  EXPECT_DOUBLE_EQ(h2osno[1], 15.0);

  double qover[NC];
  ELMxxHistoryGetField(elm, "QOVER", qover, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(qover[0], 1.0);
  EXPECT_DOUBLE_EQ(qover[1], 2.0);

  double qdrai[NC];
  ELMxxHistoryGetField(elm, "QDRAI", qdrai, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(qdrai[0], 0.5);
  EXPECT_DOUBLE_EQ(qdrai[1], 1.5);

  // PATCH_TO_COL: column 0 is the wtcol-weighted mean of its two patches;
  // column 1's zero-weight NaN patch must not poison the sum.
  double tv[NC];
  ELMxxHistoryGetField(elm, "TV", tv, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(tv[0], 0.5 * 290.0 + 0.5 * 292.0);
  EXPECT_DOUBLE_EQ(tv[1], 305.0);
  EXPECT_FALSE(std::isnan(tv[1]));
}

// SNOWDP = snow_depth * frac_sno_eff must be accumulated as a per-step
// product. The factors here are chosen so the mean of the product and the
// product of the means differ, which is what makes this test able to fail:
// column 0 gives mean(product) = (1.0*0.2 + 3.0*0.8)/2 = 1.3, whereas
// mean(snow_depth)*mean(frac_sno_eff) = 2.0*0.5 = 1.0.
TEST_F(HistoryTest, SnowdpAccumulatesProductPerStepNotProductOfMeans) {
  ELMxxHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // Step 1 uses the fixture's values: snow_depth {1.0, 2.0},
  // frac_sno_eff {0.2, 0.5}.
  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double snow_depth2[NC] = {3.0, 2.0};
  ELMxxSetSnowDepth(elm, snow_depth2, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  double frac_sno_eff2[NC] = {0.8, 0.5};
  ELMxxSetFracSnoEff(elm, frac_sno_eff2, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double snowdp[NC];
  ELMxxHistoryGetField(elm, "SNOWDP", snowdp, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(snowdp[0], (1.0 * 0.2 + 3.0 * 0.8) / 2.0);
  EXPECT_NE(snowdp[0], 2.0 * 0.5); // the product-of-means answer
  EXPECT_DOUBLE_EQ(snowdp[1], 1.0);

  // SNOW_DEPTH stays the plain (unweighted) mean of the same factor, which
  // is what makes it a different field from SNOWDP rather than a duplicate.
  double snow_depth[NC];
  ELMxxHistoryGetField(elm, "SNOW_DEPTH", snow_depth, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(snow_depth[0], 2.0);
}

TEST_F(HistoryTest, ResetZeroesAndClearsCarryover) {
  ELMxxHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryReset(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // A single accumulate step after reset should normalize back to the
  // per-step value, not a value inflated by the pre-reset step.
  ELMxxHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double tg[NC];
  ELMxxHistoryGetField(elm, "TG", tg, NC, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(tg[0], 300.0);
  EXPECT_DOUBLE_EQ(tg[1], 310.0);
}

TEST_F(HistoryTest, GetFieldOnInactiveFieldFails) {
  // TG is registered but never activated in this test.
  double tg[NC];
  ELMxxHistoryGetField(elm, "TG", tg, NC, &ierr);
  EXPECT_EQ(ierr, ELMXX_ERR_INVALID_ARGUMENT);
}

// Main function to initialize Kokkos and run tests
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
