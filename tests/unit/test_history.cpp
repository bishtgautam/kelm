/// @file test_history.cpp
/// Tests for the minimal monthly history-output registry (History.cpp,
/// HistData.h). Two parts:
///
///   1. Combine(): a pure-logic test of all four AvgFlag branches, straight
///      against the private header (matches the existing precedent of
///      test_monin_obukhov.cpp including a private header directly).
///   2. End-to-end through the public C API: register (done inside
///      kELMCreate) -> activate -> accumulate -> normalize -> get -> reset,
///      covering both HistLevel::COL and HistLevel::PATCH_TO_COL, the
///      wtcol(p) > 0.0-before-multiply exclusion (a NaN on a zero-weight
///      patch must not poison its column), unknown/duplicate activation
///      errors, and reset-clears-for-the-next-interval.
///
/// See plans/active/2026_08_23_kelm_history_output_plan.md, "Explicit
/// tests to add".

#include <kELM.h>
#include <main/HistData.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>
#include <string>
#include <limits>
#include <vector>

// ── Part 1: Combine() branch coverage ──────────────────────────────────

TEST(HistoryCombine, Avg) {
  KELM::Real hbuf = 0.0;
  KELM::Combine(hbuf, 3.0, KELM::AvgFlag::AVG, 0);
  KELM::Combine(hbuf, 5.0, KELM::AvgFlag::AVG, 1);
  EXPECT_DOUBLE_EQ(hbuf, 8.0);
}

TEST(HistoryCombine, Inst) {
  KELM::Real hbuf = 0.0;
  KELM::Combine(hbuf, 3.0, KELM::AvgFlag::INST, 0);
  KELM::Combine(hbuf, 5.0, KELM::AvgFlag::INST, 1);
  EXPECT_DOUBLE_EQ(hbuf, 5.0); // overwrite, not accumulate
}

TEST(HistoryCombine, Max) {
  KELM::Real hbuf = 0.0;
  KELM::Combine(hbuf, 3.0, KELM::AvgFlag::MAX, 0);
  KELM::Combine(hbuf, -1.0, KELM::AvgFlag::MAX, 1); // must not lower it
  KELM::Combine(hbuf, 7.0, KELM::AvgFlag::MAX, 2);
  EXPECT_DOUBLE_EQ(hbuf, 7.0);
}

TEST(HistoryCombine, Min) {
  KELM::Real hbuf = 100.0; // stale value from a prior, already-reset interval
  KELM::Combine(hbuf, 3.0, KELM::AvgFlag::MIN, 0); // nacs==0: overwrite, not min()
  KELM::Combine(hbuf, 7.0, KELM::AvgFlag::MIN, 1);
  KELM::Combine(hbuf, -2.0, KELM::AvgFlag::MIN, 2);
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
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  static constexpr int NC = 2;
  static constexpr int NP = 4;

  void SetUp() override {
    kELMCreate(NC, NP, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    // The radiation diagnostics read each column's cell forcing.
    kELMAllocateCells(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    int patch_column[NP] = {0, 0, 1, 1};
    kELMSetPatchColumn(elm, patch_column, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    int col_npfts[NC] = {2, 2};
    int col_pfti[NC] = {0, 2};
    kELMSetColNpfts(elm, col_npfts, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMSetColPfti(elm, col_pfti, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    double wtcol[NP] = {0.5, 0.5, 1.0, 0.0};
    kELMSetWtcol(elm, wtcol, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    int patch_active[NP] = {1, 1, 1, 1};
    kELMSetPatchActive(elm, patch_active, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // COL-level source data.
    double t_grnd[NC] = {300.0, 310.0};
    kELMSetTGrnd(elm, t_grnd, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    double h2osno[NC] = {5.0, 15.0};
    kELMSetH2osno(elm, h2osno, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    double qflx_surf[NC] = {1.0, 2.0};
    kELMSetQflxSurf(elm, qflx_surf, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    double qflx_drain[NC] = {0.5, 1.5};
    kELMSetQflxDrain(elm, qflx_drain, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // SNOWDP's two factors (see the product test below).
    double snow_depth[NC] = {1.0, 2.0};
    kELMSetSnowDepth(elm, snow_depth, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    double frac_sno_eff[NC] = {0.2, 0.5};
    kELMSetFracSnoEff(elm, frac_sno_eff, NC, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // PATCH_TO_COL source data: patch 3 (zero weight) is NaN on purpose.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double t_veg[NP] = {290.0, 292.0, 305.0, nan};
    kELMSetTVeg(elm, t_veg, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }

  void TearDown() override {
    kELMDestroy(&elm, &ierr);
  }
};

TEST_F(HistoryTest, ActivateDefaultsActivatesEveryLiveTier1Field) {
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  // The 4 diagnostic-only BalanceCheck-prerequisite fields (BEGWB,
  // H2OCAN_COL, SABG_CHK, QFLX_SNWCP_ICE_COL) are default-off, as is the
  // errh2o/errh2osno decomposition, so 43 activate -- 38 plus the five
  // balance errors. QDRAI/QDRAI_PERCH rejoined the default set once
  // WaterTable/Drainage were ported and gave them a producer; ERRH2OSNO
  // joined it when the snow mass balance was ported.
  EXPECT_EQ(kELMHistoryActiveCount(elm, &ierr), 43);
  ASSERT_EQ(ierr, KELM_SUCCESS);
}

TEST_F(HistoryTest, DrainageFieldsAreDefaultActive) {
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double v[NC];
  kELMHistoryGetField(elm, "QDRAI", v, NC, &ierr);
  EXPECT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryGetField(elm, "QDRAI_PERCH", v, NC, &ierr);
  EXPECT_EQ(ierr, KELM_SUCCESS);

  // Already on, so a second activation is rejected as a duplicate.
  kELMHistoryActivate(elm, "QDRAI", &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

TEST_F(HistoryTest, ActivateUnknownNameFails) {
  kELMHistoryActivate(elm, "NOT_A_FIELD", &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

TEST_F(HistoryTest, ActivateDuplicateFails) {
  kELMHistoryActivate(elm, "TG", &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryActivate(elm, "TG", &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

TEST_F(HistoryTest, ColAndPatchToColAccumulateAndNormalize) {
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  // Two identical steps: an AVG field's normalized mean should equal the
  // (constant) per-step value.
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  kELMHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double tg[NC];
  kELMHistoryGetField(elm, "TG", tg, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(tg[0], 300.0);
  EXPECT_DOUBLE_EQ(tg[1], 310.0);

  double h2osno[NC];
  kELMHistoryGetField(elm, "H2OSNO", h2osno, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(h2osno[0], 5.0);
  EXPECT_DOUBLE_EQ(h2osno[1], 15.0);

  double qover[NC];
  kELMHistoryGetField(elm, "QOVER", qover, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(qover[0], 1.0);
  EXPECT_DOUBLE_EQ(qover[1], 2.0);

  double qdrai[NC];
  kELMHistoryGetField(elm, "QDRAI", qdrai, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(qdrai[0], 0.5);
  EXPECT_DOUBLE_EQ(qdrai[1], 1.5);

  // PATCH_TO_COL: column 0 is the wtcol-weighted mean of its two patches;
  // column 1's zero-weight NaN patch must not poison the sum.
  double tv[NC];
  kELMHistoryGetField(elm, "TV", tv, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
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
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  // Step 1 uses the fixture's values: snow_depth {1.0, 2.0},
  // frac_sno_eff {0.2, 0.5}.
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double snow_depth2[NC] = {3.0, 2.0};
  kELMSetSnowDepth(elm, snow_depth2, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  double frac_sno_eff2[NC] = {0.8, 0.5};
  kELMSetFracSnoEff(elm, frac_sno_eff2, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double snowdp[NC];
  kELMHistoryGetField(elm, "SNOWDP", snowdp, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(snowdp[0], (1.0 * 0.2 + 3.0 * 0.8) / 2.0);
  EXPECT_NE(snowdp[0], 2.0 * 0.5); // the product-of-means answer
  EXPECT_DOUBLE_EQ(snowdp[1], 1.0);

  // SNOW_DEPTH stays the plain (unweighted) mean of the same factor, which
  // is what makes it a different field from SNOWDP rather than a duplicate.
  double snow_depth[NC];
  kELMHistoryGetField(elm, "SNOW_DEPTH", snow_depth, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(snow_depth[0], 2.0);
}

TEST_F(HistoryTest, ResetZeroesAndClearsCarryover) {
  kELMHistoryActivateDefaults(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryReset(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  // A single accumulate step after reset should normalize back to the
  // per-step value, not a value inflated by the pre-reset step.
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double tg[NC];
  kELMHistoryGetField(elm, "TG", tg, NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(tg[0], 300.0);
  EXPECT_DOUBLE_EQ(tg[1], 310.0);
}

TEST_F(HistoryTest, GetFieldOnInactiveFieldFails) {
  // TG is registered but never activated in this test.
  double tg[NC];
  kELMHistoryGetField(elm, "TG", tg, NC, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

// The subgrid tape h1 (HistorySubgrid.cpp). The host's order differs from the
// containers' (column 1's entries first), a third column stands for a
// zero-weight one no surface holds, and patch 3 is inactive and NaN. Each
// entry keeps its own value, an inactive one is spval, and an entry missing on
// one step averages over the steps it had.
TEST_F(HistoryTest, SubgridTapeKeepsEachEntry) {
  const double spval = 1.0e36;
  const int csurf[3] = {0, 0, 0}, cidx[3] = {1, 0, 0}, ccell[3] = {1, 0, 0}, cact[3] = {1, 1, 0};
  const int psurf[4] = {0, 0, 0, 0}, pidx[4] = {2, 3, 0, 1}, pcol[4] = {0, 0, 1, 1},
            pact[4] = {1, 0, 1, 1};
  kELMHistorySubgridActivate(elm, "TV", &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "a field before the layout";
  const int bad[3] = {2, 0, 0};   // column index out of range
  kELMHistorySubgridSetLayout(elm, 3, csurf, bad, ccell, cact, 4, psurf, pidx, pcol, pact, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
  kELMHistorySubgridSetLayout(elm, 3, csurf, cidx, ccell, cact, 4, psurf, pidx, pcol, pact, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (const char *n : {"TV", "TG", "SNOWDP"}) {
    kELMHistorySubgridActivate(elm, n, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << n;
  }
  kELMHistorySubgridActivate(elm, "TV", &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "named twice";
  ASSERT_EQ(kELMHistorySubgridCount(elm, &ierr), 3);
  char name[32], units[32], ln[128], lev[16];
  int is_patch, nlev, avgflag;
  kELMHistorySubgridInfo(elm, 0, name, 32, units, 32, ln, 128, lev, 16, &is_patch, &nlev,
                         &avgflag, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_STREQ(name, "TV");
  EXPECT_EQ(is_patch, 1);
  kELMHistorySubgridInfo(elm, 1, name, 32, units, 32, ln, 128, lev, 16, &is_patch, &nlev,
                         &avgflag, &ierr);
  EXPECT_EQ(is_patch, 0);

  kELMHistoryAccumulate(elm, &ierr);   // no h0 field is active: h1 stands alone
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  double t_veg[NP] = {spval, 296.0, 307.0, nan};
  kELMSetTVeg(elm, t_veg, NP, &ierr);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);

  double tv[4], tg[3], sd[3];
  kELMHistorySubgridGet(elm, 0, tv, 4, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(tv[0], 306.0);
  EXPECT_DOUBLE_EQ(tv[1], spval);
  EXPECT_DOUBLE_EQ(tv[2], 290.0);   // one sample: the missing step is not counted
  EXPECT_DOUBLE_EQ(tv[3], 294.0);
  kELMHistorySubgridGet(elm, 1, tg, 3, &ierr);
  EXPECT_DOUBLE_EQ(tg[0], 310.0);
  EXPECT_DOUBLE_EQ(tg[1], 300.0);
  EXPECT_DOUBLE_EQ(tg[2], spval);
  kELMHistorySubgridGet(elm, 2, sd, 3, &ierr);
  EXPECT_DOUBLE_EQ(sd[0], 1.0);
  EXPECT_DOUBLE_EQ(sd[1], 0.2);

  // Restart: the sums and each entry's own count cross the registry.
  int nf = 0, n1, n2, kind, found = 0;
  kELMRestartFieldCount(elm, &nf, &ierr);
  std::vector<double> sum(4), cnt(4);
  int isum = -1, icnt = -1;
  for (int i = 0; i < nf; ++i) {
    char f[128];
    kELMRestartFieldInfo(elm, i, f, 128, &n1, &n2, &kind, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    if (std::string(f).rfind("hist1", 0) != 0) continue;
    ++found;
    const bool tvf = std::string(f).find("TV") != std::string::npos;
    EXPECT_EQ(kind, tvf ? KELM_RESTART_KIND_SUBPATCH : KELM_RESTART_KIND_SUBCOL) << f;
    if (std::string(f) == "hist1:TV") isum = i;
    if (std::string(f) == "hist1_n:TV") icnt = i;
  }
  EXPECT_EQ(found, 6);
  ASSERT_TRUE(isum >= 0 && icnt >= 0);
  kELMRestartFieldGet(elm, isum, sum.data(), 4, &ierr);
  kELMRestartFieldGet(elm, icnt, cnt.data(), 4, &ierr);
  EXPECT_DOUBLE_EQ(cnt[2], 1.0);
  EXPECT_DOUBLE_EQ(cnt[3], 2.0);
  kELMHistoryReset(elm, &ierr);
  kELMHistorySubgridGet(elm, 0, tv, 4, &ierr);
  EXPECT_DOUBLE_EQ(tv[0], spval);
  kELMRestartFieldSet(elm, isum, sum.data(), 4, &ierr);
  kELMRestartFieldSet(elm, icnt, cnt.data(), 4, &ierr);
  kELMHistorySubgridGet(elm, 0, tv, 4, &ierr);
  EXPECT_DOUBLE_EQ(tv[0], 306.0);
  EXPECT_DOUBLE_EQ(tv[3], 294.0);
}

// Main function to initialize Kokkos and run tests
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
