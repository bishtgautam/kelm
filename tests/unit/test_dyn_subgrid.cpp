/// @file test_dyn_subgrid.cpp
/// Transient land use (src/dyn_subgrid): time interpolation of the yearly
/// patch weights as ELM's dynVarTimeInterpMod does it, the canopy-water flux
/// of a weight change, the state an inactive patch keeps, and history.

#include <kELM.h>

#include "main/ELMImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <vector>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace {

double Interp(double lo, double up, int month, int day, int tod) {
  double w = -1.0;
  kELMErrorCode ierr;
  kELMInterpDynPftWeights(&lo, &up, 1, month, day, tod, &w, &ierr);
  EXPECT_EQ(ierr, KELM_SUCCESS);
  return w;
}

TEST(DynPftInterp, FollowsElmYearFraction) {
  // 00Z on January 1: the year's own slice.
  EXPECT_DOUBLE_EQ(Interp(0.3, 0.7, 1, 1, 0), 0.3);
  // Noon on July 2 (day 183): 182.5 of 365 days, half way.
  EXPECT_DOUBLE_EQ(Interp(0.3, 0.7, 7, 2, 43200), 0.5);
  // The last half hour of the year.
  const double f = (365.0 + 84600.0 / 86400.0 - 1.0) / 365.0;
  EXPECT_NEAR(Interp(0.3, 0.7, 12, 31, 84600), 0.7 + (1.0 - f) * (0.3 - 0.7), 1e-15);
  // Equal slices (before the first year, after the last) are exact.
  EXPECT_EQ(Interp(0.123456789, 0.123456789, 5, 17, 1800), 0.123456789);
  // A patch absent in both years stays exactly 0: ELM's active test.
  EXPECT_EQ(Interp(0.0, 0.0, 5, 17, 1800), 0.0);
}

TEST(DynPftInterp, RefusesBadDates) {
  double a = 0.0, w = 0.0;
  kELMErrorCode ierr;
  kELMInterpDynPftWeights(&a, &a, 1, 13, 1, 0, &w, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

// 2 columns, 3 patches each (itype 0, 1, 2). Column 0: the third patch
// appears; column 1: the second vanishes.
class DynPft : public ::testing::Test {
protected:
  static constexpr int NC = 2, NP = 6;
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  std::vector<double> lower{0.6, 0.4, 0.0, 0.5, 0.1, 0.4};
  std::vector<double> upper{0.6, 0.3, 0.1, 0.5, 0.0, 0.5};

  void SetUp() override {
    kELMCreate(NC, NP, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMAllocateCells(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int pc[NP] = {0, 0, 0, 1, 1, 1}, np[NC] = {3, 3}, p0[NC] = {0, 3};
    int ones[NP] = {1, 1, 1, 1, 1, 1};
    kELMSetPatchColumn(elm, pc, NP, &ierr);
    kELMSetColNpfts(elm, np, NC, &ierr);
    kELMSetColPfti(elm, p0, NC, &ierr);
    kELMSetWtcol(elm, lower.data(), NP, &ierr);
    kELMSetPatchActive(elm, ones, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    Set(elm->naturalPatch.patch_itype, {0, 1, 2, 0, 1, 2});
  }
  void TearDown() override { kELMDestroy(&elm, &ierr); }

  template <typename V> void Set(const V &v, const std::vector<double> &a) {
    auto h = Kokkos::create_mirror_view(v);
    for (size_t i = 0; i < a.size(); ++i) h(i) = static_cast<typename V::value_type>(a[i]);
    Kokkos::deep_copy(v, h);
  }
  template <typename V> std::vector<double> Get(const V &v) {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    std::vector<double> a(h.extent(0));
    for (size_t i = 0; i < a.size(); ++i) a[i] = static_cast<double>(h(i));
    return a;
  }
  void Turn_on() {
    kELMSetDynPftSlices(elm, lower.data(), upper.data(), NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }
};

TEST_F(DynPft, OffByDefault) {
  EXPECT_FALSE(elm->dynPftOn);
  EXPECT_EQ(elm->dynPft.wt_lower.extent(0), 0u);  // so the restart skips the container
  const auto &m = elm->hist.masterlist;
  EXPECT_TRUE(m[elm->hist.by_name.at("QFLX_LIQ_DYNBAL")].is_const);
  EXPECT_EQ(m[elm->hist.by_name.at("QRUNOFF")].source.data(),
            elm->naturalCol.qflx_runoff.data());
  double w[NP];
  kELMGetDynPftWeights(elm, 0, w, NP, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

TEST_F(DynPft, WeightsFlagsAndDynbal) {
  Turn_on();
  Set(elm->naturalPatch.h2ocan, {0.0, 0.2, 0.0, 0.0, 0.1, 0.05});
  KELM::DynSubgridBegin(*elm, 7, 2, 43200, 1800.0);
  const auto w = Get(elm->naturalPatch.wtcol);
  const double want[NP] = {0.6, 0.35, 0.05, 0.5, 0.05, 0.45};
  for (int p = 0; p < NP; ++p) {
    EXPECT_NEAR(w[p], want[p], 1e-15);
    double h;
    kELMInterpDynPftWeights(&lower[p], &upper[p], 1, 7, 2, 43200, &h, &ierr);
    EXPECT_EQ(w[p], h);  // the host's initial weights are the step's, to the bit
  }
  EXPECT_EQ(Get(elm->naturalPatch.patch_active), (std::vector<double>{1, 1, 1, 1, 1, 1}));
  EXPECT_EQ(Get(elm->naturalPatch.phen_active), (std::vector<double>{0, 1, 1, 0, 1, 1}));
  const auto d = Get(elm->dynPft.qflx_liq_dynbal);
  EXPECT_NEAR(d[0], 0.2 * (0.35 - 0.4) / 1800.0, 1e-18);
  EXPECT_NEAR(d[1], (0.1 * (0.05 - 0.1) + 0.05 * (0.45 - 0.4)) / 1800.0, 1e-18);

  // The runoff history reports is the runoff less the canopy's gain.
  Set(elm->naturalCol.qflx_runoff, {1.0e-5, 2.0e-5});
  KELM::DynSubgridRestoreInactive(*elm);
  const auto r = Get(elm->dynPft.qflx_rofliq);
  EXPECT_DOUBLE_EQ(r[0], 1.0e-5 - d[0]);
  EXPECT_DOUBLE_EQ(r[1], 2.0e-5 - d[1]);
}

TEST_F(DynPft, InactivePatchStandsStill) {
  Turn_on();
  auto &P = elm->naturalPatch;
  EXPECT_EQ(Get(P.t_ref2m), std::vector<double>(NP, 283.0));  // ELM's cold start
  Set(P.frac_veg_nosno, {0, 1, 1, 0, 1, 1});
  Set(P.t_veg, std::vector<double>(NP, 283.0));
  Set(P.elai, {0, 1, 2, 0, 1, 2});
  // 00Z January 1: patch 2 has weight 0, patch 4 still 0.1.
  KELM::DynSubgridBegin(*elm, 1, 1, 0, 1800.0);
  EXPECT_EQ(Get(P.patch_active), (std::vector<double>{1, 1, 0, 1, 1, 1}));
  EXPECT_EQ(Get(P.frac_veg_nosno), (std::vector<double>{0, 1, 0, 0, 1, 1}));
  // The kernels write on every patch.
  Kokkos::deep_copy(P.t_veg, 300.0);
  Kokkos::deep_copy(P.t_ref2m, 301.0);
  Kokkos::deep_copy(P.elai, 5.0);
  Kokkos::deep_copy(P.t10, 290.0);
  KELM::DynSubgridRestoreInactive(*elm);
  EXPECT_EQ(Get(P.t_veg), (std::vector<double>{300, 300, 283, 300, 300, 300}));
  EXPECT_EQ(Get(P.t_ref2m), (std::vector<double>{301, 301, 283, 301, 301, 301}));
  EXPECT_EQ(Get(P.elai), (std::vector<double>{5, 5, 2, 5, 5, 5}));
  EXPECT_EQ(Get(P.frac_veg_nosno), (std::vector<double>{0, 1, 1, 0, 1, 1}));
  EXPECT_EQ(Get(P.t10), std::vector<double>(NP, 290.0));  // its running mean goes on
}

TEST_F(DynPft, HistoryMeanWeights) {
  Turn_on();
  double w[NP];
  KELM::DynSubgridBegin(*elm, 1, 1, 0, 1800.0);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  KELM::DynSubgridBegin(*elm, 7, 2, 43200, 1800.0);
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMGetDynPftWeights(elm, 1, w, NP, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_NEAR(w[1], 0.5 * (0.4 + 0.35), 1e-15);
  EXPECT_NEAR(w[2], 0.5 * 0.05, 1e-15);
  kELMGetDynPftWeights(elm, 0, w, NP, &ierr);
  EXPECT_NEAR(w[1], 0.35, 1e-15);
  kELMHistoryReset(elm, &ierr);
  EXPECT_EQ(Get(elm->dynPft.wtcol_hist), std::vector<double>(NP, 0.0));
}

TEST_F(DynPft, RefusesWrongSize) {
  kELMSetDynPftSlices(elm, lower.data(), upper.data(), NP - 1, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_SIZE_MISMATCH);
  EXPECT_FALSE(elm->dynPftOn);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
