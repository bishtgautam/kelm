/// @file test_balance_stop.cpp
/// The stop on balance errors (src/main/BalanceStop.cpp) with ELM's limits:
/// every check on every surface, by an error put into the state after the
/// step's checks, and what must not stop: small errors, the first steps, and
/// columns and patches that ELM's active flags leave out.

#include <kELM.h>

#include "main/BalanceStop.h"
#include "main/ELMImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <string>
#include <vector>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace {

enum { WATER, SNOW, SOLAR, LONGWAVE, SURFACE, SOIL };
constexpr double STOP[KELM_NBALANCE] = {1e-4, 1e-4, 1e-5, 1e-5, 1e-5, 1e-4};
constexpr double WARN[KELM_NBALANCE] = {1e-7, 1e-7, 1e-7, 1e-7, 1e-7, 1e-5};

class BalanceStopTest : public ::testing::Test {
protected:
  static constexpr int NC = 2, NP = 4;
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMStepInputs in{};

  void SetUp() override {
    kELMCreate(NC, NP, 1, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMAllocateCells(elm, NC, &ierr);
    kELMAllocateLakeSurface(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int pc[NP] = {0, 0, 1, 1}, np[NC] = {2, 2}, p0[NC] = {0, 2}, ones[NP] = {1, 1, 1, 1};
    double wt[NP] = {0.5, 0.5, 1.0, 0.0};
    kELMSetPatchColumn(elm, pc, NP, &ierr);
    kELMSetColNpfts(elm, np, NC, &ierr);
    kELMSetColPfti(elm, p0, NC, &ierr);
    kELMSetWtcol(elm, wt, NP, &ierr);
    kELMSetPatchActive(elm, ones, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    Kokkos::deep_copy(elm->naturalCol.col_active, 1);
    Put(elm->naturalCol.col_gridcell, 1, 1);
    for (int &k : elm->activeKernels) k = 1;
    in.nstep = 3;
    in.lake_built = 1;
  }
  void TearDown() override { kELMDestroy(&elm, &ierr); }

  template <typename V> void Put(const V &v, int i, double x) {
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
    h(i) = static_cast<typename V::value_type>(x);
    Kokkos::deep_copy(v, h);
  }
  struct Answer {
    double largest;
    int count, stop, cell;
    std::string text;
  };
  Answer Ask(int k) {
    Answer a;
    char buf[2400];
    kELMGetBalanceError(elm, k, &a.largest, &a.count, &a.stop, &a.cell, buf, sizeof(buf), &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS);
    a.text = buf;
    return a;
  }
  /// Error x in v(i) stops the run at check k, and at that check only.
  void Stops(const KELM::Array1DReal &v, int i, int k, const std::string &name,
             const std::string &surface) {
    SCOPED_TRACE(name + " " + surface);
    Put(v, i, -1.5 * STOP[k]);
    EXPECT_TRUE(KELM::BalanceStop(*elm, in));
    for (int j = 0; j < KELM_NBALANCE; ++j) EXPECT_EQ(Ask(j).stop, j == k ? 1 : 0) << j;
    const Answer a = Ask(k);
    EXPECT_DOUBLE_EQ(a.largest, 1.5 * STOP[k]);
    EXPECT_EQ(a.count, 1);
    EXPECT_EQ(a.text.rfind(name + " = -", 0), 0u) << a.text;
    EXPECT_NE(a.text.find("surface: " + surface), std::string::npos) << a.text;
    // ELM: nstep > 2
    in.nstep = 2;
    EXPECT_FALSE(KELM::BalanceStop(*elm, in));
    EXPECT_EQ(Ask(k).count, 1);
    in.nstep = 3;
    // Between ELM's limits: a warning. Below: nothing.
    Put(v, i, 0.9 * STOP[k]);
    EXPECT_FALSE(KELM::BalanceStop(*elm, in));
    EXPECT_EQ(Ask(k).count, 1);
    EXPECT_FALSE(Ask(k).text.empty());
    Put(v, i, 0.9 * WARN[k]);
    EXPECT_FALSE(KELM::BalanceStop(*elm, in));
    EXPECT_EQ(Ask(k).count, 0);
    EXPECT_TRUE(Ask(k).text.empty());
    Put(v, i, 0.0);
  }
};

TEST_F(BalanceStopTest, BalancedStateRuns) {
  EXPECT_FALSE(KELM::BalanceStop(*elm, in));
  for (int k = 0; k < KELM_NBALANCE; ++k) EXPECT_EQ(Ask(k).largest, 0.0);
}

TEST_F(BalanceStopTest, NaturalSurface) {
  const auto &C = elm->naturalCol;
  const auto &P = elm->naturalPatch;
  const std::string n = "natural vegetation, local cell 2, column 2";
  Stops(C.errh2o, 1, WATER, "errh2o", n);
  Stops(C.errh2osno, 1, SNOW, "errh2osno", n);
  Stops(P.errsol, 2, SOLAR, "errsol", n);
  Stops(P.errlon, 2, LONGWAVE, "errlon", n);
  Stops(P.errseb, 2, SURFACE, "errseb", n);
  Stops(C.errsoi_col, 1, SOIL, "errsoi_col", n);
}

TEST_F(BalanceStopTest, LakeSurface) {
  const auto &L = elm->lakeCol;
  Stops(L.errh2o, 0, WATER, "errh2o", "lake");
  Stops(L.errh2osno, 0, SNOW, "errh2osno", "lake");
  Stops(L.errsol, 0, SOLAR, "errsol", "lake");
  Stops(L.errlon, 0, LONGWAVE, "errlon", "lake");
  Stops(L.errseb, 0, SURFACE, "errseb", "lake");
  Stops(L.errsoi, 0, SOIL, "errsoi_col", "lake");
}

TEST_F(BalanceStopTest, GlacierSurface) {
  kELMAllocateGlacierSurface(elm, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const auto &G = elm->glacier;
  Kokkos::deep_copy(G.col_active, 1);
  Stops(G.errh2o, 0, WATER, "errh2o", "glacier");
  Stops(G.errh2osno, 0, SNOW, "errh2osno", "glacier");
  Stops(G.errsol, 0, SOLAR, "errsol", "glacier");
  Stops(G.errlon, 0, LONGWAVE, "errlon", "glacier");
  Stops(G.errseb, 0, SURFACE, "errseb", "glacier");
  Stops(G.errsoi_col, 0, SOIL, "errsoi_col", "glacier");
}

/// ELM looks only at the last column over the warning limit; kELM at each.
TEST_F(BalanceStopTest, AnyColumnStops) {
  Put(elm->naturalCol.errh2o, 0, 2.0e-3);
  Put(elm->naturalCol.errh2o, 1, 2.0e-7);
  EXPECT_TRUE(KELM::BalanceStop(*elm, in));
  const Answer a = Ask(WATER);
  EXPECT_EQ(a.count, 2);
  EXPECT_EQ(a.cell, 0);
  EXPECT_NE(a.text.find("begwb"), std::string::npos);
}

/// ELM's active flags: a patch without weight, the soil column of a cell
/// that is all glacier, and spval (urban's solar and longwave errors).
TEST_F(BalanceStopTest, InactiveDoesNotCount) {
  Put(elm->naturalPatch.errseb, 3, 1.0);
  EXPECT_FALSE(KELM::BalanceStop(*elm, in));
  EXPECT_EQ(Ask(SURFACE).count, 0);
  Put(elm->naturalPatch.errsol, 0, KELM::SPVAL);
  EXPECT_FALSE(KELM::BalanceStop(*elm, in));

  elm->hist.wt_glc = KELM::Array1DReal("wt_glc", NC);
  Put(elm->hist.wt_glc, 1, 1.0);
  Put(elm->naturalCol.errh2o, 1, 1.0);
  Put(elm->naturalPatch.errseb, 2, 1.0);
  EXPECT_FALSE(KELM::BalanceStop(*elm, in));
  Put(elm->hist.wt_glc, 1, 0.999);
  EXPECT_TRUE(KELM::BalanceStop(*elm, in));
}

TEST_F(BalanceStopTest, FollowsTheChecks) {
  Put(elm->naturalCol.errh2o, 0, 1.0);
  elm->activeKernels[KELM_K_BALANCECHK - 1] = 0;
  EXPECT_FALSE(KELM::BalanceStop(*elm, in));
  double x;
  int n;
  char t[8];
  kELMGetBalanceError(elm, KELM_NBALANCE, &x, &n, &n, &n, t, 8, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
