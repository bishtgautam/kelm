/// @file test_dyn_subgrid.cpp
/// Transient land use (src/dyn_subgrid): time interpolation of the yearly
/// patch weights as ELM's dynVarTimeInterpMod does it, the canopy-water flux
/// of a weight change, the state an inactive patch keeps, and history. With
/// BGC: the C, N and P a weight change and wood harvest move are conserved.

#include <kELM.h>

#include "main/ELMImpl.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "dyn_subgrid/dynConsBiogeochemImpl.h"
#include "dyn_subgrid/dynHarvest.h"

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

// The same subgrid in BGC mode. Patch type 1 is an evergreen tree, 2 a
// deciduous tree; every pool of every patch differs.
class DynPftBgc : public DynPft {
protected:
  static constexpr int NLEV = 10, NFULL = 15;
  static constexpr double DT = 1800.0;
  using ES = KELM::VegElementState;

  void SetUp() override {
    DynPft::SetUp();
    kELMSetNumPft(elm, 3, &ierr);
    kELMAllocateBgc(elm, NLEV, NFULL, 8, 9, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto &par = elm->bgcPar;
    auto pft = Kokkos::create_mirror_view(par.pft);
    auto phen = Kokkos::create_mirror_view(par.phen_pft);
    for (int i = 0; i < 3; ++i) {
      pft(i) = KELM::AllocPftParams{};
      phen(i) = KELM::PhenologyPftParams{};
      pft(i).woody = i > 0 ? 1.0 : 0.0;
      pft(i).leafcn = 30.0; pft(i).deadwdcn = 500.0; pft(i).leafcp = 400.0; pft(i).deadwdcp = 5000.0;
      pft(i).pconv = 0.6; pft(i).pprod10 = 0.3; pft(i).pprod100 = 0.1; pft(i).pprodharv10 = 0.75;
      phen(i).evergreen = i == 1 ? 1.0 : 0.0;
      phen(i).lf_flab = 0.25; phen(i).lf_fcel = 0.5; phen(i).lf_flig = 0.25;
      phen(i).fr_flab = 0.2; phen(i).fr_fcel = 0.5; phen(i).fr_flig = 0.3;
    }
    Kokkos::deep_copy(par.pft, pft);
    Kokkos::deep_copy(par.phen_pft, phen);
    kELMSetDynPftSlices(elm, lower.data(), upper.data(), NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto &in = elm->bgcIn;
    Set(in.itype, {0, 1, 2, 0, 1, 2});
    Set(in.col_pfirst, {0, 3});
    Set(in.col_npatches, {3, 3});
    Set(in.patch_column, {0, 0, 0, 1, 1, 1});
    // Uniform profiles over NLEV layers of DZ, so sum(prof * dz) = 1.
    for (const auto &v : {elm->bgcPatch.cnstate.leaf_prof, elm->bgcPatch.cnstate.froot_prof,
                          elm->bgcPatch.cnstate.croot_prof, elm->bgcPatch.cnstate.stem_prof})
      Kokkos::deep_copy(v, 1.0 / (NLEV * DZ));
    Kokkos::deep_copy(elm->bgcColumn.cnstate.annavg_t2m, 280.0);
    auto &C = elm->bgcColumn;
    for (const auto *s : {&C.cs.base, &C.ns.base, &C.ps.base}) {
      Kokkos::deep_copy(s->decomp_pools_vr, 2.0);
      Kokkos::deep_copy(s->prod10, 3.0);
      Kokkos::deep_copy(s->prod100, 4.0);
    }
    double v = 1.0;
    for (const auto &a : Pools()) {
      std::vector<double> x(NP);
      for (double &y : x) y = (v += 0.37);
      Set(a, x);
    }
  }
  static constexpr double DZ = 0.1;

  std::vector<KELM::Array1DReal> Pools(const ES &s) {
    return {s.leaf, s.leaf_storage, s.leaf_xfer, s.froot, s.froot_storage, s.froot_xfer, s.livestem,
            s.livestem_storage, s.livestem_xfer, s.deadstem, s.deadstem_storage, s.deadstem_xfer, s.livecroot,
            s.livecroot_storage, s.livecroot_xfer, s.deadcroot, s.deadcroot_storage, s.deadcroot_xfer, s.pool, s.trunc};
  }
  /// Element 0 C, 1 N, 2 P: every pool a patch owns.
  std::vector<KELM::Array1DReal> Pools(int e) {
    auto &b = elm->bgcPatch;
    auto v = Pools(e == 0 ? b.cs.base : e == 1 ? b.ns.base : b.ps.base);
    if (e == 0) for (const auto &a : {b.cs.gresp_storage, b.cs.gresp_xfer, b.cs.xsmrpool}) v.push_back(a);
    if (e == 1) v.push_back(b.ns.nutrient.retrans);
    if (e == 2) v.push_back(b.ps.nutrient.retrans);
    return v;
  }
  std::vector<KELM::Array1DReal> Pools() {
    std::vector<KELM::Array1DReal> v;
    for (int e = 0; e < 3; ++e)
      for (const auto &a : Pools(e)) v.push_back(a);
    return v;
  }
  /// Plant, litter, CWD, product and seed mass of column c [g/m2 of column].
  double Mass(int e, int c, const std::vector<double> &wt) {
    const auto &s = e == 0 ? elm->bgcColumn.cs.base : e == 1 ? elm->bgcColumn.ns.base : elm->bgcColumn.ps.base;
    const auto &d = e == 0 ? elm->dynPftBgcColumn.c : e == 1 ? elm->dynPftBgcColumn.n : elm->dynPftBgcColumn.p;
    double m = Get(s.prod10)[c] + Get(s.prod100)[c] + Get(d.seed)[c];
    for (const auto &a : Pools(e)) {
      const auto x = Get(a);
      for (int p = 3 * c; p < 3 * c + 3; ++p) m += x[p] * wt[p];
    }
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), s.decomp_pools_vr);
    for (int j = 0; j < NLEV; ++j)
      for (int l = 0; l < 8; ++l) m += h(c, j, l) * DZ;
    return m;
  }
  void Transfer(const std::vector<double> &from, const std::vector<double> &to, double wtg) {
    const auto P = elm->bgcPatch;
    const auto C = elm->bgcColumn;
    const auto d = elm->dynPftBgcColumn;
    const auto pft = elm->bgcPar.pft;
    const auto phen = elm->bgcPar.phen_pft;
    KELM::Array1DReal w0("w0", NP), w1("w1", NP);
    Set(w0, from);
    Set(w1, to);
    Kokkos::parallel_for("test", NC, KOKKOS_LAMBDA(int c) {
      KELM::ZeroDwtColumn(c, NLEV, d.c, C.cf.base);
      KELM::ZeroDwtColumn(c, NLEV, d.n, C.nf.base);
      KELM::ZeroDwtColumn(c, NLEV, d.p, C.pf.base);
      for (int p = 3 * c; p < 3 * c + 3; ++p)
        KELM::DynCnbalPatch(c, p, p % 3, w0(p), w1(p), wtg, NLEV, DT, pft(p % 3), phen(p % 3), P, C, d);
      KELM::StateUpdateDynPatchColumn(c, NLEV, DT, d.c, C.cs.base);
      KELM::StateUpdateDynPatchColumn(c, NLEV, DT, d.n, C.ns.base);
      KELM::StateUpdateDynPatchColumn(c, NLEV, DT, d.p, C.ps.base);
    });
    Kokkos::fence();
  }
  double Conv(int e, int c) {
    const auto &f = e == 0 ? elm->bgcColumn.cf.base : e == 1 ? elm->bgcColumn.nf.base : elm->bgcColumn.pf.base;
    return Get(f.dwt_conv_flux)[c] * DT;
  }
};

TEST_F(DynPftBgc, TransferConservesMass) {
  const std::vector<double> w0{0.6, 0.4, 0.0, 0.5, 0.1, 0.4}, w1{0.6, 0.3, 0.1, 0.5, 0.0, 0.5};
  double before[3][NC];
  for (int e = 0; e < 3; ++e)
    for (int c = 0; c < NC; ++c) before[e][c] = Mass(e, c, w0);
  const double leaf5 = Get(elm->bgcPatch.cs.base.leaf)[5];
  Transfer(w0, w1, 1.0);
  for (int e = 0; e < 3; ++e)
    for (int c = 0; c < NC; ++c) {
      EXPECT_GT(Conv(e, c), 0.0);
      EXPECT_NEAR(Mass(e, c, w1) + Conv(e, c), before[e][c], 1e-12 * before[e][c]) << "element " << e << " column " << c;
    }
  // Patch 2 comes back from zero: only its seed (deciduous: in storage).
  EXPECT_EQ(Get(elm->bgcPatch.cs.base.leaf)[2], 0.0);
  EXPECT_DOUBLE_EQ(Get(elm->bgcPatch.cs.base.leaf_storage)[2], 1.0);
  EXPECT_DOUBLE_EQ(Get(elm->bgcPatch.cs.base.deadstem)[2], 0.1);
  EXPECT_DOUBLE_EQ(Get(elm->bgcPatch.ns.base.leaf_storage)[2], 1.0 / 30.0);
  EXPECT_EQ(Get(elm->bgcPatch.cnstate.dormant_flag)[2], 1.0);
  EXPECT_EQ(Get(elm->bgcPatch.cnstate.annavg_t2m)[2], 280.0);
  // Patch 5 grows from 0.4 to 0.5: diluted.
  EXPECT_NEAR(Get(elm->bgcPatch.cs.base.leaf)[5], leaf5 * 0.8, 1e-14 * leaf5);
  EXPECT_NEAR(Get(elm->bgcPatch.cnstate.lfpftd)[4], 0.1, 1e-16);
}

// ELM forms the conversion flux per gridcell area, everything else per
// column area.
TEST_F(DynPftBgc, ConversionFluxIsPerGridcell) {
  const std::vector<double> w0{0.6, 0.4, 0.0, 0.5, 0.1, 0.4}, w1{0.7, 0.3, 0.0, 0.6, 0.0, 0.4};
  Transfer(w0, w1, 1.0);
  const double conv = Conv(0, 0), prod = Get(elm->bgcColumn.cs.base.prod10)[0];
  TearDown();
  SetUp();
  Transfer(w0, w1, 0.25);
  EXPECT_NEAR(Conv(0, 0), 0.25 * conv, 1e-13 * conv);
  EXPECT_NEAR(Get(elm->bgcColumn.cs.base.prod10)[0], prod, 1e-13 * prod);
}

TEST_F(DynPftBgc, HarvestConservesMass) {
  const std::vector<double> w{0.6, 0.3, 0.1, 0.5, 0.0, 0.5}, one(NC, 1.0), rate{0.02, 0.0};
  Set(elm->bgcIn.wtcol, w);
  kELMSetDynPftBgcForcing(elm, one.data(), rate.data(), NC, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  double before[3][NC];
  for (int e = 0; e < 3; ++e)
    for (int c = 0; c < NC; ++c) before[e][c] = Mass(e, c, w);
  const auto dead = Get(elm->bgcPatch.cs.base.deadstem), bare = Get(elm->bgcPatch.cs.base.leaf);
  KELM::BgcClock clk;
  clk.dt = DT;
  clk.dayspyr = 365.0;
  KELM::CNHarvest(elm->bgcPatch, elm->bgcColumn, elm->bgcIn, elm->bgcPar, clk);
  KELM::VegSummaryHarvest(elm->bgcPatch, elm->bgcColumn, elm->bgcIn);
  Kokkos::fence();
  const auto &d = elm->dynPftBgcColumn;
  const auto atm = Get(elm->bgcColumn.cf.hrv_xsmrpool_to_atm);
  EXPECT_GT(atm[0], 0.0);
  EXPECT_EQ(atm[1], 0.0);
  for (int e = 0; e < 3; ++e) {
    const auto &x = e == 0 ? d.c : e == 1 ? d.n : d.p;
    for (int c = 0; c < NC; ++c) {
      const double out = (Get(x.hrv_deadstem_to_prod10)[c] + Get(x.hrv_deadstem_to_prod100)[c] + (e == 0 ? atm[c] : 0.0)) * DT;
      EXPECT_NEAR(Mass(e, c, w) + out, before[e][c], 1e-12 * before[e][c]) << "element " << e << " column " << c;
      if (c == 0) EXPECT_GT(out, 1e-9 * before[e][c]);
    }
  }
  const double m = 0.02 / (365.0 * 86400.0);
  EXPECT_NEAR(Get(d.c.hrv_deadstem_to_prod10)[0], 0.75 * m * (0.3 * dead[1] + 0.1 * dead[2]), 1e-22);
  EXPECT_EQ(Get(elm->bgcPatch.cs.base.leaf)[0], bare[0]);  // bare ground is not harvested
}

TEST_F(DynPftBgc, InactivePatchKeepsItsCanopy) {
  auto &cs = elm->bgcPatch.canopy;
  Set(cs.tlai, {0, 1, 2, 0, 1, 2});
  KELM::DynSubgridBegin(*elm, 1, 1, 0, DT);
  EXPECT_EQ(Get(elm->dynPftBgcPatch.prior_wtcol), lower);
  Kokkos::deep_copy(cs.tlai, 5.0);
  KELM::DynSubgridRestoreInactive(*elm);
  EXPECT_EQ(Get(cs.tlai), (std::vector<double>{5, 5, 2, 5, 5, 5}));
}

TEST_F(DynPft, BgcAllocatedFirst) {
  Turn_on();
  kELMAllocateBgc(elm, 10, 15, 8, 9, &ierr);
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
