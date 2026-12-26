/// @file test_lake_surface.cpp
/// The lake surface on the coupled path (plan Stage 6.5, L2): lakeCol,
/// seeded by name through the registry, stepped through the full
/// lake sequence -- begin balance, forcing gather, albedo, radiation,
/// LakeFluxes, LakeTemperature, LakeHydrology, balance check -- on persistent
/// state, the way the driver steps it.
///
/// Replay tests feed each lake kernel ELM's recorded inputs for one step, so
/// they cannot see a coupling defect: a field one kernel writes that the next
/// one never reads. These tests run many steps on the shared state:
///   - water balance closes every step, warm and through snowfall;
///   - snow forms, and the snow geometry LakeHydrology changes is the one
///     LakeFluxes and LakeTemperature read (one View, not three copies);
///   - LakeTemperature's zi is the shifted copy of the shared zi.
/// Forcing is synthetic: these are consistency checks, not a comparison with
/// ELM, which the coupled twins (brazil_lake20, glc_lake20) provide.

#include "kELM.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

constexpr int NLEVSNO = 5, NLEVGRND = 15, NLEVTOT = 20, NLEVLAK = 10;
constexpr double DT = 1800.0;

class LakeSurfaceTest : public ::testing::Test {
protected:
  kELMType elm = nullptr;
  kELMErrorCode ierr = KELM_SUCCESS;

  void SetUp() override {
    kELMCreate(1, 1, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMInitSharedMetadata(elm, 1, 1, 1, 1, 1, DT, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMAllocateLakeSurface(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    SeedColdStart();
  }
  void TearDown() override { kELMDestroy(&elm, &ierr); }

  void Set(const std::string &name, const std::vector<double> &v) {
    int i = -1;
    kELMRestartFieldFind(elm, name.c_str(), &i, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    kELMRestartFieldSet(elm, i, v.data(), static_cast<int>(v.size()), &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << name;
  }
  std::vector<double> Get(const std::string &name) {
    int i = -1, n1 = 0, n2 = 0, kind = 0;
    char buf[128];
    kELMRestartFieldFind(elm, name.c_str(), &i, &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS) << name;
    kELMRestartFieldInfo(elm, i, buf, sizeof(buf), &n1, &n2, &kind, &ierr);
    std::vector<double> v(n1 * (n2 > 0 ? n2 : 1));
    kELMRestartFieldGet(elm, i, v.data(), static_cast<int>(v.size()), &ierr);
    EXPECT_EQ(ierr, KELM_SUCCESS) << name;
    return v;
  }

  /// ELM's lake cold start, for a 10 m lake (initVerticalMod, ColumnDataType
  /// and LakeStateType InitCold), on the exponential soil grid.
  void SeedColdStart() {
    const double dzlak[NLEVLAK] = {0.1, 1, 2, 3, 4, 5, 7, 7, 10.45, 10.45};
    const double depth = 10.0, ref = 44.775 + 0.5 * 10.45;
    const double ratio = depth / ref;
    std::vector<double> dz_lake(NLEVLAK), z_lake(NLEVLAK);
    dz_lake[0] = dzlak[0];
    for (int j = 1; j < NLEVLAK - 1; ++j) dz_lake[j] = dzlak[j] * ratio;
    dz_lake[NLEVLAK - 1] = dzlak[NLEVLAK - 1] * ratio - (dz_lake[0] - dzlak[0] * ratio);
    z_lake[0] = 0.05;
    for (int j = 1; j < NLEVLAK; ++j) z_lake[j] = z_lake[j - 1] + 0.5 * (dz_lake[j - 1] + dz_lake[j]);

    std::vector<double> zsoi(NLEVGRND), dzsoi(NLEVGRND), zisoi(NLEVGRND + 1);
    for (int j = 0; j < NLEVGRND; ++j) zsoi[j] = 0.025 * (std::exp(0.5 * (j + 0.5)) - 1.0);
    dzsoi[0] = 0.5 * (zsoi[0] + zsoi[1]);
    for (int j = 1; j < NLEVGRND - 1; ++j) dzsoi[j] = 0.5 * (zsoi[j + 1] - zsoi[j - 1]);
    dzsoi[NLEVGRND - 1] = zsoi[NLEVGRND - 1] - zsoi[NLEVGRND - 2];
    zisoi[0] = 0.0;
    for (int j = 1; j < NLEVGRND; ++j) zisoi[j] = 0.5 * (zsoi[j - 1] + zsoi[j]);
    zisoi[NLEVGRND] = zsoi[NLEVGRND - 1] + 0.5 * dzsoi[NLEVGRND - 1];

    std::vector<double> dz(NLEVTOT, 0.0), z(NLEVTOT, 0.0), zi(NLEVTOT + 1, 0.0),
        t(NLEVTOT, 0.0), liq(NLEVTOT, 0.0), ice(NLEVTOT, 0.0);
    const double watsat = 0.45;
    for (int j = 0; j < NLEVGRND; ++j) {
      const int m = j + NLEVSNO;
      dz[m] = dzsoi[j];
      z[m] = zsoi[j];
      t[m] = 277.0;
      liq[m] = (j < 10) ? dzsoi[j] * 1000.0 * watsat : 0.0;
    }
    for (int i = 0; i <= NLEVGRND; ++i) zi[i + NLEVSNO] = zisoi[i];

    Set("lakecol:lakedepth", {depth});
    Set("lakecol:lakefetch", {-1.0});
    Set("lakecol:etal", {-1.0});
    Set("lakecol:dz_lake", dz_lake);
    Set("lakecol:z_lake", z_lake);
    Set("lakecol:watsat", std::vector<double>(NLEVGRND, watsat));
    Set("lakecol:tksatu", std::vector<double>(NLEVGRND, 2.0));
    Set("lakecol:tkmg", std::vector<double>(NLEVGRND, 3.0));
    Set("lakecol:tkdry", std::vector<double>(NLEVGRND, 0.25));
    Set("lakecol:csol", std::vector<double>(NLEVGRND, 2.0e6));
    Set("lakecol:t_lake", std::vector<double>(NLEVLAK, 277.0));
    Set("lakecol:savedtke1", {0.57});
    Set("lakecol:ust_lake", {0.1});
    Set("lakecol:z0mg", {0.0004});
    Set("lakecol:t_grnd", {277.0});
    Set("lakecol:dz", dz);
    Set("lakecol:z", z);
    Set("lakecol:zi", zi);
    Set("lakecol:t_soisno", t);
    Set("lakecol:h2osoi_liq", liq);
    Set("lakecol:h2osoi_ice", ice);
    Set("lakecol:snw_rds", std::vector<double>(NLEVSNO, 0.0));
    Set("lakecol:forc_hgt", {30.0});
  }

  /// Forcing as the driver leaves it: the cell's (`cell`), which
  /// kELMLakeGatherForcing copies.
  void Force(double tbot, double rain, double snow, double sw) {
    Set("cell:forc_t", {tbot});
    Set("cell:forc_th", {tbot});
    Set("cell:forc_q", {tbot > 273.15 ? 0.008 : 0.002});
    Set("cell:forc_pbot", {1.0e5});
    Set("cell:forc_rho", {1.0e5 / (287.04 * tbot)});
    Set("cell:forc_u", {4.0});
    Set("cell:forc_v", {1.0});
    Set("cell:forc_lwrad", {tbot > 273.15 ? 380.0 : 230.0});
    Set("cell:lat_rad", {0.8});
    Set("cell:coszen", {sw > 0.0 ? 0.5 : -0.1});
    Set("cell:forc_rain", {rain});
    Set("cell:forc_snow", {snow});
    Set("lakecol:forc_solad", {0.6 * sw, 0.6 * sw});
    Set("lakecol:forc_solai", {0.4 * sw, 0.4 * sw});
  }

  void Step() {
    kELMComputeBeginWaterBalanceLake(elm, &ierr); ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMLakeGatherForcing(elm, &ierr);            ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSurfaceRadiationLake(elm, &ierr);  ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeLakeFluxesLake(elm, &ierr);        ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeLakeTemperatureLake(elm, DT, &ierr); ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeLakeHydrologyLake(elm, DT, &ierr); ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeWaterBalanceCheckLake(elm, DT, &ierr); ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSurfaceAlbedoLake(elm, &ierr);     ASSERT_EQ(ierr, KELM_SUCCESS);
  }
};

/// A warm, rainy day: the water balance closes every step, and the lake
/// stays physical.
TEST_F(LakeSurfaceTest, WarmLakeConservesWater) {
  double worst = 0.0;
  for (int n = 0; n < 48; ++n) {
    const double sw = (n % 48 >= 12 && n % 48 < 36) ? 500.0 : 0.0;
    Force(293.0, 2.0e-4, 0.0, sw);
    Step();
    worst = std::max(worst, std::fabs(Get("lakecol:errh2o")[0]));
    for (double tl : Get("lakecol:t_lake")) {
      ASSERT_TRUE(std::isfinite(tl));
      ASSERT_GT(tl, 270.0);
      ASSERT_LT(tl, 310.0);
    }
  }
  std::printf("  warm: worst |errh2o| %.3e mm, t_lake(1) %.4f K, eflx_lh_tot %.2f W/m2\n",
              worst, Get("lakecol:t_lake")[0], Get("lakecol:eflx_lh_tot")[0]);
  EXPECT_LT(worst, 1.0e-9) << "lake water balance, mm";
  EXPECT_GT(Get("lakecol:eflx_lh_tot")[0], -500.0);
}

/// Snowfall on a freezing lake: snow layers form on the persistent state,
/// water still closes, and the snow geometry is one View -- LakeHydrology's
/// changes to dz are what the other kernels see next step.
TEST_F(LakeSurfaceTest, SnowOnFrozenLakeSharesGeometry) {
  double worst = 0.0, worst_sno = 0.0;
  int min_snl = 0;
  for (int n = 0; n < 96; ++n) {
    Force(258.0, 0.0, 4.0e-4, 0.0);
    Step();
    worst = std::max(worst, std::fabs(Get("lakecol:errh2o")[0]));
    min_snl = std::min(min_snl, static_cast<int>(Get("lakecol:snl")[0]));
    worst_sno = std::max(worst_sno, std::fabs(Get("lakecol:errh2osno")[0]));
    if (Get("lakecol:snl")[0] < 0) {
      EXPECT_GE(Get("lakecol:snow_sources")[0], 4.0e-4);
    }
  }
  EXPECT_LT(worst_sno, 1.0e-9) << "lake snow balance through snowfall, mm";
  std::printf("  snow: worst |errh2o| %.3e mm, min snl %d, snow_depth %.4f m, "
              "h2osno %.3f mm, icefrac(1) %.4f\n", worst, min_snl,
              Get("lakecol:snow_depth")[0], Get("lakecol:h2osno")[0],
              Get("lakecol:lake_icefrac")[0]);
  EXPECT_LT(worst, 1.0e-9) << "lake water balance through snowfall, mm";
  ASSERT_LT(min_snl, 0) << "no snow layer formed in 48 h of snowfall";

  // The snow pack's thickness is the sum of the active snow dz -- in the ONE
  // shared view -- and equals snow_depth.
  const auto dz = Get("lakecol:dz");
  const int snl = static_cast<int>(Get("lakecol:snl")[0]);
  double sum = 0.0;
  for (int j = NLEVSNO + snl; j < NLEVSNO; ++j) sum += dz[j];
  EXPECT_NEAR(sum, Get("lakecol:snow_depth")[0], 1.0e-9);

  // The top lake layer has frozen under 48 h at 258 K.
  EXPECT_GT(Get("lakecol:lake_icefrac")[0], 0.0);
}

/// Over H2OSNO_MAX the snowfall leaves as qflx_snwcp_ice and the snow balance
/// still closes on ELM's capped sources and sinks.
TEST_F(LakeSurfaceTest, CappedLakeSnowConserves) {
  for (int n = 0; n < 48; ++n) {
    Force(258.0, 0.0, 4.0e-4, 0.0);
    Step();
  }
  const int j = NLEVSNO - 1;
  auto ice = Get("lakecol:h2osoi_ice");
  auto sno = Get("lakecol:h2osno");
  ASSERT_LT(Get("lakecol:snl")[0], 0.0);
  ice[j] += 1100.0;
  sno[0] += 1100.0;
  Set("lakecol:h2osoi_ice", ice);
  Set("lakecol:h2osno", sno);
  Force(258.0, 0.0, 4.0e-4, 0.0);
  Step();
  EXPECT_EQ(Get("lakecol:do_capsnow")[0], 1.0);
  EXPECT_GE(Get("lakecol:qflx_snwcp_ice")[0], 4.0e-4);
  EXPECT_LT(std::fabs(Get("lakecol:errh2osno")[0]), 1.0e-9);
  EXPECT_LT(std::fabs(Get("lakecol:errh2o")[0]), 1.0e-9);
}

/// LakeTemperature's zi is the shared zi shifted one slot: its slot j is the
/// bottom interface of layer j (ELM zi(j-4)), the shared slot j+1.
TEST_F(LakeSurfaceTest, TemperatureZiIsShiftedSharedZi) {
  Force(290.0, 0.0, 0.0, 0.0);
  Step();
  const auto zi = Get("lakecol:zi");
  const auto zlt = Get("lakecol:zi_lt");
  for (int j = 0; j < NLEVTOT; ++j) EXPECT_EQ(zlt[j], zi[j + 1]) << "slot " << j;
  EXPECT_EQ(zi[NLEVSNO], 0.0) << "snow/ground interface";
}

/// History over a cell that is part lake: the cell is ELM's landunit-weighted
/// mean -- the lake surface's own value for a lake-defined field (TG), zero
/// for one ELM zeroes over lake (H2OCAN), the natural value for one ELM
/// leaves missing over lake (BTRAN).
TEST_F(LakeSurfaceTest, HistoryBlendsLakeByLandunitWeight) {
  Set("natpatch:wtcol", {1.0}); // PATCH_TO_COL activation checks sum(wtcol) = 1
  Set("natcol:col_npfts", {1.0});
  for (const char *n : {"TG", "H2OCAN", "BTRAN"}) {
    kELMHistoryActivate(elm, n, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << n;
  }
  const int lake_of[1] = {0};
  const double wn[1] = {0.8}, wl[1] = {0.2};
  kELMHistorySetLandunitWeights(elm, lake_of, wn, wl, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  Set("natcol:t_grnd", {300.0});
  Set("lakecol:t_grnd", {280.0});
  Set("natpatch:h2ocan", {0.5});
  Set("natpatch:btran", {0.7});
  kELMHistoryAccumulate(elm, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_DOUBLE_EQ(Get("hist:TG")[0], 0.8 * 300.0 + 0.2 * 280.0);
  EXPECT_DOUBLE_EQ(Get("hist:H2OCAN")[0], 0.8 * 0.5);
  EXPECT_DOUBLE_EQ(Get("hist:BTRAN")[0], 0.7);
}

/// A lake surface needs at least one column.
TEST(LakeSurfaceAlloc, RefusesNoColumns) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMCreate(1, 1, 0, &elm, &ierr);
  kELMAllocateLakeSurface(elm, 0, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT);
  kELMDestroy(&elm, &ierr);
}

/// ELM's one lake patch per column lives in lakeCol: its fields are lakecol
/// kind, sized by the lake column count, and no lakepatch field remains.
TEST(LakeSurfaceAlloc, PatchFieldsAreLakeColumnFields) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMCreate(1, 1, 0, &elm, &ierr);
  kELMAllocateLakeSurface(elm, 3, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (const char *nm : {"lakecol:albd", "lakecol:sabg_lyr", "lakecol:eflx_lh_tot",
                         "lakecol:forc_hgt", "lakecol:qflx_snow_grnd_patch"}) {
    int i = -1, n1 = 0, n2 = 0, kind = -1;
    char buf[128];
    kELMRestartFieldFind(elm, nm, &i, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    kELMRestartFieldInfo(elm, i, buf, sizeof(buf), &n1, &n2, &kind, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << nm;
    EXPECT_EQ(n1, 3) << nm;
    EXPECT_EQ(kind, KELM_RESTART_KIND_LAKECOL) << nm;
  }
  for (const char *nm : {"lakepatch:albd", "lakepatch:patch_column"}) {
    int i = 0;
    kELMRestartFieldFind(elm, nm, &i, &ierr);
    EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << nm;
    EXPECT_EQ(i, -1) << nm;
  }
  kELMDestroy(&elm, &ierr);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
