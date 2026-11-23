/// @file test_glacier_surface.cpp
/// The glacier surface on the coupled path (glacier plan, G1/G3): `glacier`,
/// seeded by name through the registry, stepped through the glacier
/// sequence in kELMRunStep's order -- begin balance, canopy hydrology,
/// radiation, canopy temperature, bare-ground fluxes, ground heat flux,
/// SoilTemperature, SoilFluxes, snow water, snow layers, drainage, balance
/// check, albedo -- on persistent state, as the driver steps it.
///
/// The replay tests feed each kernel ELM's recorded glacier inputs for one
/// step, so they cannot see a coupling defect: a field one stage writes
/// that the next never reads. These run many steps on the shared state:
///   - the water balance closes every step, capped (cold start at
///     h2osno_max, snowing) and on bare ice melting in the sun;
///   - capped snowfall leaves as qflx_snwcp_ice, the diagnostic ice growth;
///   - melt in the ice layers shows up as the diagnostic ice melt;
///   - every glacier registry field is a GLCCOL (or TOPO) field.
/// Forcing is synthetic: these are consistency checks, not a comparison with
/// ELM, which the glacier twins (glc_gla20, glc_gla100) provide.

#include "kELM.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

namespace {

constexpr int NLEVSNO = 5, NLEVGRND = 15, NLEVTOT_P1 = 21;
constexpr double DT = 1800.0;
constexpr double DENICE = 917.0;

class GlacierSurfaceTest : public ::testing::Test {
protected:
  kELMType elm = nullptr;
  kELMErrorCode ierr = KELM_SUCCESS;

  void SetUp() override {
    kELMCreate(1, 1, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMInitSharedMetadata(elm, 1, 1, 1, 1, 1, DT, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMAllocateCells(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMAllocateGlacierSurface(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMSetGroundHeatFluxSb(elm, 5.670374419e-8, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    SeedIce();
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
  double Get1(const std::string &name) { return Get(name)[0]; }

  /// ELM's glacier cold start on the exponential ground grid: ice at 250 K
  /// (h2osoi_vol = 1, so h2osoi_ice = dz*denice), no liquid; snow-free.
  void SeedIce(double t_ice = 250.0) {
    std::vector<double> zsoi(NLEVGRND), dzsoi(NLEVGRND), zisoi(NLEVGRND + 1);
    for (int j = 0; j < NLEVGRND; ++j) zsoi[j] = 0.025 * (std::exp(0.5 * (j + 0.5)) - 1.0);
    dzsoi[0] = 0.5 * (zsoi[0] + zsoi[1]);
    for (int j = 1; j < NLEVGRND - 1; ++j) dzsoi[j] = 0.5 * (zsoi[j + 1] - zsoi[j - 1]);
    dzsoi[NLEVGRND - 1] = zsoi[NLEVGRND - 1] - zsoi[NLEVGRND - 2];
    zisoi[0] = 0.0;
    for (int j = 1; j < NLEVGRND; ++j) zisoi[j] = 0.5 * (zsoi[j - 1] + zsoi[j]);
    zisoi[NLEVGRND] = zsoi[NLEVGRND - 1] + 0.5 * dzsoi[NLEVGRND - 1];

    std::vector<double> ice(NLEVGRND), t(NLEVGRND, t_ice);
    for (int j = 0; j < NLEVGRND; ++j) ice[j] = dzsoi[j] * DENICE;
    Set("glccol:thermal.dz_soi", dzsoi);
    Set("glccol:thermal.zc_soi", zsoi);
    Set("glccol:thermal.zi_soi", zisoi);
    Set("glccol:thermal.t_soisno_soi", t);
    Set("glccol:snowsoil.h2osoi_ice_soi", ice);
    Set("glccol:snowsoil.h2osoi_liq_soi", std::vector<double>(NLEVGRND, 0.0));

    // The SoilTemperature layout's static ice geometry (slot NLEVSNO+1+j).
    std::vector<double> z(NLEVTOT_P1, 0.0), dz(NLEVTOT_P1, 0.0), zi(NLEVTOT_P1 + 1, 0.0);
    for (int j = 0; j < NLEVGRND; ++j) {
      z[NLEVSNO + 1 + j]  = zsoi[j];
      dz[NLEVSNO + 1 + j] = dzsoi[j];
    }
    for (int i = 0; i <= NLEVGRND; ++i) zi[NLEVSNO + 1 + i] = zisoi[i];
    Set("glccol:z_p1", z);
    Set("glccol:dz_p1", dz);
    Set("glccol:zi_p1", zi);
    Set("glccol:t_grnd", {t_ice});
    Set("cell:n_melt", {2.0});
  }

  /// A 4 m snow pack in one layer at 260 K, just over h2osno_max: capped
  /// (BeginColWaterBalance decides it each step, h2osno > 1000 mm).
  void SeedCappedSnow() {
    const double dzs = 4.0, h2osno = 1000.5;
    std::vector<double> dz(NLEVSNO, 0.0), ice(NLEVSNO, 0.0), t(NLEVSNO, 0.0);
    dz[0] = dzs; ice[0] = h2osno; t[0] = 260.0;   // slot 0 = the layer on the ice
    Set("glccol:snowsoil.dz_sno", dz);
    Set("glccol:snowsoil.h2osoi_ice_sno", ice);
    Set("glccol:snowsoil.h2osoi_liq_sno", std::vector<double>(NLEVSNO, 0.0));
    Set("glccol:snowsoil.t_soisno_sno", t);
    Set("glccol:snowsoil.snl", {-1.0});
    Set("glccol:snowsoil.h2osno", {h2osno});
    Set("glccol:snowsoil.snow_depth", {dzs});
    Set("glccol:snowsoil.frac_sno", {1.0});
    Set("glccol:snowsoil.frac_sno_eff", {1.0});
    Set("glccol:snowsoil.int_snow", {h2osno});
    Set("glccol:snowsoil.do_capsnow", {1.0});
    Set("glccol:snowsoil.snw_rds", std::vector<double>(NLEVSNO, 54.526));
  }

  /// Forcing as the driver leaves it, on the cell.
  void Force(double tbot, double rain, double snow, double sw) {
    Set("cell:forc_t", {tbot});
    Set("cell:forc_th", {tbot});
    Set("cell:forc_q", {tbot > 273.15 ? 0.006 : 0.001});
    Set("cell:forc_pbot", {7.0e4});
    Set("cell:forc_rho", {7.0e4 / (287.04 * tbot)});
    Set("cell:forc_u", {4.0});
    Set("cell:forc_v", {1.0});
    Set("cell:forc_hgt", {30.0});
    Set("cell:forc_lwrad", {tbot > 273.15 ? 330.0 : 200.0});
    Set("cell:coszen", {sw > 0.0 ? 0.6 : -0.1});
    Set("cell:forc_rain", {rain});
    Set("cell:forc_snow", {snow});
    Set("cell:forc_solad", {0.6 * sw, 0.6 * sw});
    Set("cell:forc_solai", {0.4 * sw, 0.4 * sw});
  }

  void Step() {
    kELMGlacierGatherForcing(elm, &ierr);                  ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeBeginWaterBalanceGlacier(elm, &ierr);       ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeCanopyHydrologyGlacier(elm, DT, &ierr);     ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSurfaceRadiationGlacier(elm, &ierr);        ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeCanopyTemperatureGlacier(elm, &ierr);       ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeBareGroundFluxesGlacier(elm, &ierr);        ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeGroundHeatFluxGlacier(elm, &ierr);          ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSoilTemperatureGlacier(elm, &ierr);         ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSoilFluxesGlacier(elm, &ierr);              ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSnowWaterGlacier(elm, DT, &ierr);           ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSnowLayersGlacier(elm, DT, &ierr);          ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeHydrologyDrainageGlacier(elm, &ierr);       ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMSnowAgeGrainGlacier(elm, &ierr);                   ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeWaterBalanceCheckGlacier(elm, &ierr);       ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMComputeSurfaceAlbedoGlacier(elm, &ierr);           ASSERT_EQ(ierr, KELM_SUCCESS);
  }
};

/// Capped from the start, snowing: while capped, snowfall becomes capped ice
/// (the diagnostic ice growth) and the pack does not grow; water closes.
TEST_F(GlacierSurfaceTest, CappedSnowfallBecomesIceRunoff) {
  SeedCappedSnow();
  const double snow = 1.0e-4;   // 0.36 mm/h
  int n_capped = 0;
  for (int n = 0; n < 48; ++n) {
    Force(255.0, 0.0, snow, n % 48 < 24 ? 300.0 : 0.0);
    ASSERT_NO_FATAL_FAILURE(Step());
    EXPECT_LT(std::fabs(Get1("glccol:errh2o")), 1.0e-9) << "step " << n;
    EXPECT_LT(std::fabs(Get1("glccol:errh2osno")), 1.0e-9) << "step " << n;
    EXPECT_LT(std::fabs(Get1("glccol:errsoi_col")), 1.0e-8) << "step " << n;
    // Capped while the pack is over h2osno_max: snowfall and frost leave as
    // capped ice; once sublimation takes it under, snow reaches the pack.
    const bool capped = Get1("glccol:snowsoil.do_capsnow") != 0.0;
    n_capped += capped ? 1 : 0;
    EXPECT_NEAR(Get1("glccol:qflx_snwcp_ice"),
                capped ? snow + Get1("glccol:qflx_dew_snow") : 0.0, 1e-15)
        << "step " << n;
    EXPECT_EQ(Get1("glccol:qflx_glcice_frz_diag"), Get1("glccol:qflx_snwcp_ice_col"));
  }
  EXPECT_LT(Get1("glccol:snowsoil.h2osno"), 1000.5 + 1.0e-6);
  EXPECT_GT(n_capped, 0);
  EXPECT_GT(Get1("glccol:qflx_snwcp_ice_col"), 0.0);
}

/// Bare ice at the melting point in strong sun: the top ice layer melts,
/// the liquid shows up as the diagnostic ice melt, and water still closes
/// (it leaves through the qflx_qrgwl residual, not the drainage).
TEST_F(GlacierSurfaceTest, BareIceMeltsIntoDiagnostic) {
  SeedIce(273.0);
  double melt_seen = 0.0;
  for (int n = 0; n < 48; ++n) {
    Force(283.0, 0.0, 0.0, 600.0);
    ASSERT_NO_FATAL_FAILURE(Step());
    EXPECT_LT(std::fabs(Get1("glccol:errh2o")), 1.0e-8) << "step " << n;
    EXPECT_LT(std::fabs(Get1("glccol:errsoi_col")), 1.0e-8) << "step " << n;
    EXPECT_EQ(Get1("glccol:qflx_drain"), 0.0);
    EXPECT_EQ(Get1("glccol:qflx_surf"), 0.0);
    melt_seen = std::fmax(melt_seen, Get1("glccol:qflx_glcice_melt_diag"));
    EXPECT_NEAR(Get1("glccol:qflx_glcice_diag"),
                Get1("glccol:qflx_glcice_frz_diag") - Get1("glccol:qflx_glcice_melt_diag"), 1e-15);
  }
  EXPECT_GT(melt_seen, 0.0);
  EXPECT_GT(Get("glccol:snowsoil.h2osoi_liq_soi")[0], 0.0);
  EXPECT_NEAR(Get1("glccol:emg"), 0.97, 0.0);
  EXPECT_NEAR(Get1("glccol:soilbeta"), 1.0, 0.0);
  // Lit bare ice: the ground and patch albedo are albice (0.60, 0.40).
  auto albd = Get("glccol:albd");
  EXPECT_NEAR(albd[0], 0.60, 1e-15);
  EXPECT_NEAR(albd[1], 0.40, 1e-15);
}

/// ELM's *_ICE profiles (set_nonice=spval) are the cell's glacier column on
/// levgrnd; a cell without glacier is spval.
TEST_F(GlacierSurfaceTest, IceProfilesAreGlacierColumnProfiles) {
  const int lake_of[1] = {-1};
  const double wn[1] = {0.0}, wl[1] = {0.0};
  kELMHistorySetLandunitWeights(elm, lake_of, wn, wl, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  const int glc_of[1] = {0};
  const double wg[1] = {1.0};
  kELMHistorySetGlacierWeights(elm, glc_of, wg, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (const char *n : {"TSOI_ICE", "SOILLIQ_ICE", "SOILICE_ICE"}) {
    kELMHistoryActivate(elm, n, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS) << n;
  }
  kELMHistoryAccumulate(elm, &ierr);  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);   ASSERT_EQ(ierr, KELM_SUCCESS);

  const auto ice = Get("glccol:snowsoil.h2osoi_ice_soi");
  std::vector<double> t(NLEVGRND), liq(NLEVGRND), sice(NLEVGRND);
  kELMHistoryGetField(elm, "TSOI_ICE", t.data(), NLEVGRND, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryGetField(elm, "SOILLIQ_ICE", liq.data(), NLEVGRND, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryGetField(elm, "SOILICE_ICE", sice.data(), NLEVGRND, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (int j = 0; j < NLEVGRND; ++j) {
    EXPECT_DOUBLE_EQ(t[j], 250.0) << j;
    EXPECT_DOUBLE_EQ(liq[j], 0.0) << j;
    EXPECT_DOUBLE_EQ(sice[j], ice[j]) << j;
  }

  // No glacier on the cell: spval, never the glacier column's profile.
  kELMHistoryReset(elm, &ierr);       ASSERT_EQ(ierr, KELM_SUCCESS);
  const int none[1] = {-1};
  const double w0[1] = {0.0}, w1[1] = {1.0};
  kELMHistorySetLandunitWeights(elm, lake_of, w1, wl, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistorySetGlacierWeights(elm, none, w0, 1, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryAccumulate(elm, &ierr);  ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryNormalize(elm, &ierr);   ASSERT_EQ(ierr, KELM_SUCCESS);
  kELMHistoryGetField(elm, "TSOI_ICE", t.data(), NLEVGRND, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  for (int j = 0; j < NLEVGRND; ++j) EXPECT_GT(t[j], 1.0e35) << j;
}

TEST(GlacierSurfaceAlloc, RefusesNoColumns) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMCreate(1, 1, 0, &elm, &ierr);
  kELMAllocateGlacierSurface(elm, 0, &ierr);
  EXPECT_NE(ierr, KELM_SUCCESS);
  kELMDestroy(&elm, &ierr);
}

/// Every glccol registry field is a glacier-column field (or rank-local
/// topology), so a glacier restart is layout-independent.
TEST(GlacierSurfaceAlloc, FieldsAreGlacierColumnFields) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  kELMCreate(1, 1, 0, &elm, &ierr);
  kELMAllocateGlacierSurface(elm, 3, &ierr);
  ASSERT_EQ(ierr, KELM_SUCCESS);
  EXPECT_EQ(kELMNumGlacierColumns(elm), 3);
  int n = 0;
  kELMRestartFieldCount(elm, &n, &ierr);
  int seen = 0;
  for (int i = 0; i < n; ++i) {
    char buf[128];
    int n1 = 0, n2 = 0, kind = 0;
    kELMRestartFieldInfo(elm, i, buf, sizeof(buf), &n1, &n2, &kind, &ierr);
    if (std::string(buf).rfind("glccol:", 0) != 0) continue;
    ++seen;
    EXPECT_TRUE(kind == KELM_RESTART_KIND_GLCCOL || kind == KELM_RESTART_KIND_TOPO) << buf;
    EXPECT_EQ(n1, 3) << buf;
  }
  EXPECT_GT(seen, 200);
  kELMDestroy(&elm, &ierr);
}

} // namespace

int main(int argc, char **argv) {
  Kokkos::initialize(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
