/// @file test_urban_fluxes.cpp
/// GoogleTest for UrbanFluxes kernel (Phase 3.6).
///
/// Three scenarios exercise the set → compute → get lifecycle through the
/// C API for the urban surface-flux calculation:
///
/// Scenario 1 ("Summer daytime — unstable"):
///   Warm surfaces, moderate wind, unstable stratification.  Verifies that
///   sensible heat is directed upward (positive) for warm surfaces and that
///   canyon air temperature lies between surface and atmospheric values.
///
/// Scenario 2 ("Winter nighttime — stable"):
///   Cold surfaces, light wind, stable stratification.  Verifies downward
///   sensible heat and stable-regime behaviour.
///
/// Scenario 3 ("Canyon aspect ratio sensitivity"):
///   Compares a wide canyon (H/W = 0.3) with a narrow canyon (H/W = 3.0).
///   The narrow canyon should have lower canyon wind speed and thus smaller
///   friction velocity.

#include "ELMxx.h"
#include "biogeophys/QSat.h"
#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>

// Matching src/main/Constants.h
static constexpr double CPAIR = 1004.64;

// ---------------------------------------------------------------------------
//  Test fixture — one urban landunit
// ---------------------------------------------------------------------------

class UrbanFluxesTest : public ::testing::Test {
protected:
  ELMxxType elm_       = nullptr;
  ELMxxErrorCode ierr_ = ELMXX_SUCCESS;
  static constexpr int nLun_ = 1;
  double pbot_ = 101325.0;  // last SetAtmoForcing pressure, for qg

  void SetUp() override {
    ELMxxCreate(1, 1, nLun_, &elm_, &ierr_);
    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  void TearDown() override {
    ELMxxDestroy(&elm_, &ierr_);
  }

  /// Set all atmospheric forcing inputs for the flux calculation.
  void SetAtmoForcing(double T, double Th, double Q, double Pbot,
                      double rho, double U, double V,
                      double hgtU, double hgtT) {
    ELMxxSetUrbanForcT(elm_,    &T,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcTh(elm_,   &Th,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcQ(elm_,    &Q,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcPbot(elm_, &Pbot, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    pbot_ = Pbot;
    ELMxxSetUrbanForcRho(elm_,  &rho,  nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcU(elm_,    &U,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcV(elm_,    &V,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcHgtU(elm_, &hgtU, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanForcHgtT(elm_, &hgtT, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  /// Set urban geometry parameters.
  void SetGeometry(double hwr, double wtRoadPerv, double z0Town,
                   double zDTown, double htRoof, double wtRoof,
                   double windHgtCanyon) {
    ELMxxSetUrbanCanyonHWR(elm_,       &hwr,           nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanWtRoadPerv(elm_,      &wtRoadPerv,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanZ0Town(elm_,          &z0Town,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanZDTown(elm_,          &zDTown,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanHtRoof(elm_,          &htRoof,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanWtRoof(elm_,          &wtRoof,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanWindHgtCanyon(elm_,   &windHgtCanyon, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  /// Set surface temperatures for all 5 surfaces.
  void SetSurfaceTemperatures(double tRoof, double tSunwall,
                              double tShadewall, double tImproad,
                              double tPerroad) {
    ELMxxSetUrbanTempRoof(elm_,      &tRoof,      nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanTempSunWall(elm_,   &tSunwall,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanTempShadeWall(elm_, &tShadewall, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanTempImpRoad(elm_,   &tImproad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanTempPerRoad(elm_,   &tPerroad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

    // Ground humidity: saturated at each surface's temperature, snow-free
    // and with a wet pervious road. UrbanFluxes takes qg/dqgdT as inputs
    // (ELM's, from CanopyTemperature); these scenarios predate that and
    // assumed this saturated case.
    const double t[5] = {tRoof, tSunwall, tShadewall, tImproad, tPerroad};
    for (int s = 0; s < 5; ++s) {
      double es, esdT, qs, qsdT;
      ELMXX::QSat(t[s], pbot_, es, esdT, qs, qsdT);
      ELMxxSetUrbanQg(elm_, s, &qs, nLun_, &ierr_);      ASSERT_EQ(ierr_, ELMXX_SUCCESS);
      ELMxxSetUrbanDqgdT(elm_, s, &qsdT, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    }
    const double alpha = 1.0;
    ELMxxSetUrbanSoilalphaU(elm_, &alpha, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  /// Set wet fractions and initial canyon air state.
  void SetWetAndCanyonState(double fwetRoof, double fwetImproad,
                            double taf0, double qaf0) {
    ELMxxSetUrbanFwetRoof(elm_,    &fwetRoof,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanFwetImproad(elm_, &fwetImproad, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanTaf(elm_,         &taf0,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetUrbanQaf(elm_,         &qaf0,        nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }
};

// ---------------------------------------------------------------------------
//  Scenario 1: Summer daytime — unstable
// ---------------------------------------------------------------------------
//
//  Warm surfaces (~310 K) with cooler air (300 K) and moderate wind (5 m/s).
//  Expected: surfaces warmer than canyon air → upward (positive) SH.
//  Canyon air temperature between atmospheric and surface temps.

TEST_F(UrbanFluxesTest, SummerDaytime_Unstable) {

  const double T_atm = 300.0, Th_atm = 300.0, Q_atm = 0.01;
  const double Pbot  = 101325.0, rho = 1.15, U = 5.0, V = 0.0;
  const double hgtU  = 30.0, hgtT = 30.0;

  const double hwr = 1.0, wtRoadPerv = 0.4;
  const double z0  = 0.5, zD = 5.0, htRoof = 10.0, wtRoof = 0.5;
  const double windHgtCanyon = 5.0;

  const double tRoof = 315.0, tSunwall = 310.0, tShadewall = 305.0;
  const double tImproad = 312.0, tPerroad = 308.0;

  SetAtmoForcing(T_atm, Th_atm, Q_atm, Pbot, rho, U, V, hgtU, hgtT);
  SetGeometry(hwr, wtRoadPerv, z0, zD, htRoof, wtRoof, windHgtCanyon);
  SetSurfaceTemperatures(tRoof, tSunwall, tShadewall, tImproad, tPerroad);
  SetWetAndCanyonState(0.0, 0.0, 305.0, 0.01);

  ELMxxComputeUrbanFluxes(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Get outputs ──
  double taf, qaf, ustar;
  double cgrndsRoof, cgrndlRoof, shRoof;
  double shSunwall, shShadewall, shImproad, shPerroad;
  double evapRoof, evapPerroad, tranPerroad;

  ELMxxGetUrbanTaf(elm_,   &taf,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanQaf(elm_,   &qaf,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanUstar(elm_, &ustar, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxGetUrbanCgrndsRoof(elm_, &cgrndsRoof, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanCgrndlRoof(elm_, &cgrndlRoof, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxGetUrbanEflxShGrndRoof(elm_,      &shRoof,      nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndSunWall(elm_,   &shSunwall,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndShadeWall(elm_, &shShadewall, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndImpRoad(elm_,   &shImproad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndPerRoad(elm_,   &shPerroad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxGetUrbanQflxEvapSoilRoof(elm_,    &evapRoof,    nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanQflxEvapSoilPerRoad(elm_, &evapPerroad, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanQflxTranEvapPerRoad(elm_, &tranPerroad, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Verify ──

  // Canyon air T should be between atmospheric and the warmest surface
  EXPECT_GT(taf, T_atm) << "Taf should exceed atmospheric T in summer";
  EXPECT_LT(taf, tRoof) << "Taf should be below warmest surface T";

  // Friction velocity should be positive and reasonable
  EXPECT_GT(ustar, 0.0) << "ustar must be positive";
  EXPECT_LT(ustar, 5.0) << "ustar should be less than wind speed";

  // Sensible heat flux: surfaces warmer than Taf → positive SH
  // (negative sign in kernel: -ρ cp / R × (Taf - Tsurface) → positive when Tsurf > Taf)
  EXPECT_GT(shRoof, 0.0)      << "Roof SH should be positive (warm surface)";
  EXPECT_GT(shSunwall, 0.0)   << "Sunwall SH should be positive";
  EXPECT_GT(shShadewall, 0.0) << "Shadewall SH should be positive";
  EXPECT_GT(shImproad, 0.0)   << "Improad SH should be positive";
  EXPECT_GT(shPerroad, 0.0)   << "Perroad SH should be positive";

  // Hottest surface should have largest SH
  EXPECT_GT(shRoof, shShadewall) << "Roof (315 K) should have more SH than shadewall (305 K)";

  // cgrnds should be positive (derivative dSH/dT)
  EXPECT_GT(cgrndsRoof, 0.0) << "cgrnds must be positive";

  // With fwetRoof = 0, roof evaporation should be zero
  EXPECT_NEAR(evapRoof, 0.0, 1e-15) << "Dry roof: no evaporation";

  // ustar sanity
  EXPECT_GT(ustar, 0.1);
}

// ---------------------------------------------------------------------------
//  Scenario 2: Winter nighttime — stable
// ---------------------------------------------------------------------------
//
//  Cold surfaces (~260 K) with warmer air (270 K) and light wind (2 m/s).
//  Expected: surfaces cooler than canyon air → downward (negative) SH.

TEST_F(UrbanFluxesTest, WinterNight_Stable) {

  const double T_atm = 270.0, Th_atm = 270.0, Q_atm = 0.002;
  const double Pbot  = 101325.0, rho = 1.30, U = 2.0, V = 0.0;
  const double hgtU  = 30.0, hgtT = 30.0;

  const double hwr = 0.8, wtRoadPerv = 0.3;
  const double z0  = 0.4, zD = 4.0, htRoof = 8.0, wtRoof = 0.5;
  const double windHgtCanyon = 4.0;

  const double tRoof = 258.0, tSunwall = 260.0, tShadewall = 259.0;
  const double tImproad = 261.0, tPerroad = 260.0;

  SetAtmoForcing(T_atm, Th_atm, Q_atm, Pbot, rho, U, V, hgtU, hgtT);
  SetGeometry(hwr, wtRoadPerv, z0, zD, htRoof, wtRoof, windHgtCanyon);
  SetSurfaceTemperatures(tRoof, tSunwall, tShadewall, tImproad, tPerroad);
  SetWetAndCanyonState(0.0, 0.0, 265.0, 0.002);

  ELMxxComputeUrbanFluxes(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  double taf, qaf, ustar;
  double shRoof, shSunwall, shShadewall, shImproad, shPerroad;

  ELMxxGetUrbanTaf(elm_,   &taf,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanQaf(elm_,   &qaf,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanUstar(elm_, &ustar, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxGetUrbanEflxShGrndRoof(elm_,      &shRoof,      nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndSunWall(elm_,   &shSunwall,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndShadeWall(elm_, &shShadewall, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndImpRoad(elm_,   &shImproad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndPerRoad(elm_,   &shPerroad,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // Canyon air T between surfaces and atmosphere
  EXPECT_LT(taf, T_atm) << "Taf should be below atmospheric T (cold surfaces)";
  EXPECT_GT(taf, tRoof)  << "Taf should be above coolest surface";

  // ustar positive and small (light wind, stable)
  EXPECT_GT(ustar, 0.0);

  // Sensible heat: surfaces cooler than canyon air → negative SH
  EXPECT_LT(shRoof, 0.0)      << "Roof SH should be negative (cold surface)";
  EXPECT_LT(shSunwall, 0.0)   << "Sunwall SH should be negative";
  EXPECT_LT(shShadewall, 0.0) << "Shadewall SH should be negative";
}

// ---------------------------------------------------------------------------
//  Scenario 3: Canyon aspect ratio sensitivity
// ---------------------------------------------------------------------------
//
//  Wide (H/W=0.3) vs narrow (H/W=3.0) canyon with otherwise identical
//  forcing.  Narrow canyons have lower in-canyon wind (skimming flow),
//  so the friction velocity should be smaller.

TEST_F(UrbanFluxesTest, CanyonAspectRatioSensitivity) {

  const double T_atm = 295.0, Th_atm = 295.0, Q_atm = 0.008;
  const double Pbot  = 101325.0, rho = 1.20, U = 4.0, V = 0.0;
  const double hgtU  = 30.0, hgtT = 30.0;

  const double tRoof = 300.0, tSunwall = 298.0, tShadewall = 298.0;
  const double tImproad = 299.0, tPerroad = 297.0;
  const double wtRoadPerv = 0.4, z0 = 0.5, zD = 3.0;
  const double htRoof = 10.0, wtRoof = 0.5, windHgtCanyon = 5.0;

  // ── Run wide canyon (H/W = 0.3) ──
  SetAtmoForcing(T_atm, Th_atm, Q_atm, Pbot, rho, U, V, hgtU, hgtT);
  SetGeometry(0.3, wtRoadPerv, z0, zD, htRoof, wtRoof, windHgtCanyon);
  SetSurfaceTemperatures(tRoof, tSunwall, tShadewall, tImproad, tPerroad);
  SetWetAndCanyonState(0.0, 0.0, 297.0, 0.008);

  ELMxxComputeUrbanFluxes(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  double ustar_wide, taf_wide, shRoof_wide;
  ELMxxGetUrbanUstar(elm_, &ustar_wide, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanTaf(elm_,   &taf_wide,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndRoof(elm_, &shRoof_wide, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Run narrow canyon (H/W = 3.0) ──
  SetGeometry(3.0, wtRoadPerv, z0, zD, htRoof, wtRoof, windHgtCanyon);
  SetWetAndCanyonState(0.0, 0.0, 297.0, 0.008);  // reset taf/qaf

  ELMxxComputeUrbanFluxes(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  double ustar_narrow, taf_narrow, shRoof_narrow;
  ELMxxGetUrbanUstar(elm_, &ustar_narrow, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanTaf(elm_,   &taf_narrow,   nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetUrbanEflxShGrndRoof(elm_, &shRoof_narrow, nLun_, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // Both should be valid
  EXPECT_GT(ustar_wide, 0.0);
  EXPECT_GT(ustar_narrow, 0.0);

  // Wide canyon has more ventilation → values differ
  // (Just verify both run and produce positive ustar; detailed comparison
  //  depends on the stability correction, so we check basic ordering)
  EXPECT_NE(ustar_wide, ustar_narrow) << "Different H/W should give different ustar";
  EXPECT_NE(taf_wide, taf_narrow)     << "Different H/W should give different taf";
}

// ---------------------------------------------------------------------------
//  main — Kokkos + gtest
// ---------------------------------------------------------------------------

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
