/// @file test_monin_obukhov.cpp
/// Analytical unit tests for the MoninObukhov shared header.
///
/// Three test groups:
///   A) StabilityFunc1/2 — neutral limit (ζ=0) and specific unstable points
///   B) MoninObukIni — stable vs unstable initialisation
///   C) FrictionVelocity — neutral, stable, and unstable scenarios
///
/// All expected values are hand-computed from the formula definitions.

#include <biogeophys/FrictionVelocity.h>

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>

using namespace ELMXX;

// ── Helper: relative tolerance check ────────────────────────────────────
static bool relClose(double a, double b, double rtol = 1.0e-10) {
  if (a == b) return true;
  double denom = std::max(std::fabs(a), std::fabs(b));
  if (denom == 0.0) return true;
  return std::fabs(a - b) / denom < rtol;
}

// ═══════════════════════════════════════════════════════════════════════
//  A) Stability function tests
// ═══════════════════════════════════════════════════════════════════════

TEST(MoninObukhov, StabilityFunc1_Neutral) {
  // At ζ = 0: chik2 = sqrt(1) = 1, chik = 1
  //   2*ln(1) + ln(1) - 2*atan(1) + π/2 = 0 + 0 - π/2 + π/2 = 0
  double psi = StabilityFunc1(0.0);
  EXPECT_NEAR(psi, 0.0, 1.0e-14);
}

TEST(MoninObukhov, StabilityFunc2_Neutral) {
  // At ζ = 0: chik2 = sqrt(1) = 1, 2*ln((1+1)/2) = 2*ln(1) = 0
  double psi = StabilityFunc2(0.0);
  EXPECT_NEAR(psi, 0.0, 1.0e-14);
}

TEST(MoninObukhov, StabilityFunc1_Unstable) {
  // ζ = -1: chik2 = sqrt(17) ≈ 4.12311, chik = 17^0.25 ≈ 2.03054
  //   psi = 2*ln((1+chik)/2) + ln((1+chik2)/2) - 2*atan(chik) + π/2
  double zeta = -1.0;
  double chik2 = std::sqrt(1.0 - 16.0 * zeta);
  double chik  = std::sqrt(chik2);
  double expected = 2.0 * std::log((1.0 + chik) * 0.5)
                  + std::log((1.0 + chik2) * 0.5)
                  - 2.0 * std::atan(chik)
                  + M_PI * 0.5;
  double psi = StabilityFunc1(zeta);
  EXPECT_TRUE(relClose(psi, expected, 1.0e-14))
    << "psi=" << psi << " expected=" << expected;
}

TEST(MoninObukhov, StabilityFunc2_Unstable) {
  // ζ = -1: chik2 = sqrt(17) ≈ 4.12311
  //   psi = 2*ln((1 + chik2)/2)
  double zeta = -1.0;
  double chik2 = std::sqrt(1.0 - 16.0 * zeta);
  double expected = 2.0 * std::log((1.0 + chik2) * 0.5);
  double psi = StabilityFunc2(zeta);
  EXPECT_TRUE(relClose(psi, expected, 1.0e-14))
    << "psi=" << psi << " expected=" << expected;
}

TEST(MoninObukhov, StabilityFunc1_MonotonicallyIncreasing) {
  // ψ_m should increase as ζ becomes more negative (more unstable)
  double psi_a = StabilityFunc1(-0.1);
  double psi_b = StabilityFunc1(-1.0);
  double psi_c = StabilityFunc1(-10.0);
  EXPECT_GT(psi_b, psi_a);
  EXPECT_GT(psi_c, psi_b);
}

// ═══════════════════════════════════════════════════════════════════════
//  B) MoninObukIni tests
// ═══════════════════════════════════════════════════════════════════════

TEST(MoninObukhov, MoninObukIni_Stable) {
  // Stable: dthv > 0 (warm air over cool surface)
  double ur = 3.0, thv = 290.0, dthv = 2.0;
  double zldis = 10.0, z0m = 0.01;
  double um, obu;
  MoninObukIni(ur, thv, dthv, zldis, z0m, um, obu);

  // um = max(ur, 0.1) = 3.0
  EXPECT_DOUBLE_EQ(um, 3.0);
  // obu > 0 for stable
  EXPECT_GT(obu, 0.0);

  // Verify: rib = g * zldis * dthv / (thv * um^2) > 0
  double rib = GRAV * zldis * dthv / (thv * um * um);
  EXPECT_GT(rib, 0.0);
  // zeta = rib * ln(zldis/z0m) / (1 - 5*min(rib,0.19)), clamped [0.01, 2.0]
  double lnz = std::log(zldis / z0m);
  double zeta_exp = rib * lnz / (1.0 - 5.0 * std::min(rib, 0.19));
  zeta_exp = std::max(0.01, std::min(zeta_exp, 2.0));
  double obu_exp = zldis / zeta_exp;
  EXPECT_TRUE(relClose(obu, obu_exp, 1.0e-14))
    << "obu=" << obu << " expected=" << obu_exp;
}

TEST(MoninObukhov, MoninObukIni_Unstable) {
  // Unstable: dthv < 0 (cool air over warm surface)
  double ur = 3.0, thv = 290.0, dthv = -2.0;
  double zldis = 10.0, z0m = 0.01;
  double um, obu;
  MoninObukIni(ur, thv, dthv, zldis, z0m, um, obu);

  // um = sqrt(ur^2 + 0.5^2) = sqrt(9.25)
  double um_exp = std::sqrt(ur * ur + 0.25);
  EXPECT_TRUE(relClose(um, um_exp, 1.0e-14));
  // obu < 0 for unstable
  EXPECT_LT(obu, 0.0);
}

TEST(MoninObukhov, MoninObukIni_NearNeutral) {
  // dthv = 0 → rib = 0 → zeta clamped to 0.01 → obu = zldis/0.01
  double ur = 5.0, thv = 300.0, dthv = 0.0;
  double zldis = 10.0, z0m = 0.01;
  double um, obu;
  MoninObukIni(ur, thv, dthv, zldis, z0m, um, obu);

  EXPECT_DOUBLE_EQ(um, 5.0);
  // rib=0, stable branch, zeta = 0/(1-0) = 0, clamped to 0.01
  EXPECT_TRUE(relClose(obu, zldis / 0.01, 1.0e-12));
}

// ═══════════════════════════════════════════════════════════════════════
//  C) ComputeUstar and ComputeScalarTransferCoeff tests
// ═══════════════════════════════════════════════════════════════════════

TEST(MoninObukhov, ComputeUstar_NeutralStable) {
  // Stable with zeta close to 0: use log-law + small correction
  double um = 5.0, zldis = 10.0, z0m = 0.01;
  double obu = 1000.0;  // zeta = 10/1000 = 0.01 (marginally stable)
  double ustar = ComputeUstar(um, zldis, z0m, obu);
  // Expected: VKC * um / (ln(z/z0) + 5*zeta - 5*z0/obu)
  double zeta = zldis / obu;
  double expected = VKC * um / (std::log(zldis / z0m) + 5.0 * zeta - 5.0 * z0m / obu);
  EXPECT_TRUE(relClose(ustar, expected, 1.0e-14))
    << "ustar=" << ustar << " expected=" << expected;
  EXPECT_GT(ustar, 0.0);
}

TEST(MoninObukhov, ComputeUstar_Unstable) {
  // Unstable with 0 > zeta > -ZETAM
  double um = 5.0, zldis = 10.0, z0m = 0.01;
  double obu = -50.0;  // zeta = 10/(-50) = -0.2
  double ustar = ComputeUstar(um, zldis, z0m, obu);
  double zeta = zldis / obu;
  // Expected: VKC * um / (ln(z/z0) - psi1(zeta) + psi1(z0/obu))
  double expected = VKC * um / (std::log(zldis / z0m)
                   - StabilityFunc1(zeta) + StabilityFunc1(z0m / obu));
  EXPECT_TRUE(relClose(ustar, expected, 1.0e-14));
  EXPECT_GT(ustar, 0.0);
}

TEST(MoninObukhov, ComputeUstar_VeryUnstable) {
  // Very unstable: zeta < -ZETAM
  double um = 5.0, zldis = 10.0, z0m = 0.01;
  double obu = -5.0;  // zeta = 10/(-5) = -2.0 < -1.574
  double ustar = ComputeUstar(um, zldis, z0m, obu);
  EXPECT_GT(ustar, 0.0);
  // Should be larger than the neutral case
  double ustar_neutral = VKC * um / std::log(zldis / z0m);
  EXPECT_GT(ustar, ustar_neutral);
}

TEST(MoninObukhov, ComputeUstar_VeryStable) {
  // Very stable: zeta > 1
  double um = 2.0, zldis = 10.0, z0m = 0.01;
  double obu = 5.0;  // zeta = 10/5 = 2.0 > 1
  double ustar = ComputeUstar(um, zldis, z0m, obu);
  double zeta = zldis / obu;
  double expected = VKC * um
                  / (std::log(obu / z0m) + 5.0 - 5.0 * z0m / obu
                     + (5.0 * std::log(zeta) + zeta - 1.0));
  EXPECT_TRUE(relClose(ustar, expected, 1.0e-14));
  EXPECT_GT(ustar, 0.0);
}

TEST(MoninObukhov, ComputeScalarTransferCoeff_Stable) {
  double zldis = 10.0, z0h = 0.01, obu = 1000.0;
  double temp = ComputeScalarTransferCoeff(zldis, z0h, obu);
  double zeta = zldis / obu;
  double expected = VKC / (std::log(zldis / z0h) + 5.0 * zeta - 5.0 * z0h / obu);
  EXPECT_TRUE(relClose(temp, expected, 1.0e-14));
  EXPECT_GT(temp, 0.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  D) Full FrictionVelocity orchestrator test
// ═══════════════════════════════════════════════════════════════════════

TEST(MoninObukhov, FrictionVelocity_BareSoilScenario) {
  // Bare soil scenario: displa = 0, same heights, same z0h = z0q
  double forc_hgt_u = 10.0, forc_hgt_t = 10.0, forc_hgt_q = 10.0;
  double displa = 0.0;
  double z0m = 0.01, z0h = 0.01, z0q = 0.01;
  double obu = -50.0;  // moderately unstable
  double ur = 5.0, um = 5.0;

  double ustar, temp1, temp2, temp12m, temp22m;
  FrictionVelocity(forc_hgt_u, forc_hgt_t, forc_hgt_q,
                   displa, z0m, z0h, z0q,
                   obu, ur, um,
                   ustar, temp1, temp2, temp12m, temp22m);

  // ustar should match ComputeUstar directly
  double ustar_exp = ComputeUstar(um, forc_hgt_u, z0m, obu);
  EXPECT_DOUBLE_EQ(ustar, ustar_exp);

  // temp1 should match ComputeScalarTransferCoeff
  double temp1_exp = ComputeScalarTransferCoeff(forc_hgt_t, z0h, obu);
  EXPECT_DOUBLE_EQ(temp1, temp1_exp);

  // temp2 == temp1 since same heights & z0
  EXPECT_DOUBLE_EQ(temp2, temp1);

  // temp22m == temp12m since z0q == z0h
  EXPECT_DOUBLE_EQ(temp22m, temp12m);

  // 2-m coefficient should differ from measurement height
  double temp12m_exp = ComputeScalarTransferCoeff(2.0 + z0h, z0h, obu);
  EXPECT_DOUBLE_EQ(temp12m, temp12m_exp);

  // All should be positive
  EXPECT_GT(ustar, 0.0);
  EXPECT_GT(temp1, 0.0);
  EXPECT_GT(temp12m, 0.0);
}

TEST(MoninObukhov, FrictionVelocity_DifferentZ0) {
  // Test that temp2 differs from temp1 when z0q != z0h
  double forc_hgt_u = 10.0, forc_hgt_t = 10.0, forc_hgt_q = 10.0;
  double displa = 0.0;
  double z0m = 0.01, z0h = 0.01, z0q = 0.005;
  double obu = 100.0;  // stable
  double ur = 3.0, um = 3.0;

  double ustar, temp1, temp2, temp12m, temp22m;
  FrictionVelocity(forc_hgt_u, forc_hgt_t, forc_hgt_q,
                   displa, z0m, z0h, z0q,
                   obu, ur, um,
                   ustar, temp1, temp2, temp12m, temp22m);

  // temp2 should NOT equal temp1 since z0q != z0h
  EXPECT_NE(temp2, temp1);
  // temp22m should NOT equal temp12m since z0q != z0h
  EXPECT_NE(temp22m, temp12m);
}

// ═══════════════════════════════════════════════════════════════════════
//  Main
// ═══════════════════════════════════════════════════════════════════════

int main(int argc, char *argv[]) {
  Kokkos::initialize(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
