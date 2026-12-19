/// @file test_soil_water_movement.cpp
/// Frozen-soil pieces of the Richards solve against ELM's formulas
/// (SoilWaterMovementMod :: soilwater_zengdecker2009).

#include "biogeophys/SoilWaterMovementImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>

namespace {

constexpr double WATSAT = 0.45, SUCSAT = 200.0, BSW = 6.0, HKSAT = 0.005, DZ = 0.5;
constexpr int JB = KELM::NLEVSOI - 1;

/// One column of equal layers, 0.5 m each (soil to 5 m, bedrock to 7.5 m).
KELM::SoilWaterData MakeColumn(double zwt, double temperature) {
  constexpr int N = KELM::NLEVGRND;
  KELM::SoilWaterData d;
  d.numCols = 1;
  const auto make = [](double value, int n = KELM::NLEVGRND) {
    decltype(d.watsat) v("v", 1, n);
    Kokkos::deep_copy(v, value);
    return v;
  };
  d.watsat = make(WATSAT);
  d.hksat = make(HKSAT);
  d.bsw = make(BSW);
  d.sucsat = make(SUCSAT);
  d.dz = make(DZ);
  d.zc = make(0.0);
  d.zi = make(0.0, N + 1);
  auto zc = Kokkos::create_mirror_view(d.zc);
  auto zi = Kokkos::create_mirror_view(d.zi);
  for (int j = 0; j < N; ++j) zc(0, j) = (j + 0.5) * DZ;
  for (int j = 0; j <= N; ++j) zi(0, j) = j * DZ;
  Kokkos::deep_copy(d.zc, zc);
  Kokkos::deep_copy(d.zi, zi);
  d.h2osoi_liq = make(0.10 * DZ * KELM::DENH2O);
  d.h2osoi_ice = make(0.20 * DZ * KELM::DENICE);
  d.h2osoi_vol = make(0.30);
  d.eff_porosity = make(0.0);
  d.t_soisno = make(temperature);
  d.hk = make(0.0);
  d.smp = make(0.0);
  d.qflx_rootsoi = make(0.0);
  d.amx = make(0.0);
  d.bmx = make(0.0);
  d.cmx = make(0.0);
  d.rmx = make(0.0);
  d.dwat = make(0.0);
  d.jwt = decltype(d.jwt)("jwt", 1);
  d.zwt = decltype(d.zwt)("zwt", 1);
  d.qflx_infl = decltype(d.qflx_infl)("qflx_infl", 1);
  d.qcharge = decltype(d.qcharge)("qcharge", 1);
  d.qflx_deficit = decltype(d.qflx_deficit)("qflx_deficit", 1);
  Kokkos::deep_copy(d.zwt, zwt);
  return d;
}

double Aquifer(const KELM::SoilWaterData &d) {
  double out = 0.0;
  Kokkos::parallel_reduce(
      "Aquifer", 1,
      KOKKOS_LAMBDA(const int c, double &sum) { sum += KELM::AquiferLiquidWater(d, c); }, out);
  return out;
}

TEST(SoilWaterMovement, ThawedAquiferIsSaturated) {
  EXPECT_DOUBLE_EQ(Aquifer(MakeColumn(6.2, 280.0)), WATSAT);
  EXPECT_DOUBLE_EQ(Aquifer(MakeColumn(6.2, KELM::TFRZ)), WATSAT);
}

TEST(SoilWaterMovement, FrozenAquiferHoldsTheFreezingPointWater) {
  const double t = 270.0;
  const double smp = KELM::HFUS * (KELM::TFRZ - t) / (KELM::GRAV * t) * 1000.0;
  const double expected = WATSAT * std::pow(smp / SUCSAT, -1.0 / BSW);
  ASSERT_LT(expected, 0.5 * (WATSAT + 0.30));
  EXPECT_NEAR(Aquifer(MakeColumn(6.2, t)), expected, 1e-14);
}

TEST(SoilWaterMovement, NearFreezingIsLimitedByTheTotalWater) {
  EXPECT_NEAR(Aquifer(MakeColumn(6.2, KELM::TFRZ - 1e-4)), 0.5 * (WATSAT + 0.30), 1e-14);
}

TEST(SoilWaterMovement, WaterTableBelowTheBedrockKeepsTheBottomLiquid) {
  EXPECT_NEAR(Aquifer(MakeColumn(9.0, 270.0)), 0.10, 1e-14);
}

/// Recharge with the water table in layer 3 and the given ice in layer 4.
double Recharge(double vol_ice_next) {
  auto d = MakeColumn(1.7, 272.0);
  auto ice = Kokkos::create_mirror_view(d.h2osoi_ice);
  Kokkos::deep_copy(ice, d.h2osoi_ice);
  ice(0, 4) = vol_ice_next * DZ * KELM::DENICE;
  Kokkos::deep_copy(d.h2osoi_ice, ice);
  KELM::ComputeHydraulicProperties(d);
  KELM::UpdateSoilWater(d, 1800.0);
  auto q = Kokkos::create_mirror_view(d.qcharge);
  Kokkos::deep_copy(q, d.qcharge);
  return q(0);
}

TEST(SoilWaterMovement, RechargeImpedanceAveragesTheNextLayer) {
  const double dry = Recharge(0.0), icy = Recharge(0.3);
  ASSERT_NE(dry, 0.0);
  EXPECT_NEAR(icy / dry, std::pow(10.0, -KELM::E_ICE * 0.5 * 0.3 / WATSAT), 1e-12);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int rc = RUN_ALL_TESTS();
  Kokkos::finalize();
  return rc;
}
