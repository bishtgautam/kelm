/// @file test_snow_multilayer.cpp
/// A snowpack with more than one layer, through the public entry point.
///
/// ELMxx never held more than one snow layer on any tested configuration
/// until the G6 fix let 1x1_glc accumulate a real pack. The first time snl
/// reached -3 the layer temperatures went non-finite (G8), so this drives
/// SnowLayers on a multi-layer column and checks the result is finite and
/// conserves mass.
///
/// State is seeded through the NLEVTOT setters, which fan out to the _sno
/// arrays and apply the H7 reflection, so this exercises the same path the
/// coupled model uses.

#include "ELMxx.h"
#include "private/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

namespace {
constexpr int NC = 1;
constexpr int NP = 1;
constexpr int NLEVSNO_T = ELMXX::NLEVSNO;
constexpr int NLEVGRND_T = ELMXX::NLEVGRND;
constexpr int NLEVTOT_T = NLEVSNO_T + NLEVGRND_T;
constexpr double DTIME = 1800.0;

/// Seed a column carrying `nsnow` snow layers and run SnowLayers on it.
/// Layer values are given top-first, as ELM orders them.
void RunMultilayer(int nsnow, const std::vector<double> &dz_top_first,
                   const std::vector<double> &ice_top_first,
                   const std::vector<double> &liq_top_first,
                   double t_snow, double frac_sno_eff,
                   std::vector<double> &dz_out, std::vector<double> &ice_out,
                   std::vector<double> &liq_out, std::vector<double> &t_out) {
  ELMxxErrorCode ierr = ELMXX_SUCCESS;
  ELMxxType elm = nullptr;
  ELMxxCreate(NC, NP, 0, &elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  int snl = -nsnow;
  ELMxxSetSnl(elm, &snl, NC, &ierr);
  double fse = frac_sno_eff;
  ELMxxSetFracSnoEff(elm, &fse, NC, &ierr);
  ELMxxSetFracSno(elm, &fse, NC, &ierr);

  // NLEVTOT arrays in ELM ordering: the pack occupies the slots just above
  // the soil, i.e. NLEVSNO-nsnow .. NLEVSNO-1, top first.
  std::vector<double> dz(NC * NLEVTOT_T, 0.0), ice(NC * NLEVTOT_T, 0.0),
      liq(NC * NLEVTOT_T, 0.0), tt(NC * NLEVTOT_T, 273.15);
  for (int k = 0; k < nsnow; ++k) {
    const int slot = NLEVSNO_T - nsnow + k;   // top-first
    dz[slot]  = dz_top_first[k];
    ice[slot] = ice_top_first[k];
    liq[slot] = liq_top_first[k];
    tt[slot]  = t_snow;
  }
  for (int j = NLEVSNO_T; j < NLEVTOT_T; ++j) { dz[j] = 0.1; tt[j] = 272.0; }

  int sz[2] = {NC, NLEVTOT_T};
  ELMxxSetDz(elm, dz.data(), sz, &ierr);          ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxSetH2osoiIce(elm, ice.data(), sz, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxSetH2osoiLiq(elm, liq.data(), sz, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxSetTSoisno(elm, tt.data(), sz, &ierr);     ASSERT_EQ(ierr, ELMXX_SUCCESS);

  ELMxxComputeSnowLayers(elm, DTIME, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  dz_out.assign(NC * NLEVTOT_T, 0.0);
  ice_out.assign(NC * NLEVTOT_T, 0.0);
  liq_out.assign(NC * NLEVTOT_T, 0.0);
  t_out.assign(NC * NLEVTOT_T, 0.0);
  ELMxxGetDz(elm, dz_out.data(), sz, &ierr);
  ELMxxGetH2osoiIce(elm, ice_out.data(), sz, &ierr);
  ELMxxGetH2osoiLiq(elm, liq_out.data(), sz, &ierr);
  ELMxxGetTSoisno(elm, t_out.data(), sz, &ierr);

  ELMxxDestroy(&elm, &ierr);
}
} // namespace

// The state 1x1_glc reaches at ts 1180, where t_grnd first went NaN.
TEST(SnowMultilayer, ThreeLayersStayFinite) {
  std::vector<double> dz_o, ice_o, liq_o, t_o;
  RunMultilayer(3,
                {0.04889, 0.10175, 0.10175},   // dz, top first
                {1.00169, 2.08472, 2.08472},   // ice
                {0.0, 0.0, 0.0},               // liq
                260.83, 0.40910,
                dz_o, ice_o, liq_o, t_o);

  const double mass_in = 1.00169 + 2.08472 + 2.08472;
  double mass_out = 0.0;
  for (int j = 0; j < NLEVSNO_T; ++j) mass_out += ice_o[j] + liq_o[j];

  for (int j = 0; j < NLEVSNO_T; ++j) {
    EXPECT_TRUE(std::isfinite(t_o[j]))   << "t_soisno slot " << j;
    EXPECT_TRUE(std::isfinite(dz_o[j]))  << "dz slot " << j;
    EXPECT_TRUE(std::isfinite(ice_o[j])) << "ice slot " << j;
    EXPECT_TRUE(std::isfinite(liq_o[j])) << "liq slot " << j;
  }
  EXPECT_NEAR(mass_out, mass_in, 1.0e-9 * mass_in) << "snow mass not conserved";
}

TEST(SnowMultilayer, TwoLayersStayFinite) {
  std::vector<double> dz_o, ice_o, liq_o, t_o;
  RunMultilayer(2, {0.05, 0.12}, {1.2, 3.0}, {0.0, 0.0}, 262.0, 0.5,
                dz_o, ice_o, liq_o, t_o);
  for (int j = 0; j < NLEVSNO_T; ++j)
    EXPECT_TRUE(std::isfinite(t_o[j])) << "t_soisno slot " << j;
}

/// ELM's SnowWater decides each layer's outflow from its liquid BEFORE this
/// step's inflow: vol_liq is computed once, ahead of the top-to-bottom flow
/// loop, and not refreshed after qin is added. So water arriving from above
/// stops in the first layer that was under capacity to begin with, even if
/// the inflow takes it over. ELMxx used to refresh vol_liq after adding qin,
/// letting the water run on -- the first snow-layer divergence of the year on
/// 1x1_glc (ts 4003).
///
/// Three layers, ELM order, no phase change or surface fluxes. The top layer
/// is over its holding capacity and drains; the middle one is under capacity
/// before the inflow and over it after. ELM keeps all of the inflow in the
/// middle layer and passes nothing to the bottom.
TEST(SnowMultilayer, PercolationUsesPreInflowLiquid) {
  using ELMXX::NLEVSNO;
  constexpr double DENICE = 917.0, SSI = 0.033, DTIME = 1800.0;
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  ELMxxCreate(1, 1, 0, &elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  const int snl = -3, top = NLEVSNO + snl, mid = top + 1, bot = top + 2;
  std::vector<double> ice(NLEVSNO, 0.0), liq(NLEVSNO, 0.0), dz(NLEVSNO, 0.0);
  ice[top] = 2.0;  dz[top] = 0.02; liq[top] = 1.0;
  ice[mid] = 7.0;  dz[mid] = 0.05; liq[mid] = 1.2;
  ice[bot] = 20.0; dz[bot] = 0.11; liq[bot] = 0.0;
  int sz[2] = {1, NLEVSNO};
  ELMxxSetH2osoiIceSno(elm, ice.data(), sz, &ierr);
  ELMxxSetH2osoiLiqSno(elm, liq.data(), sz, &ierr);
  ELMxxSetDzSno(elm, dz.data(), sz, &ierr);
  int snl_v[1] = {snl}, nocap[1] = {0};
  ELMxxSetSnl(elm, snl_v, 1, &ierr);
  ELMxxSetDoCapsnow(elm, nocap, 1, &ierr);
  double one[1] = {1.0};
  ELMxxSetFracSnoEff(elm, one, 1, &ierr);

  // ELM, by hand (frac_sno_eff = 1). Holding capacity of a layer, in kg/m2:
  // SSI * porosity * dz * 1000, porosity = 1 - ice / (dz * DENICE).
  auto capacity = [&](int j) {
    return SSI * (1.0 - ice[j] / (dz[j] * DENICE)) * dz[j] * 1000.0;
  };
  const double drain_top = liq[top] - capacity(top);   // over capacity
  ASSERT_GT(drain_top, 0.0);
  ASSERT_LT(liq[mid], capacity(mid));                  // under, before inflow
  ASSERT_GT(liq[mid] + drain_top, capacity(mid));      // over, after it

  ELMxxComputeSnowWater(elm, DTIME, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  std::vector<double> out(NLEVSNO);
  ELMxxGetH2osoiLiqSno(elm, out.data(), sz, &ierr);

  EXPECT_NEAR(out[top], capacity(top), 1e-12) << "top layer drains to capacity";
  EXPECT_NEAR(out[mid], liq[mid] + drain_top, 1e-12)
      << "the middle layer was under capacity BEFORE the inflow, so ELM "
         "computes qout = 0 there and keeps all of it";
  EXPECT_NEAR(out[bot], 0.0, 1e-12)
      << "water passed through the middle layer in the same step it arrived";
  ELMxxDestroy(&elm, &ierr);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
