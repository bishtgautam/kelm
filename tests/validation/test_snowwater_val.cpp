/// @file test_snowwater_val.cpp
/// Replay SnowWater against the ELM diagnostic contract.

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

class SnowWaterValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 1.0e-12;

  static std::vector<double> snow_to_combined(const std::vector<double> &snow,
                                              int ncol) {
    std::vector<double> combined(ncol * KELM::NLEVTOT, 0.0);
    for (int c = 0; c < ncol; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        combined[c * KELM::NLEVTOT + j] = snow[c * KELM::NLEVSNO + j];
    return combined;
  }

  void compare_snow_2d(kELMType elm, const RecordMap &outputs,
                        const char *name,
                        Getter2D getter) {
    int n1, n2;
    auto full = get_2d(outputs, name, n1, n2);
    ASSERT_FALSE(full.empty()) << "missing SnowWater reference: " << name;
    ASSERT_EQ(n2, KELM::NLEVSNO);
    auto expected = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> actual_cm(numNatCol_ * KELM::NLEVTOT);
    int size[2] = {numNatCol_, KELM::NLEVTOT};
    kELMErrorCode ierr;
    getter(elm, actual_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto actual = to_row_major(actual_cm, numNatCol_, KELM::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        EXPECT_NEAR(actual[c * KELM::NLEVTOT + j], expected[c * KELM::NLEVSNO + j],
                    RTOL * std::max(std::fabs(expected[c * KELM::NLEVSNO + j]), 1.0))
            << name << "[" << c << "," << j << "]";
  }

  void validate_timestep(const int ts) {
    const auto inputs = reader().get_inputs("snowhydro", ts);
    const auto outputs = reader().get_outputs("snowwater", ts);
    // Only binaries from a snow-bearing case carry these records; a snow-free
    // case (e.g. 2x1_brazil) has nothing to grade here.
    if (inputs.empty())
      GTEST_SKIP() << "No snowwater records at timestep " << ts
                   << " (binary is from a case without snow)";
    ASSERT_FALSE(outputs.empty())
        << "reference must be regenerated with snowwater_out diagnostics";

    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});
    set_col_1d(elm, inputs,
               {{"frac_sno", kELMSetFracSno},
                {"frac_sno_eff", kELMSetFracSnoEff},
                {"h2osno", kELMSetH2osno},
                {"snow_depth", kELMSetSnowDepth},
                {"int_snow", kELMSetIntSnow},
                {"qflx_snomelt", kELMSetQflxSnomelt},
                {"qflx_rain_grnd", kELMSetQflxRainGrnd}});
    // qflx_snow_melt is deliberately NOT seeded from qflx_snomelt. ELM's
    // PhaseChange zeroes it (SoilTemperatureMod.F90:1499) and SnowWater then
    // adds the layered pack's bottom outflow to it, so it enters SnowWater
    // as 0; the thin-snow branch sets it itself. Seeding it with the melt
    // passed in January, when nothing melts, and failed every melt step.

    auto set_snow_field = [&](const char *name, Setter2D setter) {
      int n1, n2;
      auto full = get_2d(inputs, name, n1, n2);
      ASSERT_EQ(n2, KELM::NLEVSNO);
      auto snow = extract_natural_columns_2d(full, n1, n2);
      auto combined = snow_to_combined(snow, numNatCol_);
      auto cm = to_layout_left(combined, numNatCol_, KELM::NLEVTOT);
      int size[2] = {numNatCol_, KELM::NLEVTOT};
      setter(elm, cm.data(), size, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    };
    set_snow_field("dz", kELMSetDz);
    set_snow_field("h2osoi_liq", kELMSetH2osoiLiq);
    set_snow_field("h2osoi_ice", kELMSetH2osoiIce);

    // SnowWater consumes column-average phase-change fluxes. Reconstructing
    // each patch with its parent-column value makes the p2c reduction exact.
    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    const auto canhydro = reader().get_inputs("canhydro", ts);
    {
      // The step's capping flag (set before CanopyHydrology, unchanged until
      // SnowWater). Capped columns renew the top layer without dew or rain:
      // a glacier cold-starts at h2osno_max, so it is capped from step 1.
      const auto &cap = canhydro.at("do_capsnow")->idata;
      std::vector<int> v(numNatCol_);
      for (int c = 0; c < numNatCol_; ++c) v[c] = cap[natural_col_idx_[c]];
      kELMSetDoCapsnow(elm, v.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    auto wtcol = extract_natural_patches(get_1d(canhydro, "wtcol"));
    kELMSetWtcol(elm, wtcol.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto set_col_flux_to_patch = [&](const char *name, Setter1D setter) {
      auto col = extract_natural_columns(get_1d(inputs, name));
      auto patch = broadcast_col_to_patch(col);
      setter(elm, patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << name;
    };
    set_col_flux_to_patch("qflx_sub_snow", kELMSetQflxSubSnow);
    set_col_flux_to_patch("qflx_dew_snow", kELMSetQflxDewSnow);
    set_col_flux_to_patch("qflx_evap_grnd", kELMSetQflxEvapGrnd);
    set_col_flux_to_patch("qflx_dew_grnd", kELMSetQflxDewGrnd);

    kELMComputeSnowWater(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    compare_col_int(elm, outputs, {{"snl", kELMGetSnl}});
    compare_col_1d(elm, outputs,
                   {{"frac_sno", kELMGetFracSno},
                    {"frac_sno_eff", kELMGetFracSnoEff},
                    {"h2osno", kELMGetH2osno},
                    {"int_snow", kELMGetIntSnow},
                    {"snow_depth", kELMGetSnowDepth},
                    {"qflx_snow_melt", kELMGetQflxSnowMelt},
                    {"qflx_top_soil", kELMGetQflxTopSoil}}, RTOL);
    compare_snow_2d(elm, outputs, "dz", kELMGetDz);
    compare_snow_2d(elm, outputs, "h2osoi_liq", kELMGetH2osoiLiq);
    compare_snow_2d(elm, outputs, "h2osoi_ice", kELMGetH2osoiIce);

    kELMDestroy(&elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }
};

TEST_F(SnowWaterValidation, Timestep1) { validate_timestep(1); }
TEST_F(SnowWaterValidation, Timestep208) { validate_timestep(208); }
TEST_F(SnowWaterValidation, Timestep600) { validate_timestep(600); }
TEST_F(SnowWaterValidation, Timestep1400) { validate_timestep(1400); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step that has snow-water records (short or glacier binaries
// need not contain the fixed steps above).
TEST_F(SnowWaterValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("snowhydro", ts).empty() ||
        reader().get_outputs("snowwater", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no snowwater records";
}
