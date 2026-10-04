/// @file test_snowwater_val.cpp
/// Replay SnowWater against the ELM diagnostic contract.

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

class SnowWaterValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 1.0e-12;

  static std::vector<double> snow_to_combined(const std::vector<double> &snow,
                                              int ncol) {
    std::vector<double> combined(ncol * ELMXX::NLEVTOT, 0.0);
    for (int c = 0; c < ncol; ++c)
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        combined[c * ELMXX::NLEVTOT + j] = snow[c * ELMXX::NLEVSNO + j];
    return combined;
  }

  void compare_snow_2d(ELMxxType elm, const RecordMap &outputs,
                        const char *name,
                        Getter2D getter) {
    int n1, n2;
    auto full = get_2d(outputs, name, n1, n2);
    ASSERT_FALSE(full.empty()) << "missing SnowWater reference: " << name;
    ASSERT_EQ(n2, ELMXX::NLEVSNO);
    auto expected = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> actual_cm(numNatCol_ * ELMXX::NLEVTOT);
    int size[2] = {numNatCol_, ELMXX::NLEVTOT};
    ELMxxErrorCode ierr;
    getter(elm, actual_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    auto actual = to_row_major(actual_cm, numNatCol_, ELMXX::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        EXPECT_NEAR(actual[c * ELMXX::NLEVTOT + j], expected[c * ELMXX::NLEVSNO + j],
                    RTOL * std::max(std::fabs(expected[c * ELMXX::NLEVSNO + j]), 1.0))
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

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});
    set_col_1d(elm, inputs,
               {{"frac_sno", ELMxxSetFracSno},
                {"frac_sno_eff", ELMxxSetFracSnoEff},
                {"h2osno", ELMxxSetH2osno},
                {"snow_depth", ELMxxSetSnowDepth},
                {"int_snow", ELMxxSetIntSnow},
                {"qflx_snomelt", ELMxxSetQflxSnomelt},
                {"qflx_rain_grnd", ELMxxSetQflxRainGrnd}});
    // qflx_snow_melt is deliberately NOT seeded from qflx_snomelt. ELM's
    // PhaseChange zeroes it (SoilTemperatureMod.F90:1499) and SnowWater then
    // adds the layered pack's bottom outflow to it, so it enters SnowWater
    // as 0; the thin-snow branch sets it itself. Seeding it with the melt
    // passed in January, when nothing melts, and failed every melt step.

    auto set_snow_field = [&](const char *name, Setter2D setter) {
      int n1, n2;
      auto full = get_2d(inputs, name, n1, n2);
      ASSERT_EQ(n2, ELMXX::NLEVSNO);
      auto snow = extract_natural_columns_2d(full, n1, n2);
      auto combined = snow_to_combined(snow, numNatCol_);
      auto cm = to_layout_left(combined, numNatCol_, ELMXX::NLEVTOT);
      int size[2] = {numNatCol_, ELMXX::NLEVTOT};
      setter(elm, cm.data(), size, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << name;
    };
    set_snow_field("dz", ELMxxSetDz);
    set_snow_field("h2osoi_liq", ELMxxSetH2osoiLiq);
    set_snow_field("h2osoi_ice", ELMxxSetH2osoiIce);

    // SnowWater consumes column-average phase-change fluxes. Reconstructing
    // each patch with its parent-column value makes the p2c reduction exact.
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    const auto canhydro = reader().get_inputs("canhydro", ts);
    auto wtcol = extract_natural_patches(get_1d(canhydro, "wtcol"));
    ELMxxSetWtcol(elm, wtcol.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    auto set_col_flux_to_patch = [&](const char *name, Setter1D setter) {
      auto col = extract_natural_columns(get_1d(inputs, name));
      auto patch = broadcast_col_to_patch(col);
      setter(elm, patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << name;
    };
    set_col_flux_to_patch("qflx_sub_snow", ELMxxSetQflxSubSnow);
    set_col_flux_to_patch("qflx_dew_snow", ELMxxSetQflxDewSnow);
    set_col_flux_to_patch("qflx_evap_grnd", ELMxxSetQflxEvapGrnd);
    set_col_flux_to_patch("qflx_dew_grnd", ELMxxSetQflxDewGrnd);

    ELMxxComputeSnowWater(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    compare_col_int(elm, outputs, {{"snl", ELMxxGetSnl}});
    compare_col_1d(elm, outputs,
                   {{"frac_sno", ELMxxGetFracSno},
                    {"frac_sno_eff", ELMxxGetFracSnoEff},
                    {"h2osno", ELMxxGetH2osno},
                    {"int_snow", ELMxxGetIntSnow},
                    {"snow_depth", ELMxxGetSnowDepth},
                    {"qflx_snow_melt", ELMxxGetQflxSnowMelt},
                    {"qflx_top_soil", ELMxxGetQflxTopSoil}}, RTOL);
    compare_snow_2d(elm, outputs, "dz", ELMxxGetDz);
    compare_snow_2d(elm, outputs, "h2osoi_liq", ELMxxGetH2osoiLiq);
    compare_snow_2d(elm, outputs, "h2osoi_ice", ELMxxGetH2osoiIce);

    ELMxxDestroy(&elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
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
