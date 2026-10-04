/// @file test_snowcompaction_val.cpp
/// Replay natural SnowCompaction against the ELM diagnostic contract.

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

class SnowCompactionValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 2.0e-12;

  static std::vector<double> combined(const std::vector<double> &snow, int nc) {
    std::vector<double> result(nc * ELMXX::NLEVTOT, 0.0);
    for (int c = 0; c < nc; ++c)
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        result[c * ELMXX::NLEVTOT + j] = snow[c * ELMXX::NLEVSNO + j];
    return result;
  }

  void set_snow_2d(ELMxxType elm, const RecordMap &inputs, const char *name,
                   Setter2D setter, ELMxxErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(inputs, name, n1, n2);
    ASSERT_EQ(n2, ELMXX::NLEVSNO);
    auto data = combined(extract_natural_columns_2d(full, n1, n2), numNatCol_);
    auto cm = to_layout_left(data, numNatCol_, ELMXX::NLEVTOT);
    int size[2] = {numNatCol_, ELMXX::NLEVTOT};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, ELMXX_SUCCESS) << name;
  }

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("snowcompact", ts);
    auto outputs = reader().get_outputs("snowcompact", ts);
    // Only binaries from a snow-bearing case carry these records; a snow-free
    // case (e.g. 2x1_brazil) has nothing to grade here.
    if (inputs.empty())
      GTEST_SKIP() << "No snowcompact records at timestep " << ts
                   << " (binary is from a case without snow)";
    ASSERT_FALSE(outputs.empty());
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});
    set_col_1d(elm, inputs, {{"frac_sno_eff", ELMxxSetFracSnoEff}});
    set_col_1d(elm, inputs, {{"int_snow", ELMxxSetIntSnow},
                             {"n_melt", ELMxxSetNMelt}});
    set_snow_2d(elm, inputs, "dz", ELMxxSetDz, &ierr);
    set_snow_2d(elm, inputs, "t_soisno", ELMxxSetTSoisno, &ierr);
    set_snow_2d(elm, inputs, "h2osoi_liq", ELMxxSetH2osoiLiq, &ierr);
    set_snow_2d(elm, inputs, "h2osoi_ice", ELMxxSetH2osoiIce, &ierr);
    set_snow_2d(elm, inputs, "frac_iceold", ELMxxSetFracIceold, &ierr);
    set_snow_2d(elm, inputs, "swe_old", ELMxxSetSweOld, &ierr);

    int n1, n2;
    auto imelt_full = get_2d(inputs, "imelt", n1, n2);
    auto imelt_snow = extract_natural_columns_2d(imelt_full, n1, n2);
    std::vector<int> imelt(numNatCol_ * ELMXX::NLEVTOT, 0);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        imelt[c * ELMXX::NLEVTOT + j] = static_cast<int>(imelt_snow[c * ELMXX::NLEVSNO + j]);
    std::vector<int> imelt_cm(numNatCol_ * ELMXX::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVTOT; ++j)
        imelt_cm[c + j * numNatCol_] = imelt[c * ELMXX::NLEVTOT + j];
    int size[2] = {numNatCol_, ELMXX::NLEVTOT};
    ELMxxSetImelt(elm, imelt_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    ELMxxComputeSnowCompaction(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    int on1, on2;
    auto expected_full = get_2d(outputs, "dz", on1, on2);
    auto expected = extract_natural_columns_2d(expected_full, on1, on2);
    std::vector<double> actual_cm(numNatCol_ * ELMXX::NLEVTOT);
    ELMxxGetDz(elm, actual_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    auto actual = to_row_major(actual_cm, numNatCol_, ELMXX::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        EXPECT_NEAR(actual[c * ELMXX::NLEVTOT + j], expected[c * ELMXX::NLEVSNO + j],
                    RTOL * std::max(1.0, std::fabs(expected[c * ELMXX::NLEVSNO + j])))
            << "dz[" << c << "," << j << "]";
    ELMxxDestroy(&elm, &ierr);
  }
};

TEST_F(SnowCompactionValidation, EarlySnow) { validate_timestep(208); }
TEST_F(SnowCompactionValidation, MidSeason) { validate_timestep(600); }
TEST_F(SnowCompactionValidation, LateSeason) { validate_timestep(1400); }
TEST_F(SnowCompactionValidation, MeltEvent) { validate_timestep(1313); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
