/// @file test_snowcompaction_val.cpp
/// Replay natural SnowCompaction against the ELM diagnostic contract.

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

class SnowCompactionValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 2.0e-12;

  static std::vector<double> combined(const std::vector<double> &snow, int nc) {
    std::vector<double> result(nc * KELM::NLEVTOT, 0.0);
    for (int c = 0; c < nc; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        result[c * KELM::NLEVTOT + j] = snow[c * KELM::NLEVSNO + j];
    return result;
  }

  void set_snow_2d(kELMType elm, const RecordMap &inputs, const char *name,
                   Setter2D setter, kELMErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(inputs, name, n1, n2);
    ASSERT_EQ(n2, KELM::NLEVSNO);
    auto data = combined(extract_natural_columns_2d(full, n1, n2), numNatCol_);
    auto cm = to_layout_left(data, numNatCol_, KELM::NLEVTOT);
    int size[2] = {numNatCol_, KELM::NLEVTOT};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, KELM_SUCCESS) << name;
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
    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    {
      // Landunit type per column: a glacier column (istice) is non-soil in
      // compaction and keeps the vanished pack's water out of its ice.
      auto lun = natural_col_lun_itype(ts);
      kELMSetLunItype(elm, lun.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }
    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});
    set_col_1d(elm, inputs, {{"frac_sno_eff", kELMSetFracSnoEff}});
    set_col_1d(elm, inputs, {{"int_snow", kELMSetIntSnow},
                             {"n_melt", kELMSetNMelt}});
    set_snow_2d(elm, inputs, "dz", kELMSetDz, &ierr);
    set_snow_2d(elm, inputs, "t_soisno", kELMSetTSoisno, &ierr);
    set_snow_2d(elm, inputs, "h2osoi_liq", kELMSetH2osoiLiq, &ierr);
    set_snow_2d(elm, inputs, "h2osoi_ice", kELMSetH2osoiIce, &ierr);
    set_snow_2d(elm, inputs, "frac_iceold", kELMSetFracIceold, &ierr);
    set_snow_2d(elm, inputs, "swe_old", kELMSetSweOld, &ierr);

    int n1, n2;
    auto imelt_full = get_2d(inputs, "imelt", n1, n2);
    auto imelt_snow = extract_natural_columns_2d(imelt_full, n1, n2);
    std::vector<int> imelt(numNatCol_ * KELM::NLEVTOT, 0);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        imelt[c * KELM::NLEVTOT + j] = static_cast<int>(imelt_snow[c * KELM::NLEVSNO + j]);
    std::vector<int> imelt_cm(numNatCol_ * KELM::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVTOT; ++j)
        imelt_cm[c + j * numNatCol_] = imelt[c * KELM::NLEVTOT + j];
    int size[2] = {numNatCol_, KELM::NLEVTOT};
    kELMSetImelt(elm, imelt_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    kELMComputeSnowCompaction(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    int on1, on2;
    auto expected_full = get_2d(outputs, "dz", on1, on2);
    auto expected = extract_natural_columns_2d(expected_full, on1, on2);
    std::vector<double> actual_cm(numNatCol_ * KELM::NLEVTOT);
    kELMGetDz(elm, actual_cm.data(), size, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto actual = to_row_major(actual_cm, numNatCol_, KELM::NLEVTOT);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        EXPECT_NEAR(actual[c * KELM::NLEVTOT + j], expected[c * KELM::NLEVSNO + j],
                    RTOL * std::max(1.0, std::fabs(expected[c * KELM::NLEVSNO + j])))
            << "dz[" << c << "," << j << "]";
    kELMDestroy(&elm, &ierr);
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

// Every recorded step (the fixed steps above belong to the 1x1_glc year and
// are absent from short or glacier binaries).
TEST_F(SnowCompactionValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("snowcompact", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no snowcompact records";
}
