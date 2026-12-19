/// @file test_soilwater_val.cpp
/// Replay the Richards solve against ELM's own records.
///
/// ELM brackets SoilWater with soilwater_in/soilwater_out. The transpiration
/// sink it consumes -- qflx_rootsoi = rootr*qflx_tran_veg -- is validated
/// separately (root_stress_replay, bit-identical), so a mismatch here belongs
/// to the solve rather than to its forcing.

#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace kelm;

class SoilWaterValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 1.0e-11;

  /// Set a soil-only (C, NLEVGRND) field from an ELM record of the same shape.
  void set_soi(kELMType elm, const RecordMap &in, const char *name,
               Setter2D setter, kELMErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_GE(n2, KELM::NLEVGRND) << name;
    auto nat = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> trimmed(numNatCol_ * KELM::NLEVGRND);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVGRND; ++j)
        trimmed[c * KELM::NLEVGRND + j] = nat[c * n2 + j];
    auto cm = to_layout_left(trimmed, numNatCol_, KELM::NLEVGRND);
    int size[2] = {numNatCol_, KELM::NLEVGRND};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, KELM_SUCCESS) << name;
  }

  void validate_timestep(int ts) {
    auto in = reader().get_inputs("soilwater", ts);
    auto out = reader().get_outputs("soilwater", ts);
    if (in.empty())
      GTEST_SKIP() << "No soilwater records at timestep " << ts
                   << " (ELM build predates the soilwater_in/out contract)";
    ASSERT_FALSE(out.empty());

    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Soil hydraulic properties and geometry ──
    // These come from cantemp_in/surfrun_in rather than soilwater_in: they are
    // time-constant, and ELM records them where they are first read.
    auto props = reader().get_inputs("cantemp", ts);
    auto srin = reader().get_inputs("surfrun", ts);
    set_soi(elm, props, "watsat", kELMSetWatsatSoi, &ierr);
    set_soi(elm, props, "bsw", kELMSetBsw, &ierr);
    set_soi(elm, props, "sucsat", kELMSetSucsat, &ierr);
    set_soi(elm, srin, "hksat", kELMSetHksat, &ierr);

    // ── Vertical grid ──
    set_soi(elm, in, "dz", kELMSetDzSoi, &ierr);
    set_soi(elm, in, "zc", kELMSetZcSoi, &ierr);
    set_soi(elm, in, "eff_porosity", kELMSetEffPorosity, &ierr);
    {
      int n1, n2;
      auto full = get_2d(in, "zi", n1, n2);
      ASSERT_EQ(n2, KELM::NLEVGRND + 1);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, KELM::NLEVGRND + 1);
      int sz[2] = {numNatCol_, KELM::NLEVGRND + 1};
      kELMSetZiSoi(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "zi";
    }
    {
      auto nb = get_int(in, "nlevbed");
      std::vector<int> nat(numNatCol_);
      for (int c = 0; c < numNatCol_; ++c) nat[c] = nb[natural_col_idx_[c]];
      kELMSetNlevbed(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "nlevbed";
    }

    // ── State entering the solve ──
    set_soi(elm, in, "h2osoi_liq", kELMSetH2osoiLiqSoi, &ierr);
    set_soi(elm, in, "h2osoi_ice", kELMSetH2osoiIceSoi, &ierr);
    set_soi(elm, in, "qflx_rootsoi", kELMSetQflxRootsoi, &ierr);
    // ELM records the soil temperature only after the solve, which leaves it
    // unchanged. It decides whether the aquifer is frozen.
    auto wt = reader().get_inputs("watertable", ts);
    set_soi(elm, wt, "t_soisno", kELMSetTSoisnoSoi, &ierr);
    set_col_1d(elm, in, {{"qflx_infl", kELMSetQflxInfl},
                         {"zwt", kELMSetZwt}});

    kELMComputeSoilWaterNatural(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Compare the solved liquid profile ──
    int size[2] = {numNatCol_, KELM::NLEVGRND};
    std::vector<double> cm(numNatCol_ * KELM::NLEVGRND);
    kELMGetH2osoiLiqSoi(elm, cm.data(), size, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    auto actual = to_row_major(cm, numNatCol_, KELM::NLEVGRND);

    int on1, on2;
    auto exp_full = get_2d(out, "h2osoi_liq", on1, on2);
    auto expected = extract_natural_columns_2d(exp_full, on1, on2);

    // Only the layers above bedrock are solved; below nlevbed ELM leaves the
    // profile untouched and both models carry whatever was there.
    auto nlevbed = get_int(in, "nlevbed");
    for (int c = 0; c < numNatCol_; ++c) {
      const int nb = nlevbed.empty()
                         ? KELM::NLEVGRND
                         : std::min(nlevbed[natural_col_idx_[c]], KELM::NLEVGRND);
      for (int j = 0; j < nb; ++j) {
        const double e = expected[c * on2 + j];
        const double a = actual[c * KELM::NLEVGRND + j];
        EXPECT_NEAR(a, e, RTOL * std::max(1.0, std::fabs(e)))
            << "ts=" << ts << " h2osoi_liq[" << c << "," << j << "]";
      }
    }
    kELMDestroy(&elm, &ierr);
  }
};

TEST_F(SoilWaterValidation, Step1)   { validate_timestep(1); }
TEST_F(SoilWaterValidation, Step33)  { validate_timestep(33); }
TEST_F(SoilWaterValidation, Step50)  { validate_timestep(50); }
TEST_F(SoilWaterValidation, Step120) { validate_timestep(120); }
TEST_F(SoilWaterValidation, Step145) { validate_timestep(145); }
TEST_F(SoilWaterValidation, Step240) { validate_timestep(240); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
