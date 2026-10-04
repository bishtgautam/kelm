/// @file test_soilwater_val.cpp
/// Replay the Richards solve against ELM's own records.
///
/// ELM brackets SoilWater with soilwater_in/soilwater_out. The transpiration
/// sink it consumes -- qflx_rootsoi = rootr*qflx_tran_veg -- is validated
/// separately (root_stress_replay, bit-identical), so a mismatch here belongs
/// to the solve rather than to its forcing.

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace elmxx;

class SoilWaterValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 1.0e-11;

  /// Set a soil-only (C, NLEVGRND) field from an ELM record of the same shape.
  void set_soi(ELMxxType elm, const RecordMap &in, const char *name,
               Setter2D setter, ELMxxErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_GE(n2, ELMXX::NLEVGRND) << name;
    auto nat = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> trimmed(numNatCol_ * ELMXX::NLEVGRND);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVGRND; ++j)
        trimmed[c * ELMXX::NLEVGRND + j] = nat[c * n2 + j];
    auto cm = to_layout_left(trimmed, numNatCol_, ELMXX::NLEVGRND);
    int size[2] = {numNatCol_, ELMXX::NLEVGRND};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, ELMXX_SUCCESS) << name;
  }

  void validate_timestep(int ts) {
    auto in = reader().get_inputs("soilwater", ts);
    auto out = reader().get_outputs("soilwater", ts);
    if (in.empty())
      GTEST_SKIP() << "No soilwater records at timestep " << ts
                   << " (ELM build predates the soilwater_in/out contract)";
    ASSERT_FALSE(out.empty());

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Soil hydraulic properties and geometry ──
    // These come from cantemp_in/surfrun_in rather than soilwater_in: they are
    // time-constant, and ELM records them where they are first read.
    auto props = reader().get_inputs("cantemp", ts);
    auto srin = reader().get_inputs("surfrun", ts);
    set_soi(elm, props, "watsat", ELMxxSetWatsatSoi, &ierr);
    set_soi(elm, props, "bsw", ELMxxSetBsw, &ierr);
    set_soi(elm, props, "sucsat", ELMxxSetSucsat, &ierr);
    set_soi(elm, srin, "hksat", ELMxxSetHksat, &ierr);

    // ── Vertical grid ──
    set_soi(elm, in, "dz", ELMxxSetDzSoi, &ierr);
    set_soi(elm, in, "zc", ELMxxSetZcSoi, &ierr);
    set_soi(elm, in, "eff_porosity", ELMxxSetEffPorosity, &ierr);
    {
      int n1, n2;
      auto full = get_2d(in, "zi", n1, n2);
      ASSERT_EQ(n2, ELMXX::NLEVGRND + 1);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, ELMXX::NLEVGRND + 1);
      int sz[2] = {numNatCol_, ELMXX::NLEVGRND + 1};
      ELMxxSetZiSoi(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "zi";
    }
    {
      auto nb = get_int(in, "nlevbed");
      std::vector<int> nat(numNatCol_);
      for (int c = 0; c < numNatCol_; ++c) nat[c] = nb[natural_col_idx_[c]];
      ELMxxSetNlevbed(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "nlevbed";
    }

    // ── State entering the solve ──
    set_soi(elm, in, "h2osoi_liq", ELMxxSetH2osoiLiqSoi, &ierr);
    set_soi(elm, in, "h2osoi_ice", ELMxxSetH2osoiIceSoi, &ierr);
    set_soi(elm, in, "qflx_rootsoi", ELMxxSetQflxRootsoi, &ierr);
    set_col_1d(elm, in, {{"qflx_infl", ELMxxSetQflxInfl},
                         {"zwt", ELMxxSetZwt}});

    ELMxxComputeSoilWaterNatural(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare the solved liquid profile ──
    int size[2] = {numNatCol_, ELMXX::NLEVGRND};
    std::vector<double> cm(numNatCol_ * ELMXX::NLEVGRND);
    ELMxxGetH2osoiLiqSoi(elm, cm.data(), size, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    auto actual = to_row_major(cm, numNatCol_, ELMXX::NLEVGRND);

    int on1, on2;
    auto exp_full = get_2d(out, "h2osoi_liq", on1, on2);
    auto expected = extract_natural_columns_2d(exp_full, on1, on2);

    // Only the layers above bedrock are solved; below nlevbed ELM leaves the
    // profile untouched and both models carry whatever was there.
    auto nlevbed = get_int(in, "nlevbed");
    for (int c = 0; c < numNatCol_; ++c) {
      const int nb = nlevbed.empty()
                         ? ELMXX::NLEVGRND
                         : std::min(nlevbed[natural_col_idx_[c]], ELMXX::NLEVGRND);
      for (int j = 0; j < nb; ++j) {
        const double e = expected[c * on2 + j];
        const double a = actual[c * ELMXX::NLEVGRND + j];
        EXPECT_NEAR(a, e, RTOL * std::max(1.0, std::fabs(e)))
            << "ts=" << ts << " h2osoi_liq[" << c << "," << j << "]";
      }
    }
    ELMxxDestroy(&elm, &ierr);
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
