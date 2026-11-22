/// @file test_snowlayers_val.cpp
/// Replay CombineSnowLayers + DivideSnowLayers against the ELM diagnostic
/// contract.  ELM records the state on either side of the pair, so the two
/// are validated together as one stage.

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

class SnowLayersValidation : public ValidationFixture {
protected:
  static constexpr double DTIME = 1800.0;
  static constexpr double RTOL = 1.0e-11;

  /// Widen an (nc, NLEVSNO) snow field into the (nc, NLEVTOT) layout.
  static std::vector<double> widen(const std::vector<double> &snow, int nc) {
    std::vector<double> out(nc * KELM::NLEVTOT, 0.0);
    for (int c = 0; c < nc; ++c)
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        out[c * KELM::NLEVTOT + j] = snow[c * KELM::NLEVSNO + j];
    return out;
  }

  void set_snow_2d(kELMType elm, const RecordMap &in, const char *name,
                   Setter2D setter, kELMErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_EQ(n2, KELM::NLEVSNO) << name;
    auto data = widen(extract_natural_columns_2d(full, n1, n2), numNatCol_);
    auto cm = to_layout_left(data, numNatCol_, KELM::NLEVTOT);
    int size[2] = {numNatCol_, KELM::NLEVTOT};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, KELM_SUCCESS) << name;
  }

  /// Aerosol masses are stored on NLEVSNO layers, not the widened NLEVTOT grid.
  void set_snow5(kELMType elm, const RecordMap &in, const char *name,
                 Setter2D setter, kELMErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_EQ(n2, KELM::NLEVSNO) << name;
    auto nat = extract_natural_columns_2d(full, n1, n2);
    auto cm = to_layout_left(nat, numNatCol_, KELM::NLEVSNO);
    int size[2] = {numNatCol_, KELM::NLEVSNO};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, KELM_SUCCESS) << name;
  }

  void compare_snow5(const char *label, Getter2D g, kELMType elm,
                     const std::vector<double> &expected,
                     const std::vector<int> &snl_out, int ts) {
    kELMErrorCode ierr;
    int size[2] = {numNatCol_, KELM::NLEVSNO};
    std::vector<double> cm(numNatCol_ * KELM::NLEVSNO);
    g(elm, cm.data(), size, &ierr);
    auto actual = to_row_major(cm, numNatCol_, KELM::NLEVSNO);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = snl_out[c] + KELM::NLEVSNO; j < KELM::NLEVSNO; ++j) {
        const double e = expected[c * KELM::NLEVSNO + j];
        const double a = actual[c * KELM::NLEVSNO + j];
        // Aerosol masses run from 1e-11 to 1e-7 kg, so the max(1.0, |e|) floor
        // used for the water fields would exceed the values themselves and let
        // a hardcoded zero pass.  Compare relative to the expected value.
        EXPECT_NEAR(a, e, RTOL * std::fabs(e))
            << "ts=" << ts << " " << label << "[" << c << "," << j << "]";
      }
  }

  void compare_snow(const char *label, const std::vector<double> &actual_full,
                    const std::vector<double> &expected_snow,
                    const std::vector<int> &snl_out, int ts) {
    for (int c = 0; c < numNatCol_; ++c) {
      // Only layers ELM leaves active carry meaning; the slots above snl are
      // zeroed by a separate loop that is not part of this stage.
      for (int j = snl_out[c] + KELM::NLEVSNO; j < KELM::NLEVSNO; ++j) {
        const double e = expected_snow[c * KELM::NLEVSNO + j];
        const double a = actual_full[c * KELM::NLEVTOT + j];
        EXPECT_NEAR(a, e, RTOL * std::max(1.0, std::fabs(e)))
            << "ts=" << ts << " " << label << "[" << c << "," << j << "]";
      }
    }
  }

  void validate_timestep(int ts) {
    auto in  = reader().get_inputs("snowlayer", ts);
    auto out = reader().get_outputs("snowlayer", ts);
    if (in.empty())
      GTEST_SKIP() << "No snowlayer records at timestep " << ts
                   << " (binary is from a case without snow)";
    ASSERT_FALSE(out.empty());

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

    set_col_int(elm, in, {{"snl", kELMSetSnl}});
    set_col_1d(elm, in, {{"frac_sno_eff", kELMSetFracSnoEff},
                         {"h2osno", kELMSetH2osno},
                         {"snow_depth", kELMSetSnowDepth}});
    set_snow_2d(elm, in, "dz", kELMSetDz, &ierr);
    set_snow_2d(elm, in, "t_soisno", kELMSetTSoisno, &ierr);
    set_snow_2d(elm, in, "h2osoi_liq", kELMSetH2osoiLiq, &ierr);
    set_snow_2d(elm, in, "h2osoi_ice", kELMSetH2osoiIce, &ierr);
    // Aerosol load travels with the water through both routines.
    set_snow5(elm, in, "mss_bcphi", kELMSetMssBcphi, &ierr);
    set_snow5(elm, in, "mss_bcpho", kELMSetMssBcpho, &ierr);
    set_snow5(elm, in, "mss_ocphi", kELMSetMssOcphi, &ierr);
    set_snow5(elm, in, "mss_ocpho", kELMSetMssOcpho, &ierr);
    set_snow5(elm, in, "mss_dst1", kELMSetMssDst1, &ierr);
    set_snow5(elm, in, "mss_dst2", kELMSetMssDst2, &ierr);
    set_snow5(elm, in, "mss_dst3", kELMSetMssDst3, &ierr);
    set_snow5(elm, in, "mss_dst4", kELMSetMssDst4, &ierr);

    // zi spans -nlevsno..0, one entry more than the snow layers.
    {
      int n1, n2;
      auto full = get_2d(in, "zi", n1, n2);
      ASSERT_EQ(n2, KELM::NLEVSNO + 1);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      std::vector<double> zi(numNatCol_ * (KELM::NLEVTOT + 1), 0.0);
      for (int c = 0; c < numNatCol_; ++c)
        for (int j = 0; j <= KELM::NLEVSNO; ++j)
          zi[c * (KELM::NLEVTOT + 1) + j] = nat[c * (KELM::NLEVSNO + 1) + j];
      auto cm = to_layout_left(zi, numNatCol_, KELM::NLEVTOT + 1);
      int size[2] = {numNatCol_, KELM::NLEVTOT + 1};
      kELMSetZi(elm, cm.data(), size, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
    }

    kELMComputeSnowLayers(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── snl first: it selects which layers the rest of the comparison uses ──
    std::vector<int> snl_act(numNatCol_);
    kELMGetSnl(elm, snl_act.data(), numNatCol_, &ierr);
    auto snl_exp_full = get_int(out, "snl");
    std::vector<int> snl_exp(numNatCol_);
    for (int c = 0; c < numNatCol_; ++c) {
      snl_exp[c] = snl_exp_full[natural_col_idx_[c]];
      EXPECT_EQ(snl_act[c], snl_exp[c]) << "ts=" << ts << " snl[" << c << "]";
    }

    int size[2] = {numNatCol_, KELM::NLEVTOT};
    auto fetch = [&](Getter2D g) {
      std::vector<double> cm(numNatCol_ * KELM::NLEVTOT);
      g(elm, cm.data(), size, &ierr);
      return to_row_major(cm, numNatCol_, KELM::NLEVTOT);
    };
    int on1, on2;
    auto exp2d = [&](const char *n) {
      auto full = get_2d(out, n, on1, on2);
      return extract_natural_columns_2d(full, on1, on2);
    };

    compare_snow("dz", fetch(kELMGetDz), exp2d("dz"), snl_exp, ts);
    compare_snow("t_soisno", fetch(kELMGetTSoisno), exp2d("t_soisno"), snl_exp, ts);
    compare_snow("h2osoi_liq", fetch(kELMGetH2osoiLiq), exp2d("h2osoi_liq"), snl_exp, ts);
    compare_snow("h2osoi_ice", fetch(kELMGetH2osoiIce), exp2d("h2osoi_ice"), snl_exp, ts);
    compare_snow5("mss_bcphi", kELMGetMssBcphi, elm, exp2d("mss_bcphi"), snl_exp, ts);
    compare_snow5("mss_bcpho", kELMGetMssBcpho, elm, exp2d("mss_bcpho"), snl_exp, ts);
    compare_snow5("mss_ocphi", kELMGetMssOcphi, elm, exp2d("mss_ocphi"), snl_exp, ts);
    compare_snow5("mss_ocpho", kELMGetMssOcpho, elm, exp2d("mss_ocpho"), snl_exp, ts);
    compare_snow5("mss_dst1", kELMGetMssDst1, elm, exp2d("mss_dst1"), snl_exp, ts);
    compare_snow5("mss_dst2", kELMGetMssDst2, elm, exp2d("mss_dst2"), snl_exp, ts);
    compare_snow5("mss_dst3", kELMGetMssDst3, elm, exp2d("mss_dst3"), snl_exp, ts);
    compare_snow5("mss_dst4", kELMGetMssDst4, elm, exp2d("mss_dst4"), snl_exp, ts);

    // Column scalars
    std::vector<double> h2osno(numNatCol_), sdep(numNatCol_);
    kELMGetH2osno(elm, h2osno.data(), numNatCol_, &ierr);
    kELMGetSnowDepth(elm, sdep.data(), numNatCol_, &ierr);
    auto e_h2osno = get_1d(out, "h2osno");
    auto e_sdep   = get_1d(out, "snow_depth");
    for (int c = 0; c < numNatCol_; ++c) {
      const int ci = natural_col_idx_[c];
      EXPECT_NEAR(h2osno[c], e_h2osno[ci], RTOL * std::max(1.0, std::fabs(e_h2osno[ci])))
          << "ts=" << ts << " h2osno[" << c << "]";
      EXPECT_NEAR(sdep[c], e_sdep[ci], RTOL * std::max(1.0, std::fabs(e_sdep[ci])))
          << "ts=" << ts << " snow_depth[" << c << "]";
    }
    kELMDestroy(&elm, &ierr);
  }
};

// The glc run only ever divides on two timesteps, and combines on 708.  Both
// divides are covered explicitly — without them the DivideSnowLayers port is
// never executed and the suite passes on the combine path alone.
TEST_F(SnowLayersValidation, PackCombinesAway) { validate_timestep(208); }
TEST_F(SnowLayersValidation, NoSnow)           { validate_timestep(350); }
TEST_F(SnowLayersValidation, DeepPack)         { validate_timestep(1400); }
TEST_F(SnowLayersValidation, MeltEvent)        { validate_timestep(1313); }
TEST_F(SnowLayersValidation, DivideToThree)    { validate_timestep(1219); }
TEST_F(SnowLayersValidation, DivideToFour)     { validate_timestep(1272); }
TEST_F(SnowLayersValidation, CascadeNoSplit)   { validate_timestep(1226); }
// The run's only multi-layer collapse; without it the snl < -1 merge branch
// of CombineSnowLayers is never executed.
TEST_F(SnowLayersValidation, MultiLayerCollapse) { validate_timestep(1229); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step (the fixed steps above belong to the 1x1_glc year and
// are absent from short or glacier binaries).
TEST_F(SnowLayersValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("snowlayer", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no snowlayer records";
}
