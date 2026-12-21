/// @file test_rootstress_val.cpp
/// Replay the C++ root water stress kernel against ELM's own records.
///
/// The Fortran kelmRootKernelMod this replaces is bit-identical to ELM over
/// 30 timesteps (tools/root_stress_replay), so "matches ELM" and "matches the
/// Fortran it replaces" are the same requirement here.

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

class RootStressValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-13;

  void set_soi(kELMType elm, const RecordMap &in, const char *name,
               Setter2D setter, kELMErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_GE(n2, KELM::NLEVGRND) << name;
    auto nat = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> t(numNatCol_ * KELM::NLEVGRND);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < KELM::NLEVGRND; ++j)
        t[c * KELM::NLEVGRND + j] = nat[c * n2 + j];
    auto cm = to_layout_left(t, numNatCol_, KELM::NLEVGRND);
    int size[2] = {numNatCol_, KELM::NLEVGRND};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, KELM_SUCCESS) << name;
  }

  void validate_timestep(int ts) {
    auto in = reader().get_inputs("rootstress", ts);
    auto out = reader().get_outputs("rootstress", ts);
    if (in.empty())
      GTEST_SKIP() << "No rootstress records at timestep " << ts;
    ASSERT_FALSE(out.empty());

    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // Soil state and properties, as this routine sees them.
    set_soi(elm, in, "h2osoi_liq", kELMSetH2osoiLiqSoi, &ierr);
    set_soi(elm, in, "h2osoi_ice", kELMSetH2osoiIceSoi, &ierr);
    set_soi(elm, in, "dz", kELMSetDzSoi, &ierr);
    set_soi(elm, in, "watsat", kELMSetWatsatSoi, &ierr);
    set_soi(elm, in, "bsw", kELMSetBsw, &ierr);
    set_soi(elm, in, "sucsat", kELMSetSucsat, &ierr);

    // t_soisno is the NLEVTOT array; ELM records soil layers only, so widen.
    {
      int n1, n2;
      auto full = get_2d(in, "t_soisno", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      std::vector<double> wide(numNatCol_ * KELM::NLEVTOT, 0.0);
      for (int c = 0; c < numNatCol_; ++c)
        for (int j = 0; j < KELM::NLEVGRND; ++j)
          wide[c * KELM::NLEVTOT + KELM::NLEVSNO + j] = nat[c * n2 + j];
      auto cm = to_layout_left(wide, numNatCol_, KELM::NLEVTOT);
      int sz[2] = {numNatCol_, KELM::NLEVTOT};
      kELMSetTSoisno(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "t_soisno";
    }

    // Patch parameters and topology.
    {
      int n1, n2;
      auto full = get_2d(in, "rootfr", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, KELM::NLEVGRND);
      int sz[2] = {numNatPatch_, KELM::NLEVGRND};
      kELMSetRootfr(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "rootfr";
    }
    set_patch_1d(elm, in, {{"smpsc", kELMSetSmpsc}, {"smpso", kELMSetSmpso}});
    set_patch_int(elm, in, {{"patch_itype", kELMSetPatchItype}});
    {
      // ELM calls calc_root_moist_stress only for its vegetated filter, so a
      // leafless patch keeps btran = 0. kELM's kernel now honours the same
      // rule, which means the test has to supply frac_veg_nosno -- ELM does
      // not record it under rootstress_in, so take it from the canflx record
      // for the same step (the filter above is sourced the same way).
      auto fvn = get_int(reader().get_inputs("canflx", ts), "frac_veg_nosno");
      std::vector<int> nat(numNatPatch_);
      for (int p = 0; p < numNatPatch_; ++p)
        nat[p] = fvn[natural_patch_idx_[p]];
      kELMSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "frac_veg_nosno";
    }
    {
      // The DENSE natural column, not ELM's grid column: the two coincide
      // only while every column up to the last natural one is natural
      // (brazil); with crop columns before them (smallville) they do not.
      std::vector<int> nat(patch_column_natural_);
      kELMSetPatchColumn(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "patch_column";
    }
    {
      auto nb = get_int(in, "nlevbed");
      std::vector<int> nat(numNatCol_);
      for (int c = 0; c < numNatCol_; ++c) nat[c] = nb[natural_col_idx_[c]];
      kELMSetNlevbed(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "nlevbed";
    }
    kELMSetRootStressTcStress(elm, get_1d(in, "tc_stress")[0], &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    kELMComputeSoilMoistStressNatural(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Compare, on the patches ELM integrates ──
    // calc_root_moist_stress runs over filter_nolakep; untouched patches keep
    // zeros, and grading those against computed values reads as total
    // disagreement when it is nothing of the kind.
    auto filt = get_int(reader().get_inputs("cantemp", ts), "filter_nolakep");
    ASSERT_FALSE(filt.empty()) << "no patch filter";

    std::vector<double> btran(numNatPatch_);
    kELMGetBtran(elm, btran.data(), numNatPatch_, &ierr);
    std::vector<double> rcm(numNatPatch_ * KELM::NLEVGRND);
    int sz[2] = {numNatPatch_, KELM::NLEVGRND};
    kELMGetRootrPatch(elm, rcm.data(), sz, &ierr);
    auto rootr = to_row_major(rcm, numNatPatch_, KELM::NLEVGRND);

    auto eb = get_1d(out, "btran");
    int on1, on2;
    auto er_full = get_2d(out, "rootr", on1, on2);

    for (int gp : filt) {
      const int p = gp - 1;                       // -> 0-based global patch
      int kp = -1;
      for (int k = 0; k < numNatPatch_; ++k)
        if (natural_patch_idx_[k] == p) { kp = k; break; }
      if (kp < 0) continue;
      EXPECT_NEAR(btran[kp], eb[p], RTOL * std::max(1.0, std::fabs(eb[p])))
          << "ts=" << ts << " btran[" << p << "]";
      for (int j = 0; j < KELM::NLEVGRND; ++j) {
        const double e = er_full[p * on2 + j];
        EXPECT_NEAR(rootr[kp * KELM::NLEVGRND + j], e,
                    RTOL * std::max(1.0, std::fabs(e)))
            << "ts=" << ts << " rootr[" << p << "," << j << "]";
      }
    }
    kELMDestroy(&elm, &ierr);
  }
};

TEST_F(RootStressValidation, Step1)   { validate_timestep(1); }
TEST_F(RootStressValidation, Step4)   { validate_timestep(4); }
TEST_F(RootStressValidation, Step33)  { validate_timestep(33); }
TEST_F(RootStressValidation, Step50)  { validate_timestep(50); }
TEST_F(RootStressValidation, Step145) { validate_timestep(145); }
TEST_F(RootStressValidation, Step240) { validate_timestep(240); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
