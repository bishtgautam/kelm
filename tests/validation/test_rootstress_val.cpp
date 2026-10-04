/// @file test_rootstress_val.cpp
/// Replay the C++ root water stress kernel against ELM's own records.
///
/// The Fortran elmxxRootKernelMod this replaces is bit-identical to ELM over
/// 30 timesteps (tools/root_stress_replay), so "matches ELM" and "matches the
/// Fortran it replaces" are the same requirement here.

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

class RootStressValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-13;

  void set_soi(ELMxxType elm, const RecordMap &in, const char *name,
               Setter2D setter, ELMxxErrorCode *ierr) {
    int n1, n2;
    auto full = get_2d(in, name, n1, n2);
    ASSERT_GE(n2, ELMXX::NLEVGRND) << name;
    auto nat = extract_natural_columns_2d(full, n1, n2);
    std::vector<double> t(numNatCol_ * ELMXX::NLEVGRND);
    for (int c = 0; c < numNatCol_; ++c)
      for (int j = 0; j < ELMXX::NLEVGRND; ++j)
        t[c * ELMXX::NLEVGRND + j] = nat[c * n2 + j];
    auto cm = to_layout_left(t, numNatCol_, ELMXX::NLEVGRND);
    int size[2] = {numNatCol_, ELMXX::NLEVGRND};
    setter(elm, cm.data(), size, ierr);
    ASSERT_EQ(*ierr, ELMXX_SUCCESS) << name;
  }

  void validate_timestep(int ts) {
    auto in = reader().get_inputs("rootstress", ts);
    auto out = reader().get_outputs("rootstress", ts);
    if (in.empty())
      GTEST_SKIP() << "No rootstress records at timestep " << ts;
    ASSERT_FALSE(out.empty());

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // Soil state and properties, as this routine sees them.
    set_soi(elm, in, "h2osoi_liq", ELMxxSetH2osoiLiqSoi, &ierr);
    set_soi(elm, in, "h2osoi_ice", ELMxxSetH2osoiIceSoi, &ierr);
    set_soi(elm, in, "dz", ELMxxSetDzSoi, &ierr);
    set_soi(elm, in, "watsat", ELMxxSetWatsatSoi, &ierr);
    set_soi(elm, in, "bsw", ELMxxSetBsw, &ierr);
    set_soi(elm, in, "sucsat", ELMxxSetSucsat, &ierr);

    // t_soisno is the NLEVTOT array; ELM records soil layers only, so widen.
    {
      int n1, n2;
      auto full = get_2d(in, "t_soisno", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      std::vector<double> wide(numNatCol_ * ELMXX::NLEVTOT, 0.0);
      for (int c = 0; c < numNatCol_; ++c)
        for (int j = 0; j < ELMXX::NLEVGRND; ++j)
          wide[c * ELMXX::NLEVTOT + ELMXX::NLEVSNO + j] = nat[c * n2 + j];
      auto cm = to_layout_left(wide, numNatCol_, ELMXX::NLEVTOT);
      int sz[2] = {numNatCol_, ELMXX::NLEVTOT};
      ELMxxSetTSoisno(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "t_soisno";
    }

    // Patch parameters and topology.
    {
      int n1, n2;
      auto full = get_2d(in, "rootfr", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, ELMXX::NLEVGRND);
      int sz[2] = {numNatPatch_, ELMXX::NLEVGRND};
      ELMxxSetRootfr(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "rootfr";
    }
    set_patch_1d(elm, in, {{"smpsc", ELMxxSetSmpsc}, {"smpso", ELMxxSetSmpso}});
    set_patch_int(elm, in, {{"patch_itype", ELMxxSetPatchItype}});
    {
      // ELM calls calc_root_moist_stress only for its vegetated filter, so a
      // leafless patch keeps btran = 0. ELMxx's kernel now honours the same
      // rule, which means the test has to supply frac_veg_nosno -- ELM does
      // not record it under rootstress_in, so take it from the canflx record
      // for the same step (the filter above is sourced the same way).
      auto fvn = get_int(reader().get_inputs("canflx", ts), "frac_veg_nosno");
      std::vector<int> nat(numNatPatch_);
      for (int p = 0; p < numNatPatch_; ++p)
        nat[p] = fvn[natural_patch_idx_[p]];
      ELMxxSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "frac_veg_nosno";
    }
    {
      auto pc = get_int(in, "patch_column");
      std::vector<int> nat(numNatPatch_);
      for (int p = 0; p < numNatPatch_; ++p)
        nat[p] = pc[natural_patch_idx_[p]] - 1;   // ELM is 1-based
      ELMxxSetPatchColumn(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "patch_column";
    }
    {
      auto nb = get_int(in, "nlevbed");
      std::vector<int> nat(numNatCol_);
      for (int c = 0; c < numNatCol_; ++c) nat[c] = nb[natural_col_idx_[c]];
      ELMxxSetNlevbed(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS) << "nlevbed";
    }
    ELMxxSetRootStressTcStress(elm, get_1d(in, "tc_stress")[0], &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    ELMxxComputeSoilMoistStressNatural(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare, on the patches ELM integrates ──
    // calc_root_moist_stress runs over filter_nolakep; untouched patches keep
    // zeros, and grading those against computed values reads as total
    // disagreement when it is nothing of the kind.
    auto filt = get_int(reader().get_inputs("cantemp", ts), "filter_nolakep");
    ASSERT_FALSE(filt.empty()) << "no patch filter";

    std::vector<double> btran(numNatPatch_);
    ELMxxGetBtran(elm, btran.data(), numNatPatch_, &ierr);
    std::vector<double> rcm(numNatPatch_ * ELMXX::NLEVGRND);
    int sz[2] = {numNatPatch_, ELMXX::NLEVGRND};
    ELMxxGetRootrPatch(elm, rcm.data(), sz, &ierr);
    auto rootr = to_row_major(rcm, numNatPatch_, ELMXX::NLEVGRND);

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
      for (int j = 0; j < ELMXX::NLEVGRND; ++j) {
        const double e = er_full[p * on2 + j];
        EXPECT_NEAR(rootr[kp * ELMXX::NLEVGRND + j], e,
                    RTOL * std::max(1.0, std::fabs(e)))
            << "ts=" << ts << " rootr[" << p << "," << j << "]";
      }
    }
    ELMxxDestroy(&elm, &ierr);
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
