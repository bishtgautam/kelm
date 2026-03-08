/// @file test_canhydro_val.cpp
/// Data-driven validation of CanopyHydrology kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative kernel).
/// dtime = 1800.0 s (standard ELM half-hour timestep).

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// ─── Fixture ────────────────────────────────────────────────────────────

class CanHydroValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;
  static constexpr double DTIME = 1800.0; // seconds

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("canhydro", ts);
    auto outputs = reader().get_outputs("canhydro", ts);

    // Create ELMxx instance
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set column-level inputs ──

    { // snl (int)
      auto full = get_int(inputs, "snl");
      auto nat = extract_natural_columns_int(full);
      ELMxxSetSnl(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // snow_depth
      auto nat = extract_natural_columns(get_1d(inputs, "snow_depth"));
      ELMxxSetSnowDepth(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_sno
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2osno
      auto nat = extract_natural_columns(get_1d(inputs, "h2osno"));
      ELMxxSetH2osno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // int_snow
      auto nat = extract_natural_columns(get_1d(inputs, "int_snow"));
      ELMxxSetIntSnow(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "h2osfc"));
      ELMxxSetH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // micro_sigma
      auto nat = extract_natural_columns(get_1d(inputs, "micro_sigma"));
      ELMxxSetMicroSigma(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // n_melt
      auto nat = extract_natural_columns(get_1d(inputs, "n_melt"));
      ELMxxSetNMelt(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // t_grnd
      auto nat = extract_natural_columns(get_1d(inputs, "t_grnd"));
      ELMxxSetTGrnd(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // do_capsnow (int)
      auto full = get_int(inputs, "do_capsnow");
      auto nat = extract_natural_columns_int(full);
      ELMxxSetDoCapsnow(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // qflx_snow_melt
      auto nat = extract_natural_columns(get_1d(inputs, "qflx_snow_melt"));
      ELMxxSetQflxSnowMelt(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_t_topo → column-level temperature → broadcast to patch via ForcT,
      // and also to column via ForcTCol
      auto nat_col = extract_natural_columns(get_1d(inputs, "forc_t_topo"));
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      // Also broadcast column→patch for patch-level ForcT
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    { // patch_column mapping (dense, 0-based)
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // elai
      auto nat = extract_natural_patches(get_1d(inputs, "elai"));
      ELMxxSetElai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // esai
      auto nat = extract_natural_patches(get_1d(inputs, "esai"));
      ELMxxSetEsai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // dewmx
      auto nat = extract_natural_patches(get_1d(inputs, "dewmx"));
      ELMxxSetDewmx(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_veg_nosno (int)
      auto full = get_int(inputs, "frac_veg_nosno");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2ocan
      auto nat = extract_natural_patches(get_1d(inputs, "h2ocan"));
      ELMxxSetH2ocan(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // wtcol
      auto nat = extract_natural_patches(get_1d(inputs, "wtcol"));
      ELMxxSetWtcol(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // patch_itype (int)
      auto full = get_int(inputs, "patch_itype");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetPatchItype(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_rain_topo → column-level → broadcast to patch
      auto nat_col = extract_natural_columns(get_1d(inputs, "forc_rain_topo"));
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcRain(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_snow_topo → column-level → broadcast to patch
      auto nat_col =
          extract_natural_columns(get_1d(inputs, "forc_snow_topo"));
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcSnow(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeCanopyHydrology(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs ──
    auto check_patch_1d = [&](const char *varname, auto getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty())
        return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL, varname);
    };

    check_patch_1d("h2ocan", ELMxxGetH2ocan);
    check_patch_1d("qflx_prec_intr", ELMxxGetQflxPrecIntr);
    check_patch_1d("qflx_prec_grnd", ELMxxGetQflxPrecGrnd);
    check_patch_1d("qflx_rain_grnd_patch", ELMxxGetQflxRainGrndPatch);
    check_patch_1d("qflx_snow_grnd_patch", ELMxxGetQflxSnowGrndPatch);
    check_patch_1d("fwet", ELMxxGetFwet);
    check_patch_1d("fdry", ELMxxGetFdry);

    // ── Compare column-level outputs ──
    auto check_col_1d = [&](const char *varname, auto getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty())
        return;
      auto expected = extract_natural_columns(full);
      std::vector<double> actual(numNatCol_);
      getter_fn(elm, actual.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatCol_, RTOL, varname);
    };

    check_col_1d("h2osno", ELMxxGetH2osno);
    check_col_1d("snow_depth", ELMxxGetSnowDepth);
    check_col_1d("int_snow", ELMxxGetIntSnow);
    check_col_1d("frac_sno", ELMxxGetFracSno);
    check_col_1d("frac_sno_eff", ELMxxGetFracSnoEff);
    check_col_1d("frac_h2osfc", ELMxxGetFracH2osfc);
    check_col_1d("h2osfc", ELMxxGetH2osfc);
    // NOTE: qflx_rain_grnd col-level skipped — Fortran diagnostic snapshot
    // captures a stale value (p2c happens later in elm_driver, not in
    // CanopyHydrologyMod). The patch-level qflx_rain_grnd_patch is validated.
    check_col_1d("qflx_snow_grnd", ELMxxGetQflxSnowGrnd);

    // snl (int output)
    {
      auto full = get_int(outputs, "snl");
      if (!full.empty()) {
        auto expected = extract_natural_columns_int(full);
        std::vector<int> actual(numNatCol_);
        ELMxxGetSnl(elm, actual.data(), numNatCol_, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        expect_eq_int(actual.data(), expected, numNatCol_, "snl");
      }
    }

    ELMxxDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(CanHydroValidation, Timestep1) { validate_timestep(1); }
TEST_F(CanHydroValidation, Timestep50) { validate_timestep(50); }
TEST_F(CanHydroValidation, Timestep100) { validate_timestep(100); }
TEST_F(CanHydroValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
