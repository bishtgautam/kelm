/// @file test_sunshade_val.cpp
/// Data-driven validation of CanopySunShadeFractions kernel against Fortran
/// reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative kernel).
/// All fields are patch-level (64,) in the binary, 1D per-patch in ELMxx.
///
/// Note: forc_solad/forc_solai are stored as 1D in the sunshade binary (VIS
/// band only) but the C API expects 2D (P,2). We pack VIS in column 0, NIR=0.
///
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left().

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// ─── Fixture ────────────────────────────────────────────────────────────

class SunShadeValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("sunshade", ts);
    auto outputs = reader().get_outputs("sunshade", ts);

    // Create ELMxx instance
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set patch→column mapping ──
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set patch-level inputs ──

    { // elai
      auto nat = extract_natural_patches(get_1d(inputs, "elai"));
      ELMxxSetElai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // tlai_z
      auto nat = extract_natural_patches(get_1d(inputs, "tlai_z"));
      ELMxxSetTlaiZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fsun_z
      auto nat = extract_natural_patches(get_1d(inputs, "fsun_z"));
      ELMxxSetFsunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fabd_sun_z
      auto nat = extract_natural_patches(get_1d(inputs, "fabd_sun_z"));
      ELMxxSetFabdSunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fabd_sha_z
      auto nat = extract_natural_patches(get_1d(inputs, "fabd_sha_z"));
      ELMxxSetFabdShaZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fabi_sun_z
      auto nat = extract_natural_patches(get_1d(inputs, "fabi_sun_z"));
      ELMxxSetFabiSunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fabi_sha_z
      auto nat = extract_natural_patches(get_1d(inputs, "fabi_sha_z"));
      ELMxxSetFabiShaZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // nrad (int)
      auto full = get_int(inputs, "nrad");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetNrad(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_solad: 1D in binary (VIS only) → pack into 2D (P,2) with NIR=0
      auto nat_vis = extract_natural_patches(get_1d(inputs, "forc_solad"));
      // Build row-major 2D: [p0_VIS, p0_NIR, p1_VIS, p1_NIR, ...]
      std::vector<double> sol2d_rm(numNatPatch_ * 2, 0.0);
      for (int i = 0; i < numNatPatch_; ++i) {
        sol2d_rm[i * 2 + 0] = nat_vis[i]; // VIS
        // NIR stays 0
      }
      auto sol2d = to_layout_left(sol2d_rm, numNatPatch_, 2);
      int sz[2] = {numNatPatch_, 2};
      ELMxxSetForcSolad(elm, sol2d.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_solai: 1D in binary (VIS only) → pack into 2D (P,2) with NIR=0
      auto nat_vis = extract_natural_patches(get_1d(inputs, "forc_solai"));
      std::vector<double> sol2d_rm(numNatPatch_ * 2, 0.0);
      for (int i = 0; i < numNatPatch_; ++i) {
        sol2d_rm[i * 2 + 0] = nat_vis[i]; // VIS
      }
      auto sol2d = to_layout_left(sol2d_rm, numNatPatch_, 2);
      int sz[2] = {numNatPatch_, 2};
      ELMxxSetForcSolai(elm, sol2d.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeCanopySunShadeFractions(elm, &ierr);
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

    check_patch_1d("fsun", ELMxxGetFsun);
    check_patch_1d("laisun", ELMxxGetLaisun);
    check_patch_1d("laisha", ELMxxGetLaisha);
    check_patch_1d("laisun_z", ELMxxGetLaisunZ);
    check_patch_1d("laisha_z", ELMxxGetLaishaZ);
    check_patch_1d("parsun_z", ELMxxGetParsunZ);
    check_patch_1d("parsha_z", ELMxxGetParshaZ);

    ELMxxDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(SunShadeValidation, Timestep1) { validate_timestep(1); }
TEST_F(SunShadeValidation, Timestep50) { validate_timestep(50); }
TEST_F(SunShadeValidation, Timestep100) { validate_timestep(100); }
TEST_F(SunShadeValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
