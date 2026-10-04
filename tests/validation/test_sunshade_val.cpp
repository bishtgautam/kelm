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

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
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

    set_patch_1d(elm, inputs,
                 {{"elai", ELMxxSetElai},
                  {"tlai_z", ELMxxSetTlaiZ},
                  {"fsun_z", ELMxxSetFsunZ},
                  {"fabd_sun_z", ELMxxSetFabdSunZ},
                  {"fabd_sha_z", ELMxxSetFabdShaZ},
                  {"fabi_sun_z", ELMxxSetFabiSunZ},
                  {"fabi_sha_z", ELMxxSetFabiShaZ}});

    set_patch_int(elm, inputs, {{"nrad", ELMxxSetNrad}});

    // forc_solad/forc_solai: 1D in binary (VIS only) → pack into 2D (P,2)
    auto pack_1d_to_2d = [&](const char *name, Setter2D setter) {
      auto nat_vis = extract_natural_patches(get_1d(inputs, name));
      std::vector<double> sol2d_rm(numNatPatch_ * 2, 0.0);
      for (int i = 0; i < numNatPatch_; ++i)
        sol2d_rm[i * 2] = nat_vis[i]; // VIS; NIR stays 0
      auto sol2d = to_layout_left(sol2d_rm, numNatPatch_, 2);
      int sz[2] = {numNatPatch_, 2};
      setter(elm, sol2d.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };
    pack_1d_to_2d("forc_solad", ELMxxSetForcSolad);
    pack_1d_to_2d("forc_solai", ELMxxSetForcSolai);

    // ── Compute ──
    ELMxxComputeCanopySunShadeFractions(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"fsun", ELMxxGetFsun},
                      {"laisun", ELMxxGetLaisun},
                      {"laisha", ELMxxGetLaisha},
                      {"laisun_z", ELMxxGetLaisunZ},
                      {"laisha_z", ELMxxGetLaishaZ},
                      {"parsun_z", ELMxxGetParsunZ},
                      {"parsha_z", ELMxxGetParshaZ}},
                     RTOL);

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
