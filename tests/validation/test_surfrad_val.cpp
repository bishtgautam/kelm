/// @file test_surfrad_val.cpp
/// Data-driven validation of SurfaceRadiation kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative linear kernel).
///
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left() / to_row_major().

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// ─── Fixture ────────────────────────────────────────────────────────────

class SurfRadValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("surfrad", ts);
    auto outputs = reader().get_outputs("surfrad", ts);

    // Create ELMxx instance with natural dimensions
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set column-level inputs ──

    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});

    set_col_1d(elm, inputs,
               {{"snow_depth", ELMxxSetSnowDepth},
                {"frac_sno", ELMxxSetFracSno}});

    set_col_2d(elm, inputs,
               {{"albgrd", ELMxxSetAlbgrd},
                {"albgri", ELMxxSetAlbgri},
                {"albsod", ELMxxSetAlbsod},
                {"albsoi", ELMxxSetAlbsoi},
                {"albsnd_hst", ELMxxSetAlbsndHst},
                {"albsni_hst", ELMxxSetAlbsniHst},
                {"flx_absdv", ELMxxSetFlxAbsdv},
                {"flx_absdn", ELMxxSetFlxAbsdn},
                {"flx_absiv", ELMxxSetFlxAbsiv},
                {"flx_absin", ELMxxSetFlxAbsin}});

    // ── Set patch-level inputs ──

    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                        &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    set_patch_1d(elm, inputs, {{"elai", ELMxxSetElai}});

    set_patch_2d(elm, inputs,
                 {{"forc_solad", ELMxxSetForcSolad},
                  {"forc_solai", ELMxxSetForcSolai},
                  {"albd", ELMxxSetAlbd},
                  {"albi", ELMxxSetAlbi},
                  {"fabd", ELMxxSetFabd},
                  {"fabi", ELMxxSetFabi},
                  {"ftdd", ELMxxSetFtdd},
                  {"ftid", ELMxxSetFtid},
                  {"ftii", ELMxxSetFtii}});

    // ── Compute ──
    ELMxxComputeSurfaceRadiation(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"fsa", ELMxxGetFsa},
                      {"fsr", ELMxxGetFsr},
                      {"sabv", ELMxxGetSabv},
                      {"sabg", ELMxxGetSabg},
                      {"sabg_soil", ELMxxGetSabgSoil},
                      {"sabg_snow", ELMxxGetSabgSnow},
                      {"sabg_pen", ELMxxGetSabgPen},
                      {"fsa_r", ELMxxGetFsaR},
                      // fsun is NOT compared here. ELM computes it inside
                      // SurfaceRadiation (SurfaceRadiationMod:947,
                      // fsun = laisun/elai); ELMxx computes the same formula
                      // one kernel earlier, in CanopySunShadeFractions, and
                      // SurfaceRadiation treats it as a pass-through. It is
                      // graded there, by test_sunshade_val, against
                      // sunshade_out:fsun -- which passes on 1x1_glc where
                      // these values are 0.2-0.6. Comparing it here measured
                      // an output this kernel does not produce, and read as
                      // "ELMxx fsun = 0" only because the test never set it.
                      // It went unnoticed while the pinned timesteps were all
                      // night, where ELM's fsun is 0 too.
                      {"fsr_vis_d", ELMxxGetFsrVisD},
                      {"fsr_vis_i", ELMxxGetFsrVisI},
                      {"fsr_nir_d", ELMxxGetFsrNirD},
                      {"fsr_nir_i", ELMxxGetFsrNirI},
                      {"fsds_vis_d", ELMxxGetFsdsVisD},
                      {"fsds_vis_i", ELMxxGetFsdsVisI},
                      {"fsds_nir_d", ELMxxGetFsdsNirD},
                      {"fsds_nir_i", ELMxxGetFsdsNirI}},
                     RTOL);

    compare_patch_2d(elm, outputs, {{"sabg_lyr", ELMxxGetSabgLyr}}, RTOL);

    // ── Compare column-level outputs ──

    compare_col_1d(elm, outputs,
                   {{"sub_surf_abs_SW", ELMxxGetSubSurfAbsSW}}, RTOL);

    ELMxxDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(SurfRadValidation, Timestep1) { validate_timestep(1); }
TEST_F(SurfRadValidation, Timestep50) { validate_timestep(50); }
TEST_F(SurfRadValidation, Timestep100) { validate_timestep(100); }
TEST_F(SurfRadValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
