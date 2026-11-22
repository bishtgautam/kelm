/// @file test_surfrad_val.cpp
/// Data-driven validation of SurfaceRadiation kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// kELM results against Fortran at rtol = 1e-12 (non-iterative linear kernel).
///
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left() / to_row_major().

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

// ─── Fixture ────────────────────────────────────────────────────────────

class SurfRadValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("surfrad", ts);
    auto outputs = reader().get_outputs("surfrad", ts);

    // Create kELM instance with natural dimensions
    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Set column-level inputs ──

    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});

    set_col_1d(elm, inputs,
               {{"snow_depth", kELMSetSnowDepth},
                {"frac_sno", kELMSetFracSno}});

    set_col_2d(elm, inputs,
               {{"albgrd", kELMSetAlbgrd},
                {"albgri", kELMSetAlbgri},
                {"albsod", kELMSetAlbsod},
                {"albsoi", kELMSetAlbsoi},
                {"albsnd_hst", kELMSetAlbsndHst},
                {"albsni_hst", kELMSetAlbsniHst},
                {"flx_absdv", kELMSetFlxAbsdv},
                {"flx_absdn", kELMSetFlxAbsdn},
                {"flx_absiv", kELMSetFlxAbsiv},
                {"flx_absin", kELMSetFlxAbsin}});

    // ── Set patch-level inputs ──

    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                        &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    set_patch_1d(elm, inputs, {{"elai", kELMSetElai}});

    set_patch_2d(elm, inputs,
                 {{"forc_solad", kELMSetForcSolad},
                  {"forc_solai", kELMSetForcSolai},
                  {"albd", kELMSetAlbd},
                  {"albi", kELMSetAlbi},
                  {"fabd", kELMSetFabd},
                  {"fabi", kELMSetFabi},
                  {"ftdd", kELMSetFtdd},
                  {"ftid", kELMSetFtid},
                  {"ftii", kELMSetFtii}});

    // ── Compute ──
    kELMComputeSurfaceRadiation(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"fsa", kELMGetFsa},
                      {"fsr", kELMGetFsr},
                      {"sabv", kELMGetSabv},
                      {"sabg", kELMGetSabg},
                      {"sabg_soil", kELMGetSabgSoil},
                      {"sabg_snow", kELMGetSabgSnow},
                      {"sabg_pen", kELMGetSabgPen},
                      {"fsa_r", kELMGetFsaR},
                      // fsun is NOT compared here. ELM computes it inside
                      // SurfaceRadiation (SurfaceRadiationMod:947,
                      // fsun = laisun/elai); kELM computes the same formula
                      // one kernel earlier, in CanopySunShadeFractions, and
                      // SurfaceRadiation treats it as a pass-through. It is
                      // graded there, by test_sunshade_val, against
                      // sunshade_out:fsun -- which passes on 1x1_glc where
                      // these values are 0.2-0.6. Comparing it here measured
                      // an output this kernel does not produce, and read as
                      // "kELM fsun = 0" only because the test never set it.
                      // It went unnoticed while the pinned timesteps were all
                      // night, where ELM's fsun is 0 too.
                      {"fsr_vis_d", kELMGetFsrVisD},
                      {"fsr_vis_i", kELMGetFsrVisI},
                      {"fsr_nir_d", kELMGetFsrNirD},
                      {"fsr_nir_i", kELMGetFsrNirI},
                      {"fsds_vis_d", kELMGetFsdsVisD},
                      {"fsds_vis_i", kELMGetFsdsVisI},
                      {"fsds_nir_d", kELMGetFsdsNirD},
                      {"fsds_nir_i", kELMGetFsdsNirI}},
                     RTOL);

    compare_patch_2d(elm, outputs, {{"sabg_lyr", kELMGetSabgLyr}}, RTOL);

    // ── Compare column-level outputs ──

    compare_col_1d(elm, outputs,
                   {{"sub_surf_abs_SW", kELMGetSubSurfAbsSW}}, RTOL);

    kELMDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(SurfRadValidation, Timestep1) { validate_timestep(1); }
TEST_F(SurfRadValidation, Timestep50) { validate_timestep(50); }
TEST_F(SurfRadValidation, Timestep100) { validate_timestep(100); }
TEST_F(SurfRadValidation, Timestep200) { validate_timestep(200); }
// The pinned steps above never put absorbed solar in a SNOW slot of sabg_lyr
// on 1x1_glc -- night, or snow not yet layered -- so a getter returning the
// snow half in the wrong order passed every one of them (F3; measured by
// removing the getter's reflection). Rather than pin a step that happens to
// work, find the ones that grade the snow half: ELM put non-zero absorption
// in a snow slot of some natural patch. Grade the first few.
TEST_F(SurfRadValidation, StepsWithSnowLayerAbsorption) {
  constexpr int kWant = 4;
  std::vector<int> found;
  for (int ts : reader().timesteps()) {
    if (reader().count(ts, "surfrad_out:sabg_lyr") == 0) continue;
    const auto &r = reader().get(ts, "surfrad_out:sabg_lyr");
    const auto nat = extract_natural_patches_2d(r.data2d, r.n1, r.n2);
    bool snowy = false;
    for (int p = 0; p < numNatPatch_ && !snowy; ++p)
      for (int j = 0; j < r.n2 - 1; ++j)            // last slot is the soil
        if (std::fabs(nat[p * r.n2 + j]) > 1.0) { snowy = true; break; }
    if (snowy) found.push_back(ts);
    if (static_cast<int>(found.size()) == kWant) break;
  }
  if (found.empty())
    GTEST_SKIP() << "no step in this binary absorbs solar in a snow layer -- "
                    "the snow half of sabg_lyr is not graded here";
  for (int ts : found) {
    SCOPED_TRACE("ts " + std::to_string(ts));
    validate_timestep(ts);
  }
  std::printf("  graded sabg_lyr's snow half at ts");
  for (int ts : found) std::printf(" %d", ts);
  std::printf("\n");
}

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step, so a short or glacier binary (whose steps need not
// include the fixed ones above) is graded on all of them.
TEST_F(SurfRadValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("surfrad", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no surfrad records";
}
