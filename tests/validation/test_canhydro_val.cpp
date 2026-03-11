/// @file test_canhydro_val.cpp
/// Data-driven validation of CanopyHydrology kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative kernel).
/// dtime = 1800.0 s (standard ELM half-hour timestep).

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include "VarSpec.h"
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

    set_col_int(elm, inputs,
                {{"snl", ELMxxSetSnl},
                 {"do_capsnow", ELMxxSetDoCapsnow}});

    set_col_1d(elm, inputs,
               {{"snow_depth", ELMxxSetSnowDepth},
                {"frac_sno", ELMxxSetFracSno},
                {"h2osno", ELMxxSetH2osno},
                {"int_snow", ELMxxSetIntSnow},
                {"h2osfc", ELMxxSetH2osfc},
                {"micro_sigma", ELMxxSetMicroSigma},
                {"n_melt", ELMxxSetNMelt},
                {"t_grnd", ELMxxSetTGrnd},
                {"qflx_snow_melt", ELMxxSetQflxSnowMelt}});

    // forc_t_topo → column-level AND broadcast to patch
    {
      auto nat_col = extract_natural_columns(get_1d(inputs, "forc_t_topo"));
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                        &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    set_patch_1d(elm, inputs,
                 {{"elai", ELMxxSetElai},
                  {"esai", ELMxxSetEsai},
                  {"dewmx", ELMxxSetDewmx},
                  {"h2ocan", ELMxxSetH2ocan},
                  {"wtcol", ELMxxSetWtcol}});

    set_patch_int(elm, inputs,
                  {{"frac_veg_nosno", ELMxxSetFracVegNosno},
                   {"patch_itype", ELMxxSetPatchItype}});

    // Column → patch broadcasts
    set_col_to_patch(elm, inputs,
                     {{"forc_rain_topo", ELMxxSetForcRain},
                      {"forc_snow_topo", ELMxxSetForcSnow}});

    // ── Compute ──
    ELMxxComputeCanopyHydrology(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs ──

    compare_patch_1d(elm, outputs,
                     {{"h2ocan", ELMxxGetH2ocan},
                      {"qflx_prec_intr", ELMxxGetQflxPrecIntr},
                      {"qflx_prec_grnd", ELMxxGetQflxPrecGrnd},
                      {"qflx_rain_grnd_patch", ELMxxGetQflxRainGrndPatch},
                      {"qflx_snow_grnd_patch", ELMxxGetQflxSnowGrndPatch},
                      {"fwet", ELMxxGetFwet},
                      {"fdry", ELMxxGetFdry}},
                     RTOL);

    // ── Compare column-level outputs ──
    // NOTE: qflx_rain_grnd col-level skipped — Fortran diagnostic snapshot
    // captures a stale value (p2c happens later in elm_driver, not in
    // CanopyHydrologyMod). The patch-level qflx_rain_grnd_patch is validated.

    compare_col_1d(elm, outputs,
                   {{"h2osno", ELMxxGetH2osno},
                    {"snow_depth", ELMxxGetSnowDepth},
                    {"int_snow", ELMxxGetIntSnow},
                    {"frac_sno", ELMxxGetFracSno},
                    {"frac_sno_eff", ELMxxGetFracSnoEff},
                    {"frac_h2osfc", ELMxxGetFracH2osfc},
                    {"h2osfc", ELMxxGetH2osfc},
                    {"qflx_snow_grnd", ELMxxGetQflxSnowGrnd}},
                   RTOL);

    compare_col_int(elm, outputs, {{"snl", ELMxxGetSnl}});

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
