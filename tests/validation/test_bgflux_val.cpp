/// @file test_bgflux_val.cpp
/// Data-driven validation of BareGroundFluxes kernel against Fortran reference.
///
/// BareGroundFluxes only runs for patches where frac_veg_nosno == 0; output
/// comparisons are restricted to bare-ground patches.

#include <iostream>
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace kelm;

static constexpr int NLEVSOI = 10;

class BgFluxValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-10;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("bgflux", ts);
    auto outputs = reader().get_outputs("bgflux", ts);

    kELMType elm = nullptr;
    kELMErrorCode ierr;
    kELMCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Column-level inputs ──
    set_col_int(elm, inputs, {{"snl", kELMSetSnl}});
    set_col_1d(elm, inputs, {
      {"frac_sno", kELMSetFracSno}, {"t_grnd", kELMSetTGrnd},
      {"t_h2osfc", kELMSetTH2osfc}, {"thv", kELMSetThv},
      {"emg", kELMSetEmg}, {"htvp", kELMSetHtvp},
      {"z0mg", kELMSetZ0mg}, {"z0hg", kELMSetZ0hg},
      {"z0qg", kELMSetZ0qg}, {"qg", kELMSetQg},
      {"qg_snow", kELMSetQgSnow}, {"qg_soil", kELMSetQgSoil},
      {"qg_h2osfc", kELMSetQgH2osfc}, {"dqgdT", kELMSetDqgdT},
      {"soilbeta", kELMSetSoilbeta}, {"zii", kELMSetZii},
    });
    set_col_2d(elm, inputs, {
      {"t_soisno", kELMSetTSoisno}, {"h2osoi_liq", kELMSetH2osoiLiq},
      {"h2osoi_ice", kELMSetH2osoiIce}, {"dz", kELMSetDz},
    });
    set_col_2d(elm, inputs, {{"watsat", kELMSetWatsat}});

    // ── Gridcell → column broadcast ──
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", kELMSetForcPbotCol}, {"forc_q", kELMSetForcQCol},
      {"forc_th", kELMSetForcThCol}, {"forc_rho", kELMSetForcRhoCol},
      {"forc_u", kELMSetForcUCol}, {"forc_v", kELMSetForcVCol},
      {"ugust", kELMSetUgustCol},
    });

    // ── Patch-level inputs ──
    kELMSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // frac_veg_nosno — keep copy for masking output comparisons
    auto fvn_nat = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
    kELMSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    set_patch_1d(elm, inputs, {
      {"thm", kELMSetThm}, {"forc_hgt_u_patch", kELMSetForcHgtUPatch},
      {"forc_hgt_t_patch", kELMSetForcHgtTPatch},
      {"forc_hgt_q_patch", kELMSetForcHgtQPatch},
    });

    // ── Compute ──
    kELMComputeBareGroundFluxes(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Compare outputs (bare-ground patches only) ──
    auto check_patch_1d = [&](const char *varname, Getter1D getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS);
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn_nat[i] != 0) continue;
        double exp_val = expected[i];
        if (exp_val >= 1.0e+35) continue;
        double act_val = actual[i];
        if (exp_val == 0.0 && act_val == 0.0) continue;
        double relerr =
            std::abs(act_val - exp_val) / std::max(1.0e-30, std::abs(exp_val));
        EXPECT_LT(relerr, RTOL)
            << varname << "[" << i << "]: actual=" << act_val
            << " expected=" << exp_val << " relerr=" << relerr;
      }
    };

    check_patch_1d("taux", kELMGetTaux);
    check_patch_1d("tauy", kELMGetTauy);
    check_patch_1d("eflx_sh_grnd", kELMGetEflxShGrnd);
    check_patch_1d("eflx_sh_snow", kELMGetEflxShSnow);
    check_patch_1d("eflx_sh_soil", kELMGetEflxShSoil);
    check_patch_1d("eflx_sh_h2osfc", kELMGetEflxShH2osfc);
    check_patch_1d("eflx_sh_tot", kELMGetEflxShTot);
    check_patch_1d("qflx_evap_soi", kELMGetQflxEvapSoi);
    check_patch_1d("qflx_evap_tot", kELMGetQflxEvapTot);
    check_patch_1d("qflx_ev_snow", kELMGetQflxEvSnow);
    check_patch_1d("qflx_ev_soil", kELMGetQflxEvSoil);
    check_patch_1d("qflx_ev_h2osfc", kELMGetQflxEvH2osfc);
    check_patch_1d("dlrad", kELMGetDlrad);
    check_patch_1d("ulrad", kELMGetUlrad);
    check_patch_1d("cgrnds", kELMGetCgrnds);
    check_patch_1d("cgrndl", kELMGetCgrndl);
    check_patch_1d("cgrnd", kELMGetCgrnd);
    check_patch_1d("ram1", kELMGetRam1);
    check_patch_1d("u10", kELMGetU10Dust);  // the dust model's 10-m wind (recorded since 2026-12-02)
    check_patch_1d("t_ref2m", kELMGetTRef2m);
    check_patch_1d("t_ref2m_r", kELMGetTRef2mR);
    check_patch_1d("q_ref2m", kELMGetQRef2m);
    check_patch_1d("rh_ref2m", kELMGetRhRef2m);
    check_patch_1d("rh_ref2m_r", kELMGetRhRef2mR);

    kELMDestroy(&elm, &ierr);
  }
};

TEST_F(BgFluxValidation, Timestep1) { validate_timestep(1); }
// ts 0 is the cold-start pass -- the step where the coupled run loses half
// the top soil layer. Reference binaries only gained a ts-0 record once
// ELM's diag_init stopped skipping the initialization pass (G6).
TEST_F(BgFluxValidation, Timestep0) {
  // Only reference binaries written after ELM's diag_init stopped
  // skipping the initialization pass carry a ts-0 record.
  if (reader().timesteps().empty() || reader().timesteps().front() != 0)
    GTEST_SKIP() << "reference binary has no ts-0 record";
  validate_timestep(0);
}
TEST_F(BgFluxValidation, Timestep50) { validate_timestep(50); }
TEST_F(BgFluxValidation, Timestep100) { validate_timestep(100); }
TEST_F(BgFluxValidation, Timestep200) { validate_timestep(200); }

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step, so a short or glacier binary (whose steps need not
// include the fixed ones above) is graded on all of them.
TEST_F(BgFluxValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : reader().timesteps()) {
    if (reader().get_inputs("bgflux", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no bgflux records";
}
