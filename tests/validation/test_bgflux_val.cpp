/// @file test_bgflux_val.cpp
/// Data-driven validation of BareGroundFluxes kernel against Fortran reference.
///
/// BareGroundFluxes only runs for patches where frac_veg_nosno == 0; output
/// comparisons are restricted to bare-ground patches.

#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

static constexpr int NLEVSOI = 10;

class BgFluxValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-10;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("bgflux", ts);
    auto outputs = reader().get_outputs("bgflux", ts);

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Column-level inputs ──
    set_col_int(elm, inputs, {{"snl", ELMxxSetSnl}});
    set_col_1d(elm, inputs, {
      {"frac_sno", ELMxxSetFracSno}, {"t_grnd", ELMxxSetTGrnd},
      {"t_h2osfc", ELMxxSetTH2osfc}, {"thv", ELMxxSetThv},
      {"emg", ELMxxSetEmg}, {"htvp", ELMxxSetHtvp},
      {"z0mg", ELMxxSetZ0mg}, {"z0hg", ELMxxSetZ0hg},
      {"z0qg", ELMxxSetZ0qg}, {"qg", ELMxxSetQg},
      {"qg_snow", ELMxxSetQgSnow}, {"qg_soil", ELMxxSetQgSoil},
      {"qg_h2osfc", ELMxxSetQgH2osfc}, {"dqgdT", ELMxxSetDqgdT},
      {"soilbeta", ELMxxSetSoilbeta}, {"zii", ELMxxSetZii},
    });
    set_col_2d(elm, inputs, {
      {"t_soisno", ELMxxSetTSoisno}, {"h2osoi_liq", ELMxxSetH2osoiLiq},
      {"h2osoi_ice", ELMxxSetH2osoiIce}, {"dz", ELMxxSetDz},
    });
    set_col_2d(elm, inputs, {{"watsat", ELMxxSetWatsat}});

    // ── Gridcell → column broadcast ──
    set_gc_to_col(elm, inputs, {
      {"forc_pbot", ELMxxSetForcPbotCol}, {"forc_q", ELMxxSetForcQCol},
      {"forc_th", ELMxxSetForcThCol}, {"forc_rho", ELMxxSetForcRhoCol},
      {"forc_u", ELMxxSetForcUCol}, {"forc_v", ELMxxSetForcVCol},
      {"ugust", ELMxxSetUgustCol},
    });

    // ── Patch-level inputs ──
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // frac_veg_nosno — keep copy for masking output comparisons
    auto fvn_nat = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
    ELMxxSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    set_patch_1d(elm, inputs, {
      {"thm", ELMxxSetThm}, {"forc_hgt_u_patch", ELMxxSetForcHgtUPatch},
      {"forc_hgt_t_patch", ELMxxSetForcHgtTPatch},
      {"forc_hgt_q_patch", ELMxxSetForcHgtQPatch},
    });

    // ── Compute ──
    ELMxxComputeBareGroundFluxes(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare outputs (bare-ground patches only) ──
    auto check_patch_1d = [&](const char *varname, Getter1D getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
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

    check_patch_1d("taux", ELMxxGetTaux);
    check_patch_1d("tauy", ELMxxGetTauy);
    check_patch_1d("eflx_sh_grnd", ELMxxGetEflxShGrnd);
    check_patch_1d("eflx_sh_snow", ELMxxGetEflxShSnow);
    check_patch_1d("eflx_sh_soil", ELMxxGetEflxShSoil);
    check_patch_1d("eflx_sh_h2osfc", ELMxxGetEflxShH2osfc);
    check_patch_1d("eflx_sh_tot", ELMxxGetEflxShTot);
    check_patch_1d("qflx_evap_soi", ELMxxGetQflxEvapSoi);
    check_patch_1d("qflx_evap_tot", ELMxxGetQflxEvapTot);
    check_patch_1d("qflx_ev_snow", ELMxxGetQflxEvSnow);
    check_patch_1d("qflx_ev_soil", ELMxxGetQflxEvSoil);
    check_patch_1d("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc);
    check_patch_1d("dlrad", ELMxxGetDlrad);
    check_patch_1d("ulrad", ELMxxGetUlrad);
    check_patch_1d("cgrnds", ELMxxGetCgrnds);
    check_patch_1d("cgrndl", ELMxxGetCgrndl);
    check_patch_1d("cgrnd", ELMxxGetCgrnd);
    check_patch_1d("ram1", ELMxxGetRam1);
    check_patch_1d("t_ref2m", ELMxxGetTRef2m);
    check_patch_1d("t_ref2m_r", ELMxxGetTRef2mR);
    check_patch_1d("q_ref2m", ELMxxGetQRef2m);
    check_patch_1d("rh_ref2m", ELMxxGetRhRef2m);
    check_patch_1d("rh_ref2m_r", ELMxxGetRhRef2mR);

    ELMxxDestroy(&elm, &ierr);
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
