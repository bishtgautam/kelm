/// @file test_bgflux_val.cpp
/// Data-driven validation of BareGroundFluxes kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-10 (3-iteration M-O solver).
///
/// Note: Gridcell-level forcing (forc_pbot, forc_q, forc_rho, forc_th,
/// forc_u, forc_v, ugust) is broadcast to column level.
/// All cantemp-output fields that are bgflux inputs (thv, emg, htvp, z0mg,
/// z0hg, z0qg, qg/qg_snow/qg_soil/qg_h2osfc, dqgdT, soilbeta, thm,
/// forc_hgt_*_patch) have dedicated setters.
///
/// Dimension note: The Fortran binary stores watsat with nlevgrnd=15 layers,
/// but C++ views use NLEVSOI=10. Truncation is applied.
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left().
///
/// BareGroundFluxes only runs for patches where frac_veg_nosno == 0. For
/// vegetated patches (frac_veg_nosno != 0) the C++ kernel correctly produces 0,
/// while the Fortran binary may retain stale values from a previous timestep.
/// Output comparisons are therefore restricted to bare-ground patches.

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// C++ NLEVSOI from Constants.h (ELMXX::NLEVSOI = 10)
static constexpr int NLEVSOI = 10;

// ─── Fixture ────────────────────────────────────────────────────────────

class BgFluxValidation : public ValidationFixture {
protected:
  // BareGroundFluxes uses a 3-iteration M-O solver; allow modest tolerance
  static constexpr double RTOL = 1.0e-10;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("bgflux", ts);
    auto outputs = reader().get_outputs("bgflux", ts);

    // Create ELMxx instance
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Set column-level inputs (most are cantemp outputs) ──

    { // snl (int)
      auto full = get_int(inputs, "snl");
      auto nat = extract_natural_columns_int(full);
      ELMxxSetSnl(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_sno
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // t_grnd
      auto nat = extract_natural_columns(get_1d(inputs, "t_grnd"));
      ELMxxSetTGrnd(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // t_h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "t_h2osfc"));
      ELMxxSetTH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // thv
      auto nat = extract_natural_columns(get_1d(inputs, "thv"));
      ELMxxSetThv(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // emg
      auto nat = extract_natural_columns(get_1d(inputs, "emg"));
      ELMxxSetEmg(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // htvp
      auto nat = extract_natural_columns(get_1d(inputs, "htvp"));
      ELMxxSetHtvp(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // z0mg
      auto nat = extract_natural_columns(get_1d(inputs, "z0mg"));
      ELMxxSetZ0mg(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // z0hg
      auto nat = extract_natural_columns(get_1d(inputs, "z0hg"));
      ELMxxSetZ0hg(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // z0qg
      auto nat = extract_natural_columns(get_1d(inputs, "z0qg"));
      ELMxxSetZ0qg(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // qg
      auto nat = extract_natural_columns(get_1d(inputs, "qg"));
      ELMxxSetQg(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // qg_snow
      auto nat = extract_natural_columns(get_1d(inputs, "qg_snow"));
      ELMxxSetQgSnow(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // qg_soil
      auto nat = extract_natural_columns(get_1d(inputs, "qg_soil"));
      ELMxxSetQgSoil(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // qg_h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "qg_h2osfc"));
      ELMxxSetQgH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // dqgdT
      auto nat = extract_natural_columns(get_1d(inputs, "dqgdT"));
      ELMxxSetDqgdT(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // soilbeta
      auto nat = extract_natural_columns(get_1d(inputs, "soilbeta"));
      ELMxxSetSoilbeta(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // zii (convective boundary-layer height)
      auto nat = extract_natural_columns(get_1d(inputs, "zii"));
      ELMxxSetZii(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // 2D column-level: t_soisno (32,20), h2osoi_liq (32,20), h2osoi_ice (32,20),
    //                  dz (32,20), watsat (32,15)
    // Row-major → column-major conversion for LayoutLeft Kokkos views.
    {
      int n1, n2;
      auto full = get_2d(inputs, "t_soisno", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetTSoisno(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "h2osoi_liq", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetH2osoiLiq(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "h2osoi_ice", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetH2osoiIce(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "dz", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetDz(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "watsat", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetWatsat(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Gridcell-level forcing → broadcast to column ──

    { // forc_pbot (2,) → column
      auto gc = get_1d(inputs, "forc_pbot");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcPbotCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_q (2,) → column
      auto gc = get_1d(inputs, "forc_q");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcQCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_th (2,) → column
      auto gc = get_1d(inputs, "forc_th");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcThCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_rho (2,) → column
      auto gc = get_1d(inputs, "forc_rho");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcRhoCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_u (2,) → column
      auto gc = get_1d(inputs, "forc_u");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcUCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_v (2,) → column
      auto gc = get_1d(inputs, "forc_v");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcVCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // ugust (2,) → column
      auto gc = get_1d(inputs, "ugust");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetUgustCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    { // patch_column mapping (dense, 0-based)
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // frac_veg_nosno (int) — bgflux only processes patches with value==0
    // Keep a copy for masking output comparisons.
    std::vector<int> fvn_nat;
    {
      auto full = get_int(inputs, "frac_veg_nosno");
      fvn_nat = extract_natural_patches_int(full);
      ELMxxSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // thm
      auto nat = extract_natural_patches(get_1d(inputs, "thm"));
      ELMxxSetThm(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_hgt_u_patch
      auto nat = extract_natural_patches(get_1d(inputs, "forc_hgt_u_patch"));
      ELMxxSetForcHgtUPatch(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_hgt_t_patch
      auto nat = extract_natural_patches(get_1d(inputs, "forc_hgt_t_patch"));
      ELMxxSetForcHgtTPatch(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_hgt_q_patch
      auto nat = extract_natural_patches(get_1d(inputs, "forc_hgt_q_patch"));
      ELMxxSetForcHgtQPatch(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeBareGroundFluxes(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs (bare-ground patches only) ──
    // BareGroundFluxes zeros all outputs then only computes for patches with
    // frac_veg_nosno == 0.  The Fortran diagnostic binary may retain stale
    // values for vegetated patches, so we compare only bare-ground entries.
    auto check_patch_1d = [&](const char *varname, auto getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty())
        return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      // Only compare patches where frac_veg_nosno == 0 (bare ground)
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn_nat[i] != 0)
          continue; // skip vegetated patches
        double exp_val = expected[i];
        if (exp_val >= 1.0e+35)
          continue; // fill value
        double act_val = actual[i];
        if (exp_val == 0.0 && act_val == 0.0)
          continue;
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

// ── Tests at multiple timesteps ──

TEST_F(BgFluxValidation, Timestep1) { validate_timestep(1); }
TEST_F(BgFluxValidation, Timestep50) { validate_timestep(50); }
TEST_F(BgFluxValidation, Timestep100) { validate_timestep(100); }
TEST_F(BgFluxValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
