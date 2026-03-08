/// @file test_cantemp_val.cpp
/// Data-driven validation of CanopyTemperature kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-12 (non-iterative kernel).
///
/// Note: Gridcell-level forcing (forc_hgt, forc_pbot, forc_q, forc_t, forc_th)
/// is broadcast to column/patch level via the gridcell mapping from the binary.
/// PFT parameters (z0mr_pft, displar_pft) are set directly (size 17).
///
/// Dimension note: The Fortran binary stores soil properties (watsat, watfc,
/// sucsat, bsw) with nlevgrnd=15 layers, but C++ views use NLEVSOI=10.
/// We truncate to the first 10 layers before setting.

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// C++ NLEVSOI from Constants.h (ELMXX::NLEVSOI = 10)
static constexpr int NLEVSOI = 10;

// ─── Fixture ────────────────────────────────────────────────────────────

class CanTempValidation : public ValidationFixture {
protected:
  static constexpr double RTOL = 1.0e-12;

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("cantemp", ts);
    auto outputs = reader().get_outputs("cantemp", ts);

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
    { // frac_sno
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_sno_eff
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno_eff"));
      ELMxxSetFracSnoEff(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "frac_h2osfc"));
      ELMxxSetFracH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "h2osfc"));
      ELMxxSetH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2osno
      auto nat = extract_natural_columns(get_1d(inputs, "h2osno"));
      ELMxxSetH2osno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // t_h2osfc
      auto nat = extract_natural_columns(get_1d(inputs, "t_h2osfc"));
      ELMxxSetTH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // smpmin
      auto nat = extract_natural_columns(get_1d(inputs, "smpmin"));
      ELMxxSetSmpmin(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // soilbeta (initial value; also an output)
      auto nat = extract_natural_columns(get_1d(inputs, "soilbeta"));
      ELMxxSetSoilbeta(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // 2D column-level: t_soisno (32,20), h2osoi_liq (32,20), h2osoi_ice (32,20), dz (32,20)
    // Note: DiagnosticReader stores 2D data in row-major order, but Kokkos
    // LayoutLeft views expect column-major. Convert via to_layout_left().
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
    // 2D soil properties: watsat, watfc, sucsat, bsw
    // Binary stores (32, nlevgrnd=15) but C++ views are (C, NLEVSOI=10).
    // Truncate to NLEVSOI layers.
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
    {
      int n1, n2;
      auto full = get_2d(inputs, "watfc", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetWatfc(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "sucsat", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetSucsat(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "bsw", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetBsw(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Gridcell-level forcing → broadcast to column/patch ──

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
    { // forc_t (2,) → column AND patch
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      // Patch-level forc_t is also needed (used in thm calculation)
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_hgt (2,) → patch (via ForcHgtPatch)
      auto gc = get_1d(inputs, "forc_hgt");
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcHgtPatch(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set PFT parameters ──

    { // z0mr_pft (17,)
      auto data = get_1d(inputs, "z0mr_pft");
      ELMxxSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // displar_pft (17,)
      auto data = get_1d(inputs, "displar_pft");
      ELMxxSetDisplarPft(elm, data.data(), static_cast<int>(data.size()),
                         &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    { // patch_column mapping (dense, 0-based)
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // patch_itype (int)
      auto full = get_int(inputs, "patch_itype");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetPatchItype(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // frac_veg_nosno (int)
      auto full = get_int(inputs, "frac_veg_nosno");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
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
    { // htop
      auto nat = extract_natural_patches(get_1d(inputs, "htop"));
      ELMxxSetHtop(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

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

    check_col_1d("t_grnd", ELMxxGetTGrnd);
    check_col_1d("emg", ELMxxGetEmg);
    check_col_1d("htvp", ELMxxGetHtvp);
    check_col_1d("zii", ELMxxGetZii);
    check_col_1d("z0mg", ELMxxGetZ0mg);
    check_col_1d("z0hg", ELMxxGetZ0hg);
    check_col_1d("z0qg", ELMxxGetZ0qg);
    check_col_1d("qg", ELMxxGetQg);
    check_col_1d("qg_snow", ELMxxGetQgSnow);
    check_col_1d("qg_soil", ELMxxGetQgSoil);
    check_col_1d("qg_h2osfc", ELMxxGetQgH2osfc);
    check_col_1d("dqgdT", ELMxxGetDqgdT);
    check_col_1d("soilalpha", ELMxxGetSoilalpha);
    check_col_1d("soilbeta", ELMxxGetSoilbeta);
    check_col_1d("thv", ELMxxGetThv);
    check_col_1d("t_h2osfc_bef", ELMxxGetTH2osfcBef);

    // 2D column: t_ssbef (32,20)
    {
      int n1, n2;
      auto full = get_2d(outputs, "t_ssbef", n1, n2);
      if (!full.empty()) {
        auto expected = extract_natural_columns_2d(full, n1, n2);
        std::vector<double> actual_cm(numNatCol_ * n2);
        int sz[2] = {numNatCol_, n2};
        ELMxxGetTSsbef(elm, actual_cm.data(), sz, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        // GetView2D returns column-major; convert to row-major for comparison
        auto actual = to_row_major(actual_cm, numNatCol_, n2);
        expect_near_2d(actual.data(), expected, numNatCol_, n2, RTOL,
                       "t_ssbef");
      }
    }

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

    check_patch_1d("emv", ELMxxGetEmv);
    check_patch_1d("thm", ELMxxGetThm);
    check_patch_1d("z0m", ELMxxGetZ0m);
    check_patch_1d("z0mv", ELMxxGetZ0mv);
    check_patch_1d("z0hv", ELMxxGetZ0hv);
    check_patch_1d("z0qv", ELMxxGetZ0qv);
    check_patch_1d("displa", ELMxxGetDispla);
    check_patch_1d("forc_hgt_u_patch", ELMxxGetForcHgtUPatch);
    check_patch_1d("forc_hgt_t_patch", ELMxxGetForcHgtTPatch);
    check_patch_1d("forc_hgt_q_patch", ELMxxGetForcHgtQPatch);
    check_patch_1d("eflx_sh_tot", ELMxxGetEflxShTot);
    check_patch_1d("eflx_lh_tot", ELMxxGetEflxLhTot);
    check_patch_1d("eflx_sh_veg", ELMxxGetEflxShVeg);
    check_patch_1d("cgrnd", ELMxxGetCgrnd);
    check_patch_1d("cgrnds", ELMxxGetCgrnds);
    check_patch_1d("cgrndl", ELMxxGetCgrndl);
    check_patch_1d("qflx_evap_tot", ELMxxGetQflxEvapTot);
    check_patch_1d("qflx_evap_veg", ELMxxGetQflxEvapVeg);
    check_patch_1d("qflx_tran_veg", ELMxxGetQflxTranVeg);

    // rootr_road_perv (32,10) — output but may not have a getter (urban-related)
    // soilalpha_u — may not have a getter

    ELMxxDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(CanTempValidation, Timestep1) { validate_timestep(1); }
TEST_F(CanTempValidation, Timestep50) { validate_timestep(50); }
TEST_F(CanTempValidation, Timestep100) { validate_timestep(100); }
TEST_F(CanTempValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
