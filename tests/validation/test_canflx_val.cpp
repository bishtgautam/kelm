/// @file test_canflx_val.cpp
/// Data-driven validation of CanopyFluxes kernel against Fortran reference.
///
/// Reads inputs/outputs from elm_diagnostics.bin (2x1_brazil case) and compares
/// ELMxx results against Fortran at rtol = 1e-8 (iterative M-O + photosynthesis
/// solver with up to 40 iterations).
///
/// Note: CanopyFluxes requires several cantemp outputs (displa, z0mv, z0hv,
/// z0qv) that don't have dedicated setters. To populate these, we first run
/// CanopyTemperature with its reference inputs, then overlay CanopyFluxes-
/// specific inputs and run CanopyFluxes.
///
/// Dimension note: The Fortran binary stores watsat/watfc/sucsat/bsw with
/// nlevgrnd=15 layers, but C++ views use NLEVSOI=10. Truncation is applied.
/// Layout note: DiagnosticReader stores 2D data row-major; Kokkos LayoutLeft
/// views expect column-major. Convert via to_layout_left().
///
/// CanopyFluxes only runs for patches where frac_veg_nosno != 0.  For
/// bare-ground patches the C++ kernel skips, while Fortran may retain stale
/// values.  Output comparisons are restricted to vegetated patches.

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

using namespace elmxx;

// C++ NLEVSOI from Constants.h (ELMXX::NLEVSOI = 10)
static constexpr int NLEVSOI = 10;

// ─── Fixture ────────────────────────────────────────────────────────────

class CanFlxValidation : public ValidationFixture {
protected:
  // CanopyFluxes uses iterative M-O + photosynthesis; wider tolerance
  static constexpr double RTOL = 1.0e-8;
  static constexpr double DTIME = 1800.0; // seconds

  /// Set common cantemp column+patch inputs from the cantemp binary data.
  void set_cantemp_inputs(ELMxxType elm, int ts) {
    ELMxxErrorCode ierr;
    auto inputs = reader().get_inputs("cantemp", ts);

    // Column 1D
    {
      auto nat = extract_natural_columns_int(get_int(inputs, "snl"));
      ELMxxSetSnl(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno_eff"));
      ELMxxSetFracSnoEff(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "frac_h2osfc"));
      ELMxxSetFracH2osfc(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "h2osfc"));
      ELMxxSetH2osfc(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "h2osno"));
      ELMxxSetH2osno(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "t_h2osfc"));
      ELMxxSetTH2osfc(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "smpmin"));
      ELMxxSetSmpmin(elm, nat.data(), numNatCol_, &ierr);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "soilbeta"));
      ELMxxSetSoilbeta(elm, nat.data(), numNatCol_, &ierr);
    }
    // Column 2D — apply layout conversion and truncation where needed
    {
      int n1, n2;
      auto full = get_2d(inputs, "t_soisno", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetTSoisno(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "h2osoi_liq", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetH2osoiLiq(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "h2osoi_ice", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetH2osoiIce(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "dz", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetDz(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "watsat", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetWatsat(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "watfc", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetWatfc(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "sucsat", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetSucsat(elm, cm.data(), sz, &ierr);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "bsw", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      ELMxxSetBsw(elm, cm.data(), sz, &ierr);
    }
    // Gridcell forcing → column/patch
    {
      auto gc = get_1d(inputs, "forc_pbot");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcPbotCol(elm, nat_col.data(), numNatCol_, &ierr);
    }
    {
      auto gc = get_1d(inputs, "forc_q");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcQCol(elm, nat_col.data(), numNatCol_, &ierr);
    }
    {
      auto gc = get_1d(inputs, "forc_th");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcThCol(elm, nat_col.data(), numNatCol_, &ierr);
    }
    {
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      // Also broadcast to patch level (kernel reads patch.forc_t)
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
    }
    {
      auto gc = get_1d(inputs, "forc_hgt");
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcHgtPatch(elm, nat_patch.data(), numNatPatch_, &ierr);
    }
    // PFT params
    {
      auto data = get_1d(inputs, "z0mr_pft");
      ELMxxSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
    }
    {
      auto data = get_1d(inputs, "displar_pft");
      ELMxxSetDisplarPft(elm, data.data(), static_cast<int>(data.size()),
                         &ierr);
    }
    // Patch-level
    ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_, &ierr);
    {
      auto nat =
          extract_natural_patches_int(get_int(inputs, "patch_itype"));
      ELMxxSetPatchItype(elm, nat.data(), numNatPatch_, &ierr);
    }
    {
      auto nat =
          extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
      ELMxxSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "elai"));
      ELMxxSetElai(elm, nat.data(), numNatPatch_, &ierr);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "esai"));
      ELMxxSetEsai(elm, nat.data(), numNatPatch_, &ierr);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "htop"));
      ELMxxSetHtop(elm, nat.data(), numNatPatch_, &ierr);
    }
  }

  void validate_timestep(int ts) {
    auto inputs = reader().get_inputs("canflx", ts);
    auto outputs = reader().get_outputs("canflx", ts);

    // Create ELMxx instance
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Phase 1: Run CanopyTemperature to populate displa, z0mv, z0hv, z0qv ──
    set_cantemp_inputs(elm, ts);
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Phase 2: Overlay CanopyFluxes-specific inputs ──

    // Column-level inputs from canflx binary (some overlap with cantemp outputs)
    { // snl (may differ from cantemp input at same ts — use canflx binary)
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
    // 2D column: t_soisno — apply layout conversion
    {
      int n1, n2;
      auto full = get_2d(inputs, "t_soisno", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetTSoisno(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // Gridcell forcing → column/patch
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
    { // forc_lwrad (2,) → column
      auto gc = get_1d(inputs, "forc_lwrad");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcLwradCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // ugust (2,) → column
      auto gc = get_1d(inputs, "ugust");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetUgustCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Patch-level inputs ──

    { // patch_column
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // frac_veg_nosno — canflx only processes patches with value!=0
    // Keep a copy for masking output comparisons.
    std::vector<int> fvn_nat;
    {
      auto full = get_int(inputs, "frac_veg_nosno");
      fvn_nat = extract_natural_patches_int(full);
      ELMxxSetFracVegNosno(elm, fvn_nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // patch_itype (int)
      auto full = get_int(inputs, "itype");
      auto nat = extract_natural_patches_int(full);
      ELMxxSetPatchItype(elm, nat.data(), numNatPatch_, &ierr);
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
    { // sabv
      auto nat = extract_natural_patches(get_1d(inputs, "sabv"));
      ELMxxSetSabv(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // emv
      auto nat = extract_natural_patches(get_1d(inputs, "emv"));
      ELMxxSetEmv(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // t_veg
      auto nat = extract_natural_patches(get_1d(inputs, "t_veg"));
      ELMxxSetTVeg(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // btran
      auto nat = extract_natural_patches(get_1d(inputs, "btran"));
      ELMxxSetBtran(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // laisun
      auto nat = extract_natural_patches(get_1d(inputs, "laisun"));
      ELMxxSetLaisun(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // laisha
      auto nat = extract_natural_patches(get_1d(inputs, "laisha"));
      ELMxxSetLaisha(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fdry
      auto nat = extract_natural_patches(get_1d(inputs, "fdry"));
      ELMxxSetFdry(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // fwet
      auto nat = extract_natural_patches(get_1d(inputs, "fwet"));
      ELMxxSetFwet(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // h2ocan
      auto nat = extract_natural_patches(get_1d(inputs, "h2ocan"));
      ELMxxSetH2ocan(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // dleaf_patch → dleaf
      auto nat = extract_natural_patches(get_1d(inputs, "dleaf_patch"));
      ELMxxSetDleaf(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeCanopyFluxes(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs (vegetated patches only) ──
    // CanopyFluxes only runs for frac_veg_nosno != 0.  The Fortran binary
    // may retain stale values for bare-ground patches.
    auto check_patch_1d = [&](const char *varname, auto getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty())
        return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      // Only compare patches where frac_veg_nosno != 0 (vegetated)
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn_nat[i] == 0)
          continue; // skip bare-ground patches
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

    check_patch_1d("t_veg", ELMxxGetTVeg);
    check_patch_1d("btran", ELMxxGetBtran);
    check_patch_1d("eflx_sh_veg", ELMxxGetEflxShVeg);
    check_patch_1d("eflx_sh_grnd", ELMxxGetEflxShGrnd);
    check_patch_1d("eflx_sh_snow", ELMxxGetEflxShSnow);
    check_patch_1d("eflx_sh_soil", ELMxxGetEflxShSoil);
    check_patch_1d("eflx_sh_h2osfc", ELMxxGetEflxShH2osfc);
    check_patch_1d("qflx_evap_veg", ELMxxGetQflxEvapVeg);
    check_patch_1d("qflx_tran_veg", ELMxxGetQflxTranVeg);
    check_patch_1d("qflx_evap_soi", ELMxxGetQflxEvapSoi);
    check_patch_1d("qflx_ev_snow", ELMxxGetQflxEvSnow);
    check_patch_1d("qflx_ev_soil", ELMxxGetQflxEvSoil);
    check_patch_1d("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc);
    check_patch_1d("taux", ELMxxGetTaux);
    check_patch_1d("tauy", ELMxxGetTauy);
    check_patch_1d("dlrad", ELMxxGetDlrad);
    check_patch_1d("ulrad", ELMxxGetUlrad);
    check_patch_1d("cgrnds", ELMxxGetCgrnds);
    check_patch_1d("cgrndl", ELMxxGetCgrndl);
    check_patch_1d("cgrnd", ELMxxGetCgrnd);
    check_patch_1d("ram1", ELMxxGetRam1);
    check_patch_1d("rb1", ELMxxGetRb1);
    check_patch_1d("ustar", ELMxxGetUstar);
    check_patch_1d("obu", ELMxxGetObu);
    check_patch_1d("um", ELMxxGetUmPatch);
    // NOTE: rssun and rssha depend on rssun_iter/rssha_iter (per-iteration
    // stomatal resistance from inline photosynthesis).  These iteration
    // arrays are not available in the diagnostic binary, so C++ produces 0.
    // Skipped until the photosynthesis data pipeline is extended.
    // check_patch_1d("rssun", ELMxxGetRssun);
    // check_patch_1d("rssha", ELMxxGetRssha);
    check_patch_1d("z0mv", ELMxxGetZ0mv);
    check_patch_1d("z0hv", ELMxxGetZ0hv);
    check_patch_1d("z0qv", ELMxxGetZ0qv);
    check_patch_1d("displa", ELMxxGetDispla);
    check_patch_1d("h2ocan", ELMxxGetH2ocan);
    check_patch_1d("t_ref2m", ELMxxGetTRef2m);
    check_patch_1d("t_ref2m_r", ELMxxGetTRef2mR);
    check_patch_1d("q_ref2m", ELMxxGetQRef2m);
    check_patch_1d("rh_ref2m", ELMxxGetRhRef2m);
    check_patch_1d("rh_ref2m_r", ELMxxGetRhRef2mR);

    ELMxxDestroy(&elm, &ierr);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(CanFlxValidation, Timestep1) { validate_timestep(1); }
TEST_F(CanFlxValidation, Timestep50) { validate_timestep(50); }
TEST_F(CanFlxValidation, Timestep100) { validate_timestep(100); }
TEST_F(CanFlxValidation, Timestep200) { validate_timestep(200); }

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
