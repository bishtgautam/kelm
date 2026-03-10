/// @file test_integration.cpp
/// Integration test: chains all ported physics kernels in ELM driver order.
///
/// Uses the C-API to maintain shared NaturalColumnData + NaturalPatchData
/// state across kernel calls. Between kernels, only "fresh" inputs (fields
/// NOT produced by a previous kernel) are loaded from the diagnostic binary.
/// Outputs from each kernel flow to subsequent kernels through the shared
/// state — this is the key integration property being tested.
///
/// Steps validated:
///   1. CanopyHydrology   (canhydro)
///   2. SunShadeFractions (sunshade)
///   3. SurfaceRadiation  (surfrad)
///   5. CanopyTemperature (cantemp)
///   6. BareGroundFluxes  (bgflux)
///   7. CanopyFluxes      (canflx)
///
/// Revision: Phase 3+ integration driver.

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "ValidationFixture.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace elmxx;

// ═══════════════════════════════════════════════════════════════════════
// Integration test fixture
// ═══════════════════════════════════════════════════════════════════════

class IntegrationTest : public ValidationFixture {
protected:
  /// Tolerance: non-iterative kernels are reproducible to machine epsilon.
  /// Iterative kernels (CanopyFluxes, BareGroundFluxes) may need 1e-7.
  static constexpr double RTOL_EXACT = 1.0e-12;
  static constexpr double RTOL_ITER  = 1.0e-7;
  static constexpr double DTIME      = 1800.0;
  static constexpr int    NLEVSOI    = 10;

  // ─────────────────────────────────────────────────────────────────
  // Step 1: CanopyHydrology
  //   Loads ALL inputs from canhydro_in — this is the initial state.
  // ─────────────────────────────────────────────────────────────────

  void load_canhydro_inputs(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("canhydro", ts);
    ELMxxErrorCode ierr;

    // ── Column-level inputs ──
    {
      auto nat = extract_natural_columns_int(get_int(inputs, "snl"));
      ELMxxSetSnl(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "snow_depth"));
      ELMxxSetSnowDepth(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "h2osno"));
      ELMxxSetH2osno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "int_snow"));
      ELMxxSetIntSnow(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "h2osfc"));
      ELMxxSetH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "micro_sigma"));
      ELMxxSetMicroSigma(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "n_melt"));
      ELMxxSetNMelt(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "t_grnd"));
      ELMxxSetTGrnd(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns_int(get_int(inputs, "do_capsnow"));
      ELMxxSetDoCapsnow(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "qflx_snow_melt"));
      ELMxxSetQflxSnowMelt(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat_col = extract_natural_columns(get_1d(inputs, "forc_t_topo"));
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Patch-level inputs ──
    {
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "elai"));
      ELMxxSetElai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "esai"));
      ELMxxSetEsai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "dewmx"));
      ELMxxSetDewmx(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));
      ELMxxSetFracVegNosno(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "h2ocan"));
      ELMxxSetH2ocan(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "wtcol"));
      ELMxxSetWtcol(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches_int(get_int(inputs, "patch_itype"));
      ELMxxSetPatchItype(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat_col = extract_natural_columns(get_1d(inputs, "forc_rain_topo"));
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcRain(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat_col =
          extract_natural_columns(get_1d(inputs, "forc_snow_topo"));
      auto nat_patch = broadcast_col_to_patch(nat_col);
      ELMxxSetForcSnow(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
  }

  void validate_canhydro_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("canhydro", ts);
    ELMxxErrorCode ierr;

    // ── Patch-level outputs ──
    auto check_patch = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL_EXACT, var);
    };
    check_patch("h2ocan", ELMxxGetH2ocan);
    check_patch("qflx_prec_intr", ELMxxGetQflxPrecIntr);
    check_patch("qflx_prec_grnd", ELMxxGetQflxPrecGrnd);
    check_patch("qflx_rain_grnd_patch", ELMxxGetQflxRainGrndPatch);
    check_patch("qflx_snow_grnd_patch", ELMxxGetQflxSnowGrndPatch);
    check_patch("fwet", ELMxxGetFwet);
    check_patch("fdry", ELMxxGetFdry);

    // ── Column-level outputs ──
    auto check_col = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_columns(full);
      std::vector<double> actual(numNatCol_);
      getter(elm, actual.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatCol_, RTOL_EXACT, var);
    };
    check_col("h2osno", ELMxxGetH2osno);
    check_col("snow_depth", ELMxxGetSnowDepth);
    check_col("int_snow", ELMxxGetIntSnow);
    check_col("frac_sno", ELMxxGetFracSno);
    check_col("frac_sno_eff", ELMxxGetFracSnoEff);
    check_col("frac_h2osfc", ELMxxGetFracH2osfc);
    check_col("h2osfc", ELMxxGetH2osfc);
    check_col("qflx_snow_grnd", ELMxxGetQflxSnowGrnd);

    // ── Int output ──
    {
      auto full = get_int(outputs, "snl");
      if (!full.empty()) {
        auto expected = extract_natural_columns_int(full);
        std::vector<int> actual(numNatCol_);
        ELMxxGetSnl(elm, actual.data(), numNatCol_, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        expect_eq_int(actual.data(), expected, numNatCol_, "snl");
      }
    }
  }

  // ─────────────────────────────────────────────────────────────────
  // Step 2: SunShadeFractions
  //   Fresh inputs only — elai and patch_column already in shared state.
  // ─────────────────────────────────────────────────────────────────

  void load_sunshade_fresh_inputs(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("sunshade", ts);
    ELMxxErrorCode ierr;

    // Fresh patch-level scalar inputs
    {
      auto nat = extract_natural_patches(get_1d(inputs, "tlai_z"));
      ELMxxSetTlaiZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "fsun_z"));
      ELMxxSetFsunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "fabd_sun_z"));
      ELMxxSetFabdSunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "fabd_sha_z"));
      ELMxxSetFabdShaZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "fabi_sun_z"));
      ELMxxSetFabiSunZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "fabi_sha_z"));
      ELMxxSetFabiShaZ(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches_int(get_int(inputs, "nrad"));
      ELMxxSetNrad(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // forc_solad: 1D (VIS only) → pack into 2D (P,2)
    {
      auto nat_vis = extract_natural_patches(get_1d(inputs, "forc_solad"));
      std::vector<double> sol2d_rm(numNatPatch_ * 2, 0.0);
      for (int i = 0; i < numNatPatch_; ++i) sol2d_rm[i * 2] = nat_vis[i];
      auto sol2d = to_layout_left(sol2d_rm, numNatPatch_, 2);
      int sz[2] = {numNatPatch_, 2};
      ELMxxSetForcSolad(elm, sol2d.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // forc_solai: 1D (VIS only) → pack into 2D (P,2)
    {
      auto nat_vis = extract_natural_patches(get_1d(inputs, "forc_solai"));
      std::vector<double> sol2d_rm(numNatPatch_ * 2, 0.0);
      for (int i = 0; i < numNatPatch_; ++i) sol2d_rm[i * 2] = nat_vis[i];
      auto sol2d = to_layout_left(sol2d_rm, numNatPatch_, 2);
      int sz[2] = {numNatPatch_, 2};
      ELMxxSetForcSolai(elm, sol2d.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
  }

  void validate_sunshade_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("sunshade", ts);
    ELMxxErrorCode ierr;

    auto check_patch = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL_EXACT, var);
    };
    check_patch("fsun", ELMxxGetFsun);
    check_patch("laisun", ELMxxGetLaisun);
    check_patch("laisha", ELMxxGetLaisha);
    check_patch("laisun_z", ELMxxGetLaisunZ);
    check_patch("laisha_z", ELMxxGetLaishaZ);
    check_patch("parsun_z", ELMxxGetParsunZ);
    check_patch("parsha_z", ELMxxGetParshaZ);
  }

  // ─────────────────────────────────────────────────────────────────
  // Step 3: SurfaceRadiation
  //   Flowing from previous: snl, snow_depth, frac_sno (from canhydro)
  //                          elai, patch_column (from canhydro)
  //   Fresh: all 2D albedo/absorption arrays
  // ─────────────────────────────────────────────────────────────────

  void load_surfrad_fresh_inputs(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("surfrad", ts);
    ELMxxErrorCode ierr;

    // NOTE: snl, snow_depth, frac_sno flow from CanopyHydrology — NOT re-set.
    // NOTE: elai, patch_column are already in shared state — NOT re-set.

    // ── Column 2D: albedo arrays ──
    auto set_col_2d = [&](const char *var, auto setter) {
      int n1, n2;
      auto full = get_2d(inputs, var, n1, n2);
      if (full.empty()) return;
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };
    set_col_2d("albgrd", ELMxxSetAlbgrd);
    set_col_2d("albgri", ELMxxSetAlbgri);
    set_col_2d("albsod", ELMxxSetAlbsod);
    set_col_2d("albsoi", ELMxxSetAlbsoi);
    set_col_2d("albsnd_hst", ELMxxSetAlbsndHst);
    set_col_2d("albsni_hst", ELMxxSetAlbsniHst);
    set_col_2d("flx_absdv", ELMxxSetFlxAbsdv);
    set_col_2d("flx_absdn", ELMxxSetFlxAbsdn);
    set_col_2d("flx_absiv", ELMxxSetFlxAbsiv);
    set_col_2d("flx_absin", ELMxxSetFlxAbsin);

    // ── Patch 2D: solar forcing + albedo/transmittance ──
    auto set_patch_2d = [&](const char *var, auto setter) {
      int n1, n2;
      auto full = get_2d(inputs, var, n1, n2);
      if (full.empty()) return;
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };
    // Overwrite forc_solad/forc_solai with true 2D (VIS+NIR)
    set_patch_2d("forc_solad", ELMxxSetForcSolad);
    set_patch_2d("forc_solai", ELMxxSetForcSolai);
    set_patch_2d("albd", ELMxxSetAlbd);
    set_patch_2d("albi", ELMxxSetAlbi);
    set_patch_2d("fabd", ELMxxSetFabd);
    set_patch_2d("fabi", ELMxxSetFabi);
    set_patch_2d("ftdd", ELMxxSetFtdd);
    set_patch_2d("ftid", ELMxxSetFtid);
    set_patch_2d("ftii", ELMxxSetFtii);
  }

  void validate_surfrad_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("surfrad", ts);
    ELMxxErrorCode ierr;

    auto check_patch = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL_EXACT, var);
    };
    check_patch("fsa", ELMxxGetFsa);
    check_patch("fsr", ELMxxGetFsr);
    check_patch("sabv", ELMxxGetSabv);
    check_patch("sabg", ELMxxGetSabg);
    check_patch("sabg_soil", ELMxxGetSabgSoil);
    check_patch("sabg_snow", ELMxxGetSabgSnow);
    check_patch("sabg_pen", ELMxxGetSabgPen);
    check_patch("fsa_r", ELMxxGetFsaR);
    check_patch("fsun", ELMxxGetFsun);
    check_patch("fsr_vis_d", ELMxxGetFsrVisD);
    check_patch("fsr_vis_i", ELMxxGetFsrVisI);
    check_patch("fsr_nir_d", ELMxxGetFsrNirD);
    check_patch("fsr_nir_i", ELMxxGetFsrNirI);
    check_patch("fsds_vis_d", ELMxxGetFsdsVisD);
    check_patch("fsds_vis_i", ELMxxGetFsdsVisI);
    check_patch("fsds_nir_d", ELMxxGetFsdsNirD);
    check_patch("fsds_nir_i", ELMxxGetFsdsNirI);

    // sabg_lyr is 2D (patches × NLEVSNO+1)
    {
      int n1, n2;
      auto full = get_2d(outputs, "sabg_lyr", n1, n2);
      if (!full.empty()) {
        auto expected = extract_natural_patches_2d(full, n1, n2);
        std::vector<double> actual_cm(numNatPatch_ * n2);
        int sz[2] = {numNatPatch_, n2};
        ELMxxGetSabgLyr(elm, actual_cm.data(), sz, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        auto actual = to_row_major(actual_cm, numNatPatch_, n2);
        expect_near_2d(actual.data(), expected, numNatPatch_, n2, RTOL_EXACT,
                       "sabg_lyr");
      }
    }

    // Column-level: sub_surf_abs_SW
    {
      auto full = get_1d(outputs, "sub_surf_abs_SW");
      if (!full.empty()) {
        auto expected = extract_natural_columns(full);
        std::vector<double> actual(numNatCol_);
        ELMxxGetSubSurfAbsSW(elm, actual.data(), numNatCol_, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        expect_near_1d(actual.data(), expected, numNatCol_, RTOL_EXACT,
                       "sub_surf_abs_SW");
      }
    }
  }

  // ─────────────────────────────────────────────────────────────────
  // Step 5: CanopyTemperature
  //   Flowing: snl, frac_sno, frac_sno_eff, h2osfc, frac_h2osfc,
  //            h2osno, snow_depth (from canhydro)
  //            frac_veg_nosno, elai, esai, h2ocan, patch_column,
  //            patch_itype (from canhydro)
  //   Fresh: soil layer arrays, forcing, displa/z0 params, soilbeta
  //
  //   NOTE: forc_t is re-set because canhydro used forc_t_topo while
  //   cantemp uses the raw forc_t (gridcell-level broadcast).
  // ─────────────────────────────────────────────────────────────────

  void load_cantemp_fresh_inputs(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("cantemp", ts);
    ELMxxErrorCode ierr;

    // ── Column 2D: soil/snow layer arrays ──
    auto set_col_2d = [&](const char *var, auto setter) {
      int n1, n2;
      auto full = get_2d(inputs, var, n1, n2);
      if (full.empty()) return;
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };
    set_col_2d("t_soisno", ELMxxSetTSoisno);
    set_col_2d("h2osoi_liq", ELMxxSetH2osoiLiq);
    set_col_2d("h2osoi_ice", ELMxxSetH2osoiIce);
    set_col_2d("dz", ELMxxSetDz);

    // 2D soil properties: binary stores (C, NLEVGRND=15), truncate to NLEVSOI=10
    auto set_col_2d_trunc = [&](const char *var, auto setter) {
      int n1, n2;
      auto full = get_2d(inputs, var, n1, n2);
      if (full.empty()) return;
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, NLEVSOI);
      auto cm = to_layout_left(trunc, numNatCol_, NLEVSOI);
      int sz[2] = {numNatCol_, NLEVSOI};
      setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    };
    set_col_2d_trunc("watsat", ELMxxSetWatsat);
    set_col_2d_trunc("watfc", ELMxxSetWatfc);
    set_col_2d_trunc("sucsat", ELMxxSetSucsat);
    set_col_2d_trunc("bsw", ELMxxSetBsw);

    // ── Column 1D: fresh scalar fields ──
    {
      auto nat = extract_natural_columns(get_1d(inputs, "t_h2osfc"));
      ELMxxSetTH2osfc(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "smpmin"));
      ELMxxSetSmpmin(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_columns(get_1d(inputs, "soilbeta"));
      ELMxxSetSoilbeta(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Gridcell-level forcing → broadcast to column/patch ──
    { // forc_pbot → column
      auto gc = get_1d(inputs, "forc_pbot");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcPbotCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_q → column
      auto gc = get_1d(inputs, "forc_q");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcQCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_th → column
      auto gc = get_1d(inputs, "forc_th");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcThCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_t → column and patch (re-set from canhydro's forc_t_topo)
      auto gc = get_1d(inputs, "forc_t");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcTCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcT(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_hgt → patch (single unified setter)
      auto gc = get_1d(inputs, "forc_hgt");
      auto nat_patch = broadcast_gc_to_patch(gc);
      ELMxxSetForcHgtPatch(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── PFT parameters (17 values each, not per-patch) ──
    {
      auto data = get_1d(inputs, "z0mr_pft");
      ELMxxSetZ0mrPft(elm, data.data(), static_cast<int>(data.size()), &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto data = get_1d(inputs, "displar_pft");
      ELMxxSetDisplarPft(elm, data.data(), static_cast<int>(data.size()),
                         &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Patch 1D: htop ──
    {
      auto nat = extract_natural_patches(get_1d(inputs, "htop"));
      ELMxxSetHtop(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
  }

  void validate_cantemp_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("cantemp", ts);
    ELMxxErrorCode ierr;

    auto check_col = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_columns(full);
      std::vector<double> actual(numNatCol_);
      getter(elm, actual.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatCol_, RTOL_EXACT, var);
    };
    check_col("t_grnd", ELMxxGetTGrnd);
    check_col("emg", ELMxxGetEmg);
    check_col("htvp", ELMxxGetHtvp);
    check_col("z0mg", ELMxxGetZ0mg);
    check_col("z0hg", ELMxxGetZ0hg);
    check_col("z0qg", ELMxxGetZ0qg);
    check_col("qg", ELMxxGetQg);
    check_col("qg_snow", ELMxxGetQgSnow);
    check_col("qg_soil", ELMxxGetQgSoil);
    check_col("qg_h2osfc", ELMxxGetQgH2osfc);
    check_col("dqgdT", ELMxxGetDqgdT);
    check_col("soilalpha", ELMxxGetSoilalpha);
    check_col("soilbeta", ELMxxGetSoilbeta);
    check_col("thv", ELMxxGetThv);
    check_col("zii", ELMxxGetZii);
    check_col("t_h2osfc_bef", ELMxxGetTH2osfcBef);

    auto check_patch = [&](const char *var, auto getter) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL_EXACT, var);
    };
    check_patch("emv", ELMxxGetEmv);
    check_patch("thm", ELMxxGetThm);
    check_patch("z0mv", ELMxxGetZ0mv);
    check_patch("z0hv", ELMxxGetZ0hv);
    check_patch("z0qv", ELMxxGetZ0qv);
    check_patch("displa", ELMxxGetDispla);
    check_patch("forc_hgt_u_patch", ELMxxGetForcHgtUPatch);
    check_patch("forc_hgt_t_patch", ELMxxGetForcHgtTPatch);
    check_patch("forc_hgt_q_patch", ELMxxGetForcHgtQPatch);
  }

  // ─────────────────────────────────────────────────────────────────
  // Step 6: BareGroundFluxes
  //   Flowing: z0mg, z0hg, z0qg, qg, qg_snow, qg_soil, qg_h2osfc,
  //            dqgdT, soilbeta, thm, thv, zii (from cantemp)
  //            forc_hgt_u/t/q_patch (from cantemp)
  //            frac_veg_nosno (from canhydro)
  //   Fresh: minimal — mostly flows from cantemp
  // ─────────────────────────────────────────────────────────────────

  void load_bgflux_fresh_inputs(ELMxxType elm, int ts) {
    // BareGroundFluxes needs column-level wind/density forcing that
    // was NOT loaded by cantemp. These are broadcast gc→col.
    auto inputs = reader().get_inputs("bgflux", ts);
    ELMxxErrorCode ierr;

    { // forc_u → column
      auto gc = get_1d(inputs, "forc_u");
      ASSERT_FALSE(gc.empty()) << "bgflux_in missing forc_u";
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcUCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_v → column
      auto gc = get_1d(inputs, "forc_v");
      ASSERT_FALSE(gc.empty()) << "bgflux_in missing forc_v";
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcVCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // forc_rho → column
      auto gc = get_1d(inputs, "forc_rho");
      ASSERT_FALSE(gc.empty()) << "bgflux_in missing forc_rho";
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcRhoCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // ugust → column
      auto gc = get_1d(inputs, "ugust");
      ASSERT_FALSE(gc.empty()) << "bgflux_in missing ugust";
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetUgustCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
  }

  void validate_bgflux_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("bgflux", ts);
    auto inputs  = reader().get_inputs("bgflux", ts);
    ELMxxErrorCode ierr;

    // Get frac_veg_nosno to mask: only compare bare-ground patches (==0)
    auto fvn = extract_natural_patches_int(get_int(inputs, "frac_veg_nosno"));

    auto check_patch_masked = [&](const char *var, auto getter, double rtol) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn[i] != 0) continue;  // skip vegetated patches
        if (std::fabs(expected[i]) >= 1.0e+35) continue;
        double denom = std::max(std::fabs(expected[i]), 1.0e-30);
        double relerr = std::fabs(actual[i] - expected[i]) / denom;
        EXPECT_LT(relerr, rtol)
            << var << "[" << i << "]: actual=" << actual[i]
            << " expected=" << expected[i] << " relerr=" << relerr;
      }
    };
    // BareGroundFluxes is iterative (Monin-Obukhov) → looser tolerance
    check_patch_masked("dlrad", ELMxxGetDlrad, RTOL_ITER);
    check_patch_masked("ulrad", ELMxxGetUlrad, RTOL_ITER);
    check_patch_masked("cgrnds", ELMxxGetCgrnds, RTOL_ITER);
    check_patch_masked("cgrndl", ELMxxGetCgrndl, RTOL_ITER);
    check_patch_masked("cgrnd", ELMxxGetCgrnd, RTOL_ITER);
    check_patch_masked("taux", ELMxxGetTaux, RTOL_ITER);
    check_patch_masked("tauy", ELMxxGetTauy, RTOL_ITER);
    check_patch_masked("eflx_sh_grnd", ELMxxGetEflxShGrnd, RTOL_ITER);
    check_patch_masked("eflx_sh_tot", ELMxxGetEflxShTot, RTOL_ITER);
    check_patch_masked("qflx_evap_soi", ELMxxGetQflxEvapSoi, RTOL_ITER);
    check_patch_masked("qflx_evap_tot", ELMxxGetQflxEvapTot, RTOL_ITER);
    check_patch_masked("qflx_ev_snow", ELMxxGetQflxEvSnow, RTOL_ITER);
    check_patch_masked("qflx_ev_soil", ELMxxGetQflxEvSoil, RTOL_ITER);
    check_patch_masked("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc, RTOL_ITER);
    check_patch_masked("ram1", ELMxxGetRam1, RTOL_ITER);
  }

  // ─────────────────────────────────────────────────────────────────
  // Step 7: CanopyFluxes
  //   Flowing: all cantemp + bgflux outputs
  //   Fresh: btran, dleaf, rssun_iter, rssha_iter, stomatal params
  // ─────────────────────────────────────────────────────────────────

  void load_canflx_fresh_inputs(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("canflx", ts);
    ELMxxErrorCode ierr;

    // ── Column: longwave radiation (fresh — not loaded by any prior kernel) ──
    {
      auto gc = get_1d(inputs, "forc_lwrad");
      auto nat_col = broadcast_gc_to_col(gc);
      ELMxxSetForcLwradCol(elm, nat_col.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Patch 1D: fresh fields for the iterative solver ──
    {
      auto nat = extract_natural_patches(get_1d(inputs, "t_veg"));
      ELMxxSetTVeg(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "btran"));
      ELMxxSetBtran(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      auto nat = extract_natural_patches(get_1d(inputs, "dleaf_patch"));
      ELMxxSetDleaf(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // NOTE: sabv, emv, laisun, laisha, fwet, fdry, h2ocan all flow from
    // previous kernels (surfrad, cantemp, sunshade, canhydro).
    // forc_u/v/rho, ugust flow from bgflux_fresh load.
    // forc_pbot/q/th, thm, forc_hgt_u_patch flow from cantemp.
  }

  void validate_canflx_outputs(ELMxxType elm, int ts) {
    auto outputs = reader().get_outputs("canflx", ts);
    auto inputs  = reader().get_inputs("canflx", ts);
    ELMxxErrorCode ierr;

    // Get frac_veg_nosno to mask: only compare vegetated patches (!=0)
    auto fvn = extract_natural_patches_int(
        get_int(inputs, "frac_veg_nosno"));

    auto check_patch_masked = [&](const char *var, auto getter, double rtol) {
      auto full = get_1d(outputs, var);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      for (int i = 0; i < numNatPatch_; ++i) {
        if (fvn[i] == 0) continue;  // skip bare-ground patches
        if (std::fabs(expected[i]) >= 1.0e+35) continue;
        double denom = std::max(std::fabs(expected[i]), 1.0e-30);
        double relerr = std::fabs(actual[i] - expected[i]) / denom;
        EXPECT_LT(relerr, rtol)
            << var << "[" << i << "]: actual=" << actual[i]
            << " expected=" << expected[i] << " relerr=" << relerr;
      }
    };
    // CanopyFluxes is iterative → looser tolerance
    check_patch_masked("t_veg", ELMxxGetTVeg, RTOL_ITER);
    check_patch_masked("eflx_sh_veg", ELMxxGetEflxShVeg, RTOL_ITER);
    check_patch_masked("eflx_sh_grnd", ELMxxGetEflxShGrnd, RTOL_ITER);
    check_patch_masked("qflx_evap_veg", ELMxxGetQflxEvapVeg, RTOL_ITER);
    check_patch_masked("qflx_tran_veg", ELMxxGetQflxTranVeg, RTOL_ITER);
    check_patch_masked("qflx_evap_soi", ELMxxGetQflxEvapSoi, RTOL_ITER);
    check_patch_masked("qflx_ev_snow", ELMxxGetQflxEvSnow, RTOL_ITER);
    check_patch_masked("qflx_ev_soil", ELMxxGetQflxEvSoil, RTOL_ITER);
    check_patch_masked("qflx_ev_h2osfc", ELMxxGetQflxEvH2osfc, RTOL_ITER);
    check_patch_masked("dlrad", ELMxxGetDlrad, RTOL_ITER);
    check_patch_masked("ulrad", ELMxxGetUlrad, RTOL_ITER);
    check_patch_masked("cgrnds", ELMxxGetCgrnds, RTOL_ITER);
    check_patch_masked("cgrndl", ELMxxGetCgrndl, RTOL_ITER);
    check_patch_masked("ustar", ELMxxGetUstar, RTOL_ITER);
    // NOTE: rssun/rssha depend on rssun_iter/rssha_iter (per-iteration
    // stomatal resistance from inline photosynthesis). These iteration
    // arrays are not available in the diagnostic binary. Skipped.
    // check_patch_masked("rssun", ELMxxGetRssun, RTOL_ITER);
    // check_patch_masked("rssha", ELMxxGetRssha, RTOL_ITER);
    check_patch_masked("ram1", ELMxxGetRam1, RTOL_ITER);
    check_patch_masked("btran", ELMxxGetBtran, RTOL_ITER);
  }

  // ═══════════════════════════════════════════════════════════════════
  // Main timestep integration
  // ═══════════════════════════════════════════════════════════════════

  void validate_timestep(int ts) {
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(numNatCol_, numNatPatch_, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ASSERT_NE(elm, nullptr);

    // ── Step 1: CanopyHydrology ──
    load_canhydro_inputs(elm, ts);
    ELMxxComputeCanopyHydrology(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "CanopyHydrology failed at ts=" << ts;
    validate_canhydro_outputs(elm, ts);

    // ── Step 2: SunShadeFractions ──
    load_sunshade_fresh_inputs(elm, ts);
    ELMxxComputeCanopySunShadeFractions(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "SunShadeFractions failed at ts=" << ts;
    validate_sunshade_outputs(elm, ts);

    // ── Step 3: SurfaceRadiation ──
    // frac_sno, snow_depth, snl flow from Step 1 (NOT re-loaded).
    load_surfrad_fresh_inputs(elm, ts);
    ELMxxComputeSurfaceRadiation(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "SurfaceRadiation failed at ts=" << ts;
    validate_surfrad_outputs(elm, ts);

    // ── Step 5: CanopyTemperature ──
    load_cantemp_fresh_inputs(elm, ts);
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "CanopyTemperature failed at ts=" << ts;
    validate_cantemp_outputs(elm, ts);

    // ── Step 6: BareGroundFluxes ──
    load_bgflux_fresh_inputs(elm, ts);
    ELMxxComputeBareGroundFluxes(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "BareGroundFluxes failed at ts=" << ts;
    validate_bgflux_outputs(elm, ts);

    // ── Step 7: CanopyFluxes ──
    load_canflx_fresh_inputs(elm, ts);
    ELMxxComputeCanopyFluxes(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "CanopyFluxes failed at ts=" << ts;
    validate_canflx_outputs(elm, ts);

    ELMxxDestroy(&elm, &ierr);
  }
};

// ═══════════════════════════════════════════════════════════════════════
// Tests at multiple timesteps
// ═══════════════════════════════════════════════════════════════════════

TEST_F(IntegrationTest, Timestep1)   { validate_timestep(1);   }
TEST_F(IntegrationTest, Timestep50)  { validate_timestep(50);  }
TEST_F(IntegrationTest, Timestep100) { validate_timestep(100); }
TEST_F(IntegrationTest, Timestep200) { validate_timestep(200); }

// ═══════════════════════════════════════════════════════════════════════
// main
// ═══════════════════════════════════════════════════════════════════════

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
