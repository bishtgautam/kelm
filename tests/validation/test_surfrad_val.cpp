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

    { // snl (int, column-level)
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
    { // frac_sno
      auto nat = extract_natural_columns(get_1d(inputs, "frac_sno"));
      ELMxxSetFracSno(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // 2D column-level: albgrd, albgri, albsod, albsoi, albsnd_hst, albsni_hst
    // Row-major → column-major conversion for LayoutLeft Kokkos views.
    {
      int n1, n2;
      auto full = get_2d(inputs, "albgrd", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbgrd(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albgri", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbgri(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albsod", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbsod(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albsoi", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbsoi(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albsnd_hst", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbsndHst(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albsni_hst", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetAlbsniHst(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // SNICAR absorption: flx_absdv, flx_absdn, flx_absiv, flx_absin (32, 6)
    {
      int n1, n2;
      auto full = get_2d(inputs, "flx_absdv", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetFlxAbsdv(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "flx_absdn", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetFlxAbsdn(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "flx_absiv", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetFlxAbsiv(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "flx_absin", n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      ELMxxSetFlxAbsin(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Set patch-level inputs ──

    { // patch_column mapping (dense, 0-based)
      ELMxxSetPatchColumn(elm, patch_column_natural_.data(), numNatPatch_,
                          &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    { // elai
      auto nat = extract_natural_patches(get_1d(inputs, "elai"));
      ELMxxSetElai(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    // 2D patch-level: forc_solad, forc_solai, albd, albi, fabd, fabi, ftdd, ftid, ftii
    // Row-major → column-major conversion for LayoutLeft Kokkos views.
    {
      int n1, n2;
      auto full = get_2d(inputs, "forc_solad", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetForcSolad(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "forc_solai", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetForcSolai(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albd", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetAlbd(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "albi", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetAlbi(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "fabd", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetFabd(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "fabi", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetFabi(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "ftdd", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetFtdd(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "ftid", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetFtid(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }
    {
      int n1, n2;
      auto full = get_2d(inputs, "ftii", n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      ELMxxSetFtii(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    // ── Compute ──
    ELMxxComputeSurfaceRadiation(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── Compare patch-level outputs ──
    auto check_patch_1d = [&](const char *varname, auto getter_fn) {
      auto full = get_1d(outputs, varname);
      if (full.empty()) return;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      getter_fn(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      expect_near_1d(actual.data(), expected, numNatPatch_, RTOL, varname);
    };

    check_patch_1d("fsa", ELMxxGetFsa);
    check_patch_1d("fsr", ELMxxGetFsr);
    check_patch_1d("sabv", ELMxxGetSabv);
    check_patch_1d("sabg", ELMxxGetSabg);
    check_patch_1d("sabg_soil", ELMxxGetSabgSoil);
    check_patch_1d("sabg_snow", ELMxxGetSabgSnow);
    check_patch_1d("sabg_pen", ELMxxGetSabgPen);
    check_patch_1d("fsa_r", ELMxxGetFsaR);
    check_patch_1d("fsun", ELMxxGetFsun);
    check_patch_1d("fsr_vis_d", ELMxxGetFsrVisD);
    check_patch_1d("fsr_vis_i", ELMxxGetFsrVisI);
    check_patch_1d("fsr_nir_d", ELMxxGetFsrNirD);
    check_patch_1d("fsr_nir_i", ELMxxGetFsrNirI);
    check_patch_1d("fsds_vis_d", ELMxxGetFsdsVisD);
    check_patch_1d("fsds_vis_i", ELMxxGetFsdsVisI);
    check_patch_1d("fsds_nir_d", ELMxxGetFsdsNirD);
    check_patch_1d("fsds_nir_i", ELMxxGetFsdsNirI);

    // sabg_lyr is 2D (patches × NLEVSNO+1)
    // GetView2D returns column-major; convert to row-major for comparison.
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
        expect_near_2d(actual.data(), expected, numNatPatch_, n2, RTOL,
                       "sabg_lyr");
      }
    }

    // ── Compare column-level outputs ──
    {
      auto full = get_1d(outputs, "sub_surf_abs_SW");
      if (!full.empty()) {
        auto expected = extract_natural_columns(full);
        std::vector<double> actual(numNatCol_);
        ELMxxGetSubSurfAbsSW(elm, actual.data(), numNatCol_, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        expect_near_1d(actual.data(), expected, numNatCol_, RTOL,
                       "sub_surf_abs_SW");
      }
    }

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
