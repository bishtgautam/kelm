/// @file test_surface_radiation.cpp
/// GoogleTest for SurfaceRadiation kernel.
///
/// Tests the full set → compute → get lifecycle with hand-crafted inputs
/// whose expected outputs can be verified analytically.
///
/// Scenario 1 ("clear tropical"): single column, single patch, no snow
///   (snl=0).  All flux absorbed by ground = transmitted × (1 - albedo).
///
/// Scenario 2 ("snowy"): single column, single patch, 1 snow layer
///   (snl=-1).  Exercises SNICAR distribution and error-redistribution path.

#include "ELMxx.h"
#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>

// Constants matching include/private/Constants.h
static constexpr int NUMRAD  = 2;
static constexpr int NLEVSNO = 5;
static constexpr int NLYR    = NLEVSNO + 1;

// ---------------------------------------------------------------------------
//  Helpers
// ---------------------------------------------------------------------------

static double rel_err(double a, double b) {
  const double denom = std::max(std::fabs(a), 1.0e-30);
  return std::fabs(a - b) / denom;
}

// ---------------------------------------------------------------------------
//  Test fixture
// ---------------------------------------------------------------------------

class SurfaceRadiationTest : public ::testing::Test {
protected:
  ELMxxType elm_ = nullptr;
  ELMxxErrorCode ierr_;

  void SetUp() override {
    // One column, one patch
    ELMxxCreate(1, 1, 0, &elm_, &ierr_);
    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  void TearDown() override {
    ELMxxDestroy(&elm_, &ierr_);
  }
};

// ---------------------------------------------------------------------------
//  Scenario 1: clear tropical — no snow, simple albedos
// ---------------------------------------------------------------------------

TEST_F(SurfaceRadiationTest, ClearTropical_NoSnow) {
  // --- Column-level inputs ---
  int snl_val = 0;
  double snow_depth_val = 0.0;
  double frac_sno_val   = 0.0;

  // Ground albedo: VIS=0.10, NIR=0.20
  double albgrd_vals[2] = {0.10, 0.20};
  double albgri_vals[2] = {0.10, 0.20};
  // Soil albedo = ground albedo (no snow, so composite = soil)
  double albsod_vals[2] = {0.10, 0.20};
  double albsoi_vals[2] = {0.10, 0.20};
  // Snow albedos (unused when no snow, but set to consistent values)
  double albsnd_hst_vals[2] = {0.80, 0.40};
  double albsni_hst_vals[2] = {0.80, 0.40};

  // SNICAR absorption factors: all zero (no snow)
  double flx_abs_zero[NLYR] = {0};

  // --- Patch-level inputs ---
  int patch_column_val = 0;
  //   Direct:  VIS=200, NIR=300 W/m²
  //   Diffuse: VIS=50,  NIR=100 W/m²
  double forc_solad_vals[2] = {200.0, 300.0};
  double forc_solai_vals[2] = {50.0, 100.0};

  // Surface albedo = ground albedo (bare ground, no canopy absorption)
  double albd_vals[2] = {0.10, 0.20};
  double albi_vals[2] = {0.10, 0.20};

  // fabd/fabi = 0 (bare ground → no canopy absorption)
  double fabd_vals[2] = {0.0, 0.0};
  double fabi_vals[2] = {0.0, 0.0};
  // ftdd = 1.0 (all direct passes through), ftid = 0, ftii = 1.0
  double ftdd_vals[2] = {1.0, 1.0};
  double ftid_vals[2] = {0.0, 0.0};
  double ftii_vals[2] = {1.0, 1.0};

  double elai_val = 0.0;
  double fsun_val = 0.0;

  // --- Set all inputs ---
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_);           ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnowDepth(elm_, &snow_depth_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSno(elm_, &frac_sno_val, 1, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  int size2[2] = {1, 2};
  ELMxxSetAlbgrd(elm_, albgrd_vals, size2, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbgri(elm_, albgri_vals, size2, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsod(elm_, albsod_vals, size2, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsoi(elm_, albsoi_vals, size2, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsndHst(elm_, albsnd_hst_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsniHst(elm_, albsni_hst_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  int size_snicar[2] = {1, NLYR};
  ELMxxSetFlxAbsdv(elm_, flx_abs_zero, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsdn(elm_, flx_abs_zero, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsiv(elm_, flx_abs_zero, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsin(elm_, flx_abs_zero, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxSetPatchColumn(elm_, &patch_column_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcSolad(elm_, forc_solad_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcSolai(elm_, forc_solai_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbd(elm_, albd_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbi(elm_, albi_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFabd(elm_, fabd_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFabi(elm_, fabi_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtdd(elm_, ftdd_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtid(elm_, ftid_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtii(elm_, ftii_vals, size2, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetElai(elm_, &elai_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFsun(elm_, &fsun_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // --- Compute ---
  ELMxxComputeSurfaceRadiation(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // --- Get outputs ---
  double fsa, fsr, sabv, sabg, sabg_soil, sabg_snow, sabg_pen, fsa_r;
  double fsun_out, parveg, sub_surf_abs_SW;
  double sabg_lyr_vals[NLYR];
  double fsr_vis_d, fsr_vis_i, fsr_nir_d, fsr_nir_i;
  double fsds_vis_d, fsds_vis_i, fsds_nir_d, fsds_nir_i;

  ELMxxGetFsa(elm_, &fsa, 1, &ierr_);               ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsr(elm_, &fsr, 1, &ierr_);               ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSabv(elm_, &sabv, 1, &ierr_);             ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSabg(elm_, &sabg, 1, &ierr_);             ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSabgSoil(elm_, &sabg_soil, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSabgSnow(elm_, &sabg_snow, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSabgPen(elm_, &sabg_pen, 1, &ierr_);      ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsaR(elm_, &fsa_r, 1, &ierr_);            ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsun(elm_, &fsun_out, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetParveg(elm_, &parveg, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetSubSurfAbsSW(elm_, &sub_surf_abs_SW, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  int size_lyr[2] = {1, NLYR};
  ELMxxGetSabgLyr(elm_, sabg_lyr_vals, size_lyr, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxGetFsrVisD(elm_, &fsr_vis_d, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsrVisI(elm_, &fsr_vis_i, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsrNirD(elm_, &fsr_nir_d, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsrNirI(elm_, &fsr_nir_i, 1, &ierr_);    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsdsVisD(elm_, &fsds_vis_d, 1, &ierr_);   ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsdsVisI(elm_, &fsds_vis_i, 1, &ierr_);   ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsdsNirD(elm_, &fsds_nir_d, 1, &ierr_);   ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxGetFsdsNirI(elm_, &fsds_nir_i, 1, &ierr_);   ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // --- Analytical expectations ---
  // No canopy (fabd=fabi=0): sabv=0, parveg=0
  // trd[VIS] = 200*1.0 = 200, tri[VIS] = 200*0 + 50*1.0 = 50
  // trd[NIR] = 300*1.0 = 300, tri[NIR] = 300*0 + 100*1.0 = 100
  //
  // sabg_soil: VIS part = 200*(1-0.10) + 50*(1-0.10) = 180+45 = 225
  //            NIR part = 300*(1-0.20) + 100*(1-0.20) = 240+80 = 320
  //            total = 545
  // sabg_snow: 200*(1-0.80)+50*(1-0.80) = 40+10 = 50  (VIS)
  //            300*(1-0.40)+100*(1-0.40) = 180+60=240 (NIR)
  //            total = 290  — but snl==0 → sabg_snow = sabg
  // sabg (composite): same as sabg_soil = 545 (since composite = soil here)
  // fsa = sabv + sabg = 0 + 545 = 545
  //
  // fsr = albd[0]*solad[0] + albi[0]*solai[0] + albd[1]*solad[1] + albi[1]*solai[1]
  //     = 0.10*200 + 0.10*50 + 0.20*300 + 0.20*100
  //     = 20 + 5 + 60 + 20 = 105
  //
  // sabg_lyr: [0..4]=0, [5]=sabg=545   (no snow → all at soil surface)
  // sabg_pen = sabg - lyr[NLEVSNO] = 545 - 545 = 0
  // sub_surf_abs_SW = 0  (no snow)

  const double tol = 1.0e-12;

  EXPECT_NEAR(sabv, 0.0, tol);
  EXPECT_NEAR(parveg, 0.0, tol);
  EXPECT_NEAR(sabg, 545.0, tol);
  EXPECT_NEAR(sabg_soil, 545.0, tol);
  EXPECT_NEAR(sabg_snow, 545.0, tol);  // no snow override
  EXPECT_NEAR(fsa, 545.0, tol);
  EXPECT_NEAR(fsa_r, 545.0, tol);
  EXPECT_NEAR(fsr, 105.0, tol);
  EXPECT_NEAR(sabg_pen, 0.0, tol);
  EXPECT_NEAR(sub_surf_abs_SW, 0.0, tol);
  EXPECT_NEAR(fsun_out, 0.0, tol);

  // Layer absorption: soil surface only
  for (int j = 0; j < NLEVSNO; ++j) {
    EXPECT_NEAR(sabg_lyr_vals[j], 0.0, tol) << "layer " << j;
  }
  EXPECT_NEAR(sabg_lyr_vals[NLEVSNO], 545.0, tol);

  // Diagnostics
  EXPECT_NEAR(fsds_vis_d, 200.0, tol);
  EXPECT_NEAR(fsds_nir_d, 300.0, tol);
  EXPECT_NEAR(fsds_vis_i, 50.0, tol);
  EXPECT_NEAR(fsds_nir_i, 100.0, tol);
  EXPECT_NEAR(fsr_vis_d, 20.0, tol);
  EXPECT_NEAR(fsr_nir_d, 60.0, tol);
  EXPECT_NEAR(fsr_vis_i, 5.0, tol);
  EXPECT_NEAR(fsr_nir_i, 20.0, tol);
}

// ---------------------------------------------------------------------------
//  Scenario 2: snowy — 1 snow layer, triggers SNICAR + error redistribution
// ---------------------------------------------------------------------------

TEST_F(SurfaceRadiationTest, Snowy_OneLayer) {
  // --- Column-level inputs ---
  int snl_val = -1; // 1 snow layer
  double snow_depth_val = 0.5; // 50 cm (not shallow)
  double frac_sno_val   = 1.0;

  // Ground albedo (composite): VIS=0.50, NIR=0.30
  double albgrd_vals[2] = {0.50, 0.30};
  double albgri_vals[2] = {0.50, 0.30};
  // Soil albedo: VIS=0.10, NIR=0.20
  double albsod_vals[2] = {0.10, 0.20};
  double albsoi_vals[2] = {0.10, 0.20};
  // Snow albedo: VIS=0.80, NIR=0.40
  double albsnd_hst_vals[2] = {0.80, 0.40};
  double albsni_hst_vals[2] = {0.80, 0.40};

  // SNICAR absorption: put all absorption in layer 0 (top snow) and soil
  // flx_absdv: (1, 6). These arrays are ELM-ORDERED -- SNICAR writes
  // snl_top = NLEVSNO+snl .. snl_btm = NLEVSNO-1, then the soil surface at
  // NLEVSNO (SnicarImpl.h, HarvestSnicar). This case has snl = -1, so the one
  // active snow layer is index 4, NOT index 0: index 0 is the top of a FULL
  // five-layer pack and does not exist here. The values were on index 0 until
  // 2026-09-11, which only worked because SurfaceRadiation read these arrays
  // as if they were H7 -- the bug that inverted the profile on a full pack.
  // 0.3 on the active snow layer, 0.7 on the soil surface, as before.
  double flx_absdv_vals[NLYR] = {0.0, 0.0, 0.0, 0.0, 0.3, 0.7};
  double flx_absdn_vals[NLYR] = {0.0, 0.0, 0.0, 0.0, 0.3, 0.7};
  double flx_absiv_vals[NLYR] = {0.0, 0.0, 0.0, 0.0, 0.3, 0.7};
  double flx_absin_vals[NLYR] = {0.0, 0.0, 0.0, 0.0, 0.3, 0.7};

  // --- Patch-level inputs ---
  int patch_column_val = 0;
  double forc_solad_vals[2] = {200.0, 300.0};
  double forc_solai_vals[2] = {50.0, 100.0};

  // Bare ground (no canopy)
  double albd_vals[2] = {0.50, 0.30};
  double albi_vals[2] = {0.50, 0.30};
  double fabd_vals[2] = {0.0, 0.0};
  double fabi_vals[2] = {0.0, 0.0};
  double ftdd_vals[2] = {1.0, 1.0};
  double ftid_vals[2] = {0.0, 0.0};
  double ftii_vals[2] = {1.0, 1.0};
  double elai_val = 0.0;
  double fsun_val = 0.0;

  // --- Set all inputs ---
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnowDepth(elm_, &snow_depth_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSno(elm_, &frac_sno_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  int size2[2] = {1, 2};
  ELMxxSetAlbgrd(elm_, albgrd_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbgri(elm_, albgri_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsod(elm_, albsod_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsoi(elm_, albsoi_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsndHst(elm_, albsnd_hst_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbsniHst(elm_, albsni_hst_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  int size_snicar[2] = {1, NLYR};
  ELMxxSetFlxAbsdv(elm_, flx_absdv_vals, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsdn(elm_, flx_absdn_vals, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsiv(elm_, flx_absiv_vals, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFlxAbsin(elm_, flx_absin_vals, size_snicar, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  ELMxxSetPatchColumn(elm_, &patch_column_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcSolad(elm_, forc_solad_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcSolai(elm_, forc_solai_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbd(elm_, albd_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetAlbi(elm_, albi_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFabd(elm_, fabd_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFabi(elm_, fabi_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtdd(elm_, ftdd_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtid(elm_, ftid_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFtii(elm_, ftii_vals, size2, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetElai(elm_, &elai_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFsun(elm_, &fsun_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // --- Compute ---
  ELMxxComputeSurfaceRadiation(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // --- Get outputs ---
  double fsa, fsr, sabv, sabg, sabg_soil, sabg_snow, sabg_pen, fsa_r;
  double fsun_out, parveg, sub_surf_abs_SW;
  double sabg_lyr_vals[NLYR];

  ELMxxGetFsa(elm_, &fsa, 1, &ierr_);
  ELMxxGetFsr(elm_, &fsr, 1, &ierr_);
  ELMxxGetSabv(elm_, &sabv, 1, &ierr_);
  ELMxxGetSabg(elm_, &sabg, 1, &ierr_);
  ELMxxGetSabgSoil(elm_, &sabg_soil, 1, &ierr_);
  ELMxxGetSabgSnow(elm_, &sabg_snow, 1, &ierr_);
  ELMxxGetSabgPen(elm_, &sabg_pen, 1, &ierr_);
  ELMxxGetFsaR(elm_, &fsa_r, 1, &ierr_);
  ELMxxGetFsun(elm_, &fsun_out, 1, &ierr_);
  ELMxxGetParveg(elm_, &parveg, 1, &ierr_);
  ELMxxGetSubSurfAbsSW(elm_, &sub_surf_abs_SW, 1, &ierr_);

  int size_lyr[2] = {1, NLYR};
  ELMxxGetSabgLyr(elm_, sabg_lyr_vals, size_lyr, &ierr_);

  // --- Analytical expectations ---
  // trd[VIS] = 200, tri[VIS] = 50, trd[NIR] = 300, tri[NIR] = 100
  //
  // sabg(composite): VIS = 200*(1-0.50)+50*(1-0.50) = 100+25 = 125
  //                  NIR = 300*(1-0.30)+100*(1-0.30) = 210+70 = 280
  //                  total = 405
  //
  // sabg_soil: VIS = 200*(1-0.10)+50*(1-0.10) = 180+45 = 225
  //            NIR = 300*(1-0.20)+100*(1-0.20) = 240+80 = 320
  //            total = 545
  //
  // sabg_snow: VIS = 200*(1-0.80)+50*(1-0.80) = 40+10 = 50
  //            NIR = 300*(1-0.40)+100*(1-0.40) = 180+60 = 240
  //            total = 290

  const double tol = 1.0e-10;

  EXPECT_NEAR(sabv, 0.0, tol);
  EXPECT_NEAR(sabg, 405.0, tol);
  EXPECT_NEAR(sabg_soil, 545.0, tol);
  EXPECT_NEAR(sabg_snow, 290.0, tol);
  EXPECT_NEAR(fsa, 405.0, tol);

  // SNICAR layer distribution:
  // Each flx_abs* has 0.3 on the active snow layer (ELM index 4) and 0.7 at
  // the soil surface (index 5); H7 slot 0 reads ELM index 4.
  // snicar_all[j] = flx_absdv[j]*trd[0] + flx_absdn[j]*trd[1]
  //               + flx_absiv[j]*tri[0] + flx_absin[j]*tri[1]
  // Active snow slot: 0.3*200 + 0.3*300 + 0.3*50 + 0.3*100 = 0.3*650 = 195
  // At j=5: 0.7*200 + 0.7*300 + 0.7*50 + 0.7*100 = 0.7*650 = 455
  // sabg_snl_sum = 195 + 455 = 650
  //
  // Error check: |sabg_snl_sum - sabg_snow| = |650 - 290| = 360 > 0.00001
  // → error redistribution: snl=-1 case → 60% top, 40% soil
  //   lyr[0] = 290 * 0.6 = 174,  lyr[5] = 290 * 0.4 = 116
  const double expected_lyr0 = 290.0 * 0.6;  // 174
  const double expected_lyr5 = 290.0 * 0.4;  // 116

  // ELMxxGetSabgLyr returns ELM order: with snl = -1 the one snow layer is
  // ELM index NLEVSNO-1 (H7 slot 0 in storage).
  EXPECT_NEAR(sabg_lyr_vals[NLEVSNO - 1], expected_lyr0, tol) << "top snow layer";
  for (int j = 0; j < NLEVSNO - 1; ++j) {
    EXPECT_NEAR(sabg_lyr_vals[j], 0.0, tol) << "inactive ELM slot " << j;
  }
  EXPECT_NEAR(sabg_lyr_vals[NLEVSNO], expected_lyr5, tol) << "layer 5 (soil)";

  // sabg_pen = sabg - lyr[top_pen=0] = 405 - 174 = 231
  EXPECT_NEAR(sabg_pen, 405.0 - expected_lyr0, tol);

  // sub_surf_abs_SW: for snl=-1 the only sub-surface layer is the soil.
  // ELM takes both numerator and denominator from SNICAR's profile BEFORE the
  // redistribution (SurfaceRadiationMod.F90:606-623): 455 / 650 = 0.7. This
  // used to expect 116 / 650 -- the post-redistribution soil share over the
  // pre-redistribution total, which was the defect, written down.
  EXPECT_NEAR(sub_surf_abs_SW, 455.0 / 650.0, tol);

  // fsr = 0.50*200 + 0.50*50 + 0.30*300 + 0.30*100 = 100+25+90+30 = 245
  EXPECT_NEAR(fsr, 245.0, tol);
}

// ---------------------------------------------------------------------------
//  Scenario 3: canopy + ground — simple vegetation
// ---------------------------------------------------------------------------

TEST_F(SurfaceRadiationTest, Canopy_NoSnow) {
  // One column, one patch with canopy interception (no snow)
  int snl_val = 0;
  double snow_depth_val = 0.0;
  double frac_sno_val   = 0.0;

  double albgrd_vals[2] = {0.10, 0.20};
  double albgri_vals[2] = {0.10, 0.20};
  double albsod_vals[2] = {0.10, 0.20};
  double albsoi_vals[2] = {0.10, 0.20};
  double albsnd_vals[2] = {0.80, 0.40};
  double albsni_vals[2] = {0.80, 0.40};
  double flx_zero[NLYR] = {0};

  int patch_column_val = 0;
  // Direct=100, Diffuse=50 for both bands
  double forc_solad_vals[2] = {100.0, 100.0};
  double forc_solai_vals[2] = {50.0, 50.0};

  // Canopy absorbs 40% direct, 30% diffuse
  double fabd_vals[2] = {0.40, 0.40};
  double fabi_vals[2] = {0.30, 0.30};
  // Surface albedo
  double albd_vals[2] = {0.15, 0.25};
  double albi_vals[2] = {0.15, 0.25};
  // Below-canopy transmission
  double ftdd_vals[2] = {0.50, 0.50};   // 50% of direct passes as direct
  double ftid_vals[2] = {0.05, 0.05};   // 5% of direct becomes diffuse below
  double ftii_vals[2] = {0.60, 0.60};   // 60% of diffuse passes through
  double elai_val = 2.0;
  double fsun_val = 0.5;

  // Set everything
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_);
  ELMxxSetSnowDepth(elm_, &snow_depth_val, 1, &ierr_);
  ELMxxSetFracSno(elm_, &frac_sno_val, 1, &ierr_);

  int size2[2] = {1, 2};
  ELMxxSetAlbgrd(elm_, albgrd_vals, size2, &ierr_);
  ELMxxSetAlbgri(elm_, albgri_vals, size2, &ierr_);
  ELMxxSetAlbsod(elm_, albsod_vals, size2, &ierr_);
  ELMxxSetAlbsoi(elm_, albsoi_vals, size2, &ierr_);
  ELMxxSetAlbsndHst(elm_, albsnd_vals, size2, &ierr_);
  ELMxxSetAlbsniHst(elm_, albsni_vals, size2, &ierr_);

  int size_s[2] = {1, NLYR};
  ELMxxSetFlxAbsdv(elm_, flx_zero, size_s, &ierr_);
  ELMxxSetFlxAbsdn(elm_, flx_zero, size_s, &ierr_);
  ELMxxSetFlxAbsiv(elm_, flx_zero, size_s, &ierr_);
  ELMxxSetFlxAbsin(elm_, flx_zero, size_s, &ierr_);

  ELMxxSetPatchColumn(elm_, &patch_column_val, 1, &ierr_);
  ELMxxSetForcSolad(elm_, forc_solad_vals, size2, &ierr_);
  ELMxxSetForcSolai(elm_, forc_solai_vals, size2, &ierr_);
  ELMxxSetAlbd(elm_, albd_vals, size2, &ierr_);
  ELMxxSetAlbi(elm_, albi_vals, size2, &ierr_);
  ELMxxSetFabd(elm_, fabd_vals, size2, &ierr_);
  ELMxxSetFabi(elm_, fabi_vals, size2, &ierr_);
  ELMxxSetFtdd(elm_, ftdd_vals, size2, &ierr_);
  ELMxxSetFtid(elm_, ftid_vals, size2, &ierr_);
  ELMxxSetFtii(elm_, ftii_vals, size2, &ierr_);
  ELMxxSetElai(elm_, &elai_val, 1, &ierr_);
  ELMxxSetFsun(elm_, &fsun_val, 1, &ierr_);

  ELMxxComputeSurfaceRadiation(elm_, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  double fsa, sabv, sabg, parveg;
  ELMxxGetFsa(elm_, &fsa, 1, &ierr_);
  ELMxxGetSabv(elm_, &sabv, 1, &ierr_);
  ELMxxGetSabg(elm_, &sabg, 1, &ierr_);
  ELMxxGetParveg(elm_, &parveg, 1, &ierr_);

  // --- Analytical expectations ---
  // VIS (ib=0): cad = 100*0.40 = 40, cai = 50*0.30 = 15
  // NIR (ib=1): cad = 100*0.40 = 40, cai = 50*0.30 = 15
  // sabv = 40+15+40+15 = 110
  // parveg = cad[VIS]+cai[VIS] = 40+15 = 55
  //
  // trd[VIS] = 100*0.50 = 50, tri[VIS] = 100*0.05 + 50*0.60 = 5+30 = 35
  // trd[NIR] = 100*0.50 = 50, tri[NIR] = 100*0.05 + 50*0.60 = 5+30 = 35
  //
  // sabg[VIS] = 50*(1-0.10) + 35*(1-0.10) = 45 + 31.5 = 76.5
  // sabg[NIR] = 50*(1-0.20) + 35*(1-0.20) = 40 + 28.0 = 68.0
  // sabg = 76.5 + 68.0 = 144.5
  //
  // fsa = sabv + sabg = 110 + 144.5 = 254.5

  const double tol = 1.0e-10;
  EXPECT_NEAR(sabv, 110.0, tol);
  EXPECT_NEAR(parveg, 55.0, tol);
  EXPECT_NEAR(sabg, 144.5, tol);
  EXPECT_NEAR(fsa, 254.5, tol);
}

// ---------------------------------------------------------------------------
//  main: Kokkos init + gtest
// ---------------------------------------------------------------------------
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
