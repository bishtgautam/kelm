/// @file test_canopy_sun_shade_fractions.cpp
/// Analytical unit tests for the CanopySunShadeFractions kernel.
///
/// Three scenarios:
///   A) Active canopy: nrad=1, verify laisun/laisha/fsun/parsun/parsha
///   B) No canopy:     nrad=0, verify all outputs are zero
///   C) Zero LAI guard: nrad=1, elai=0, verify fsun=0

#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

// ── Fixture: 1 col / 1 patch ───────────────────────────────────────────

class CanopySunShadeFractionsTest : public ::testing::Test {
protected:
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  static constexpr int NC = 1;
  static constexpr int NP = 1;
  static constexpr int NU = 0;

  void SetUp() override {
    ELMxxCreate(NC, NP, NU, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // patch_column mapping: patch 0 → column 0
    int pc[1] = {0};
    ELMxxSetPatchColumn(elm, pc, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void TearDown() override {
    if (elm) {
      ELMxxDestroy(&elm, &ierr);
    }
  }
};

// ── Scenario A: Active Canopy ──────────────────────────────────────────

TEST_F(CanopySunShadeFractionsTest, ActiveCanopy) {
  // Inputs
  double tlai_z[1]     = {2.0};
  double fsun_z[1]     = {0.6};
  double elai[1]       = {2.0};
  double fabd_sun_z[1] = {0.30};
  double fabd_sha_z[1] = {0.10};
  double fabi_sun_z[1] = {0.20};
  double fabi_sha_z[1] = {0.15};
  int    nrad[1]       = {1};

  // forc_solad/forc_solai are 2D (P, 2). Band 0 = PAR (VIS).
  double forc_solad[2] = {400.0, 200.0};   // VIS=400, NIR=200
  double forc_solai[2] = {100.0, 50.0};    // VIS=100, NIR=50
  int size2d[2] = {1, 2};

  ELMxxSetTlaiZ(elm, tlai_z, NP, &ierr);
  ELMxxSetFsunZ(elm, fsun_z, NP, &ierr);
  ELMxxSetElai(elm, elai, NP, &ierr);
  ELMxxSetFabdSunZ(elm, fabd_sun_z, NP, &ierr);
  ELMxxSetFabdShaZ(elm, fabd_sha_z, NP, &ierr);
  ELMxxSetFabiSunZ(elm, fabi_sun_z, NP, &ierr);
  ELMxxSetFabiShaZ(elm, fabi_sha_z, NP, &ierr);
  ELMxxSetNrad(elm, nrad, NP, &ierr);
  ELMxxSetForcSolad(elm, forc_solad, size2d, &ierr);
  ELMxxSetForcSolai(elm, forc_solai, size2d, &ierr);

  // Compute
  ELMxxComputeCanopySunShadeFractions(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // Expected:
  // laisun_z = tlai_z * fsun_z = 2.0 * 0.6 = 1.2
  // laisha_z = tlai_z * (1 - fsun_z) = 2.0 * 0.4 = 0.8
  // laisun = 1.2, laisha = 0.8 (nlevcan=1)
  // fsun = laisun / elai = 1.2 / 2.0 = 0.6
  // parsun_z = 400*0.30 + 100*0.20 = 120.0 + 20.0 = 140.0
  // parsha_z = 400*0.10 + 100*0.15 = 40.0 + 15.0 = 55.0

  double laisun_z_got[1], laisha_z_got[1], laisun_got[1], laisha_got[1];
  double fsun_got[1], parsun_z_got[1], parsha_z_got[1];

  ELMxxGetLaisunZ(elm, laisun_z_got, NP, &ierr);
  ELMxxGetLaishaZ(elm, laisha_z_got, NP, &ierr);
  ELMxxGetLaisun(elm, laisun_got, NP, &ierr);
  ELMxxGetLaisha(elm, laisha_got, NP, &ierr);
  ELMxxGetFsun(elm, fsun_got, NP, &ierr);
  ELMxxGetParsunZ(elm, parsun_z_got, NP, &ierr);
  ELMxxGetParshaZ(elm, parsha_z_got, NP, &ierr);

  const double tol = 1e-15;
  EXPECT_NEAR(laisun_z_got[0], 1.2, tol);
  EXPECT_NEAR(laisha_z_got[0], 0.8, tol);
  EXPECT_NEAR(laisun_got[0], 1.2, tol);
  EXPECT_NEAR(laisha_got[0], 0.8, tol);
  EXPECT_NEAR(fsun_got[0], 0.6, tol);
  EXPECT_NEAR(parsun_z_got[0], 140.0, tol);
  EXPECT_NEAR(parsha_z_got[0], 55.0, tol);
}

// ── Scenario B: No Canopy (nrad=0) ────────────────────────────────────

TEST_F(CanopySunShadeFractionsTest, NoCanopy) {
  // nrad=0 means no active canopy layer — all outputs should be 0
  double tlai_z[1]     = {3.0};  // nonzero, but nrad=0 should skip
  double fsun_z[1]     = {0.5};
  double elai[1]       = {3.0};
  double fabd_sun_z[1] = {0.30};
  double fabd_sha_z[1] = {0.10};
  double fabi_sun_z[1] = {0.20};
  double fabi_sha_z[1] = {0.15};
  int    nrad[1]       = {0};    // ← no canopy layers
  double forc_solad[2] = {500.0, 300.0};
  double forc_solai[2] = {200.0, 100.0};
  int size2d[2] = {1, 2};

  ELMxxSetTlaiZ(elm, tlai_z, NP, &ierr);
  ELMxxSetFsunZ(elm, fsun_z, NP, &ierr);
  ELMxxSetElai(elm, elai, NP, &ierr);
  ELMxxSetFabdSunZ(elm, fabd_sun_z, NP, &ierr);
  ELMxxSetFabdShaZ(elm, fabd_sha_z, NP, &ierr);
  ELMxxSetFabiSunZ(elm, fabi_sun_z, NP, &ierr);
  ELMxxSetFabiShaZ(elm, fabi_sha_z, NP, &ierr);
  ELMxxSetNrad(elm, nrad, NP, &ierr);
  ELMxxSetForcSolad(elm, forc_solad, size2d, &ierr);
  ELMxxSetForcSolai(elm, forc_solai, size2d, &ierr);

  ELMxxComputeCanopySunShadeFractions(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double laisun_z_got[1], laisha_z_got[1], laisun_got[1], laisha_got[1];
  double fsun_got[1], parsun_z_got[1], parsha_z_got[1];

  ELMxxGetLaisunZ(elm, laisun_z_got, NP, &ierr);
  ELMxxGetLaishaZ(elm, laisha_z_got, NP, &ierr);
  ELMxxGetLaisun(elm, laisun_got, NP, &ierr);
  ELMxxGetLaisha(elm, laisha_got, NP, &ierr);
  ELMxxGetFsun(elm, fsun_got, NP, &ierr);
  ELMxxGetParsunZ(elm, parsun_z_got, NP, &ierr);
  ELMxxGetParshaZ(elm, parsha_z_got, NP, &ierr);

  EXPECT_DOUBLE_EQ(laisun_z_got[0], 0.0);
  EXPECT_DOUBLE_EQ(laisha_z_got[0], 0.0);
  EXPECT_DOUBLE_EQ(laisun_got[0], 0.0);
  EXPECT_DOUBLE_EQ(laisha_got[0], 0.0);
  EXPECT_DOUBLE_EQ(fsun_got[0], 0.0);
  EXPECT_DOUBLE_EQ(parsun_z_got[0], 0.0);
  EXPECT_DOUBLE_EQ(parsha_z_got[0], 0.0);
}

// ── Scenario C: Zero LAI guard (nrad=1, elai=0) ──────────────────────

TEST_F(CanopySunShadeFractionsTest, ZeroLaiGuard) {
  // nrad=1 means active canopy, but elai=0 → fsun must be 0 (division guard)
  double tlai_z[1]     = {0.5};
  double fsun_z[1]     = {0.7};
  double elai[1]       = {0.0};  // ← zero LAI
  double fabd_sun_z[1] = {0.30};
  double fabd_sha_z[1] = {0.10};
  double fabi_sun_z[1] = {0.20};
  double fabi_sha_z[1] = {0.15};
  int    nrad[1]       = {1};
  double forc_solad[2] = {400.0, 200.0};
  double forc_solai[2] = {100.0, 50.0};
  int size2d[2] = {1, 2};

  ELMxxSetTlaiZ(elm, tlai_z, NP, &ierr);
  ELMxxSetFsunZ(elm, fsun_z, NP, &ierr);
  ELMxxSetElai(elm, elai, NP, &ierr);
  ELMxxSetFabdSunZ(elm, fabd_sun_z, NP, &ierr);
  ELMxxSetFabdShaZ(elm, fabd_sha_z, NP, &ierr);
  ELMxxSetFabiSunZ(elm, fabi_sun_z, NP, &ierr);
  ELMxxSetFabiShaZ(elm, fabi_sha_z, NP, &ierr);
  ELMxxSetNrad(elm, nrad, NP, &ierr);
  ELMxxSetForcSolad(elm, forc_solad, size2d, &ierr);
  ELMxxSetForcSolai(elm, forc_solai, size2d, &ierr);

  ELMxxComputeCanopySunShadeFractions(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double fsun_got[1];
  ELMxxGetFsun(elm, fsun_got, NP, &ierr);

  // fsun must be 0 when elai == 0 (division guard)
  EXPECT_DOUBLE_EQ(fsun_got[0], 0.0);

  // laisun_z/laisha_z should still be computed from tlai_z * fsun_z
  double laisun_z_got[1], laisha_z_got[1];
  ELMxxGetLaisunZ(elm, laisun_z_got, NP, &ierr);
  ELMxxGetLaishaZ(elm, laisha_z_got, NP, &ierr);

  const double tol = 1e-15;
  EXPECT_NEAR(laisun_z_got[0], 0.5 * 0.7, tol);     // 0.35
  EXPECT_NEAR(laisha_z_got[0], 0.5 * 0.3, tol);     // 0.15

  // PAR should still be computed
  double parsun_z_got[1], parsha_z_got[1];
  ELMxxGetParsunZ(elm, parsun_z_got, NP, &ierr);
  ELMxxGetParshaZ(elm, parsha_z_got, NP, &ierr);

  // parsun_z = 400*0.30 + 100*0.20 = 140.0
  // parsha_z = 400*0.10 + 100*0.15 = 55.0
  EXPECT_NEAR(parsun_z_got[0], 140.0, tol);
  EXPECT_NEAR(parsha_z_got[0], 55.0, tol);
}

// ── Main ─────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  ELMxxKokkosInitialize();
  int result = RUN_ALL_TESTS();
  ELMxxKokkosFinalize();
  return result;
}
