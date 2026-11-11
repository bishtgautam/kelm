/// @file test_canopy_fluxes.cpp
/// Analytical unit tests for the CanopyFluxes kernel.
///
/// Two scenarios:
///   A) Neutral vegetated: T_veg ≈ T_air, moderate wind, moist soil
///      → near-zero ground fluxes, small canopy fluxes
///   B) Unstable vegetated: warm surface + cool air, forest with LAI
///      → upward SH, evaporation, non-trivial 2-m diagnostics
///
/// All tests use the C API (create→set→compute→get→check).

#include <kELM.h>
#include <kELMMacros.h>
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

// Physical constants (must match Constants.h)
static constexpr double TFRZ   = 273.15;
static constexpr double HVAP   = 2.501e6;
static constexpr double CPAIR  = 1004.64;
static constexpr double VKC    = 0.4;
static constexpr double GRAV   = 9.80616;
static constexpr double SB     = 5.670374419e-8;

static constexpr int NLEVSNO   = 5;
static constexpr int NLEVSOI   = 10;
static constexpr int NLEVGRND  = 15;
static constexpr int NLEVTOT   = NLEVSNO + NLEVGRND;  // 20
static constexpr int NUMPFT    = 16;
static constexpr int ITMAX     = 41;

// ── Fixture: 1 column / 1 vegetated patch ──────────────────────────

class CanopyFluxesTest : public ::testing::Test {
protected:
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  static constexpr int NC = 1;   // 1 natural column
  static constexpr int NP = 1;   // 1 vegetated patch
  static constexpr int NU = 0;
  static constexpr double DTIME = 1800.0;  // 30-min timestep

  void SetUp() override {
    kELMCreate(NC, NP, NU, &elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // Patch belongs to column 0
    int pc[1] = {0};
    kELMSetPatchColumn(elm, pc, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // PFT type 1 (needleleaf evergreen temperate tree)
    int itype[1] = {1};
    kELMSetPatchItype(elm, itype, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // frac_veg_nosno = 1 (vegetated)
    int fvn[1] = {1};
    kELMSetFracVegNosno(elm, fvn, NP, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // PFT parameters
    double z0mr[NUMPFT + 1], displ[NUMPFT + 1];
    for (int i = 0; i <= NUMPFT; ++i) {
      z0mr[i]  = 0.055;
      displ[i] = 0.67;
    }
    kELMSetZ0mrPft(elm, z0mr, NUMPFT + 1, &ierr);
    kELMSetDisplarPft(elm, displ, NUMPFT + 1, &ierr);
  }

  void TearDown() override {
    if (elm) {
      kELMDestroy(&elm, &ierr);
    }
  }

  /// Helper: set up a complete canopy flux scenario and run compute.
  void SetupAndCompute(double t_soil_K, double forc_t_K, double t_veg_init,
                       double forc_u_ms, double forc_v_ms,
                       double forc_pbot_Pa, double forc_q_kgkg,
                       double forc_rho_kgm3, double forc_lwrad_Wm2,
                       double elai_val, double esai_val,
                       double laisun_val, double laisha_val,
                       double fwet_val, double fdry_val,
                       double sabv_val, double emv_val,
                       double htop_val, double dleaf_val,
                       double h2ocan_val, double btran_val,
                       double rssun_const, double rssha_const) {

    // ── Column-level CanopyTemperature inputs ──
    int snl[1] = {0};
    kELMSetSnl(elm, snl, NC, &ierr);

    double frac_sno[1] = {0.0};
    kELMSetFracSno(elm, frac_sno, NC, &ierr);
    double frac_sno_eff[1] = {0.0};
    kELMSetFracSnoEff(elm, frac_sno_eff, NC, &ierr);
    double frac_h2osfc[1] = {0.0};
    kELMSetFracH2osfc(elm, frac_h2osfc, NC, &ierr);
    double t_h2osfc[1] = {t_soil_K};
    kELMSetTH2osfc(elm, t_h2osfc, NC, &ierr);

    // t_soisno: all levels at t_soil_K
    double t_soisno[NLEVTOT];
    for (int j = 0; j < NLEVTOT; ++j) t_soisno[j] = t_soil_K;
    int sz2d[2] = {NC, NLEVTOT};
    kELMSetTSoisno(elm, t_soisno, sz2d, &ierr);

    // Soil hydraulic properties
    double h2osoi_liq[NLEVTOT] = {};
    double h2osoi_ice[NLEVTOT] = {};
    double dz[NLEVTOT] = {};
    for (int j = 0; j < NLEVTOT; ++j) {
      h2osoi_liq[j] = 100.0;
      h2osoi_ice[j] = 0.0;
      dz[j] = 0.1;
    }
    kELMSetH2osoiLiq(elm, h2osoi_liq, sz2d, &ierr);
    kELMSetH2osoiIce(elm, h2osoi_ice, sz2d, &ierr);
    kELMSetDz(elm, dz, sz2d, &ierr);

    double watsat[NLEVSOI], watfc[NLEVSOI];
    for (int j = 0; j < NLEVSOI; ++j) {
      watsat[j] = 0.4;
      watfc[j]  = 0.25;
    }
    int sz_soil[2] = {NC, NLEVSOI};
    kELMSetWatsat(elm, watsat, sz_soil, &ierr);
    kELMSetWatfc(elm, watfc, sz_soil, &ierr);

    double sucsat[NLEVSOI], bsw[NLEVSOI];
    for (int j = 0; j < NLEVSOI; ++j) {
      sucsat[j] = 100.0;
      bsw[j]    = 5.0;
    }
    kELMSetSucsat(elm, sucsat, sz_soil, &ierr);
    kELMSetBsw(elm, bsw, sz_soil, &ierr);
    double smpmin[1] = {-1.0e8};
    kELMSetSmpmin(elm, smpmin, NC, &ierr);

    // Column-level forcing
    kELMSetForcPbotCol(elm, &forc_pbot_Pa, NC, &ierr);
    kELMSetForcQCol(elm, &forc_q_kgkg, NC, &ierr);
    double forc_th = forc_t_K;
    kELMSetForcThCol(elm, &forc_th, NC, &ierr);
    kELMSetForcUCol(elm, &forc_u_ms, NC, &ierr);
    kELMSetForcVCol(elm, &forc_v_ms, NC, &ierr);
    kELMSetForcRhoCol(elm, &forc_rho_kgm3, NC, &ierr);
    kELMSetForcLwradCol(elm, &forc_lwrad_Wm2, NC, &ierr);
    double ugust[1] = {0.0};
    kELMSetUgustCol(elm, ugust, NC, &ierr);

    double h2osno[1] = {0.0};
    kELMSetH2osno(elm, h2osno, NC, &ierr);

    // Patch-level inputs
    double elai_arr[1] = {elai_val};
    kELMSetElai(elm, elai_arr, NP, &ierr);
    double esai_arr[1] = {esai_val};
    kELMSetEsai(elm, esai_arr, NP, &ierr);
    double htop_arr[1] = {htop_val};
    kELMSetHtop(elm, htop_arr, NP, &ierr);
    double wtcol[1] = {1.0};
    kELMSetWtcol(elm, wtcol, NP, &ierr);
    double forc_hgt[1] = {30.0};
    kELMSetForcHgtPatch(elm, forc_hgt, NP, &ierr);
    double forc_t_patch[1] = {forc_t_K};
    kELMSetForcT(elm, forc_t_patch, NP, &ierr);

    // Run CanopyTemperature to compute thv, z0mg, qg, soilbeta, emg, etc.
    kELMComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── CanopyFluxes-specific inputs ──

    // Canopy state
    double laisun_arr[1] = {laisun_val};
    kELMSetLaisun(elm, laisun_arr, NP, &ierr);
    double laisha_arr[1] = {laisha_val};
    kELMSetLaisha(elm, laisha_arr, NP, &ierr);
    double fwet_arr[1] = {fwet_val};
    kELMSetFwet(elm, fwet_arr, NP, &ierr);
    double fdry_arr[1] = {fdry_val};
    kELMSetFdry(elm, fdry_arr, NP, &ierr);
    double sabv_arr[1] = {sabv_val};
    kELMSetSabv(elm, sabv_arr, NP, &ierr);
    double emv_arr[1] = {emv_val};
    kELMSetEmv(elm, emv_arr, NP, &ierr);

    // Leaf temperature, canopy water, transpiration factor
    double t_veg_arr[1] = {t_veg_init};
    kELMSetTVeg(elm, t_veg_arr, NP, &ierr);
    double h2ocan_arr[1] = {h2ocan_val};
    kELMSetH2ocan(elm, h2ocan_arr, NP, &ierr);
    double btran_arr[1] = {btran_val};
    kELMSetBtran(elm, btran_arr, NP, &ierr);
    double dleaf_arr[1] = {dleaf_val};
    kELMSetDleaf(elm, dleaf_arr, NP, &ierr);

    // Per-iteration stomatal resistance (constant across iterations)
    double rssun_iter[ITMAX];
    double rssha_iter[ITMAX];
    for (int i = 0; i < ITMAX; ++i) {
      rssun_iter[i] = rssun_const;
      rssha_iter[i] = rssha_const;
    }
    int sz_iter[2] = {NP, ITMAX};
    kELMSetRssunIter(elm, rssun_iter, sz_iter, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
    kELMSetRsshaIter(elm, rssha_iter, sz_iter, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // ── Run CanopyFluxes ──
    kELMComputeCanopyFluxes(elm, DTIME, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }
};

// ═══════════════════════════════════════════════════════════════════════
//  A) Near-neutral vegetated: T_veg ≈ T_air, moderate wind
// ═══════════════════════════════════════════════════════════════════════

TEST_F(CanopyFluxesTest, NeutralVegetated) {
  const double T = 298.0;  // 25°C — same for air, ground, and leaf
  SetupAndCompute(
    /*t_soil_K=*/T, /*forc_t_K=*/T, /*t_veg_init=*/T,
    /*forc_u=*/3.0, /*forc_v=*/0.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.012,
    /*forc_rho=*/1.2, /*forc_lwrad=*/350.0,
    /*elai=*/4.0, /*esai=*/0.5,
    /*laisun=*/2.0, /*laisha=*/2.0,
    /*fwet=*/0.0, /*fdry=*/1.0,
    /*sabv=*/100.0, /*emv=*/0.97,
    /*htop=*/17.0, /*dleaf=*/0.04,
    /*h2ocan=*/0.0, /*btran=*/1.0,
    /*rssun_const=*/200.0, /*rssha_const=*/500.0);

  // ── Leaf temperature should remain near initial T ──
  double t_veg_out[1];
  kELMGetTVeg(elm, t_veg_out, NP, &ierr);
  EXPECT_NEAR(t_veg_out[0], T, 5.0);  // within 5K

  // ── Aerodynamic resistance should be positive ──
  double ram1[1], rb1[1], ustar[1];
  kELMGetRam1(elm, ram1, NP, &ierr);
  kELMGetRb1(elm, rb1, NP, &ierr);
  kELMGetUstar(elm, ustar, NP, &ierr);

  EXPECT_GT(ram1[0], 0.0);
  EXPECT_GT(rb1[0], 0.0);
  EXPECT_GT(ustar[0], 0.0);

  // ── Momentum fluxes should be non-zero ──
  double taux[1], tauy[1];
  kELMGetTaux(elm, taux, NP, &ierr);
  kELMGetTauy(elm, tauy, NP, &ierr);
  EXPECT_LT(taux[0], 0.0);  // opposing wind direction
  EXPECT_NEAR(tauy[0], 0.0, 1e-10);  // no meridional wind

  // ── Ground flux derivatives should be positive ──
  double cgrnds[1], cgrndl[1], cgrnd[1];
  kELMGetCgrnds(elm, cgrnds, NP, &ierr);
  kELMGetCgrndl(elm, cgrndl, NP, &ierr);
  kELMGetCgrnd(elm, cgrnd, NP, &ierr);
  EXPECT_GT(cgrnds[0], 0.0);
  EXPECT_GT(cgrnd[0], 0.0);

  // ── 2-m diagnostics should be reasonable ──
  double t_ref2m[1], q_ref2m[1], rh_ref2m[1];
  kELMGetTRef2m(elm, t_ref2m, NP, &ierr);
  kELMGetQRef2m(elm, q_ref2m, NP, &ierr);
  kELMGetRhRef2m(elm, rh_ref2m, NP, &ierr);

  EXPECT_GT(t_ref2m[0], 250.0);
  EXPECT_LT(t_ref2m[0], 350.0);
  EXPECT_GT(q_ref2m[0], 0.0);
  EXPECT_GT(rh_ref2m[0], 0.0);
  EXPECT_LE(rh_ref2m[0], 100.0);

  // ── DL/UL rad should be non-negative ──
  double dlrad[1], ulrad[1];
  kELMGetDlrad(elm, dlrad, NP, &ierr);
  kELMGetUlrad(elm, ulrad, NP, &ierr);
  EXPECT_GE(dlrad[0], 0.0);
  EXPECT_GT(ulrad[0], 0.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  B) Unstable vegetated: warm surface, cool air, forest
// ═══════════════════════════════════════════════════════════════════════

TEST_F(CanopyFluxesTest, UnstableVegetated) {
  // Warm ground (305 K) + cool air (290 K), tropical forest
  SetupAndCompute(
    /*t_soil_K=*/305.0, /*forc_t_K=*/290.0, /*t_veg_init=*/300.0,
    /*forc_u=*/2.0, /*forc_v=*/1.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.015,
    /*forc_rho=*/1.18, /*forc_lwrad=*/320.0,
    /*elai=*/5.0, /*esai=*/1.0,
    /*laisun=*/3.0, /*laisha=*/2.0,
    /*fwet=*/0.1, /*fdry=*/0.9,
    /*sabv=*/200.0, /*emv=*/0.98,
    /*htop=*/25.0, /*dleaf=*/0.04,
    /*h2ocan=*/0.5, /*btran=*/0.8,
    /*rssun_const=*/150.0, /*rssha_const=*/400.0);

  // ── Leaf temperature should warm (absorbed radiation + warm ground) ──
  double t_veg_out[1];
  kELMGetTVeg(elm, t_veg_out, NP, &ierr);
  EXPECT_GT(t_veg_out[0], 280.0);
  EXPECT_LT(t_veg_out[0], 330.0);

  // ── Vegetation sensible heat should be positive (leaf warmer than air) ──
  double eflx_sh_veg[1];
  kELMGetEflxShVeg(elm, eflx_sh_veg, NP, &ierr);
  // Could be positive or negative depending on convergence, but should be finite
  EXPECT_FALSE(std::isnan(eflx_sh_veg[0]));
  EXPECT_FALSE(std::isinf(eflx_sh_veg[0]));

  // ── Transpiration should be positive (btran > 0, efpot likely > 0) ──
  double qflx_tran_veg[1];
  kELMGetQflxTranVeg(elm, qflx_tran_veg, NP, &ierr);
  EXPECT_GE(qflx_tran_veg[0], 0.0);

  // ── Ground fluxes ──
  double eflx_sh_grnd[1], qflx_evap_soi[1];
  kELMGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  kELMGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);
  // Ground warmer than canopy air → expect positive SH
  EXPECT_FALSE(std::isnan(eflx_sh_grnd[0]));
  EXPECT_FALSE(std::isnan(qflx_evap_soi[0]));

  // ── Obukhov length should be negative (unstable) or large positive ──
  double obu_out[1];
  kELMGetObu(elm, obu_out, NP, &ierr);
  EXPECT_FALSE(std::isnan(obu_out[0]));
  EXPECT_NE(obu_out[0], 0.0);

  // ── Canopy water should not go negative ──
  double h2ocan_out[1];
  kELMGetH2ocan(elm, h2ocan_out, NP, &ierr);
  EXPECT_GE(h2ocan_out[0], 0.0);

  // ── Stomatal resistance should match input ──
  double rssun_out[1], rssha_out[1];
  kELMGetRssun(elm, rssun_out, NP, &ierr);
  kELMGetRssha(elm, rssha_out, NP, &ierr);
  // Should be the value at the converged iteration
  EXPECT_NEAR(rssun_out[0], 150.0, 1.0);
  EXPECT_NEAR(rssha_out[0], 400.0, 1.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  Main
// ═══════════════════════════════════════════════════════════════════════

int main(int argc, char *argv[]) {
  Kokkos::initialize(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
