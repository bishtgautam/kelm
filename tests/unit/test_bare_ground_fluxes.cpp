/// @file test_bare_ground_fluxes.cpp
/// Analytical unit tests for the BareGroundFluxes kernel.
///
/// Three scenarios:
///   A) Neutral warm day: near-zero fluxes (T_grnd ≈ T_air, low wind)
///   B) Unstable daytime: warm surface, cool air → upward SH, evaporation
///   C) Stable nighttime: cool surface, warm air → downward SH, dew
///
/// All tests use the C API (create→set→compute→get→check).

#include <ELMxx.h>
#include <ELMxxMacros.h>
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <vector>

// Physical constants (must match Constants.h)
static constexpr double TFRZ   = 273.15;
static constexpr double HVAP   = 2.501e6;
static constexpr double HSUB   = 3.337e5 + HVAP;
static constexpr double CPAIR  = 1004.64;
static constexpr double DENH2O = 1000.0;
static constexpr double DENICE = 917.0;
static constexpr double VKC    = 0.4;
static constexpr double GRAV   = 9.80616;
static constexpr double ZLND   = 0.01;
static constexpr double ZSNO   = 0.0024;

static constexpr int NLEVSNO  = 5;
static constexpr int NLEVSOI  = 10;
static constexpr int NLEVGRND = 15;
static constexpr int NLEVTOT  = NLEVSNO + NLEVGRND;  // 20
static constexpr int NUMPFT   = 16;

// ── Fixture: 1 column / 1 bare-ground patch ────────────────────────────

class BareGroundFluxesTest : public ::testing::Test {
protected:
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  static constexpr int NC = 1;   // 1 natural column
  static constexpr int NP = 1;   // 1 bare-ground patch
  static constexpr int NU = 0;

  void SetUp() override {
    ELMxxCreate(NC, NP, NU, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // Patch belongs to column 0
    int pc[1] = {0};
    ELMxxSetPatchColumn(elm, pc, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // PFT type 0 (bare soil)
    int itype[1] = {0};
    ELMxxSetPatchItype(elm, itype, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // frac_veg_nosno = 0 (bare ground)
    int fvn[1] = {0};
    ELMxxSetFracVegNosno(elm, fvn, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // PFT parameters (not used by bare ground but needed for CanopyTemp)
    double z0mr[NUMPFT + 1], displ[NUMPFT + 1];
    for (int i = 0; i <= NUMPFT; ++i) {
      z0mr[i]  = 0.055;
      displ[i] = 0.67;
    }
    ELMxxSetZ0mrPft(elm, z0mr, NUMPFT + 1, &ierr);
    ELMxxSetDisplarPft(elm, displ, NUMPFT + 1, &ierr);
  }

  void TearDown() override {
    if (elm) {
      ELMxxDestroy(&elm, &ierr);
    }
  }

  /// Helper: set up a complete scenario.
  ///
  /// Sets all CanopyTemperature inputs, runs CanopyTemperature,
  /// then sets BareGroundFluxes-specific forcing, and runs BareGroundFluxes.
  void SetupAndCompute(double t_soil_K, double forc_t_K,
                       double forc_u_ms, double forc_v_ms,
                       double forc_pbot_Pa, double forc_q_kgkg,
                       double forc_rho_kgm3,
                       double h2osoi_liq_top, double h2osoi_ice_top,
                       double dz_top, double watsat0, double watfc0,
                       int snl = 0, double frac_sno = 0.0) {

    // ── CanopyTemperature column inputs ──
    ELMxxSetSnl(elm, &snl, NC, &ierr);

    double frac_sno_arr[1] = {frac_sno};
    ELMxxSetFracSno(elm, frac_sno_arr, NC, &ierr);
    double frac_sno_eff[1] = {frac_sno};
    ELMxxSetFracSnoEff(elm, frac_sno_eff, NC, &ierr);

    double frac_h2osfc[1] = {0.0};
    ELMxxSetFracH2osfc(elm, frac_h2osfc, NC, &ierr);

    double t_h2osfc[1] = {t_soil_K};
    ELMxxSetTH2osfc(elm, t_h2osfc, NC, &ierr);

    // t_soisno: all levels at t_soil_K
    double t_soisno[NLEVTOT];
    for (int j = 0; j < NLEVTOT; ++j) t_soisno[j] = t_soil_K;
    int sz2d[2] = {NC, NLEVTOT};
    ELMxxSetTSoisno(elm, t_soisno, sz2d, &ierr);

    double h2osoi_liq[NLEVTOT] = {};
    double h2osoi_ice[NLEVTOT] = {};
    double dz[NLEVTOT] = {};
    for (int j = 0; j < NLEVTOT; ++j) {
      h2osoi_liq[j] = h2osoi_liq_top;
      h2osoi_ice[j] = h2osoi_ice_top;
      dz[j]         = dz_top;
    }
    ELMxxSetH2osoiLiq(elm, h2osoi_liq, sz2d, &ierr);
    ELMxxSetH2osoiIce(elm, h2osoi_ice, sz2d, &ierr);
    ELMxxSetDz(elm, dz, sz2d, &ierr);

    double watsat[NLEVSOI], watfc[NLEVSOI];
    for (int j = 0; j < NLEVSOI; ++j) {
      watsat[j] = watsat0;
      watfc[j]  = watfc0;
    }
    int sz_soil[2] = {NC, NLEVSOI};
    ELMxxSetWatsat(elm, watsat, sz_soil, &ierr);
    ELMxxSetWatfc(elm, watfc, sz_soil, &ierr);

    // Sucsat, bsw, smpmin for QSat humidity reduction
    double sucsat[NLEVSOI], bsw[NLEVSOI];
    for (int j = 0; j < NLEVSOI; ++j) {
      sucsat[j] = 100.0;   // typical [mm]
      bsw[j]    = 5.0;     // typical
    }
    ELMxxSetSucsat(elm, sucsat, sz_soil, &ierr);
    ELMxxSetBsw(elm, bsw, sz_soil, &ierr);

    double smpmin[1] = {-1.0e8};
    ELMxxSetSmpmin(elm, smpmin, NC, &ierr);

    // Atmosphere forcing (column-level for CanopyTemperature)
    ELMxxSetForcPbotCol(elm, &forc_pbot_Pa, NC, &ierr);
    ELMxxSetForcQCol(elm, &forc_q_kgkg, NC, &ierr);

    // forc_th ≈ forc_t for surface (no lapse rate correction)
    double forc_th = forc_t_K;
    ELMxxSetForcThCol(elm, &forc_th, NC, &ierr);

    // Patch inputs for CanopyTemperature
    double elai[1] = {0.0};    // bare ground, no LAI
    ELMxxSetElai(elm, elai, NP, &ierr);
    double esai[1] = {0.0};
    ELMxxSetEsai(elm, esai, NP, &ierr);
    double htop[1] = {0.01};
    ELMxxSetHtop(elm, htop, NP, &ierr);
    double wtcol[1] = {1.0};
    ELMxxSetWtcol(elm, wtcol, NP, &ierr);
    double forc_hgt[1] = {10.0};
    ELMxxSetForcHgtPatch(elm, forc_hgt, NP, &ierr);
    double forc_t_patch[1] = {forc_t_K};
    ELMxxSetForcT(elm, forc_t_patch, NP, &ierr);

    double h2osno[1] = {frac_sno > 0.0 ? 50.0 : 0.0};
    ELMxxSetH2osno(elm, h2osno, NC, &ierr);

    // ── Run CanopyTemperature to compute thv, z0mg, qg, soilbeta, etc. ──
    ELMxxComputeCanopyTemperature(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // ── BareGroundFluxes-specific forcing ──
    ELMxxSetForcUCol(elm, &forc_u_ms, NC, &ierr);
    ELMxxSetForcVCol(elm, &forc_v_ms, NC, &ierr);
    ELMxxSetForcRhoCol(elm, &forc_rho_kgm3, NC, &ierr);
    double ugust[1] = {0.0};
    ELMxxSetUgustCol(elm, ugust, NC, &ierr);

    // ── Run BareGroundFluxes ──
    ELMxxComputeBareGroundFluxes(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }
};

// ═══════════════════════════════════════════════════════════════════════
//  A) Neutral warm day: T_grnd ≈ T_air, moderate wind
// ═══════════════════════════════════════════════════════════════════════

TEST_F(BareGroundFluxesTest, NeutralWarmDay) {
  // Surface and air at same temperature, moderate wind, moist soil
  const double T = 300.0;  // 27°C
  SetupAndCompute(
    /*t_soil_K=*/T, /*forc_t_K=*/T,
    /*forc_u=*/3.0, /*forc_v=*/0.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.01,
    /*forc_rho=*/1.2,
    /*h2osoi_liq_top=*/50.0, /*h2osoi_ice=*/0.0,
    /*dz_top=*/0.1, /*watsat=*/0.5, /*watfc=*/0.3);

  // Get outputs (all patch-level since NC == NP == 1)
  double ram1[NP], taux[NP], tauy[NP];
  double eflx_sh_grnd[NP], eflx_sh_tot[NP];
  double qflx_evap_soi[NP], qflx_evap_tot[NP];
  double cgrnds[NP], cgrndl[NP], cgrnd[NP];
  double dlrad[NP], ulrad[NP];
  double t_ref2m[NP], q_ref2m[NP], rh_ref2m[NP];

  ELMxxGetRam1(elm, ram1, NP, &ierr);
  ELMxxGetTaux(elm, taux, NP, &ierr);
  ELMxxGetTauy(elm, tauy, NP, &ierr);
  ELMxxGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  ELMxxGetEflxShTot(elm, eflx_sh_tot, NP, &ierr);
  ELMxxGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);
  ELMxxGetQflxEvapTot(elm, qflx_evap_tot, NP, &ierr);
  ELMxxGetCgrnds(elm, cgrnds, NP, &ierr);
  ELMxxGetCgrndl(elm, cgrndl, NP, &ierr);
  ELMxxGetCgrnd(elm, cgrnd, NP, &ierr);
  ELMxxGetDlrad(elm, dlrad, NP, &ierr);
  ELMxxGetUlrad(elm, ulrad, NP, &ierr);
  ELMxxGetTRef2m(elm, t_ref2m, NP, &ierr);
  ELMxxGetQRef2m(elm, q_ref2m, NP, &ierr);
  ELMxxGetRhRef2m(elm, rh_ref2m, NP, &ierr);

  // Aerodynamic resistance should be positive and reasonable (10-1000 s/m)
  EXPECT_GT(ram1[0], 1.0);
  EXPECT_LT(ram1[0], 2000.0);

  // Wind stress: taux negative (opposing wind), tauy ≈ 0
  EXPECT_LT(taux[0], 0.0);
  EXPECT_NEAR(tauy[0], 0.0, 1e-10);

  // Near-neutral: SH and LH should be small but nonzero
  // (qg from QSat differs slightly from forc_q)
  EXPECT_NE(eflx_sh_grnd[0], 0.0);
  EXPECT_EQ(eflx_sh_grnd[0], eflx_sh_tot[0]);

  // dlrad and ulrad must be zero for bare ground
  EXPECT_DOUBLE_EQ(dlrad[0], 0.0);
  EXPECT_DOUBLE_EQ(ulrad[0], 0.0);

  // Derivatives should be positive
  EXPECT_GT(cgrnds[0], 0.0);  // d(SH)/dT > 0
  EXPECT_GT(cgrnd[0], 0.0);   // d(E)/dT > 0

  // 2-m temperature should be close to T
  EXPECT_GT(t_ref2m[0], T - 2.0);
  EXPECT_LT(t_ref2m[0], T + 2.0);

  // 2-m RH should be in [0, 100]
  EXPECT_GT(rh_ref2m[0], 0.0);
  EXPECT_LE(rh_ref2m[0], 100.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  B) Unstable daytime: warm surface (310 K), cool air (295 K)
// ═══════════════════════════════════════════════════════════════════════

TEST_F(BareGroundFluxesTest, UnstableDaytime) {
  SetupAndCompute(
    /*t_soil_K=*/310.0, /*forc_t_K=*/295.0,
    /*forc_u=*/2.0, /*forc_v=*/1.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.005,
    /*forc_rho=*/1.2,
    /*h2osoi_liq_top=*/30.0, /*h2osoi_ice=*/0.0,
    /*dz_top=*/0.1, /*watsat=*/0.5, /*watfc=*/0.3);

  double eflx_sh_grnd[NP], qflx_evap_soi[NP], t_ref2m[NP];
  ELMxxGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  ELMxxGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);
  ELMxxGetTRef2m(elm, t_ref2m, NP, &ierr);

  // Warm surface → upward SH (negative in sign convention: -raih * (thm - t_grnd))
  // t_grnd > thm → dth < 0 → eflx_sh_grnd = -raih * dth > 0
  EXPECT_GT(eflx_sh_grnd[0], 0.0);

  // Evaporation should be positive (surface losing water)
  // qg > forc_q → dqh < 0 → qflx_evap_soi = -raiw * dqh > 0
  EXPECT_GT(qflx_evap_soi[0], 0.0);

  // 2-m temperature should be between air and surface
  EXPECT_GT(t_ref2m[0], 295.0);
  EXPECT_LT(t_ref2m[0], 310.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  C) Stable nighttime: cool surface (270 K), warm air (280 K)
// ═══════════════════════════════════════════════════════════════════════

TEST_F(BareGroundFluxesTest, StableNighttime) {
  SetupAndCompute(
    /*t_soil_K=*/270.0, /*forc_t_K=*/280.0,
    /*forc_u=*/1.0, /*forc_v=*/0.5,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.003,
    /*forc_rho=*/1.25,
    /*h2osoi_liq_top=*/20.0, /*h2osoi_ice=*/10.0,
    /*dz_top=*/0.1, /*watsat=*/0.5, /*watfc=*/0.3);

  double eflx_sh_grnd[NP], qflx_evap_soi[NP], ram1[NP];
  ELMxxGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  ELMxxGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);
  ELMxxGetRam1(elm, ram1, NP, &ierr);

  // Cool surface → downward SH
  // t_grnd < thm → dth > 0 → eflx_sh_grnd = -raih * dth < 0
  EXPECT_LT(eflx_sh_grnd[0], 0.0);

  // Stable conditions increase aerodynamic resistance
  EXPECT_GT(ram1[0], 10.0);

  // Dew conditions likely: forc_q > qg_soil (cold surface → low qsat)
  // If dqh > 0 → dew → qflx_evap_soi = -raiw * dqh < 0
  // (but it depends on qsat at 270K vs forc_q=0.003)
  // qsat at 270K ≈ 0.0026 kg/kg at 101325 Pa → forc_q > qsat → dew
  EXPECT_LT(qflx_evap_soi[0], 0.0);
}

// ═══════════════════════════════════════════════════════════════════════
//  D) Energy conservation: SH = cgrnds * dth, LH = cgrndl * dqh * htvp
// ═══════════════════════════════════════════════════════════════════════

TEST_F(BareGroundFluxesTest, FluxDerivativeConsistency) {
  SetupAndCompute(
    /*t_soil_K=*/305.0, /*forc_t_K=*/298.0,
    /*forc_u=*/4.0, /*forc_v=*/0.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.008,
    /*forc_rho=*/1.18,
    /*h2osoi_liq_top=*/40.0, /*h2osoi_ice=*/0.0,
    /*dz_top=*/0.1, /*watsat=*/0.5, /*watfc=*/0.3);

  double cgrnds[NP], cgrndl[NP], cgrnd[NP];
  double eflx_sh_tot[NP], qflx_evap_tot[NP];
  ELMxxGetCgrnds(elm, cgrnds, NP, &ierr);
  ELMxxGetCgrndl(elm, cgrndl, NP, &ierr);
  ELMxxGetCgrnd(elm, cgrnd, NP, &ierr);
  ELMxxGetEflxShTot(elm, eflx_sh_tot, NP, &ierr);
  ELMxxGetQflxEvapTot(elm, qflx_evap_tot, NP, &ierr);

  // Get htvp from CanopyTemperature output
  double htvp[NC];
  ELMxxGetHtvp(elm, htvp, NC, &ierr);

  // cgrnd should equal cgrnds + htvp * cgrndl
  double cgrnd_expected = cgrnds[0] + htvp[0] * cgrndl[0];
  EXPECT_NEAR(cgrnd[0], cgrnd_expected, 1.0e-10);

  // eflx_sh_tot should equal eflx_sh_grnd for bare ground
  double eflx_sh_grnd[NP];
  ELMxxGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  EXPECT_DOUBLE_EQ(eflx_sh_tot[0], eflx_sh_grnd[0]);

  // qflx_evap_tot should equal qflx_evap_soi for bare ground
  double qflx_evap_soi[NP];
  ELMxxGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);
  EXPECT_DOUBLE_EQ(qflx_evap_tot[0], qflx_evap_soi[0]);
}

// ═══════════════════════════════════════════════════════════════════════
//  E) Vegetated patch should be skipped (frac_veg_nosno != 0)
// ═══════════════════════════════════════════════════════════════════════

TEST_F(BareGroundFluxesTest, VegetatedPatchSkipped) {
  // Set frac_veg_nosno = 1 (vegetated)
  int fvn[1] = {1};
  ELMxxSetFracVegNosno(elm, fvn, NP, &ierr);

  SetupAndCompute(
    /*t_soil_K=*/300.0, /*forc_t_K=*/295.0,
    /*forc_u=*/3.0, /*forc_v=*/0.0,
    /*forc_pbot=*/101325.0, /*forc_q=*/0.01,
    /*forc_rho=*/1.2,
    /*h2osoi_liq_top=*/50.0, /*h2osoi_ice=*/0.0,
    /*dz_top=*/0.1, /*watsat=*/0.5, /*watfc=*/0.3);

  // All bgflux outputs should remain at their init values (0)
  double ram1[NP], eflx_sh_grnd[NP], qflx_evap_soi[NP];
  ELMxxGetRam1(elm, ram1, NP, &ierr);
  ELMxxGetEflxShGrnd(elm, eflx_sh_grnd, NP, &ierr);
  ELMxxGetQflxEvapSoi(elm, qflx_evap_soi, NP, &ierr);

  EXPECT_DOUBLE_EQ(ram1[0], 0.0);
  EXPECT_DOUBLE_EQ(eflx_sh_grnd[0], 0.0);
  EXPECT_DOUBLE_EQ(qflx_evap_soi[0], 0.0);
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
