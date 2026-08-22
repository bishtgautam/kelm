/// @file test_canopy_temperature.cpp
/// Analytical unit tests for the CanopyTemperature kernels.
///
/// Three scenarios:
///   A) Warm soil, no snow: emg=0.96, z0mg=ZLND, soilbeta=1, htvp=HVAP
///   B) Snow covered: emg blend, z0mg=ZSNO, soilbeta < 1, htvp=HSUB
///   C) Forcing heights: bare vs vegetated patch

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
static constexpr double DENH2O = 1000.0;
static constexpr double DENICE = 917.0;
static constexpr double ZLND   = 0.01;
static constexpr double ZSNO   = 0.0024;

static constexpr int NLEVSNO  = 5;
static constexpr int NLEVSOI  = 10;
static constexpr int NLEVGRND = 15;
static constexpr int NLEVTOT  = NLEVSNO + NLEVGRND;  // 20
static constexpr int NUMPFT   = 16;

// ── Fixture: 1 column / 2 patches ──────────────────────────────────────

class CanopyTemperatureTest : public ::testing::Test {
protected:
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr;
  static constexpr int NC = 1;   // 1 natural column
  static constexpr int NP = 2;   // 2 patches (bare + veg)
  static constexpr int NU = 0;

  void SetUp() override {
    ELMxxCreate(NC, NP, NU, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // Both patches belong to column 0
    int pc[2] = {0, 0};
    ELMxxSetPatchColumn(elm, pc, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // PFT type 1 for both patches (broadleaf evergreen tropical tree)
    int itype[2] = {1, 1};
    ELMxxSetPatchItype(elm, itype, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // PFT parameters: z0mr_pft and displar_pft (17 values, index 0..16)
    double z0mr[NUMPFT + 1], displ[NUMPFT + 1];
    for (int i = 0; i <= NUMPFT; ++i) {
      z0mr[i]  = 0.055;   // typical value
      displ[i] = 0.67;    // typical value
    }
    ELMxxSetZ0mrPft(elm, z0mr, NUMPFT + 1, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetDisplarPft(elm, displ, NUMPFT + 1, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void TearDown() override {
    if (elm) {
      ELMxxDestroy(&elm, &ierr);
    }
  }

  // Helper: set all column-level inputs for a given scenario.
  void SetColumnInputs(int snl, double frac_sno, double frac_sno_eff,
                       double frac_h2osfc, double t_soil1_K,
                       double t_snow_K, double t_h2osfc_K,
                       double h2osoi_liq_top, double h2osoi_ice_top,
                       double dz_top, double watsat0, double watfc0,
                       double sucsat0, double bsw0, double smpmin,
                       double forc_pbot, double forc_q, double forc_th) {

    // snl
    ELMxxSetSnl(elm, &snl, NC, &ierr);

    // frac_sno, frac_sno_eff, frac_h2osfc
    ELMxxSetFracSno(elm, &frac_sno, NC, &ierr);
    ELMxxSetFracSnoEff(elm, &frac_sno_eff, NC, &ierr);
    ELMxxSetFracH2osfc(elm, &frac_h2osfc, NC, &ierr);

    // t_h2osfc
    ELMxxSetTH2osfc(elm, &t_h2osfc_K, NC, &ierr);

    // t_soisno: 2D (1 column, 20 levels)
    double t_soisno[NLEVTOT];
    for (int j = 0; j < NLEVTOT; ++j) t_soisno[j] = t_soil1_K;
    // If snow present, set snow layers
    if (snl < 0) {
      // t_soisno/h2osoi_* here are the NLEVTOT views in ELM's ordering, so the
      // top snow layer is NLEVSNO + snl. This test previously used -snl-1, the
      // H7 snow-slot convention, and so asserted the very indexing bug that
      // made the coupled run read an inactive slot for the snow surface.
      int top_snow = NLEVSNO + snl;
      t_soisno[top_snow] = t_snow_K;
    }
    int sz20[2] = {NC, NLEVTOT};
    ELMxxSetTSoisno(elm, t_soisno, sz20, &ierr);

    // h2osoi_liq, h2osoi_ice, dz: 2D (1 column, 20 levels)
    double h2oliq[NLEVTOT], h2oice[NLEVTOT], dz_arr[NLEVTOT];
    for (int j = 0; j < NLEVTOT; ++j) {
      h2oliq[j] = 0.0;
      h2oice[j] = 0.0;
      dz_arr[j] = 0.1;
    }
    h2oliq[NLEVSNO] = h2osoi_liq_top;
    h2oice[NLEVSNO] = h2osoi_ice_top;
    dz_arr[NLEVSNO] = dz_top;
    // If snow present, give the top snow layer some ice
    if (snl < 0) {
      // t_soisno/h2osoi_* here are the NLEVTOT views in ELM's ordering, so the
      // top snow layer is NLEVSNO + snl. This test previously used -snl-1, the
      // H7 snow-slot convention, and so asserted the very indexing bug that
      // made the coupled run read an inactive slot for the snow surface.
      int top_snow = NLEVSNO + snl;
      h2oice[top_snow] = 10.0;  // some snow ice
    }
    ELMxxSetH2osoiLiq(elm, h2oliq, sz20, &ierr);
    ELMxxSetH2osoiIce(elm, h2oice, sz20, &ierr);
    ELMxxSetDz(elm, dz_arr, sz20, &ierr);

    // Soil property arrays: 2D (1 column, 10 levels)
    // Soil property views are (C, NLEVGRND) -- see ELMxx.h. Sizing these
    // NLEVSOI made every setter return ELMXX_ERR_SIZE_MISMATCH and silently
    // leave the views zeroed, which drove soilbeta to 1 via wx >= watfc==0.
    double watsat[NLEVGRND], watfc[NLEVGRND], sucsat[NLEVGRND], bsw[NLEVGRND];
    for (int j = 0; j < NLEVGRND; ++j) {
      watsat[j] = watsat0;
      watfc[j]  = watfc0;
      sucsat[j] = sucsat0;
      bsw[j]    = bsw0;
    }
    int sz10[2] = {NC, NLEVGRND};
    ELMxxSetWatsat(elm, watsat, sz10, &ierr);
    ELMxxSetWatfc(elm, watfc, sz10, &ierr);
    ELMxxSetSucsat(elm, sucsat, sz10, &ierr);
    ELMxxSetBsw(elm, bsw, sz10, &ierr);

    // smpmin
    ELMxxSetSmpmin(elm, &smpmin, NC, &ierr);

    // Atmospheric forcing (pre-scattered to column)
    ELMxxSetForcPbotCol(elm, &forc_pbot, NC, &ierr);
    ELMxxSetForcQCol(elm, &forc_q, NC, &ierr);
    ELMxxSetForcThCol(elm, &forc_th, NC, &ierr);
  }

  // Helper: set all patch-level inputs (NP patches).
  void SetPatchInputs(const double forc_hgt[],
                      const double htop[],
                      const double elai[],
                      const double esai[],
                      const int frac_veg_nosno[],
                      const double forc_t[]) {
    ELMxxSetForcHgtPatch(elm, forc_hgt, NP, &ierr);
    ELMxxSetHtop(elm, htop, NP, &ierr);
    ELMxxSetElai(elm, elai, NP, &ierr);
    ELMxxSetEsai(elm, esai, NP, &ierr);
    ELMxxSetFracVegNosno(elm, frac_veg_nosno, NP, &ierr);
    ELMxxSetForcT(elm, forc_t, NP, &ierr);
  }
};

// ── Scenario A: Warm Soil, No Snow ─────────────────────────────────────
// snl=0, frac_sno=0, t_soil=300K, wx > watfc → soilbeta=1, emg=0.96,
// z0mg=ZLND, htvp=HVAP

TEST_F(CanopyTemperatureTest, WarmSoilNoSnow) {
  // Column inputs: fully saturated soil, no snow, no surface water
  const double watsat0 = 0.40;
  const double watfc0  = 0.25;
  const double dz_top  = 0.02;
  // H2O content: wx = (liq/DENH2O + ice/DENICE) / dz
  // Want wx > watfc0 = 0.25 → set liq such that wx = 0.30
  const double h2osoi_liq_top = 0.30 * DENH2O * dz_top;  // wx = 0.30
  const double h2osoi_ice_top = 0.0;
  const double t_soil1 = 300.0;  // 26.85°C — warm, above freezing
  const double forc_pbot = 101325.0;
  const double forc_q    = 0.008;
  const double forc_th   = 300.0;

  SetColumnInputs(/*snl=*/0, /*frac_sno=*/0.0, /*frac_sno_eff=*/0.0,
                  /*frac_h2osfc=*/0.0, t_soil1, /*t_snow=*/t_soil1,
                  /*t_h2osfc=*/t_soil1,
                  h2osoi_liq_top, h2osoi_ice_top, dz_top,
                  watsat0, watfc0,
                  /*sucsat=*/200.0, /*bsw=*/5.0, /*smpmin=*/-1.0e8,
                  forc_pbot, forc_q, forc_th);

  // Patch inputs
  double forc_hgt[2] = {30.0, 30.0};
  double htop[2]     = {0.5, 17.0};
  double elai[2]     = {0.0, 4.0};
  double esai[2]     = {0.0, 1.0};
  int    fvn[2]      = {0, 1};       // bare, vegetated
  double forc_t[2]   = {299.0, 299.0};
  SetPatchInputs(forc_hgt, htop, elai, esai, fvn, forc_t);

  ELMxxComputeCanopyTemperature(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // ── Verify column outputs ────────────────────────
  double soilbeta_out, emg_out, z0mg_out, htvp_out, t_grnd_out;
  double zii_out, thv_out;

  ELMxxGetSoilbeta(elm, &soilbeta_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(soilbeta_out, 1.0);   // wx > watfc → beta = 1

  ELMxxGetEmg(elm, &emg_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(emg_out, 0.96);        // no snow → emg = 0.96

  ELMxxGetZ0mg(elm, &z0mg_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(z0mg_out, ZLND);       // no snow → ZLND

  ELMxxGetHtvp(elm, &htvp_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(htvp_out, HVAP);       // liquid in soil → HVAP

  ELMxxGetTGrnd(elm, &t_grnd_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(t_grnd_out, 300.0);    // no snow, no h2osfc → t_soil1

  ELMxxGetZii(elm, &zii_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(zii_out, 1000.0);

  ELMxxGetThv(elm, &thv_out, NC, &ierr);
  EXPECT_NEAR(thv_out, forc_th * (1.0 + 0.61 * forc_q), 1.0e-12);

  // ── Verify patch outputs ─────────────────────────
  double emv_out[2], z0m_out[2], displa_out[2], thm_out[2];
  double hgt_u[2], hgt_t[2], hgt_q[2];
  double eflx_sh_tot_out[2];

  ELMxxGetEmv(elm, emv_out, NP, &ierr);
  // Patch 0: bare, elai=0, esai=0 → emv = 1 - exp(0) = 0
  EXPECT_DOUBLE_EQ(emv_out[0], 0.0);
  // Patch 1: elai=4, esai=1 → emv = 1 - exp(-5) ≈ 0.99326
  EXPECT_NEAR(emv_out[1], 1.0 - std::exp(-5.0), 1.0e-12);

  ELMxxGetZ0m(elm, z0m_out, NP, &ierr);
  // z0m = z0mr * htop   (z0mr=0.055)
  EXPECT_NEAR(z0m_out[0], 0.055 * 0.5,  1.0e-14);
  EXPECT_NEAR(z0m_out[1], 0.055 * 17.0, 1.0e-14);

  ELMxxGetDispla(elm, displa_out, NP, &ierr);
  EXPECT_NEAR(displa_out[0], 0.67 * 0.5,  1.0e-14);
  EXPECT_NEAR(displa_out[1], 0.67 * 17.0, 1.0e-14);

  // Forcing heights — bare: forc_hgt + z0mg + displa
  ELMxxGetForcHgtUPatch(elm, hgt_u, NP, &ierr);
  ELMxxGetForcHgtTPatch(elm, hgt_t, NP, &ierr);
  ELMxxGetForcHgtQPatch(elm, hgt_q, NP, &ierr);

  double expect_bare = 30.0 + ZLND + 0.67 * 0.5;
  EXPECT_NEAR(hgt_u[0], expect_bare, 1.0e-12);
  EXPECT_NEAR(hgt_t[0], expect_bare, 1.0e-12);
  EXPECT_NEAR(hgt_q[0], expect_bare, 1.0e-12);

  // Forcing heights — vegetated: forc_hgt + z0m + displa
  double expect_veg = 30.0 + 0.055 * 17.0 + 0.67 * 17.0;
  EXPECT_NEAR(hgt_u[1], expect_veg, 1.0e-12);
  EXPECT_NEAR(hgt_t[1], expect_veg, 1.0e-12);
  EXPECT_NEAR(hgt_q[1], expect_veg, 1.0e-12);

  // thm = forc_t + 0.0098 * forc_hgt_t_patch
  ELMxxGetThm(elm, thm_out, NP, &ierr);
  EXPECT_NEAR(thm_out[0], 299.0 + 0.0098 * expect_bare, 1.0e-12);
  EXPECT_NEAR(thm_out[1], 299.0 + 0.0098 * expect_veg, 1.0e-12);

  // Flux init: all should be zero
  ELMxxGetEflxShTot(elm, eflx_sh_tot_out, NP, &ierr);
  EXPECT_DOUBLE_EQ(eflx_sh_tot_out[0], 0.0);
  EXPECT_DOUBLE_EQ(eflx_sh_tot_out[1], 0.0);
}

// ── Scenario B: Snow Covered ───────────────────────────────────────────
// snl=-2, frac_sno=0.8, snow T=268K → emg blend, z0mg=ZSNO, htvp=HSUB

TEST_F(CanopyTemperatureTest, SnowCovered) {
  const double watsat0 = 0.40;
  const double watfc0  = 0.25;
  const double dz_top  = 0.02;
  // Set wx < watfc → soilbeta uses Lee-Pielke formula
  const double wx = 0.10;  // < watfc0=0.25
  const double h2osoi_liq_top = wx * DENH2O * dz_top;
  const double h2osoi_ice_top = 0.0;
  const double t_soil1 = 271.0;
  const double t_snow  = 268.0;    // top snow layer
  const double forc_pbot = 101325.0;
  const double forc_q    = 0.003;
  const double forc_th   = 270.0;

  SetColumnInputs(/*snl=*/-2, /*frac_sno=*/0.8, /*frac_sno_eff=*/0.8,
                  /*frac_h2osfc=*/0.0,
                  t_soil1, t_snow, /*t_h2osfc=*/t_soil1,
                  h2osoi_liq_top, h2osoi_ice_top, dz_top,
                  watsat0, watfc0,
                  /*sucsat=*/200.0, /*bsw=*/5.0, /*smpmin=*/-1.0e8,
                  forc_pbot, forc_q, forc_th);

  // Both patches same, just varying veg fraction
  double forc_hgt[2] = {30.0, 30.0};
  double htop[2]     = {0.5, 17.0};
  double elai[2]     = {0.0, 4.0};
  double esai[2]     = {0.0, 1.0};
  int    fvn[2]      = {0, 1};
  double forc_t[2]   = {269.0, 269.0};
  SetPatchInputs(forc_hgt, htop, elai, esai, fvn, forc_t);

  ELMxxComputeCanopyTemperature(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // ── Column checks ───────────────────────────
  double soilbeta_out;
  ELMxxGetSoilbeta(elm, &soilbeta_out, NC, &ierr);
  // wx < watfc → Lee-Pielke: (1-frac_sno-frac_h2osfc) * 0.25*(1 - cos(pi*fac))^2 + frac_sno + frac_h2osfc
  // fac = max(0.01, min(1, wx/watfc0)) = 0.10/0.25 = 0.4
  // cos_val = cos(pi * 0.4) = cos(0.4*pi) ≈ 0.30901699
  // Lee-Pielke: (1-0.8) * 0.25 * (1 - 0.30901699)^2 + 0.8
  //           = 0.2 * 0.25 * (0.69098301)^2 + 0.8
  //           = 0.05 * 0.47745753 + 0.8 = 0.02387288 + 0.80 = 0.82387288
  double fac = 0.10 / 0.25;
  double cos_val = std::cos(M_PI * fac);
  double expected_beta = 0.2 * 0.25 * (1.0 - cos_val) * (1.0 - cos_val) + 0.8;
  EXPECT_NEAR(soilbeta_out, expected_beta, 1.0e-12);
  EXPECT_LT(soilbeta_out, 1.0);  // Less than 1 for dry soil

  double emg_out;
  ELMxxGetEmg(elm, &emg_out, NC, &ierr);
  // emg = (1 - 0.8)*0.96 + 0.8*0.97 = 0.192 + 0.776 = 0.968
  EXPECT_NEAR(emg_out, (1.0 - 0.8) * 0.96 + 0.8 * 0.97, 1.0e-14);

  double z0mg_out;
  ELMxxGetZ0mg(elm, &z0mg_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(z0mg_out, ZSNO);  // frac_sno > 0 → ZSNO

  double htvp_out;
  ELMxxGetHtvp(elm, &htvp_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(htvp_out, HSUB);  // top snow layer: liq=0, ice>0 → HSUB

  // t_grnd = frac_sno_eff*t_snow + (1-frac_sno_eff-frac_h2osfc)*t_soil1 + frac_h2osfc*t_h2osfc
  // = 0.8*268 + 0.2*271 = 214.4 + 54.2 = 268.6
  double t_grnd_out;
  ELMxxGetTGrnd(elm, &t_grnd_out, NC, &ierr);
  EXPECT_NEAR(t_grnd_out, 0.8 * 268.0 + 0.2 * 271.0, 1.0e-12);
}

// ── Scenario C: QSat Smoke Test ────────────────────────────────────────
// Verify that qg, qg_snow, qg_soil, qg_h2osfc are physically reasonable.

TEST_F(CanopyTemperatureTest, QSatSmokeTest) {
  // Moderate conditions: T=290K, standard pressure
  const double watsat0 = 0.40;
  const double watfc0  = 0.25;
  const double dz_top  = 0.02;
  const double h2osoi_liq_top = 0.35 * DENH2O * dz_top;  // wx=0.35 > watfc
  const double h2osoi_ice_top = 0.0;
  const double t_soil1 = 290.0;
  const double forc_pbot = 101325.0;
  const double forc_q = 0.006;
  const double forc_th = 290.0;

  SetColumnInputs(/*snl=*/0, /*frac_sno=*/0.0, /*frac_sno_eff=*/0.0,
                  /*frac_h2osfc=*/0.0,
                  t_soil1, t_soil1, t_soil1,
                  h2osoi_liq_top, h2osoi_ice_top, dz_top,
                  watsat0, watfc0,
                  /*sucsat=*/200.0, /*bsw=*/5.0, /*smpmin=*/-1.0e8,
                  forc_pbot, forc_q, forc_th);

  double forc_hgt[2] = {30.0, 30.0};
  double htop[2]     = {1.0, 1.0};
  double elai[2]     = {2.0, 2.0};
  double esai[2]     = {0.5, 0.5};
  int    fvn[2]      = {1, 1};
  double forc_t[2]   = {289.0, 289.0};
  SetPatchInputs(forc_hgt, htop, elai, esai, fvn, forc_t);

  ELMxxComputeCanopyTemperature(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  double qg_out, qg_soil_out, qg_snow_out, qg_h2osfc_out, dqgdT_out;
  double soilalpha_out;
  ELMxxGetQg(elm, &qg_out, NC, &ierr);
  ELMxxGetQgSoil(elm, &qg_soil_out, NC, &ierr);
  ELMxxGetQgSnow(elm, &qg_snow_out, NC, &ierr);
  ELMxxGetQgH2osfc(elm, &qg_h2osfc_out, NC, &ierr);
  ELMxxGetDqgdT(elm, &dqgdT_out, NC, &ierr);
  ELMxxGetSoilalpha(elm, &soilalpha_out, NC, &ierr);

  // Physical bounds: qs should be in [0, 0.1] for earth-like conditions
  EXPECT_GT(qg_out, 0.0);
  EXPECT_LT(qg_out, 0.1);
  EXPECT_GT(qg_soil_out, 0.0);
  EXPECT_LT(qg_soil_out, 0.1);
  // qg_snow = qg_soil when snl >= 0
  EXPECT_DOUBLE_EQ(qg_snow_out, qg_soil_out);
  // No surface water and no snow → qg = qg_soil
  EXPECT_NEAR(qg_out, qg_soil_out, 1.0e-14);
  // dqgdT should be positive (saturation pressure increases with T)
  EXPECT_GT(dqgdT_out, 0.0);
  // soilalpha (qred) should be in (0, 1] since wx/watsat < 1
  EXPECT_GT(soilalpha_out, 0.0);
  EXPECT_LE(soilalpha_out, 1.0);

  // Check t_ssbef = t_soisno (verification of copy)
  double t_ssbef_out[NLEVTOT];
  int sz20[2] = {NC, NLEVTOT};
  ELMxxGetTSsbef(elm, t_ssbef_out, sz20, &ierr);
  EXPECT_EQ(ierr, ELMXX_SUCCESS);
  EXPECT_DOUBLE_EQ(t_ssbef_out[NLEVSNO], t_soil1);

  // Check t_h2osfc_bef = t_h2osfc
  double t_h2osfc_bef_out;
  ELMxxGetTH2osfcBef(elm, &t_h2osfc_bef_out, NC, &ierr);
  EXPECT_DOUBLE_EQ(t_h2osfc_bef_out, t_soil1);
}

// ── Main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  Kokkos::ScopeGuard kokkos(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
