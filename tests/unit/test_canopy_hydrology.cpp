/// @file test_canopy_hydrology.cpp
/// GoogleTest for the CanopyHydrology kernel sequence.
///
/// Tests the full set → compute → get lifecycle with hand-crafted inputs
/// whose expected outputs can be verified analytically (or semi-analytically).
///
/// Scenario A ("Rainy, vegetated"): 1 col / 1 patch, rain-only, no snow on
///   ground.  Verifies interception, throughfall, h2ocan, fwet/fdry.
///
/// Scenario B ("Snowy, new layer"): 1 col / 1 patch, heavy snowfall, no
///   existing snow.  Verifies h2osno, snow_depth, frac_sno, snl = -1.
///
/// Scenario C ("Bare ground"): 1 col / 1 patch, frac_veg_nosno = 0.
///   All precipitation passes straight through to ground.

#include "ELMxx.h"
#include <Kokkos_Core.hpp>
#include <cmath>
#include <gtest/gtest.h>

// Constants matching include/private/Constants.h
static constexpr double TFRZ = 273.15;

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

class CanopyHydrologyTest : public ::testing::Test {
protected:
  ELMxxType elm_ = nullptr;
  ELMxxErrorCode ierr_;

  void SetUp() override {
    // One natural column, one natural patch, zero urban
    ELMxxCreate(1, 1, 0, &elm_, &ierr_);
    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }

  void TearDown() override {
    ELMxxDestroy(&elm_, &ierr_);
  }

  /// Set the common column + patch topology (patch 0 → column 0, weight 1).
  void SetTopology() {
    int    patch_col = 0;
    double wtcol_val = 1.0;
    ELMxxSetPatchColumn(elm_, &patch_col, 1, &ierr_);
    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
    ELMxxSetWtcol(elm_, &wtcol_val, 1, &ierr_);
    ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  }
};

// ---------------------------------------------------------------------------
//  Scenario A: Rainy, vegetated — rain-only, no snow on ground
// ---------------------------------------------------------------------------

TEST_F(CanopyHydrologyTest, RainyVegetated) {
  SetTopology();

  const double dtime = 1800.0;  // 30-minute timestep [s]

  // ── Column-level inputs ──
  double h2osno_val     = 0.0;    // no existing snow
  double int_snow_val   = 0.0;
  double frac_sno_val   = 0.0;
  double frac_sno_eff_v = 0.0;
  double h2osfc_val     = 0.0;    // no surface water
  double micro_sigma_v  = 0.001;  // 1 mm microtopography [m]
  double n_melt_val     = 200.0;  // SCA shape parameter
  double t_grnd_val     = TFRZ + 10.0; // warm ground
  int    do_capsnow_val = 0;      // not ice-sheet
  double qflx_snowmelt  = 0.0;
  double forc_t_col_val = TFRZ + 15.0; // warm atmosphere [K]
  int    snl_val        = 0;      // no snow layers
  double snow_depth_val = 0.0;

  ELMxxSetH2osno(elm_, &h2osno_val, 1, &ierr_);        ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetIntSnow(elm_, &int_snow_val, 1, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSnoEff(elm_, &frac_sno_eff_v, 1, &ierr_);ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnowDepth(elm_, &snow_depth_val, 1, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSno(elm_, &frac_sno_val, 1, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_);              ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetH2osfc(elm_, &h2osfc_val, 1, &ierr_);        ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetMicroSigma(elm_, &micro_sigma_v, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetNMelt(elm_, &n_melt_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetTGrnd(elm_, &t_grnd_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetDoCapsnow(elm_, &do_capsnow_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetQflxSnowMelt(elm_, &qflx_snowmelt, 1, &ierr_);ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcTCol(elm_, &forc_t_col_val, 1, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Patch-level inputs ──
  double elai_val  = 2.0;   // effective LAI
  double esai_val  = 0.5;   // effective SAI
  double dewmx_val = 0.1;   // max dew [mm/m²]
  int    fvn_val   = 1;     // vegetated
  double h2ocan_init = 0.0; // start dry
  double forc_rain = 5.0e-3; // 5 mm/s rain (heavy)
  double forc_snow = 0.0;    // no snow
  double forc_t    = TFRZ + 15.0;
  int    pitype    = 1;      // PFT type (not used in kernel)

  ELMxxSetElai(elm_, &elai_val, 1, &ierr_);            ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetEsai(elm_, &esai_val, 1, &ierr_);            ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetDewmx(elm_, &dewmx_val, 1, &ierr_);          ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracVegNosno(elm_, &fvn_val, 1, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetH2ocan(elm_, &h2ocan_init, 1, &ierr_);       ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcRain(elm_, &forc_rain, 1, &ierr_);       ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcSnow(elm_, &forc_snow, 1, &ierr_);       ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcT(elm_, &forc_t, 1, &ierr_);             ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetPatchItype(elm_, &pitype, 1, &ierr_);        ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Compute ──
  ELMxxComputeCanopyHydrology(elm_, dtime, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Read outputs ──
  double h2ocan_out = -1.0, prec_intr_out = -1.0, prec_grnd_out = -1.0;
  double rain_grnd_p = -1.0, snow_grnd_p = -1.0, fwet_out = -1.0, fdry_out = -1.0;
  double h2osno_out = -1.0, snow_depth_out = -1.0, frac_sno_out = -1.0;
  double rain_grnd_col = -1.0, snow_grnd_col = -1.0;
  int    snl_out = -99;

  ELMxxGetH2ocan(elm_, &h2ocan_out, 1, &ierr_);
  ELMxxGetQflxPrecIntr(elm_, &prec_intr_out, 1, &ierr_);
  ELMxxGetQflxPrecGrnd(elm_, &prec_grnd_out, 1, &ierr_);
  ELMxxGetQflxRainGrndPatch(elm_, &rain_grnd_p, 1, &ierr_);
  ELMxxGetQflxSnowGrndPatch(elm_, &snow_grnd_p, 1, &ierr_);
  ELMxxGetFwet(elm_, &fwet_out, 1, &ierr_);
  ELMxxGetFdry(elm_, &fdry_out, 1, &ierr_);
  ELMxxGetH2osno(elm_, &h2osno_out, 1, &ierr_);
  ELMxxGetSnowDepth(elm_, &snow_depth_out, 1, &ierr_);
  ELMxxGetFracSno(elm_, &frac_sno_out, 1, &ierr_);
  ELMxxGetQflxRainGrnd(elm_, &rain_grnd_col, 1, &ierr_);
  ELMxxGetQflxSnowGrnd(elm_, &snow_grnd_col, 1, &ierr_);
  ELMxxGetSnl(elm_, &snl_out, 1, &ierr_);

  // ── Hand-calculated expected values ──
  //
  // elai + esai = 2.5
  // fpi = 0.25 * (1 - exp(-0.5 * 2.5)) = 0.25 * (1 - exp(-1.25))
  //     = 0.25 * (1 - 0.28650479686) = 0.25 * 0.71349520314 = 0.17837380079
  const double lai_sai = 2.0 + 0.5;
  const double fpi = 0.25 * (1.0 - std::exp(-0.5 * lai_sai));

  // total_precip = 5e-3 (rain only, no snow)
  // prec_intr = 5e-3 * fpi = 5e-3 * 0.17837380079 = 8.9187e-4
  const double total_precip = forc_rain;
  const double exp_prec_intr = total_precip * fpi;

  // h2ocan = max(0, 0 + 1800 * prec_intr) = 1800 * 8.9187e-4 = 1.60536 mm
  // h2ocanmx = dewmx * (elai + esai) = 0.1 * 2.5 = 0.25 mm
  // xrun = (1.60536 - 0.25) / 1800 = 7.5298e-4
  // xrun > 0 → candrip = 7.5298e-4, h2ocan = h2ocanmx = 0.25
  const double h2ocanmx = dewmx_val * lai_sai;
  const double h2ocan_raw = 0.0 + dtime * exp_prec_intr;
  const double xrun = (h2ocan_raw - h2ocanmx) / dtime;
  const double candrip = std::max(xrun, 0.0);
  const double exp_h2ocan = (xrun > 0.0) ? h2ocanmx : h2ocan_raw;

  // Rain-only: fracsnow=0, fracrain=1
  // through_rain = forc_rain * (1 - fpi) = 5e-3 * (1 - 0.17837380079)
  const double through_rain = forc_rain * (1.0 - fpi);
  // grnd_rain = through_rain + candrip * 1.0
  const double exp_rain_grnd = through_rain + candrip;
  // grnd_snow = 0
  // prec_grnd = grnd_rain + grnd_snow = grnd_rain

  // Since no snow: h2osno stays 0, snow_depth stays 0, frac_sno stays 0, snl stays 0

  // fwet: h2ocan>0, vegt=2.5, dewmxi=10.0
  //   arg = (10/2.5) * 0.25 = 1.0
  //   fwet = min(1.0^(2/3), 1) = 1.0
  //   fdry = (1 - 1) * elai/vegt = 0
  // NOTE: When fwet = 1.0, fdry = 0 (fully wet canopy prevents transpiration)

  // ── Assertions ──
  EXPECT_NEAR(h2ocan_out, exp_h2ocan, 1.0e-10)
    << "h2ocan should be capped at h2ocanmx";
  EXPECT_NEAR(prec_intr_out, exp_prec_intr, 1.0e-12)
    << "intercepted precipitation";
  EXPECT_NEAR(rain_grnd_p, exp_rain_grnd, 1.0e-12)
    << "rain onto ground (patch)";
  EXPECT_NEAR(snow_grnd_p, 0.0, 1.0e-15)
    << "snow onto ground should be zero (rain-only)";
  EXPECT_NEAR(prec_grnd_out, exp_rain_grnd, 1.0e-12)
    << "total ground precip = rain grnd";

  // Column-level ground fluxes (single patch, weight=1)
  EXPECT_NEAR(rain_grnd_col, exp_rain_grnd, 1.0e-12);
  EXPECT_NEAR(snow_grnd_col, 0.0, 1.0e-15);

  // Snow stays at zero
  EXPECT_DOUBLE_EQ(h2osno_out, 0.0);
  EXPECT_DOUBLE_EQ(snow_depth_out, 0.0);
  EXPECT_DOUBLE_EQ(frac_sno_out, 0.0);
  EXPECT_EQ(snl_out, 0);

  // Wet/dry fractions
  EXPECT_NEAR(fwet_out, 1.0, 1.0e-10)
    << "canopy fully wet when h2ocan = h2ocanmx";
  EXPECT_NEAR(fdry_out, 0.0, 1.0e-10)
    << "no dry fraction when fully wet";
}

// ---------------------------------------------------------------------------
//  Scenario B: Heavy snowfall, new snow layer creation
// ---------------------------------------------------------------------------

TEST_F(CanopyHydrologyTest, SnowyNewLayer) {
  SetTopology();

  const double dtime = 1800.0;

  // ── Column-level inputs ──
  double h2osno_val     = 0.0;    // no existing snow
  double int_snow_val   = 0.0;
  double frac_sno_val   = 0.0;
  double frac_sno_eff_v = 0.0;
  double h2osfc_val     = 0.0;
  double micro_sigma_v  = 0.001;
  double n_melt_val     = 200.0;
  double t_grnd_val     = TFRZ - 5.0; // cold ground
  int    do_capsnow_val = 0;
  double qflx_snowmelt  = 0.0;
  double forc_t_col_val = TFRZ - 5.0; // cold atmosphere
  int    snl_val        = 0;
  double snow_depth_val = 0.0;

  ELMxxSetH2osno(elm_, &h2osno_val, 1, &ierr_);        ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetIntSnow(elm_, &int_snow_val, 1, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSnoEff(elm_, &frac_sno_eff_v, 1, &ierr_);ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnowDepth(elm_, &snow_depth_val, 1, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetFracSno(elm_, &frac_sno_val, 1, &ierr_);     ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_);              ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetH2osfc(elm_, &h2osfc_val, 1, &ierr_);        ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetMicroSigma(elm_, &micro_sigma_v, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetNMelt(elm_, &n_melt_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetTGrnd(elm_, &t_grnd_val, 1, &ierr_);         ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetDoCapsnow(elm_, &do_capsnow_val, 1, &ierr_); ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetQflxSnowMelt(elm_, &qflx_snowmelt, 1, &ierr_);ASSERT_EQ(ierr_, ELMXX_SUCCESS);
  ELMxxSetForcTCol(elm_, &forc_t_col_val, 1, &ierr_);  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Patch-level inputs ──
  double elai_val  = 1.0;
  double esai_val  = 0.3;
  double dewmx_val = 0.1;
  int    fvn_val   = 1;
  double h2ocan_init = 0.0;
  double forc_rain = 0.0;         // no rain
  double forc_snow = 2.0e-3;      // 2 mm/s snowfall (heavy)
  double forc_t    = TFRZ - 5.0;
  int    pitype    = 1;

  ELMxxSetElai(elm_, &elai_val, 1, &ierr_);
  ELMxxSetEsai(elm_, &esai_val, 1, &ierr_);
  ELMxxSetDewmx(elm_, &dewmx_val, 1, &ierr_);
  ELMxxSetFracVegNosno(elm_, &fvn_val, 1, &ierr_);
  ELMxxSetH2ocan(elm_, &h2ocan_init, 1, &ierr_);
  ELMxxSetForcRain(elm_, &forc_rain, 1, &ierr_);
  ELMxxSetForcSnow(elm_, &forc_snow, 1, &ierr_);
  ELMxxSetForcT(elm_, &forc_t, 1, &ierr_);
  ELMxxSetPatchItype(elm_, &pitype, 1, &ierr_);

  // ── Compute ──
  ELMxxComputeCanopyHydrology(elm_, dtime, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Read outputs ──
  double h2osno_out = -1.0, snow_depth_out = -1.0, frac_sno_out = -1.0;
  double frac_sno_eff_out = -1.0;
  int    snl_out = 0;
  double snow_grnd_col = -1.0;
  double h2ocan_out = -1.0;

  ELMxxGetH2osno(elm_, &h2osno_out, 1, &ierr_);
  ELMxxGetSnowDepth(elm_, &snow_depth_out, 1, &ierr_);
  ELMxxGetFracSno(elm_, &frac_sno_out, 1, &ierr_);
  ELMxxGetFracSnoEff(elm_, &frac_sno_eff_out, 1, &ierr_);
  ELMxxGetSnl(elm_, &snl_out, 1, &ierr_);
  ELMxxGetQflxSnowGrnd(elm_, &snow_grnd_col, 1, &ierr_);
  ELMxxGetH2ocan(elm_, &h2ocan_out, 1, &ierr_);

  // ── Hand-calculated expected values ──
  //
  // Patch interception: snow-only, fvn=1
  //   fpi = 0.25*(1 - exp(-0.5*1.3)) = 0.25*(1 - exp(-0.65))
  //       = 0.25*(1 - 0.52205) = 0.25*0.47795 = 0.11949
  //   through_snow = 2e-3 * (1 - 0.11949) = 2e-3 * 0.88051
  //   prec_intr = 2e-3 * 0.11949 = 2.3898e-4
  //   h2ocan = 0 + 1800*2.3898e-4 = 0.4302 mm
  //   h2ocanmx = 0.1 * 1.3 = 0.13 mm
  //   xrun = (0.4302 - 0.13)/1800 > 0 → candrip, h2ocan = 0.13
  //   grnd_snow = through_snow + candrip * 1.0 (fracsnow=1)
  //   No capsnow → snow_onto_ground = grnd_snow
  //
  // p2c: 1 patch, weight=1 → col.qflx_snow_grnd = patch snow_onto_ground
  //
  // Column kernel: newsnow = col.qflx_snow_grnd * dtime
  //   bifall: forc_t = 268.15 = TFRZ - 5 > TFRZ-15 → tdiff = max(268.15-258.15,0) = 10
  //           bifall = 50 + 1.7 * 10^1.5 = 50 + 1.7*31.623 = 50 + 53.759 = 103.759
  //   frac_sno = tanh(0.1 * newsnow)
  //   h2osno = 0 + newsnow
  //   snow_depth = (newsnow/bifall) / frac_sno   (subgridflag=1)
  //   New layer: snl=0 and qflx_snow_grnd>0 and frac_sno*snow_depth>=0.01 → snl=-1

  // Compute newsnow step by step
  const double lai_sai = elai_val + esai_val;
  const double fpi_s = 0.25 * (1.0 - std::exp(-0.5 * lai_sai));
  const double through_snow_patch = forc_snow * (1.0 - fpi_s);
  const double prec_intr_s = forc_snow * fpi_s;
  const double h2ocan_raw = dtime * prec_intr_s;
  const double h2ocanmx = dewmx_val * lai_sai;
  const double xrun = (h2ocan_raw - h2ocanmx) / dtime;
  const double candrip = std::max(xrun, 0.0);
  const double snow_grnd_patch = through_snow_patch + candrip; // fracsnow=1.0
  // per-column = per-patch (single patch, wt=1)
  const double newsnow = snow_grnd_patch * dtime;

  // bifall
  const double tdiff_b = std::max(forc_t_col_val - TFRZ + 15.0, 0.0);
  const double bifall = 50.0 + 1.7 * std::pow(tdiff_b, 1.5);

  // 0.1f, not 0.1: ELM's accum_factor is a single-precision literal widened
  // to r8 (CanopyHydrologyImpl.h has the citation).
  const double exp_frac_sno = std::tanh(static_cast<double>(0.1f) * newsnow);
  const double z_avg = newsnow / bifall;
  const double exp_snow_depth = z_avg / exp_frac_sno;

  const double exp_h2osno = newsnow; // 0 + newsnow

  // ── Assertions ──
  EXPECT_GT(h2osno_out, 0.0) << "h2osno must be positive after snow";
  EXPECT_NEAR(h2osno_out, exp_h2osno, 1.0e-8)
    << "h2osno = newsnow for fresh snow";
  EXPECT_NEAR(frac_sno_out, exp_frac_sno, 1.0e-10)
    << "frac_sno = tanh(0.1 * newsnow) for fresh snow";
  EXPECT_NEAR(snow_depth_out, exp_snow_depth, 1.0e-8)
    << "snow_depth = z_avg / frac_sno for fresh snow";
  EXPECT_NEAR(frac_sno_eff_out, frac_sno_out, 1.0e-15)
    << "frac_sno_eff = frac_sno for soil/crop";

  // New snow layer created: frac_sno * snow_depth ought to be >> 0.01
  EXPECT_EQ(snl_out, -1) << "new snow layer expected (snl = -1)";

  // Column snow grnd should match patch value (single patch, weight=1)
  EXPECT_NEAR(snow_grnd_col, snow_grnd_patch, 1.0e-12);

  // Canopy water should equal h2ocanmx (capacity exceeded)
  EXPECT_NEAR(h2ocan_out, h2ocanmx, 1.0e-10);
}

// ---------------------------------------------------------------------------
//  Scenario C: Bare ground — all precip passes through
// ---------------------------------------------------------------------------

TEST_F(CanopyHydrologyTest, BareGround) {
  SetTopology();

  const double dtime = 1800.0;

  // ── Column-level inputs (warm, no snow) ──
  double zero = 0.0;
  double micro_sigma_v = 0.001;
  double n_melt_val = 200.0;
  double t_grnd_val = TFRZ + 20.0;
  int    do_capsnow_val = 0;
  double forc_t_col_v = TFRZ + 20.0;
  int    snl_val = 0;

  ELMxxSetH2osno(elm_, &zero, 1, &ierr_);
  ELMxxSetIntSnow(elm_, &zero, 1, &ierr_);
  ELMxxSetFracSnoEff(elm_, &zero, 1, &ierr_);
  ELMxxSetSnowDepth(elm_, &zero, 1, &ierr_);
  ELMxxSetFracSno(elm_, &zero, 1, &ierr_);
  ELMxxSetSnl(elm_, &snl_val, 1, &ierr_);
  ELMxxSetH2osfc(elm_, &zero, 1, &ierr_);
  ELMxxSetMicroSigma(elm_, &micro_sigma_v, 1, &ierr_);
  ELMxxSetNMelt(elm_, &n_melt_val, 1, &ierr_);
  ELMxxSetTGrnd(elm_, &t_grnd_val, 1, &ierr_);
  ELMxxSetDoCapsnow(elm_, &do_capsnow_val, 1, &ierr_);
  ELMxxSetQflxSnowMelt(elm_, &zero, 1, &ierr_);
  ELMxxSetForcTCol(elm_, &forc_t_col_v, 1, &ierr_);

  // ── Patch-level inputs: bare ground ──
  double elai_val = 0.0;   // no leaves
  double esai_val = 0.0;
  double dewmx_val = 0.1;
  int    fvn_val = 0;       // bare ground!
  double h2ocan_init = 0.0;
  double forc_rain = 3.0e-3; // 3 mm/s rain
  double forc_snow = 0.0;
  double forc_t_p  = TFRZ + 20.0;
  int    pitype = 0;

  ELMxxSetElai(elm_, &elai_val, 1, &ierr_);
  ELMxxSetEsai(elm_, &esai_val, 1, &ierr_);
  ELMxxSetDewmx(elm_, &dewmx_val, 1, &ierr_);
  ELMxxSetFracVegNosno(elm_, &fvn_val, 1, &ierr_);
  ELMxxSetH2ocan(elm_, &h2ocan_init, 1, &ierr_);
  ELMxxSetForcRain(elm_, &forc_rain, 1, &ierr_);
  ELMxxSetForcSnow(elm_, &forc_snow, 1, &ierr_);
  ELMxxSetForcT(elm_, &forc_t_p, 1, &ierr_);
  ELMxxSetPatchItype(elm_, &pitype, 1, &ierr_);

  // ── Compute ──
  ELMxxComputeCanopyHydrology(elm_, dtime, &ierr_);
  ASSERT_EQ(ierr_, ELMXX_SUCCESS);

  // ── Read outputs ──
  double h2ocan_out, prec_intr_out, prec_grnd_out;
  double rain_grnd_p, snow_grnd_p, fwet_out, fdry_out;
  ELMxxGetH2ocan(elm_, &h2ocan_out, 1, &ierr_);
  ELMxxGetQflxPrecIntr(elm_, &prec_intr_out, 1, &ierr_);
  ELMxxGetQflxPrecGrnd(elm_, &prec_grnd_out, 1, &ierr_);
  ELMxxGetQflxRainGrndPatch(elm_, &rain_grnd_p, 1, &ierr_);
  ELMxxGetQflxSnowGrndPatch(elm_, &snow_grnd_p, 1, &ierr_);
  ELMxxGetFwet(elm_, &fwet_out, 1, &ierr_);
  ELMxxGetFdry(elm_, &fdry_out, 1, &ierr_);

  // ── Bare ground: all rain reaches ground, no interception ──
  EXPECT_DOUBLE_EQ(h2ocan_out, 0.0);
  EXPECT_DOUBLE_EQ(prec_intr_out, 0.0);
  EXPECT_NEAR(rain_grnd_p, forc_rain, 1.0e-15);
  EXPECT_DOUBLE_EQ(snow_grnd_p, 0.0);
  EXPECT_NEAR(prec_grnd_out, forc_rain, 1.0e-15);
  EXPECT_DOUBLE_EQ(fwet_out, 0.0);
  EXPECT_DOUBLE_EQ(fdry_out, 0.0);
}

// ---------------------------------------------------------------------------
//  main — GoogleTest + Kokkos
// ---------------------------------------------------------------------------
int main(int argc, char **argv) {
  Kokkos::initialize(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  int ret = RUN_ALL_TESTS();
  Kokkos::finalize();
  return ret;
}
