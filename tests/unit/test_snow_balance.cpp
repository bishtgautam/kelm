/// @file test_snow_balance.cpp
/// Tests for errh2osno, the snow mass balance (BalanceCheckImpl.h), ported
/// from ELM BalanceCheckMod.F90:456-540.
///
/// The check exists to answer one question — does the snowpack conserve mass
/// — so the thing worth proving is that it answers NO when it should. A check
/// that is merely "small" is indistinguishable from a check wired to
/// identically-zero inputs, which is exactly how three of this project's
/// defects survived a green suite. So every source and sink term gets its own
/// negative control: perturb it alone, and errh2osno must move by exactly the
/// perturbation.
///
/// Values are non-round and mutually distinct so that a term dropped from one
/// side and added to the other cannot coincidentally cancel.

#include <biogeophys/BalanceCheckImpl.h>

#include <Kokkos_Core.hpp>
#include <cmath>
#include <string>
#include <gtest/gtest.h>
#include <vector>

namespace {

constexpr int NC = 2;
constexpr int NP = 2;
constexpr int NL = KELM::NLEVGRND;
constexpr double kDtime = 1800.0;

// A pack that is gaining mass: snowfall and dew in, a little sublimation and
// melt out. frac_sno_eff is deliberately not 1 so that a term wrongly left
// unweighted shows up.
constexpr double kFracSnoEff = 0.6250;
constexpr double kQSnowGrnd = 3.125e-4;
constexpr double kQSnowH2osfc = 0.375e-4;
constexpr double kQRainGrnd = 1.750e-4;
constexpr double kQDewSnow = 0.625e-5;
constexpr double kQDewGrnd = 0.125e-5;
constexpr double kQH2osfcToIce = 0.875e-5;
constexpr double kQSubSnow = 0.500e-5;
constexpr double kQEvapGrnd = 0.250e-5;
constexpr double kQSnowMelt = 1.375e-4;
constexpr double kQSlTopSoil = 0.750e-5;
constexpr double kQSnwcpIce = 2.250e-5;
constexpr double kQSnwcpLiq = 1.125e-5;
constexpr double kQPrecGrnd = kQSnowGrnd + kQRainGrnd;

constexpr double kH2osnoOld = 47.5;

/// The mass change that makes the free-running column conserve exactly.
constexpr double kSourcesConserving =
    (kQSnowGrnd - kQSnowH2osfc) +
    kFracSnoEff * (kQRainGrnd + kQDewSnow + kQDewGrnd) + kQH2osfcToIce;
constexpr double kSinksConserving =
    kFracSnoEff * (kQSubSnow + kQEvapGrnd) + kQSnowMelt + kQSlTopSoil;
constexpr double kH2osnoConserving =
    kH2osnoOld + (kSourcesConserving - kSinksConserving) * kDtime;

/// Everything allocated and seeded to a conserving column, so each test can
/// perturb exactly one term and re-run.
struct Fixture {
  KELM::BalanceCheckData d;
  KELM::Array1DReal h2ocan, h2ocan_col, h2osno, h2osno_old, h2osfc, wa, tps,
      begwb, wtcol, endwb, frac_sno_eff, qflx_prec_grnd, qflx_snow_grnd,
      qflx_rain_grnd, qflx_snow_h2osfc, qflx_h2osfc_to_ice, qflx_dew_snow,
      qflx_dew_grnd, qflx_sub_snow, qflx_evap_grnd, qflx_snow_melt,
      qflx_snwcp_ice, qflx_snwcp_liq, qflx_sl_top_soil, errh2osno, snow_sources,
      snow_sinks, errh2o, dwb, forc_rain, forc_snow, qflx_floodg, qflx_evap_tot,
      qflx_surf, qflx_h2osfc_surf, qflx_qrgwl, qflx_drain, qflx_drain_perched,
      qflx_lnd2ocn, forc_lwrad;
  KELM::Array2DReal liq, ice, forc_solad, forc_solai;
  KELM::Array1DReal fsa, fsr, sabv, sabg_chk, eflx_lwrad_out, eflx_lwrad_net,
      eflx_sh_tot, eflx_lh_tot, eflx_soil_grnd, errsol, errlon, errseb, netrad;
  KELM::Array1DI4 filter, ctype, npfts, pfti, col_active, col_topounit,
      col_gridcell, filterp, patch_active, patch_column, snl, do_capsnow;

  Fixture() {
    auto R = [](const std::string &n, int len) {
      return KELM::Array1DReal(n, len);
    };
    auto I = [](const std::string &n, int len) {
      return KELM::Array1DI4(n, len);
    };

    h2ocan = R("h2ocan", NP);
    wtcol = R("wtcol", NP);
    h2ocan_col = R("h2ocan_col", NC);
    h2osno = R("h2osno", NC);
    h2osno_old = R("h2osno_old", NC);
    h2osfc = R("h2osfc", NC);
    wa = R("wa", NC);
    tps = R("tps", NC);
    begwb = R("begwb", NC);
    endwb = R("endwb", NC);
    frac_sno_eff = R("frac_sno_eff", NC);
    qflx_prec_grnd = R("qflx_prec_grnd", NC);
    qflx_snow_grnd = R("qflx_snow_grnd", NC);
    qflx_rain_grnd = R("qflx_rain_grnd", NC);
    qflx_snow_h2osfc = R("qflx_snow_h2osfc", NC);
    qflx_h2osfc_to_ice = R("qflx_h2osfc_to_ice", NC);
    qflx_dew_snow = R("qflx_dew_snow", NC);
    qflx_dew_grnd = R("qflx_dew_grnd", NC);
    qflx_sub_snow = R("qflx_sub_snow", NC);
    qflx_evap_grnd = R("qflx_evap_grnd", NC);
    qflx_snow_melt = R("qflx_snow_melt", NC);
    qflx_snwcp_ice = R("qflx_snwcp_ice", NC);
    qflx_snwcp_liq = R("qflx_snwcp_liq", NC);
    qflx_sl_top_soil = R("qflx_sl_top_soil", NC);
    errh2osno = R("errh2osno", NC);
    snow_sources = R("snow_sources", NC);
    snow_sinks = R("snow_sinks", NC);
    errh2o = R("errh2o", NC);
    dwb = R("dwb", NC);
    forc_rain = R("forc_rain", NC);
    forc_snow = R("forc_snow", NC);
    qflx_floodg = R("qflx_floodg", NC);
    qflx_evap_tot = R("qflx_evap_tot", NC);
    qflx_surf = R("qflx_surf", NC);
    qflx_h2osfc_surf = R("qflx_h2osfc_surf", NC);
    qflx_qrgwl = R("qflx_qrgwl", NC);
    qflx_drain = R("qflx_drain", NC);
    qflx_drain_perched = R("qflx_drain_perched", NC);
    qflx_lnd2ocn = R("qflx_lnd2ocn", NC);
    forc_lwrad = R("forc_lwrad", NC);

    fsa = R("fsa", NP);
    fsr = R("fsr", NP);
    sabv = R("sabv", NP);
    sabg_chk = R("sabg_chk", NP);
    eflx_lwrad_out = R("eflx_lwrad_out", NP);
    eflx_lwrad_net = R("eflx_lwrad_net", NP);
    eflx_sh_tot = R("eflx_sh_tot", NP);
    eflx_lh_tot = R("eflx_lh_tot", NP);
    eflx_soil_grnd = R("eflx_soil_grnd", NP);
    errsol = R("errsol", NP);
    errlon = R("errlon", NP);
    errseb = R("errseb", NP);
    netrad = R("netrad", NP);

    liq = KELM::Array2DReal("liq", NC, NL);
    ice = KELM::Array2DReal("ice", NC, NL);
    forc_solad = KELM::Array2DReal("forc_solad", NP, 2);
    forc_solai = KELM::Array2DReal("forc_solai", NP, 2);

    filter = I("filter", NC);
    ctype = I("ctype", NC);
    npfts = I("npfts", NC);
    pfti = I("pfti", NC);
    col_active = I("col_active", NC);
    col_topounit = I("col_topounit", NC);
    col_gridcell = I("col_gridcell", NC);
    snl = I("snl", NC);
    do_capsnow = I("do_capsnow", NC);
    filterp = I("filterp", NP);
    patch_active = I("patch_active", NP);
    patch_column = I("patch_column", NP);

    FillI(filter, [](int c) { return c; });
    FillI(ctype, [](int) { return 1; });
    FillI(npfts, [](int) { return 1; });
    FillI(pfti, [](int c) { return c; });
    FillI(col_active, [](int) { return 1; });
    FillI(col_topounit, [](int) { return 0; });
    FillI(col_gridcell, [](int) { return 0; });
    FillI(snl, [](int) { return -3; });
    FillI(do_capsnow, [](int) { return 0; });
    FillI(filterp, [](int p) { return p; });
    FillI(patch_active, [](int) { return 1; });
    FillI(patch_column, [](int p) { return p; });

    Kokkos::deep_copy(wtcol, 1.0);
    Kokkos::deep_copy(h2osno, kH2osnoConserving);
    Kokkos::deep_copy(h2osno_old, kH2osnoOld);
    Kokkos::deep_copy(frac_sno_eff, kFracSnoEff);
    Kokkos::deep_copy(qflx_prec_grnd, kQPrecGrnd);
    Kokkos::deep_copy(qflx_snow_grnd, kQSnowGrnd);
    Kokkos::deep_copy(qflx_rain_grnd, kQRainGrnd);
    Kokkos::deep_copy(qflx_snow_h2osfc, kQSnowH2osfc);
    Kokkos::deep_copy(qflx_h2osfc_to_ice, kQH2osfcToIce);
    Kokkos::deep_copy(qflx_dew_snow, kQDewSnow);
    Kokkos::deep_copy(qflx_dew_grnd, kQDewGrnd);
    Kokkos::deep_copy(qflx_sub_snow, kQSubSnow);
    Kokkos::deep_copy(qflx_evap_grnd, kQEvapGrnd);
    Kokkos::deep_copy(qflx_snow_melt, kQSnowMelt);
    Kokkos::deep_copy(qflx_snwcp_ice, kQSnwcpIce);
    Kokkos::deep_copy(qflx_snwcp_liq, kQSnwcpLiq);
    Kokkos::deep_copy(qflx_sl_top_soil, kQSlTopSoil);

    d.numCols = NC;
    d.numFilterC = NC;
    d.numFilterP = NP;
    d.numTopounits = 1;
    d.numGridcells = 1;
    d.dtime = kDtime;

    d.filter_nolakec = filter;
    d.ctype = ctype;
    d.col_npfts = npfts;
    d.col_pfti = pfti;
    d.h2ocan = h2ocan;
    d.wtcol = wtcol;
    d.h2ocan_col = h2ocan_col;
    d.h2osno = h2osno;
    d.h2osfc = h2osfc;
    d.wa = wa;
    d.h2osoi_liq = liq;
    d.h2osoi_ice = ice;
    d.total_plant_stored_h2o = tps;
    d.begwb = begwb;

    d.filter_nolakep = filterp;
    d.col_active = col_active;
    d.col_topounit = col_topounit;
    d.col_gridcell = col_gridcell;
    d.patch_active = patch_active;
    d.patch_column = patch_column;
    d.endwb = endwb;
    d.forc_rain = forc_rain;
    d.forc_snow = forc_snow;
    d.qflx_floodg = qflx_floodg;
    d.qflx_evap_tot = qflx_evap_tot;
    d.qflx_surf = qflx_surf;
    d.qflx_h2osfc_surf = qflx_h2osfc_surf;
    d.qflx_qrgwl = qflx_qrgwl;
    d.qflx_drain = qflx_drain;
    d.qflx_drain_perched = qflx_drain_perched;
    d.qflx_snwcp_ice = qflx_snwcp_ice;
    d.qflx_lnd2ocn = qflx_lnd2ocn;
    d.errh2o = errh2o;
    d.dwb = dwb;
    d.wbal_inv = begwb;

    d.snl = snl;
    d.do_capsnow = do_capsnow;
    d.h2osno_old = h2osno_old;
    d.frac_sno_eff = frac_sno_eff;
    d.qflx_prec_grnd = qflx_prec_grnd;
    d.qflx_snow_grnd = qflx_snow_grnd;
    d.qflx_rain_grnd = qflx_rain_grnd;
    d.qflx_snow_h2osfc = qflx_snow_h2osfc;
    d.qflx_h2osfc_to_ice = qflx_h2osfc_to_ice;
    d.qflx_dew_snow = qflx_dew_snow;
    d.qflx_dew_grnd = qflx_dew_grnd;
    d.qflx_sub_snow = qflx_sub_snow;
    d.qflx_evap_grnd = qflx_evap_grnd;
    d.qflx_snow_melt = qflx_snow_melt;
    d.qflx_snwcp_liq = qflx_snwcp_liq;
    d.qflx_sl_top_soil = qflx_sl_top_soil;
    d.errh2osno = errh2osno;
    d.snow_sources = snow_sources;
    d.snow_sinks = snow_sinks;

    d.forc_lwrad = forc_lwrad;
    d.forc_solad = forc_solad;
    d.forc_solai = forc_solai;
    d.fsa = fsa;
    d.fsr = fsr;
    d.sabv = sabv;
    d.sabg_chk = sabg_chk;
    d.eflx_lwrad_out = eflx_lwrad_out;
    d.eflx_lwrad_net = eflx_lwrad_net;
    d.eflx_sh_tot = eflx_sh_tot;
    d.eflx_lh_tot = eflx_lh_tot;
    d.eflx_soil_grnd = eflx_soil_grnd;
    d.errsol = errsol;
    d.errlon = errlon;
    d.errseb = errseb;
    d.netrad = netrad;
  }

  template <typename F> static void FillI(KELM::Array1DI4 v, F f) {
    auto h = Kokkos::create_mirror_view(v);
    for (int i = 0; i < static_cast<int>(v.extent(0)); ++i) h(i) = f(i);
    Kokkos::deep_copy(v, h);
  }

  static void Set(KELM::Array1DReal v, int c, double val) {
    auto h = Kokkos::create_mirror_view(v);
    Kokkos::deep_copy(h, v);
    h(c) = val;
    Kokkos::deep_copy(v, h);
  }

  std::vector<double> Run(KELM::Array1DReal out) {
    KELM::ColWaterBalanceCheckColumn(d);
    auto h = Kokkos::create_mirror_view(out);
    Kokkos::deep_copy(h, out);
    return {h(0), h(1)};
  }
};

/// Tolerance: errh2osno is a difference of ~50 mm quantities, so the floor is
/// a few ulp of that, not of the error itself.
constexpr double kTol = 1.0e-12;

TEST(SnowBalance, ConservingColumnGivesZeroError) {
  Fixture f;
  const auto err = f.Run(f.errh2osno);
  EXPECT_NEAR(err[0], 0.0, kTol);
  EXPECT_NEAR(err[1], 0.0, kTol);
}

TEST(SnowBalance, SourcesAndSinksAreReportedSeparately) {
  Fixture f;
  const auto src = f.Run(f.snow_sources);
  const auto snk = f.Run(f.snow_sinks);
  EXPECT_NEAR(src[0], kSourcesConserving, kTol);
  EXPECT_NEAR(snk[0], kSinksConserving, kTol);
  // Not the same number: a check whose two halves were accidentally the same
  // expression would still report zero error.
  EXPECT_NE(src[0], snk[0]);
}

/// ELM's branches by column type: a crop column (itype 200 + pft) balances as
/// soil does; glacier and urban take the default, without the snow fraction.
TEST(SnowBalance, ColumnTypesTakeElmsBranch) {
  Fixture f;
  const double soil = f.Run(f.snow_sources)[0];
  Fixture::FillI(f.ctype, [](int) { return 217; });
  EXPECT_DOUBLE_EQ(f.Run(f.snow_sources)[0], soil);
  EXPECT_NEAR(f.Run(f.errh2osno)[0], 0.0, kTol);
  for (int type : {3, 71, 74, 75}) {
    Fixture::FillI(f.ctype, [type](int) { return type; });
    EXPECT_DOUBLE_EQ(f.Run(f.snow_sources)[0], kQPrecGrnd + kQDewSnow + kQDewGrnd) << type;
  }
}

/// A pack that gained mass with no flux to explain it. This is precisely the
/// signature of the defect the 2026-09-02 session found by hand — snowfall
/// added to bulk h2osno and thrown away by CombineSnowLayers showed up as a
/// per-kernel budget gap of -94 mm over four months with no matching flux.
TEST(SnowBalance, UnexplainedMassGainIsReported) {
  Fixture f;
  Fixture::Set(f.h2osno, 0, kH2osnoConserving + 2.5);
  const auto err = f.Run(f.errh2osno);
  EXPECT_NEAR(err[0], 2.5, kTol);
  EXPECT_NEAR(err[1], 0.0, kTol);
}

/// Every term, one at a time. A source dropped from the formula leaves
/// errh2osno insensitive to it; a source that landed on the sink side moves it
/// the wrong way. Both show up here and nowhere else.
struct TermCase {
  const char *name;
  KELM::Array1DReal Fixture::*view;
  double weight; ///< d(errh2osno) / d(flux * dtime); sign included
};

TEST(SnowBalance, EveryTermMovesTheErrorByExactlyItsOwnAmount) {
  const double fse = kFracSnoEff;
  const TermCase cases[] = {
      // Sources: raising one makes the expected gain larger than the actual,
      // so the error goes negative.
      {"qflx_snow_grnd", &Fixture::qflx_snow_grnd, -1.0},
      {"qflx_snow_h2osfc", &Fixture::qflx_snow_h2osfc, +1.0},
      {"qflx_rain_grnd", &Fixture::qflx_rain_grnd, -fse},
      {"qflx_dew_snow", &Fixture::qflx_dew_snow, -fse},
      {"qflx_dew_grnd", &Fixture::qflx_dew_grnd, -fse},
      {"qflx_h2osfc_to_ice", &Fixture::qflx_h2osfc_to_ice, -1.0},
      // Sinks: the reverse.
      {"qflx_sub_snow", &Fixture::qflx_sub_snow, +fse},
      {"qflx_evap_grnd", &Fixture::qflx_evap_grnd, +fse},
      {"qflx_snow_melt", &Fixture::qflx_snow_melt, +1.0},
      {"qflx_sl_top_soil", &Fixture::qflx_sl_top_soil, +1.0},
  };

  constexpr double kBump = 1.0e-4; // mm/s, ~0.18 mm over the step

  for (const auto &tc : cases) {
    Fixture f;
    auto view = f.*(tc.view);
    auto h = Kokkos::create_mirror_view(view);
    Kokkos::deep_copy(h, view);
    Fixture::Set(view, 0, h(0) + kBump);

    const auto err = f.Run(f.errh2osno);
    EXPECT_NEAR(err[0], tc.weight * kBump * kDtime, kTol) << tc.name;
    EXPECT_NEAR(err[1], 0.0, kTol) << tc.name;
  }
}

/// The capping branch swaps precipitation for qflx_prec_grnd and adds the two
/// capping fluxes as sinks. It is unreachable in the coupled 1x1 cases today
/// (do_capsnow is never raised there), which is exactly why it needs a test:
/// nothing else executes it.
TEST(SnowBalance, CapsnowBranchUsesPrecGrndAndTheCappingSinks) {
  Fixture f;
  Fixture::FillI(f.do_capsnow, [](int c) { return c == 0 ? 1 : 0; });

  const double fse = kFracSnoEff;
  const double expect_src =
      fse * (kQDewSnow + kQDewGrnd) + kQH2osfcToIce + kQPrecGrnd;
  const double expect_snk = fse * (kQSubSnow + kQEvapGrnd) + kQSnwcpIce +
                            kQSnwcpLiq + kQSnowMelt + kQSlTopSoil;

  const auto src = f.Run(f.snow_sources);
  const auto snk = f.Run(f.snow_sinks);
  EXPECT_NEAR(src[0], expect_src, kTol);
  EXPECT_NEAR(snk[0], expect_snk, kTol);

  // Column 1 is still on the ordinary branch, so the two must differ.
  EXPECT_NEAR(src[1], kSourcesConserving, kTol);
  EXPECT_NEAR(snk[1], kSinksConserving, kTol);
}

/// ELM declines to grade a layerless column, and so must this: h2osno there
/// includes snow the soil column carries with no layer to account for it, and
/// a column that just lost its last layer moved its liquid to the soil inside
/// CombineSnowLayers with no flux to name.
TEST(SnowBalance, LayerlessColumnIsNotGraded) {
  Fixture f;
  Fixture::FillI(f.snl, [](int c) { return c == 0 ? 0 : -3; });
  Fixture::Set(f.h2osno, 0, kH2osnoConserving + 17.0); // wildly unbalanced

  const auto err = f.Run(f.errh2osno);
  const auto src = f.Run(f.snow_sources);
  EXPECT_DOUBLE_EQ(err[0], 0.0);
  EXPECT_DOUBLE_EQ(src[0], 0.0);
  EXPECT_NEAR(err[1], 0.0, kTol);
}

TEST(SnowBalance, InactiveColumnIsNotGraded) {
  Fixture f;
  Fixture::FillI(f.col_active, [](int c) { return c == 0 ? 0 : 1; });
  Fixture::Set(f.h2osno, 0, kH2osnoConserving + 17.0);

  const auto err = f.Run(f.errh2osno);
  EXPECT_DOUBLE_EQ(err[0], 0.0);
}

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int rc = RUN_ALL_TESTS();
  Kokkos::finalize();
  return rc;
}
