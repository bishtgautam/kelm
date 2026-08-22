/// @file test_soiltemp_collapse_val.cpp
/// Contract test for the _soi <-> _p1 round trip around SoilTemperature.
///
/// SoilTemperature works in the _p1 layout (snow, a standing-surface-water
/// node, then soil) while the rest of the model owns _sno and _soi.
/// ELMxxComputeSoilTemperatureNatural therefore expands _sno/_soi into _p1,
/// runs the kernel, and collapses the result back.
///
/// Two bugs have already hidden in that round trip, both invisible to every
/// other test:
///   H9  -- nothing refreshed _p1 from _soi, so the solve ran on a soil water
///          profile frozen at its initial values.
///   H9b -- the collapse wrote temperature back to _soi but not water, so
///          phase change was discarded every step.
/// Neither could be caught by test_soiltemp_val, which drives the kernel
/// directly and sets _p1 itself, nor by the coupled 1x1_brazil case, which
/// never freezes.
///
/// This test drives the PUBLIC entry point on a column that genuinely melts
/// or freezes, and asserts the phase change reaches the canonical _soi array.
/// It is deliberately a plumbing test: the phase-change VALUES are validated
/// by test_soiltemp_val, and what is checked here is that they survive the
/// trip home.

#include "private/DiagnosticReader.h"
#include "private/Constants.h"
#include "ELMxx.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <string>
#include <vector>

#ifndef ELMXX_DIAG_BINARY_PATH
#define ELMXX_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;

namespace {

constexpr int    NLEVSNO_T  = ELMXX::NLEVSNO;    // 5
constexpr int    NLEVGRND_T = ELMXX::NLEVGRND;   // 15
constexpr int    NLEVTOT_T  = NLEVSNO_T + NLEVGRND_T;
constexpr double DTIME      = 1800.0;
constexpr int    ISTSOIL    = 1;

#define CALL(expr)                                                        \
  do {                                                                    \
    ELMxxErrorCode e_ = ELMXX_SUCCESS;                                    \
    expr;                                                                 \
    ASSERT_EQ(e_, ELMXX_SUCCESS) << #expr;                                \
  } while (0)

/// Column-major extraction of one column's worth of a row-major 2D record.
std::vector<double> colMajorOne(const std::vector<double> &rm, int c,
                                int n2_full, int nskip, int n2_out) {
  std::vector<double> out(n2_out);
  for (int j = 0; j < n2_out; ++j) out[j] = rm[c * n2_full + nskip + j];
  return out;
}

} // namespace

TEST(SoilTempCollapse, PhaseChangeReachesSoiArray) {
  const std::string path = ELMXX_DIAG_BINARY_PATH;
  if (path.empty()) GTEST_SKIP() << "no diagnostic binary configured";

  DiagnosticReader reader(path);

  // ── Find a timestep and column where phase change actually happens on a
  //    snow-free soil column. Snow-free keeps the _sno half of the expand out
  //    of the picture, so a failure points squarely at the soil path.
  int useTs = -1, useCol = -1;
  for (int ts : reader.timesteps()) {
    auto in   = reader.get_inputs("soiltemp", ts);
    auto out  = reader.get_outputs("soiltemp", ts);
    auto snap = reader.get_snapshots("soiltemp_therm", ts);
    if (in.empty() || out.empty() || snap.empty()) continue;
    auto itSnl = in.find("snl");
    auto itXmf = out.find("xmf");
    auto itLun = snap.find("lun_itype");
    if (itSnl == in.end() || itXmf == out.end() || itLun == snap.end()) continue;

    const auto &xmf = itXmf->second->data1d;
    for (size_t c = 0; c < xmf.size(); ++c) {
      const bool snowFree = itSnl->second->idata[c] == 0;
      const bool isSoil   = itLun->second->idata[c] == ISTSOIL;
      const bool melting  = std::fabs(xmf[c]) > 1.0e-6 && std::fabs(xmf[c]) < 1.0e30;
      if (snowFree && isSoil && melting) { useTs = ts; useCol = static_cast<int>(c); break; }
    }
    if (useTs >= 0) break;
  }

  // No phase change in this dataset (1x1_brazil never freezes) means there is
  // nothing here to grade. Skip rather than pass: a pass would falsely
  // report that the collapse is covered on this configuration.
  if (useTs < 0)
    GTEST_SKIP() << "no snow-free soil column with phase change in this "
                    "binary -- the collapse contract is not exercised here";

  auto in   = reader.get_inputs("soiltemp", useTs);
  auto out  = reader.get_outputs("soiltemp", useTs);
  auto snap = reader.get_snapshots("soiltemp_therm", useTs);
  auto mid  = reader.get_snapshots("soiltemp_mid", useTs);

  const int NC = 1;
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr = ELMXX_SUCCESS;
  ELMxxCreate(NC, /*numNaturalPatches=*/1, /*numUrbanLandunits=*/0, &elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxInitST(elm, NC, DTIME, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // ── Scalars for this one column ────────────────────────────────────
  auto s1 = [&](const std::map<std::string, const DiagRecord*> &src,
                const char *v, double dflt = 0.0) {
    auto it = src.find(v);
    return it == src.end() ? dflt : it->second->data1d[useCol];
  };
  auto i1 = [&](const std::map<std::string, const DiagRecord*> &src,
                const char *v, int dflt = 0) {
    auto it = src.find(v);
    return it == src.end() ? dflt : it->second->idata[useCol];
  };

  const double h2osfc   = s1(in, "h2osfc");
  const double tH2osfc  = s1(in, "t_h2osfc");
  const double dzH2osfc = h2osfc / 1000.0;

  auto set1D  = [&](auto fn, double v) { double b = v; ELMxxErrorCode e = ELMXX_SUCCESS;
                                         fn(elm, &b, NC, &e); ASSERT_EQ(e, ELMXX_SUCCESS); };
  auto set1DI = [&](auto fn, int v)    { int b = v; ELMxxErrorCode e = ELMXX_SUCCESS;
                                         fn(elm, &b, NC, &e); ASSERT_EQ(e, ELMXX_SUCCESS); };
  auto set2D  = [&](const char *nm, auto fn, std::vector<double> v, int n2) {
    int sz[2] = {NC, n2}; ELMxxErrorCode e = ELMXX_SUCCESS;
    fn(elm, v.data(), sz, &e); ASSERT_EQ(e, ELMXX_SUCCESS) << nm << " n2=" << n2;
  };

  const int snl     = i1(in, "snl");
  const int nlevbed = i1(snap, "nlevbed", NLEVGRND_T);
  const int lun     = i1(snap, "lun_itype", ISTSOIL);

  set1DI(ELMxxSetSnl, snl);
  set1D (ELMxxSetTH2osfc, tH2osfc);
  set1D (ELMxxSetFracSnoEff, s1(in, "frac_sno_eff"));
  set1D (ELMxxSetFracH2osfc, s1(in, "frac_h2osfc"));
  set1D (ELMxxSetH2osfc, h2osfc);
  set1D (ELMxxSetEflxBot, s1(in, "eflx_bot"));
  set1D (ELMxxSetH2osno, 0.0);
  set1D (ELMxxSetDzH2osfc, dzH2osfc);
  set1DI(ELMxxSetNlevbed, nlevbed);
  set1DI(ELMxxSetLunItype, lun);
  set1DI(ELMxxSetColItype, lun);
  set1DI(ELMxxSetColIsSoil, lun == ISTSOIL ? 1 : 0);
  set1DI(ELMxxSetColIsCrop, 0);

  set1D(ELMxxSetHsSoil,    s1(mid, "hs_soil"));
  set1D(ELMxxSetHsTopSnow, s1(mid, "hs_top_snow"));
  set1D(ELMxxSetHsH2osfc,  s1(mid, "hs_h2osfc"));
  set1D(ELMxxSetDhsdT,     s1(mid, "dhsdT"));

  // ── Geometry, in the 21-slot _p1 layout ────────────────────────────
  auto expand21 = [&](const std::map<std::string, const DiagRecord*> &src,
                      const char *v, double sswVal) {
    std::vector<double> d(NLEVTOT_T + 1, 0.0);
    auto it = src.find(v);
    if (it == src.end()) return d;
    const auto &rm = it->second->data2d;
    for (int j = 0; j < NLEVSNO_T; ++j) d[j] = rm[useCol * NLEVTOT_T + j];
    d[NLEVSNO_T] = sswVal;
    for (int j = 0; j < NLEVGRND_T; ++j)
      d[NLEVSNO_T + 1 + j] = rm[useCol * NLEVTOT_T + NLEVSNO_T + j];
    return d;
  };

  set2D("ELMxxSetDzP1", ELMxxSetDzP1, expand21(in, "dz", dzH2osfc), NLEVTOT_T + 1);
  set2D("ELMxxSetZP1", ELMxxSetZP1,  expand21(in, "z",  0.5 * dzH2osfc), NLEVTOT_T + 1);
  {
    std::vector<double> zi(NLEVTOT_T + 2, 0.0);
    auto it = in.find("zi");
    ASSERT_NE(it, in.end());
    const auto &rm = it->second->data2d;
    const int ZI20 = NLEVTOT_T + 1;
    for (int j = 0; j <= NLEVSNO_T; ++j) zi[j] = rm[useCol * ZI20 + j];
    zi[NLEVSNO_T + 1] = rm[useCol * ZI20 + NLEVSNO_T];
    for (int j = NLEVSNO_T + 1; j < ZI20; ++j) zi[j + 1] = rm[useCol * ZI20 + j];
    set2D("ELMxxSetZiP1", ELMxxSetZiP1, zi, NLEVTOT_T + 2);
  }

  // ── Soil thermal properties ────────────────────────────────────────
  auto soilProp = [&](const char *v, double dflt) {
    std::vector<double> d(NLEVGRND_T, dflt);
    auto it = snap.find(v);
    if (it != snap.end())
      for (int j = 0; j < NLEVGRND_T; ++j) d[j] = it->second->data2d[useCol * NLEVGRND_T + j];
    return d;
  };
  set2D("ELMxxSetWatsat", ELMxxSetWatsat, soilProp("watsat", 0.4), NLEVGRND_T);
  set2D("ELMxxSetTkmg", ELMxxSetTkmg,   soilProp("tkmg",   1.0), NLEVGRND_T);
  set2D("ELMxxSetTkdry", ELMxxSetTkdry,  soilProp("tkdry",  0.3), NLEVGRND_T);
  set2D("ELMxxSetTksatu", ELMxxSetTksatu, soilProp("tksatu", 2.0), NLEVGRND_T);
  set2D("ELMxxSetCsol", ELMxxSetCsol,   soilProp("csol",   2.5e6), NLEVGRND_T);
  set2D("ELMxxSetSucsat", ELMxxSetSucsat, std::vector<double>(NLEVGRND_T, 100.0), NLEVGRND_T);
  set2D("ELMxxSetBsw", ELMxxSetBsw,    std::vector<double>(NLEVGRND_T, 5.0),   NLEVGRND_T);
  set2D("ELMxxSetSabgLyrCol", ELMxxSetSabgLyrCol, std::vector<double>(NLEVTOT_T, 0.0), NLEVTOT_T);

  // ── THE POINT OF THE TEST: seed state through the CANONICAL arrays.
  //    Since H9 the expand rebuilds _p1 from these, so seeding _p1 (as
  //    integration_driver still does) would simply be overwritten.
  const auto &liqRm = snap.at("h2osoi_liq")->data2d;
  const auto &iceRm = snap.at("h2osoi_ice")->data2d;
  const auto &tRm   = in.at("t_soisno")->data2d;

  const auto liqSoi0 = colMajorOne(liqRm, useCol, NLEVTOT_T, NLEVSNO_T, NLEVGRND_T);
  const auto iceSoi0 = colMajorOne(iceRm, useCol, NLEVTOT_T, NLEVSNO_T, NLEVGRND_T);
  const auto tSoi0   = colMajorOne(tRm,   useCol, NLEVTOT_T, NLEVSNO_T, NLEVGRND_T);

  set2D("ELMxxSetH2osoiLiqSoi", ELMxxSetH2osoiLiqSoi, liqSoi0, NLEVGRND_T);
  set2D("ELMxxSetH2osoiIceSoi", ELMxxSetH2osoiIceSoi, iceSoi0, NLEVGRND_T);
  set2D("ELMxxSetTSoisnoSoi", ELMxxSetTSoisnoSoi,   tSoi0,   NLEVGRND_T);

  // ── Run the public entry point: expand -> kernel -> collapse ───────
  ELMxxComputeSoilTemperatureNatural(elm, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  std::vector<double> liqSoi1(NLEVGRND_T), iceSoi1(NLEVGRND_T);
  int sz[2] = {NC, NLEVGRND_T};
  ELMxxGetH2osoiLiqSoi(elm, liqSoi1.data(), sz, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);
  ELMxxGetH2osoiIceSoi(elm, iceSoi1.data(), sz, &ierr);
  ASSERT_EQ(ierr, ELMXX_SUCCESS);

  // 1. Phase change must have reached _soi. Without the collapse writing
  //    water back, these arrays come out byte-identical to what was seeded,
  //    because the expand copied them into _p1 and nothing came home.
  double maxIceDelta = 0.0;
  for (int j = 0; j < NLEVGRND_T; ++j)
    maxIceDelta = std::max(maxIceDelta, std::fabs(iceSoi1[j] - iceSoi0[j]));

  EXPECT_GT(maxIceDelta, 1.0e-8)
      << "h2osoi_ice_soi is unchanged after a timestep with phase change "
         "(xmf != 0): SoilTemperature's result never reached the canonical "
         "soil array. This is H9b.";

  // 2. Phase change moves water between phases, it does not create or
  //    destroy it. Guards against the collapse writing something arbitrary.
  for (int j = 0; j < NLEVGRND_T; ++j) {
    const double before = liqSoi0[j] + iceSoi0[j];
    const double after  = liqSoi1[j] + iceSoi1[j];
    EXPECT_NEAR(after, before, 1.0e-8 * std::max(1.0, std::fabs(before)))
        << "layer " << j << ": total water not conserved across phase change";
  }

  // 3. Nothing may go negative.
  for (int j = 0; j < NLEVGRND_T; ++j) {
    EXPECT_GE(liqSoi1[j], -1.0e-12) << "layer " << j;
    EXPECT_GE(iceSoi1[j], -1.0e-12) << "layer " << j;
  }

  ELMxxDestroy(&elm, &ierr);
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
