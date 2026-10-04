/// @file test_groundheat_val.cpp
/// Replay ComputeGroundHeatFluxAndDeriv against ELM's own ComputeGroundHeatFluxAndDeriv
/// at every recorded timestep, broken down by snow-layer count.
///
/// The ground heat flux sits on a convention boundary. Its patch input
/// sabg_lyr is H7 in ELMxx (slot 0 soil-adjacent, NLEVSNO the soil surface)
/// while t_soisno beside it is ELM-ordered over NLEVTOT, and the kernel indexes
/// both with snl-dependent expressions. G25 and G26 were both in this file and
/// both survived every test the suite had, because nothing replayed it: the
/// SoilTemperature validation seeds hs_top_snow/hs_soil/dhsdT from ELM's
/// soiltemp_mid records and so grades the consumer, never the producer.
/// test_snow_conventions pins the one index G26 got wrong with a marker; this
/// grades the whole balance -- every term, every patch, every depth -- against
/// what ELM computed.
///
/// Inputs are ELM's, taken where ELM's own sequence has them at the moment
/// ComputeGroundHeatFluxAndDeriv runs:
///   soiltemp_in  -- column state before the solve (snl, t_soisno, t_grnd, ...)
///   soilflx_in   -- patch topology/weights and fluxes SoilTemperature does not
///                   touch (sabg_soil/snow, dlrad, qflx_ev_*, forc_lwrad)
///   canflx_out   -- cgrnd and eflx_sh_* (not carried into soilflx_in)
///   surfrad_out  -- sabg_lyr, ELM-ordered, REFLECTED here into H7
/// Reference: soiltemp_mid:{hs_top_snow, hs_soil, hs_h2osfc, dhsdT}.

#include "ValidationFixture.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxData.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxImpl.h"
#include "main/SnowIndexing.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

using namespace elmxx;
using namespace ELMXX;

namespace {

/// shr_const_mod.F90:23, which elmxxMod passes to ELMxxSetGroundHeatFluxSb.
constexpr double kStebol = 5.670374419e-8;

/// Absolute tolerance on the three heat fluxes [W/m2]. The Fortran kernel this
/// replaced replayed at 5.7e-14 snow-free and 1.4e-13 with snow; the surface
/// terms are O(100-400) W/m2 and cancel, so this is ~1e-12 relative to the
/// largest of them.
constexpr double kHsAtol = 1.0e-10;
/// Relative tolerance on dhsdT, which is a sum of like-signed terms.
constexpr double kDhsdTRtol = 1.0e-12;

struct Worst { int n = 0; double hs_top_snow = 0, hs_soil = 0, hs_h2osfc = 0, dhsdT = 0; };

} // namespace

class GroundHeatValidation : public ValidationFixture {
protected:
  const DiagRecord &rec(int ts, const std::string &label) {
    return reader().get(ts, label);
  }

  /// Natural-column values of a column record, or of a gridcell/topounit one
  /// broadcast to its columns.
  std::vector<double> col_or_gc(const DiagRecord &r) {
    if (static_cast<int>(r.data1d.size()) == numFullCols_)
      return extract_natural_columns(r.data1d);
    std::vector<double> out(numNatCol_);
    for (int c = 0; c < numNatCol_; ++c) out[c] = r.data1d[natural_col_gridcell_[c]];
    return out;
  }

  int numFullCols_ = 0;
};

TEST_F(GroundHeatValidation, ReplaysEveryTimestepAtEverySnowDepth) {
  const auto steps = reader().timesteps();
  ASSERT_FALSE(steps.empty());
  numFullCols_ = static_cast<int>(rec(steps.front(), "soiltemp_in:snl").idata.size());

  // ── Topology: natural patches must be contiguous per column ──
  const int NC = numNatCol_, NP = numNatPatch_;
  std::vector<int> npfts(NC, 0), pfti(NC, -1);
  for (int p = 0; p < NP; ++p) {
    const int c = patch_column_natural_[p];
    if (pfti[c] < 0) pfti[c] = p;
    ASSERT_EQ(pfti[c] + npfts[c], p) << "natural patches of column " << c
                                     << " are not contiguous";
    ++npfts[c];
  }

  GroundHeatFluxData d;
  d.numCols = NC;
  d.sb = kStebol;
  auto ci = [&](const std::string &n) { return Array1DI4(n, NC); };
  auto cr = [&](const std::string &n) { return Array1DReal(n, NC); };
  auto pi = [&](const std::string &n) { return Array1DI4(n, NP); };
  auto pr = [&](const std::string &n) { return Array1DReal(n, NP); };
  d.npfts = ci("npfts"); d.pfti = ci("pfti"); d.snl = ci("snl");
  d.emg = cr("emg"); d.htvp = cr("htvp"); d.t_grnd = cr("t_grnd");
  d.t_h2osfc = cr("t_h2osfc"); d.forc_lwrad = cr("forc_lwrad");
  d.frac_sno_eff = cr("frac_sno_eff");
  d.t_soisno = Array2DReal("t_soisno", NC, NLEVTOT);
  d.wtcol = pr("wtcol"); d.frac_veg_nosno = pi("fvn"); d.patch_active = pi("active");
  d.sabg_soil = pr("sabg_soil"); d.sabg_snow = pr("sabg_snow"); d.sabg_chk = pr("sabg_chk");
  d.dlrad = pr("dlrad"); d.cgrnd = pr("cgrnd");
  d.eflx_sh_soil = pr("shs"); d.eflx_sh_snow = pr("shn"); d.eflx_sh_h2osfc = pr("shh");
  d.qflx_ev_soil = pr("evs"); d.qflx_ev_snow = pr("evn"); d.qflx_ev_h2osfc = pr("evh");
  d.sabg_lyr = Array2DReal("sabg_lyr", NP, NLEVSNO + 1);
  d.hs_soil = cr("hs_soil"); d.hs_top_snow = cr("hs_top_snow");
  d.hs_h2osfc = cr("hs_h2osfc"); d.dhsdT = cr("dhsdT");
  d.sabg_lyr_col = Array2DReal("sabg_lyr_col", NC, NLEVTOT);

  auto push1 = [](auto view, const auto &host_vec) {
    auto h = Kokkos::create_mirror_view(view);
    for (size_t i = 0; i < host_vec.size(); ++i) h(i) = host_vec[i];
    Kokkos::deep_copy(view, h);
  };
  auto pull1 = [](auto view) {
    auto h = Kokkos::create_mirror_view(view);
    Kokkos::deep_copy(h, view);
    std::vector<double> v(view.extent(0));
    for (size_t i = 0; i < v.size(); ++i) v[i] = h(i);
    return v;
  };
  push1(d.npfts, npfts);
  push1(d.pfti, pfti);

  std::map<int, Worst> by_snl;   // snl -> worst abs/rel error seen
  int graded = 0;

  for (int ts : steps) {
    // A timestep without the ground-heat records (e.g. ts 0) is not gradable.
    if (reader().count(ts, "soiltemp_mid:hs_top_snow") == 0 ||
        reader().count(ts, "surfrad_out:sabg_lyr") == 0 ||
        reader().count(ts, "canflx_out:cgrnd") == 0)
      continue;

    // ── Column state, before the solve ──
    const auto snl = extract_natural_columns_int(rec(ts, "soiltemp_in:snl").idata);
    push1(d.snl, snl);
    push1(d.emg, extract_natural_columns(rec(ts, "soiltemp_in:emg").data1d));
    push1(d.htvp, extract_natural_columns(rec(ts, "soiltemp_in:htvp").data1d));
    push1(d.t_grnd, extract_natural_columns(rec(ts, "soiltemp_in:t_grnd").data1d));
    push1(d.t_h2osfc, extract_natural_columns(rec(ts, "soiltemp_in:t_h2osfc").data1d));
    push1(d.frac_sno_eff, extract_natural_columns(rec(ts, "soiltemp_in:frac_sno_eff").data1d));
    push1(d.forc_lwrad, col_or_gc(rec(ts, "soilflx_in:forc_lwrad")));
    {
      const auto &r = rec(ts, "soiltemp_in:t_soisno");
      ASSERT_EQ(r.n2, NLEVTOT);
      const auto nat = extract_natural_columns_2d(r.data2d, r.n1, r.n2);
      auto h = Kokkos::create_mirror_view(d.t_soisno);
      for (int c = 0; c < NC; ++c)
        for (int j = 0; j < NLEVTOT; ++j) h(c, j) = nat[c * NLEVTOT + j];  // ELM order
      Kokkos::deep_copy(d.t_soisno, h);
    }

    // ── Patch topology, weights and fluxes ──
    push1(d.wtcol, extract_natural_patches(rec(ts, "soilflx_in:wtcol").data1d));
    push1(d.patch_active, extract_natural_patches_int(rec(ts, "soilflx_in:patch_active").idata));
    push1(d.frac_veg_nosno, extract_natural_patches_int(rec(ts, "soilflx_in:frac_veg_nosno").idata));
    push1(d.sabg_soil, extract_natural_patches(rec(ts, "soilflx_in:sabg_soil").data1d));
    push1(d.sabg_snow, extract_natural_patches(rec(ts, "soilflx_in:sabg_snow").data1d));
    push1(d.dlrad, extract_natural_patches(rec(ts, "soilflx_in:dlrad").data1d));
    push1(d.qflx_ev_soil, extract_natural_patches(rec(ts, "soilflx_in:qflx_ev_soil").data1d));
    push1(d.qflx_ev_snow, extract_natural_patches(rec(ts, "soilflx_in:qflx_ev_snow").data1d));
    push1(d.qflx_ev_h2osfc, extract_natural_patches(rec(ts, "soilflx_in:qflx_ev_h2osfc").data1d));
    push1(d.cgrnd, extract_natural_patches(rec(ts, "canflx_out:cgrnd").data1d));
    push1(d.eflx_sh_soil, extract_natural_patches(rec(ts, "canflx_out:eflx_sh_soil").data1d));
    push1(d.eflx_sh_snow, extract_natural_patches(rec(ts, "canflx_out:eflx_sh_snow").data1d));
    push1(d.eflx_sh_h2osfc, extract_natural_patches(rec(ts, "canflx_out:eflx_sh_h2osfc").data1d));
    {
      // ELM records sabg_lyr(p, -nlevsno+1:1): ELM-ordered, top snow first,
      // the soil surface last. The kernel reads H7. REFLECT the snow half;
      // the soil-surface slot is NLEVSNO in both.
      const auto &r = rec(ts, "surfrad_out:sabg_lyr");
      ASSERT_EQ(r.n2, NLEVSNO + 1);
      const auto nat = extract_natural_patches_2d(r.data2d, r.n1, r.n2);
      auto h = Kokkos::create_mirror_view(d.sabg_lyr);
      for (int p = 0; p < NP; ++p) {
        for (int s = 0; s < NLEVSNO; ++s)
          h(p, s) = nat[p * (NLEVSNO + 1) + ElmSnowSlot(s)];
        h(p, NLEVSNO) = nat[p * (NLEVSNO + 1) + NLEVSNO];
      }
      Kokkos::deep_copy(d.sabg_lyr, h);
    }

    ComputeGroundHeatFluxAndDeriv(d);

    const auto hs_top_snow = pull1(d.hs_top_snow), hs_soil = pull1(d.hs_soil),
               hs_h2osfc = pull1(d.hs_h2osfc), dhsdT = pull1(d.dhsdT);
    const auto e_top = extract_natural_columns(rec(ts, "soiltemp_mid:hs_top_snow").data1d);
    const auto e_soil = extract_natural_columns(rec(ts, "soiltemp_mid:hs_soil").data1d);
    const auto e_h2o = extract_natural_columns(rec(ts, "soiltemp_mid:hs_h2osfc").data1d);
    const auto e_dhs = extract_natural_columns(rec(ts, "soiltemp_mid:dhsdT").data1d);

    for (int c = 0; c < NC; ++c) {
      if (npfts[c] == 0) continue;
      // Columns ELM skipped (lake, inactive) carry fill; nothing to grade.
      if (std::fabs(e_dhs[c]) >= 1.0e30 || e_dhs[c] == 0.0) continue;
      auto &w = by_snl[snl[c]];
      ++w.n;
      ++graded;
      const double a_top = std::fabs(hs_top_snow[c] - e_top[c]);
      const double a_soil = std::fabs(hs_soil[c] - e_soil[c]);
      const double a_h2o = std::fabs(hs_h2osfc[c] - e_h2o[c]);
      const double r_dhs = std::fabs(dhsdT[c] - e_dhs[c]) / std::fabs(e_dhs[c]);
      w.hs_top_snow = std::max(w.hs_top_snow, a_top);
      w.hs_soil = std::max(w.hs_soil, a_soil);
      w.hs_h2osfc = std::max(w.hs_h2osfc, a_h2o);
      w.dhsdT = std::max(w.dhsdT, r_dhs);
      EXPECT_LT(a_top, kHsAtol) << "ts " << ts << " col " << c << " snl " << snl[c]
          << ": hs_top_snow " << hs_top_snow[c] << " vs ELM " << e_top[c];
      EXPECT_LT(a_soil, kHsAtol) << "ts " << ts << " col " << c << " snl " << snl[c]
          << ": hs_soil " << hs_soil[c] << " vs ELM " << e_soil[c];
      EXPECT_LT(a_h2o, kHsAtol) << "ts " << ts << " col " << c << " snl " << snl[c]
          << ": hs_h2osfc " << hs_h2osfc[c] << " vs ELM " << e_h2o[c];
      EXPECT_LT(r_dhs, kDhsdTRtol) << "ts " << ts << " col " << c << " snl " << snl[c]
          << ": dhsdT " << dhsdT[c] << " vs ELM " << e_dhs[c];
    }
  }

  // The per-depth breakdown is the point: a convention error lives at some
  // depths and not others (G26 was invisible at snl == -3 alone).
  std::printf("  snl  column-steps  |hs_top_snow|  |hs_soil|   |hs_h2osfc|  rel dhsdT\n");
  for (const auto &kv : by_snl)
    std::printf("  %3d  %12d  %11.2e  %10.2e  %11.2e  %9.2e\n", kv.first, kv.second.n,
                kv.second.hs_top_snow, kv.second.hs_soil, kv.second.hs_h2osfc, kv.second.dhsdT);

  // Non-vacuity. A binary where no column ever carries snow would pass while
  // grading none of the snow branch, which is where both prior defects were.
  EXPECT_GT(graded, 0) << "no column-step was graded";
  int snowy_depths = 0;
  for (const auto &kv : by_snl) if (kv.first < 0 && kv.second.n > 0) ++snowy_depths;
  EXPECT_GE(snowy_depths, 2)
      << "fewer than two snow depths exercised -- the H7/ELM index expressions "
         "coincide at snl == -3, so one depth cannot tell them apart";
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
