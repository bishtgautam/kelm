/// @file test_soilhydro_val.cpp
/// Data-driven validation of the WaterTable and Drainage kernels — the two
/// halves of ELM's SoilHydrologyMod that ELMxx ported on 2026-09-01.
///
/// Until 2026-09-03 this port was graded end-to-end only, by the monthly h0
/// diff, and the physics ledger said so. It could not be replayed because
/// ELM's diagnostic binary recorded nothing at either call site: `soilwater_out`
/// is written just BEFORE WaterTable runs (HydrologyNoDrainageMod.F90:550 vs
/// :594), so its `zwt` is this routine's input rather than its output, and
/// `hydrodrain_in`/`_out` — which bracket the enclosing module — carry none of
/// `zwt`, `zwt_perched`, `frost_table` or `icefrac`. New `watertable_*` and
/// `drainage_*` records were added to the instrumented ELM to close that gap.
///
/// Why this matters beyond ticking a box: G20 established that a kernel can
/// agree end-to-end and still be wrong, because an end-to-end diff cannot see
/// a field nothing updates. WaterTable writes `zwt`, and `zwt` is exactly the
/// kind of field that went unnoticed for a whole run once already (G15).
///
/// Reference binary: a purpose-built subset (`elm_diagnostics_soilhydro.bin`)
/// carrying only the watertable_*/drainage_*/colmeta records, sampled every
/// 12th step across Jan–Apr of 1x1_glc. The full trace is 4 GB; this is 30 MB,
/// and DiagnosticReader loads whole files into memory.
///
/// Diagnostic labels:
///   watertable_in / watertable_out — WaterTable's state and fluxes
///   drainage_in   / drainage_out   — Drainage's, plus icefrac on the way out

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/SoilHydrologyData.h"
#include "biogeophys/SoilHydrologyImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cstring>
#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifndef ELMXX_SOILHYDRO_DIAG_BINARY_PATH
#define ELMXX_SOILHYDRO_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

namespace {

/// Relative tolerance. Loose next to SoilTemperature's 1e-13 for one reason
/// that is worth stating: both routines walk the soil column top-down
/// accumulating `rsub_top_tot`, and every layer's contribution is clipped by
/// a `fmax`/`fmin` pair against watmin and the specific yield. A last-ULP
/// difference in the clip argument moves which branch a layer takes, so the
/// tolerance has to admit one branch flip. Measured worst is reported by the
/// sweep below; tighten this if it ever comes in materially under.
constexpr double RTOL = 1.0e-9;

/// Absolute floor. zwt is O(1) m and qflx_drain is O(1e-10) mm/s in this case,
/// so a single relative tolerance cannot serve both — see CLAUDE.md, "Relative
/// tolerance is wrong for offset or near-zero quantities".
constexpr double ATOL = 1.0e-14;

constexpr double SPVAL_SENTINEL = 1.0e+35;  // ELM's spval, not ELMXX::SPVAL

template <typename V> void set1d(V view, const std::vector<double> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()) && i < static_cast<int>(view.extent(0)); ++i)
    h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

template <typename V> void set1di(V view, const std::vector<int32_t> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()) && i < static_cast<int>(view.extent(0)); ++i)
    h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

/// The reader stores 2D records row-major as (n1 rows = columns, n2 = layers).
template <typename V> void set2d(V view, const DiagRecord *rec) {
  if (!rec) return;
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < rec->n1 && i < static_cast<int>(view.extent(0)); ++i)
    for (int j = 0; j < rec->n2 && j < static_cast<int>(view.extent(1)); ++j)
      h(i, j) = rec->data2d[i * rec->n2 + j];
  Kokkos::deep_copy(view, h);
}

template <typename V> double get1d(V view, int i) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(i);
}

template <typename V> std::vector<double> get2drow(V view, int i, int n) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  std::vector<double> out(n);
  for (int j = 0; j < n; ++j) out[j] = h(i, j);
  return out;
}

using RecMap = std::map<std::string, const DiagRecord *>;

std::vector<double> vec1d(const RecMap &m, const std::string &k) {
  auto it = m.find(k);
  return (it == m.end()) ? std::vector<double>{} : it->second->data1d;
}

std::vector<int32_t> veci(const RecMap &m, const std::string &k) {
  auto it = m.find(k);
  return (it == m.end()) ? std::vector<int32_t>{} : it->second->idata;
}

const DiagRecord *rec(const RecMap &m, const std::string &k) {
  auto it = m.find(k);
  return (it == m.end()) ? nullptr : it->second;
}

double scalar(const RecMap &m, const std::string &k, double dflt) {
  auto it = m.find(k);
  if (it == m.end()) return dflt;
  if (it->second->ndims == 0) return it->second->scalar;
  return it->second->data1d.empty() ? dflt : it->second->data1d[0];
}

} // namespace

class SoilHydroValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;

  static void SetUpTestSuite() {
    std::string path = ELMXX_SOILHYDRO_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();
    reader_ = std::make_unique<DiagnosticReader>(path);
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) GTEST_SKIP() << "soilhydro diagnostic binary not available";
  }

  /// Worst-case trackers, reported by the sweep so the bound stays honest.
  struct Worst {
    double rel = 0.0;
    double got = 0.0, ref = 0.0;
    int ts = -1, col = -1, lyr = -1;
    std::string field;
    /// A replay over a column where the kernel happens to do nothing compares
    /// zeros to zeros and passes vacuously. `moved` counts the comparisons
    /// where ELM's own output differs from its own input, i.e. where the
    /// kernel had to do something; the sweep asserts on it.
    int moved = 0;
    void offer(double a, double e, const std::string &f, int t, int c, int l = -1,
               double in_val = 0.0, bool have_in = false) {
      if (std::fabs(e) >= SPVAL_SENTINEL) return;
      if (have_in && e != in_val) ++moved;
      const double denom = std::max(std::fabs(e), ATOL);
      const double r = std::fabs(a - e) / denom;
      if (r > rel) { rel = r; got = a; ref = e; field = f; ts = t; col = c; lyr = l; }
    }
    std::string str() const {
      std::string s = "worst rel " + std::to_string(rel) + " on " + field +
                      " at ts " + std::to_string(ts) + " col " + std::to_string(col);
      if (lyr >= 0) s += " layer " + std::to_string(lyr);
      s += "  (ELM " + std::to_string(ref) + ", ELMxx " + std::to_string(got) + ")";
      return s;
    }
  };

  /// Build a SoilHydrologyData with its own allocations, seeded from the
  /// recorded `<routine>_in` state. Nothing here aliases model state: the
  /// coupled path builds this struct as a view over naturalCol, and the whole
  /// point of a replay is to drive the same kernel off ELM's numbers instead.
  static SoilHydrologyData build(const RecMap &in, int &nc_out) {
    SoilHydrologyData d;

    auto snl_v = veci(in, "snl");
    const int nc = static_cast<int>(snl_v.size());
    nc_out = nc;

    auto filt = veci(in, "filter_hydrologyc");
    const int nfc = static_cast<int>(filt.size());

    d.numCols = nc;
    d.numFilterC = nfc;
    d.dtime = scalar(in, "dtime", 1800.0);
    d.origflag = static_cast<int>(std::lround(scalar(in, "origflag", 0.0)));
    d.h2osfcflag = static_cast<int>(std::lround(scalar(in, "h2osfcflag", 1.0)));
    // Not recorded because they are compile-time constants on both sides:
    // e_ice is elm_varcon's 6.0, watmin 0.01 mm, pondmx 0.0 mm. Kept here
    // rather than defaulted inside the kernel so a change on either side
    // shows up as a test failure and not as a silent drift.
    d.e_ice = 6.0;
    d.watmin = 0.01;
    d.pondmx = 0.0;
    d.rsub_top_globalmax = scalar(in, "rsub_top_globalmax", 10.0);

    d.filter_hydrologyc = Array1DI4("filter_hydrologyc", std::max(nfc, 1));
    d.nlevbed = Array1DI4("nlevbed", nc);
    d.snl = Array1DI4("snl", nc);

    d.dz = Array2DReal("dz", nc, NLEVGRND);
    d.z = Array2DReal("z", nc, NLEVGRND);
    d.zi = Array2DReal("zi", nc, NLEVGRND + 1);

    d.watsat = Array2DReal("watsat", nc, NLEVGRND);
    d.sucsat = Array2DReal("sucsat", nc, NLEVGRND);
    d.bsw = Array2DReal("bsw", nc, NLEVGRND);
    d.hksat = Array2DReal("hksat", nc, NLEVGRND);
    d.eff_porosity = Array2DReal("eff_porosity", nc, NLEVGRND);
    d.hkdepth = Array1DReal("hkdepth", nc);
    d.topo_slope = Array1DReal("topo_slope", nc);

    d.h2osoi_liq = Array2DReal("h2osoi_liq", nc, NLEVGRND);
    d.h2osoi_ice = Array2DReal("h2osoi_ice", nc, NLEVGRND);
    d.h2osoi_vol = Array2DReal("h2osoi_vol", nc, NLEVGRND);
    d.icefrac = Array2DReal("icefrac", nc, NLEVGRND);
    d.t_soisno = Array2DReal("t_soisno", nc, NLEVGRND);
    d.zwt = Array1DReal("zwt", nc);
    d.zwt_perched = Array1DReal("zwt_perched", nc);
    d.frost_table = Array1DReal("frost_table", nc);
    d.wa = Array1DReal("wa", nc);
    d.h2osfc = Array1DReal("h2osfc", nc);

    d.qcharge = Array1DReal("qcharge", nc);
    d.frac_h2osfc = Array1DReal("frac_h2osfc", nc);
    d.qflx_dew_grnd = Array1DReal("qflx_dew_grnd", nc);
    d.qflx_dew_snow = Array1DReal("qflx_dew_snow", nc);
    d.qflx_sub_snow = Array1DReal("qflx_sub_snow", nc);
    d.qflx_drain = Array1DReal("qflx_drain", nc);
    d.qflx_drain_perched = Array1DReal("qflx_drain_perched", nc);
    d.qflx_rsub_sat = Array1DReal("qflx_rsub_sat", nc);
    d.qflx_lnd2ocn = Array1DReal("qflx_lnd2ocn", nc);
    d.qflx_qrgwl = Array1DReal("qflx_qrgwl", nc);
    d.qflx_snwcp_ice = Array1DReal("qflx_snwcp_ice", nc);
    d.qflx_snwcp_liq = Array1DReal("qflx_snwcp_liq", nc);

    // Fortran filters are 1-based.
    for (auto &x : filt) x -= 1;
    set1di(d.filter_hydrologyc, filt);
    set1di(d.snl, snl_v);
    set1di(d.nlevbed, veci(in, "nlevbed"));

    set2d(d.dz, rec(in, "dz"));
    set2d(d.z, rec(in, "z"));
    set2d(d.zi, rec(in, "zi"));
    set2d(d.watsat, rec(in, "watsat"));
    set2d(d.sucsat, rec(in, "sucsat"));
    set2d(d.bsw, rec(in, "bsw"));
    set2d(d.hksat, rec(in, "hksat"));
    set2d(d.eff_porosity, rec(in, "eff_porosity"));
    set2d(d.h2osoi_liq, rec(in, "h2osoi_liq"));
    set2d(d.h2osoi_ice, rec(in, "h2osoi_ice"));
    set2d(d.h2osoi_vol, rec(in, "h2osoi_vol"));
    set2d(d.t_soisno, rec(in, "t_soisno"));

    set1d(d.zwt, vec1d(in, "zwt"));
    set1d(d.zwt_perched, vec1d(in, "zwt_perched"));
    set1d(d.frost_table, vec1d(in, "frost_table"));
    set1d(d.wa, vec1d(in, "wa"));
    set1d(d.h2osfc, vec1d(in, "h2osfc"));
    set1d(d.qcharge, vec1d(in, "qcharge"));
    set1d(d.frac_h2osfc, vec1d(in, "frac_h2osfc"));
    set1d(d.hkdepth, vec1d(in, "hkdepth"));
    set1d(d.topo_slope, vec1d(in, "topo_slope"));
    set1d(d.qflx_snwcp_ice, vec1d(in, "qflx_snwcp_ice"));
    set1d(d.qflx_snwcp_liq, vec1d(in, "qflx_snwcp_liq"));

    return d;
  }
};

// ── WaterTable ───────────────────────────────────────────────────────

TEST_F(SoilHydroValidation, WaterTableSweep) {
  Worst w;
  int compared = 0, steps = 0;

  for (int ts : reader_->timesteps()) {
    auto in = reader_->get_inputs("watertable", ts);
    auto out = reader_->get_outputs("watertable", ts);
    if (in.empty() || out.empty()) continue;
    if (veci(in, "snl").empty()) continue;

    int nc = 0;
    auto d = build(in, nc);
    if (nc == 0 || d.numFilterC == 0) continue;
    ++steps;

    Kokkos::fence();
    ELMXX::WaterTableColumn(d);
    Kokkos::fence();

    auto filt = veci(in, "filter_hydrologyc");
    for (int f = 0; f < static_cast<int>(filt.size()); ++f) {
      const int c = filt[f] - 1; // back to 0-based for indexing the reference
      for (const char *fld : {"zwt", "zwt_perched", "frost_table", "wa",
                              "qcharge", "h2osfc", "qflx_drain",
                              "qflx_drain_perched", "qflx_rsub_sat"}) {
        auto ref = vec1d(out, fld);
        if (ref.empty()) continue;
        double got = 0.0;
        if (!std::strcmp(fld, "zwt")) got = get1d(d.zwt, c);
        else if (!std::strcmp(fld, "zwt_perched")) got = get1d(d.zwt_perched, c);
        else if (!std::strcmp(fld, "frost_table")) got = get1d(d.frost_table, c);
        else if (!std::strcmp(fld, "wa")) got = get1d(d.wa, c);
        else if (!std::strcmp(fld, "qcharge")) got = get1d(d.qcharge, c);
        else if (!std::strcmp(fld, "h2osfc")) got = get1d(d.h2osfc, c);
        else if (!std::strcmp(fld, "qflx_drain")) got = get1d(d.qflx_drain, c);
        else if (!std::strcmp(fld, "qflx_drain_perched")) got = get1d(d.qflx_drain_perched, c);
        else got = get1d(d.qflx_rsub_sat, c);
        auto inv = vec1d(in, fld);
        w.offer(got, ref[c], fld, ts, c, -1,
                inv.empty() ? 0.0 : inv[c], !inv.empty());
        ++compared;
      }
      // ELM's WaterTable ends with a dew/sublimation renewal of soil layer 1
      // (SoilHydrologyMod.F90:1136-1155), gated on snl == 0. ELMxx does NOT
      // have it here, deliberately: the identical block already runs in
      // SurfaceRunoffInfiltration's SurfRun_DewSublimation pass, added to fix G9, and doing
      // both would double dew into the top soil layer every step (recorded in
      // the port's own commit message, e8f8032). So layer 1 is excluded from
      // this comparison exactly where ELM's block is active. Everything below
      // layer 1, and layer 1 itself whenever there is snow, is still asserted.
      const int snl_c = veci(in, "snl").at(c);
      for (const char *fld : {"h2osoi_liq", "h2osoi_ice"}) {
        const DiagRecord *r = rec(out, fld);
        const DiagRecord *ri = rec(in, fld);
        if (!r) continue;
        auto got = get2drow(!std::strcmp(fld, "h2osoi_liq") ? d.h2osoi_liq
                                                            : d.h2osoi_ice,
                            c, NLEVGRND);
        for (int j = 0; j < std::min(r->n2, NLEVGRND); ++j) {
          if (j == 0 && snl_c == 0) continue;   // see the note above
          w.offer(got[j], r->data2d[c * r->n2 + j], fld, ts, c, j,
                  ri ? ri->data2d[c * ri->n2 + j] : 0.0, ri != nullptr);
          ++compared;
        }
      }
    }
  }

  ASSERT_GT(steps, 0) << "no watertable records found in the binary";
  std::cout << "  WaterTable: " << steps << " steps, " << compared
            << " comparisons, " << w.moved << " of them on a value the kernel"
            << " actually moved\n  " << w.str() << "\n";
  EXPECT_GT(w.moved, 0) << "vacuous replay: ELM's outputs never differ from "
                           "its inputs, so nothing was actually tested";
  EXPECT_LT(w.rel, RTOL) << w.str();
}

// ── Drainage ─────────────────────────────────────────────────────────

TEST_F(SoilHydroValidation, DrainageSweep) {
  Worst w;
  int compared = 0, steps = 0;

  for (int ts : reader_->timesteps()) {
    auto in = reader_->get_inputs("drainage", ts);
    auto out = reader_->get_outputs("drainage", ts);
    if (in.empty() || out.empty()) continue;
    if (veci(in, "snl").empty()) continue;

    int nc = 0;
    auto d = build(in, nc);
    if (nc == 0 || d.numFilterC == 0) continue;
    ++steps;

    Kokkos::fence();
    ELMXX::DrainageColumn(d);
    Kokkos::fence();

    auto filt = veci(in, "filter_hydrologyc");
    for (int f = 0; f < static_cast<int>(filt.size()); ++f) {
      const int c = filt[f] - 1;
      for (const char *fld : {"zwt", "zwt_perched", "frost_table", "wa",
                              "h2osfc", "qflx_drain", "qflx_drain_perched",
                              "qflx_rsub_sat", "qflx_qrgwl"}) {
        auto ref = vec1d(out, fld);
        if (ref.empty()) continue;
        double got = 0.0;
        if (!std::strcmp(fld, "zwt")) got = get1d(d.zwt, c);
        else if (!std::strcmp(fld, "zwt_perched")) got = get1d(d.zwt_perched, c);
        else if (!std::strcmp(fld, "frost_table")) got = get1d(d.frost_table, c);
        else if (!std::strcmp(fld, "wa")) got = get1d(d.wa, c);
        else if (!std::strcmp(fld, "h2osfc")) got = get1d(d.h2osfc, c);
        else if (!std::strcmp(fld, "qflx_drain")) got = get1d(d.qflx_drain, c);
        else if (!std::strcmp(fld, "qflx_drain_perched")) got = get1d(d.qflx_drain_perched, c);
        else if (!std::strcmp(fld, "qflx_rsub_sat")) got = get1d(d.qflx_rsub_sat, c);
        else got = get1d(d.qflx_qrgwl, c);
        auto inv = vec1d(in, fld);
        w.offer(got, ref[c], fld, ts, c, -1,
                inv.empty() ? 0.0 : inv[c], !inv.empty());
        ++compared;
      }
      for (const char *fld : {"h2osoi_liq", "h2osoi_ice", "icefrac"}) {
        const DiagRecord *r = rec(out, fld);
        const DiagRecord *ri = rec(in, fld);
        if (!r) continue;
        auto &view = !std::strcmp(fld, "h2osoi_liq") ? d.h2osoi_liq
                   : !std::strcmp(fld, "h2osoi_ice") ? d.h2osoi_ice
                                                     : d.icefrac;
        auto got = get2drow(view, c, NLEVGRND);
        for (int j = 0; j < std::min(r->n2, NLEVGRND); ++j) {
          w.offer(got[j], r->data2d[c * r->n2 + j], fld, ts, c, j,
                  ri ? ri->data2d[c * ri->n2 + j] : 0.0, ri != nullptr);
          ++compared;
        }
      }
    }
  }

  ASSERT_GT(steps, 0) << "no drainage records found in the binary";
  std::cout << "  Drainage: " << steps << " steps, " << compared
            << " comparisons, " << w.moved << " of them on a value the kernel"
            << " actually moved\n  " << w.str() << "\n";
  EXPECT_GT(w.moved, 0) << "vacuous replay: ELM's outputs never differ from "
                           "its inputs, so nothing was actually tested";
  EXPECT_LT(w.rel, RTOL) << w.str();
}

// ── Negative control ─────────────────────────────────────────────────
//
// A replay that passes proves nothing unless it can fail. Perturbing the
// water table by 1 mm on input must move zwt on output; if it does not, the
// kernel is not reading what the test thinks it is.

TEST_F(SoilHydroValidation, DrainageNegativeControl) {
  bool ran = false;
  for (int ts : reader_->timesteps()) {
    auto in = reader_->get_inputs("drainage", ts);
    auto out = reader_->get_outputs("drainage", ts);
    if (in.empty() || out.empty() || veci(in, "snl").empty()) continue;
    auto ref = vec1d(out, "zwt");
    if (ref.empty()) continue;

    int nc = 0;
    auto d = build(in, nc);
    if (nc == 0 || d.numFilterC == 0) continue;

    auto filt = veci(in, "filter_hydrologyc");
    const int c = filt[0] - 1;

    // Baseline
    ELMXX::DrainageColumn(d);
    Kokkos::fence();
    const double clean = get1d(d.zwt, c);

    // Perturbed: same inputs, zwt shifted by 1 mm
    int nc2 = 0;
    auto p = build(in, nc2);
    {
      auto h = Kokkos::create_mirror_view(p.zwt);
      Kokkos::deep_copy(h, p.zwt);
      h(c) += 1.0e-3;
      Kokkos::deep_copy(p.zwt, h);
    }
    ELMXX::DrainageColumn(p);
    Kokkos::fence();
    const double dirty = get1d(p.zwt, c);

    EXPECT_NE(clean, dirty)
        << "ts " << ts << ": a 1 mm zwt perturbation did not change the "
        << "Drainage result — the kernel is not reading d.zwt";
    ran = true;
    break;
  }
  EXPECT_TRUE(ran) << "negative control found no usable timestep";
}

TEST_F(SoilHydroValidation, WaterTableNegativeControl) {
  // qcharge is WaterTable's whole reason for existing -- it is the aquifer
  // recharge SoilWater hands it. If perturbing it does not move zwt or wa,
  // the replay is seeding a view the kernel does not read, and every "0.0
  // worst error" above would be measuring nothing.
  bool ran = false;
  for (int ts : reader_->timesteps()) {
    auto in = reader_->get_inputs("watertable", ts);
    auto out = reader_->get_outputs("watertable", ts);
    if (in.empty() || out.empty() || veci(in, "snl").empty()) continue;
    if (vec1d(out, "zwt").empty()) continue;

    int nc = 0;
    auto d = build(in, nc);
    if (nc == 0 || d.numFilterC == 0) continue;
    const int c = veci(in, "filter_hydrologyc")[0] - 1;

    ELMXX::WaterTableColumn(d);
    Kokkos::fence();
    const double zwt_clean = get1d(d.zwt, c);
    const double wa_clean = get1d(d.wa, c);

    int nc2 = 0;
    auto p = build(in, nc2);
    {
      auto h = Kokkos::create_mirror_view(p.qcharge);
      Kokkos::deep_copy(h, p.qcharge);
      h(c) += 1.0e-6;   // mm/s, a millimetre of recharge over ~17 minutes
      Kokkos::deep_copy(p.qcharge, h);
    }
    ELMXX::WaterTableColumn(p);
    Kokkos::fence();

    EXPECT_TRUE(get1d(p.zwt, c) != zwt_clean || get1d(p.wa, c) != wa_clean)
        << "ts " << ts << ": a 1e-6 mm/s qcharge perturbation moved neither "
        << "zwt nor wa -- WaterTable is not reading d.qcharge";
    ran = true;
    break;
  }
  EXPECT_TRUE(ran) << "negative control found no usable timestep";
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
