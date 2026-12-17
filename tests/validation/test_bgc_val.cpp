/// @file test_bgc_val.cpp
/// Replay of ELM's BGC kernels against boundary recordings (ElmBgcDiagMod,
/// ELM_DIAG; kELM BGC plan, steps B1/B4).
///
/// ELM's recorder writes every BGC member at 14 boundaries (bgc_s0 ..
/// bgc_s13) restricted to the soil filters, plus the parameters once
/// (bgc_init:) and the clock and soil-patch topology at each boundary. A
/// kernel group is graded by feeding it the members at the boundary before
/// it and comparing its outputs with the boundary after it.
///
/// Group (a), bgc_s0 -> bgc_s1 (CNZero to decomp_rate_constants):
///   - NitrogenDeposition, PhosphorusDeposition, NitrogenFixation on every
///     soil column;
///   - MaintenanceResp on every soil patch (leaf, fine root, live stem,
///     live coarse root, grain, excess respiration);
///   - a negative control: Q10_mr * (1 + 1e-6) must move froot_mr.
///
/// The recordings are single-cell (1x1_brazil), so every column's gridcell
/// is the one gridcell; the recorder does not write col_pp%gridcell.
///
/// The binaries are KELM_BGC_DIAG_BINARY_PATHS, '|'-separated; by default
/// the in-repo cuts tests/data/bgc_ref_a_*.bin (tools/cut_bgc_binary.py).

#include "biogeochem/MaintenanceRespImpl.h"
#include "biogeochem/NitrogenDynamicsImpl.h"
#include "biogeochem/PhosphorusDynamicsImpl.h"
#include "utils/DiagnosticReader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef KELM_BGC_DIAG_BINARY_PATHS
#define KELM_BGC_DIAG_BINARY_PATHS ""
#endif

namespace {

constexpr double RTOL = 1.0e-13;

std::vector<std::string> BinaryPaths() {
  std::vector<std::string> out;
  std::stringstream ss(KELM_BGC_DIAG_BINARY_PATHS);
  std::string p;
  while (std::getline(ss, p, '|'))
    if (!p.empty() && std::ifstream(p).good()) out.push_back(p);
  return out;
}

double RelErr(double a, double e) {
  if (a == e) return 0.0;
  return std::abs(a - e) / std::max(1.0e-300, std::abs(e));
}

/// One recording: parameters, and the boundary records at each step.
struct BgcRecording {
  kelm::DiagnosticReader r;
  int init_ts = 0;
  explicit BgcRecording(const std::string &path) : r(path) {
    for (int ts : r.timesteps())
      if (Has(ts, "bgc_init:br_mr_Inst")) { init_ts = ts; break; }
  }
  bool Has(int ts, const std::string &label) const {
    try { r.get(ts, label); return true; } catch (...) { return false; }
  }
  /// Steps with both boundaries of a span recorded.
  std::vector<int> Steps(const std::string &a, const std::string &b) const {
    std::vector<int> out;
    for (int ts : r.timesteps())
      if (Has(ts, a + ":soilp") && Has(ts, b + ":soilp")) out.push_back(ts);
    return out;
  }
  const std::vector<double> &d(int ts, const std::string &tag, const std::string &m) const {
    return r.get(ts, tag + ":" + m).data1d;
  }
  const std::vector<double> &d2(int ts, const std::string &tag, const std::string &m) const {
    return r.get(ts, tag + ":" + m).data2d;
  }
  int n2(int ts, const std::string &tag, const std::string &m) const {
    return r.get(ts, tag + ":" + m).n2;
  }
  const std::vector<int32_t> &i(int ts, const std::string &tag, const std::string &m) const {
    return r.get(ts, tag + ":" + m).idata;
  }
  double s(int ts, const std::string &tag, const std::string &m) const {
    return r.get(ts, tag + ":" + m).scalar;
  }
  double param(const std::string &m) const { return r.get(init_ts, "bgc_init:" + m).scalar; }
  const std::vector<double> &param1(const std::string &m) const {
    return r.get(init_ts, "bgc_init:" + m).data1d;
  }
};

/// Worst relative error of each graded field over a recording.
struct Worst {
  std::vector<std::pair<std::string, double>> v;
  int n = 0;
  void Add(const std::string &name, double a, double e) {
    ++n;
    for (auto &kv : v)
      if (kv.first == name) { kv.second = std::max(kv.second, RelErr(a, e)); return; }
    v.emplace_back(name, RelErr(a, e));
  }
  double Max() const {
    double m = 0.0;
    for (auto &kv : v) m = std::max(m, kv.second);
    return m;
  }
  void Print(const std::string &what) const {
    std::cout << what << " (" << n << " values):";
    for (auto &kv : v) std::cout << " " << kv.first << "=" << kv.second;
    std::cout << "\n";
  }
};

struct MrOut {
  double leaf_mr = 0, froot_mr = 0, livestem_mr = 0, livecroot_mr = 0, grain_mr = 0, xr = 0;
};

/// MaintenanceResp of soil patch k at step ts, from bgc_s0's members.
MrOut ReplayMr(const BgcRecording &rec, int ts, int k, double q10) {
  const std::string s0 = "bgc_s0";
  const int ivt = rec.i(ts, s0, "itype")[k];
  const int c = rec.i(ts, s0, "patch_column")[k] - 1;  // 1-based column of the record
  // The column records are gathered over soilc: find c's position.
  const auto &soilc = rec.i(ts, s0, "soilc");
  int kc = -1;
  for (size_t q = 0; q < soilc.size(); ++q)
    if (soilc[q] - 1 == c) kc = static_cast<int>(q);
  if (kc < 0) throw std::runtime_error("patch column not in soilc");

  // t_soisno is (column, -nlevsno+1:nlevgrnd); rootfr_patch (patch, 1:nlevgrnd).
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int nlevgrnd = rec.n2(ts, s0, "soilstate_vars%rootfr_patch");
  const int nlevsno = ntot - nlevgrnd;
  std::vector<double> tsoi(nlevgrnd), rootfr(nlevgrnd);
  for (int j = 0; j < nlevgrnd; ++j) {
    tsoi[j] = rec.d2(ts, s0, "col_es%t_soisno")[kc * ntot + nlevsno + j];
    rootfr[j] = rec.d2(ts, s0, "soilstate_vars%rootfr_patch")[k * nlevgrnd + j];
  }
  MrOut o;  // CNZero
  KELM::MaintenanceRespPatch(
      rec.param("br_mr_Inst"), q10, rec.param1("vp%woody")[ivt], /*iscft=*/false,
      rec.param1("vp%br_xr")[ivt], rec.i(ts, s0, "canopystate_vars%frac_veg_nosno_patch")[k],
      rec.d(ts, s0, "canopystate_vars%laisun_patch")[k],
      rec.d(ts, s0, "canopystate_vars%laisha_patch")[k],
      rec.d(ts, s0, "photosyns_vars%lmrsun_patch")[k],
      rec.d(ts, s0, "photosyns_vars%lmrsha_patch")[k], rec.d(ts, s0, "veg_es%t_ref2m")[k],
      rec.d(ts, s0, "veg_cs%cpool")[k], rec.d(ts, s0, "veg_ns%frootn")[k],
      rec.d(ts, s0, "veg_ns%livestemn")[k], rec.d(ts, s0, "veg_ns%livecrootn")[k],
      rec.d(ts, s0, "veg_ns%grainn")[k], tsoi.data(), rootfr.data(), nlevgrnd, o.leaf_mr,
      o.froot_mr, o.livestem_mr, o.livecroot_mr, o.grain_mr, o.xr);
  return o;
}

class BgcGroupA : public ::testing::TestWithParam<std::string> {};

TEST_P(BgcGroupA, DepositionFixationMaintenanceResp) {
  BgcRecording rec(GetParam());
  const auto steps = rec.Steps("bgc_s0", "bgc_s1");
  ASSERT_FALSE(steps.empty()) << "no bgc_s0/bgc_s1 steps in " << GetParam();

  const double q10 = rec.param("share%Q10_mr");
  const double nfix_timeconst = rec.param("nfix_timeconst");
  Worst w;
  int lag_branch = 0, spval_branch = 0;
  for (int ts : steps) {
    // Columns.
    const double ndep = rec.d(ts, "bgc_s0", "atm2lnd_vars%forc_ndep_grc")[0];
    const double pdep = rec.d(ts, "bgc_s0", "atm2lnd_vars%forc_pdep_grc")[0];
    const double dayspyr = rec.s(ts, "bgc_s0", "dayspyr");
    const auto &lag = rec.d(ts, "bgc_s0", "col_cf%lag_npp");
    const auto &ann = rec.d(ts, "bgc_s0", "col_cf%annsum_npp");
    for (size_t kc = 0; kc < lag.size(); ++kc) {
      w.Add("ndep_to_sminn", KELM::NitrogenDepositionColumn(ndep),
            rec.d(ts, "bgc_s1", "col_nf%ndep_to_sminn")[kc]);
      w.Add("pdep_to_sminp", KELM::PhosphorusDepositionColumn(pdep),
            rec.d(ts, "bgc_s1", "col_pf%pdep_to_sminp")[kc]);
      w.Add("nfix_to_sminn",
            KELM::NitrogenFixationColumn(nfix_timeconst, dayspyr, lag[kc], ann[kc]),
            rec.d(ts, "bgc_s1", "col_nf%nfix_to_sminn")[kc]);
      (lag[kc] == KELM::SPVAL ? spval_branch : lag_branch)++;
    }
    // Patches.
    const int np = static_cast<int>(rec.i(ts, "bgc_s0", "soilp").size());
    for (int k = 0; k < np; ++k) {
      const MrOut o = ReplayMr(rec, ts, k, q10);
      w.Add("leaf_mr", o.leaf_mr, rec.d(ts, "bgc_s1", "veg_cf%leaf_mr")[k]);
      w.Add("froot_mr", o.froot_mr, rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]);
      w.Add("livestem_mr", o.livestem_mr, rec.d(ts, "bgc_s1", "veg_cf%livestem_mr")[k]);
      w.Add("livecroot_mr", o.livecroot_mr, rec.d(ts, "bgc_s1", "veg_cf%livecroot_mr")[k]);
      w.Add("grain_mr", o.grain_mr, rec.d(ts, "bgc_s1", "veg_cf%grain_mr")[k]);
      w.Add("xr", o.xr, rec.d(ts, "bgc_s1", "veg_cf%xr")[k]);
    }
  }
  w.Print(GetParam() + ": " + std::to_string(steps.size()) + " steps, nfix_timeconst " +
          std::to_string(nfix_timeconst) + ", lag_npp set " + std::to_string(lag_branch) +
          " / spval " + std::to_string(spval_branch));
  EXPECT_LE(w.Max(), RTOL);

  // Negative control: a Q10 change of 1e-6 must move fine-root respiration.
  const int ts = steps[steps.size() / 2];
  double moved = 0.0;
  const int np = static_cast<int>(rec.i(ts, "bgc_s0", "soilp").size());
  for (int k = 0; k < np; ++k)
    moved = std::max(moved, RelErr(ReplayMr(rec, ts, k, q10 * (1.0 + 1.0e-6)).froot_mr,
                                   rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]));
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control did not move froot_mr";
}

std::vector<std::string> Params() {
  auto p = BinaryPaths();
  if (p.empty()) p.push_back("");
  return p;
}

INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupA, ::testing::ValuesIn(Params()));

}  // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  if (BinaryPaths().empty()) {
    std::cout << "test_bgc_val: no KELM_BGC_DIAG_BINARY_PATHS binary found; skipping\n";
    return 77;
  }
  Kokkos::initialize(argc, argv);
  const int rc = RUN_ALL_TESTS();
  Kokkos::finalize();
  return rc;
}
