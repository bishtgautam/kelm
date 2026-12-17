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
/// Group (b), bgc_s1 -> bgc_s2 (decomp_rate_constants_cn):
///   - t_scalar, w_scalar, o_scalar and decomp_k of all 8 pools on every
///     soil column and decomposing layer, and scalaravg_col (the AD year
///     branches: reset < 20, accumulate 20-39, divide >= 40);
///   - a negative control: Q10_hr * (1 + 1e-6) must move decomp_k;
///   - decomp_vertprofiles: leaf, fine-root, coarse-root and stem profiles
///     on every soil patch, N fixation, N and P deposition profiles on every
///     soil column, all nlevdecomp_full layers (needs bgc_sN:nlevbed and
///     bgc_init:pft% records);
///   - Allocation1_PlantNPDemand (TotalNPDemand + p2c): potential GPP, the
///     maintenance-respiration split, allometry, retranslocation and plant
///     N/P demand on every soil patch, and the column demand.
/// Its biophysical inputs (t_soisno, sucsat, soilpsi) are bgc_s0's: group
/// (a) does not change them. Skipped on recordings older than the
/// bgc_init:zsoi record.
///
/// Group (c), bgc_s2 -> bgc_s3 (SoilLittDecompAlloc, SoilLittDecompAlloc2):
///   - SoilLittDecompAlloc's potential and actual fluxes, the latter on
///     ELM's fpi_vr/fpi_p_vr;
///   - nitrif_denitrif;
///   - Allocation2_ResolveNPLimit (RD), on the potential pmnf/pmpf;
///   - all of SoilLittDecompAlloc chained, reading nothing from bgc_s3,
///     with SoilLittDecompAlloc2's column mineralization sums.
///   - PlantCNPAlloc_RD (phase 3, in SoilLittDecompAlloc2): DistributeN_RD
///     per soil patch and the rescale of the column uptake, on Allocation2's
///     replayed fpg/fpg_p and uptake (the rescaled fields are graded here). exp(-X) fields
/// (anaerobic_frac, pot_f_denit_vr, f_denit_vr) are graded on ln(value),
/// cancelling N immobilization against potential_immob_vr, fractions
/// absolutely. KELM_BGC_DEBUG=1 prints each Allocation2 mismatch.
///
/// The recordings are single-cell (1x1_brazil), so every column's gridcell
/// is the one gridcell; the recorder does not write col_pp%gridcell.
///
/// The binaries are KELM_BGC_DIAG_BINARY_PATHS, '|'-separated; by default
/// the in-repo cuts tests/data/bgc_ref_*.bin (tools/cut_bgc_binary.py).

#include "biogeochem/AllocationImpl.h"
#include "biogeochem/DecompCascadeCNImpl.h"
#include "biogeochem/MaintenanceRespImpl.h"
#include "biogeochem/NitrifDenitrifImpl.h"
#include "biogeochem/NitrogenDynamicsImpl.h"
#include "biogeochem/PhosphorusDynamicsImpl.h"
#include "biogeochem/SoilLittDecompImpl.h"
#include "biogeochem/VerticalProfileImpl.h"
#include "utils/DiagnosticReader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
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
  /// Error relative to max(|e|, scale): for a quantity that is a small
  /// difference of terms of size scale.
  void AddScaled(const std::string &name, double a, double e, double scale) {
    const double r = (a == e) ? 0.0 : std::abs(a - e) / std::max({1.0e-300, std::abs(e), std::abs(scale)});
    ++n;
    for (auto &kv : v)
      if (kv.first == name) { kv.second = std::max(kv.second, r); return; }
    v.emplace_back(name, r);
  }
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

  // Negative control: a Q10 change of 1e-6 must move fine-root respiration
  // (on the cold start, fine roots are zero until they grow: try each step).
  double moved = 0.0;
  for (int ts : steps) {
    const int np = static_cast<int>(rec.i(ts, "bgc_s0", "soilp").size());
    for (int k = 0; k < np; ++k)
      moved = std::max(moved, RelErr(ReplayMr(rec, ts, k, q10 * (1.0 + 1.0e-6)).froot_mr,
                                     rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]));
    if (moved > 100.0 * RTOL) break;
  }
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control did not move froot_mr";
}

/// decomp_rate_constants_cn of soil column kc at step ts.
struct DecompOut {
  std::vector<double> t_scalar, w_scalar, o_scalar, scalaravg, decomp_k;
};

DecompOut ReplayDecomp(const BgcRecording &rec, int ts, int kc, double q10_scale) {
  KELM::DecompRateParamsCN p{};
  p.k_l1 = rec.param("dcn%k_l1_cn");
  p.k_l2 = rec.param("dcn%k_l2_cn");
  p.k_l3 = rec.param("dcn%k_l3_cn");
  p.k_s1 = rec.param("dcn%k_s1_cn");
  p.k_s2 = rec.param("dcn%k_s2_cn");
  p.k_s3 = rec.param("dcn%k_s3_cn");
  p.k_s4 = rec.param("dcn%k_s4_cn");
  p.k_frag = rec.param("dcn%k_frag_cn");
  p.minpsi = rec.param("dcn%minpsi_cn");
  p.q10 = rec.param("share%Q10_hr") * q10_scale;
  p.froz_q10 = rec.param("share%froz_q10");
  p.decomp_depth_efolding = rec.param("share%decomp_depth_efolding");
  p.mino2lim = rec.param("share%mino2lim");
  for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q) {
    p.spinup_vector[q] = rec.param1("dcn%spinup_vector")[q];
    p.spinup_factor[q] = rec.param1("dcc%spinup_factor")[q + 1];  // ELM allocates 0:ndecomp_pools
  }
  p.anoxia = rec.param("anoxia") != 0.0;
  p.anoxia_wtsat = rec.param("anoxia_wtsat") != 0.0;

  const int nlevdecomp = static_cast<int>(rec.param("nlevdecomp"));
  const int nfull = static_cast<int>(rec.param("nlevdecomp_full"));
  const std::string s0 = "bgc_s0", s1 = "bgc_s1";
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int ngrnd = rec.n2(ts, s0, "soilstate_vars%sucsat_col");
  const int nsoi = rec.n2(ts, s1, "ch4_vars%o2stress_unsat_col");
  std::vector<double> tsoi(nlevdecomp), sucsat(nlevdecomp), soilpsi(nlevdecomp),
      o2u(nlevdecomp), o2s(nlevdecomp);
  for (int j = 0; j < nlevdecomp; ++j) {
    tsoi[j] = rec.d2(ts, s0, "col_es%t_soisno")[kc * ntot + (ntot - ngrnd) + j];
    sucsat[j] = rec.d2(ts, s0, "soilstate_vars%sucsat_col")[kc * ngrnd + j];
    soilpsi[j] = rec.d2(ts, s0, "soilstate_vars%soilpsi_col")[kc * ngrnd + j];
    o2u[j] = rec.d2(ts, s1, "ch4_vars%o2stress_unsat_col")[kc * nsoi + j];
    o2s[j] = rec.d2(ts, s1, "ch4_vars%o2stress_sat_col")[kc * nsoi + j];
  }
  DecompOut o;
  o.t_scalar.assign(nlevdecomp, 0.0);
  o.w_scalar.assign(nlevdecomp, 0.0);
  o.o_scalar.assign(nlevdecomp, 0.0);
  o.decomp_k.assign(nlevdecomp * KELM::DECOMP_CN_NPOOLS, 0.0);
  o.scalaravg.assign(nfull, 0.0);
  for (int j = 0; j < nfull; ++j)
    o.scalaravg[j] = rec.d2(ts, s1, "cnstate_vars%scalaravg_col")[kc * nfull + j];
  KELM::DecompRateConstantsCNColumn(
      p, static_cast<int>(rec.param("spinup_state")), static_cast<int>(rec.s(ts, s1, "year")),
      rec.s(ts, s1, "dt"), nlevdecomp, nfull, tsoi.data(), sucsat.data(), soilpsi.data(),
      o2u.data(), o2s.data(), rec.d(ts, s1, "ch4_vars%finundated_col")[kc],
      rec.param1("zsoi").data(), o.t_scalar.data(), o.w_scalar.data(), o.o_scalar.data(),
      o.scalaravg.data(), o.decomp_k.data());
  return o;
}

class BgcGroupB : public ::testing::TestWithParam<std::string> {};

TEST_P(BgcGroupB, DecompRateConstantsCN) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:zsoi") || rec.Steps("bgc_s1", "bgc_s2").empty())
    GTEST_SKIP() << "no group (b) records in " << GetParam();
  const auto steps = rec.Steps("bgc_s1", "bgc_s2");
  const int nlevdecomp = static_cast<int>(rec.param("nlevdecomp"));
  const int nfull = static_cast<int>(rec.param("nlevdecomp_full"));
  Worst w;
  int years[3] = {0, 0, 0};
  for (int ts : steps) {
    const int year = static_cast<int>(rec.s(ts, "bgc_s1", "year"));
    years[year < 20 ? 0 : (year < 40 ? 1 : 2)]++;
    const int nc = static_cast<int>(rec.i(ts, "bgc_s1", "soilc").size());
    for (int kc = 0; kc < nc; ++kc) {
      const DecompOut o = ReplayDecomp(rec, ts, kc, 1.0);
      for (int j = 0; j < nlevdecomp; ++j) {
        w.Add("t_scalar", o.t_scalar[j], rec.d2(ts, "bgc_s2", "col_cf%t_scalar")[kc * nfull + j]);
        w.Add("w_scalar", o.w_scalar[j], rec.d2(ts, "bgc_s2", "col_cf%w_scalar")[kc * nfull + j]);
        w.Add("o_scalar", o.o_scalar[j], rec.d2(ts, "bgc_s2", "col_cf%o_scalar")[kc * nfull + j]);
        for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q)
          w.Add("decomp_k", o.decomp_k[j * KELM::DECOMP_CN_NPOOLS + q],
                rec.d2(ts, "bgc_s2", "col_cf%decomp_k#" + std::to_string(q + 1))[kc * nfull + j]);
      }
      for (int j = 0; j < nfull; ++j)
        w.Add("scalaravg", o.scalaravg[j],
              rec.d2(ts, "bgc_s2", "cnstate_vars%scalaravg_col")[kc * nfull + j]);
    }
  }
  w.Print(GetParam() + ": " + std::to_string(steps.size()) + " steps, spinup_state " +
          std::to_string(static_cast<int>(rec.param("spinup_state"))) + ", steps by AD year branch <20/20-39/>=40: " +
          std::to_string(years[0]) + "/" + std::to_string(years[1]) + "/" + std::to_string(years[2]));
  EXPECT_LE(w.Max(), RTOL);

  const int ts = steps[steps.size() / 2];
  const DecompOut o = ReplayDecomp(rec, ts, 0, 1.0 + 1.0e-6);
  EXPECT_GT(RelErr(o.decomp_k[4], rec.d2(ts, "bgc_s2", "col_cf%decomp_k#5")[0]), 100.0 * RTOL)
      << "negative control did not move decomp_k";
}

TEST_P(BgcGroupB, DecompVertProfiles) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:pft%rootprof_beta") || rec.Steps("bgc_s1", "bgc_s2").empty())
    GTEST_SKIP() << "no decomp_vertprofiles records in " << GetParam();
  const auto steps = rec.Steps("bgc_s1", "bgc_s2");
  const int nlevdecomp = static_cast<int>(rec.param("nlevdecomp"));
  const int nfull = static_cast<int>(rec.param("nlevdecomp_full"));
  KELM::VertProfileParams vp{};
  vp.surfprof_exp = rec.param("surfprof_exp");
  vp.rootprof_exp = rec.param("rootprof_exp");
  vp.exponential_rooting_profile = rec.param("exponential_rooting_profile") != 0.0;
  vp.pftspecific_rootingprofile = rec.param("pftspecific_rootingprofile") != 0.0;
  const auto &zsoi = rec.param1("zsoi");
  const auto &zisoi = rec.param1("zisoi");  // ELM zisoi(0:), so index j is level j
  const auto &dz = rec.param1("dzsoi_decomp");
  const auto &beta = rec.param1("pft%rootprof_beta");  // ELM rootprof_beta(0:mxpft)
  Worst w;
  int main_branch = 0, fallback = 0;
  for (int ts : steps) {
    const std::string s0 = "bgc_s0", s1 = "bgc_s1", s2 = "bgc_s2";
    const auto &soilc = rec.i(ts, s1, "soilc");
    const auto &alt = rec.i(ts, s0, "canopystate_vars%altmax_lastyear_indx_col");
    const auto &nlevbed = rec.i(ts, s1, "nlevbed");
    const auto &itype = rec.i(ts, s1, "itype");
    const auto &pcol = rec.i(ts, s1, "patch_column");
    const auto &wtcol = rec.d(ts, s1, "wtcol");
    const int ngrnd = rec.n2(ts, s0, "soilstate_vars%rootfr_patch");
    std::vector<std::vector<double>> col_rootfr(soilc.size(), std::vector<double>(nfull, 0.0));
    for (size_t k = 0; k < itype.size(); ++k) {
      size_t kc = 0;
      while (kc < soilc.size() && soilc[kc] != pcol[k]) ++kc;
      ASSERT_LT(kc, soilc.size());
      std::vector<double> rootfr(nlevdecomp), cin(nfull), lp(nfull), fp(nfull), cp(nfull), sp(nfull);
      for (int j = 0; j < nlevdecomp; ++j)
        rootfr[j] = rec.d2(ts, s0, "soilstate_vars%rootfr_patch")[k * ngrnd + j];
      KELM::DecompVertProfilesPatch(vp, itype[k], beta[itype[k]], nlevbed[kc], alt[kc], nlevdecomp,
                                    nfull, zsoi.data(), zisoi.data(), dz.data(), rootfr.data(),
                                    cin.data(), lp.data(), fp.data(), cp.data(), sp.data());
      for (int j = 0; j < nlevdecomp; ++j)
        col_rootfr[kc][j] = col_rootfr[kc][j] + cin[j] * wtcol[k];
      for (int j = 0; j < nfull; ++j) {
        const size_t i = k * nfull + j;
        w.Add("leaf_prof", lp[j], rec.d2(ts, s2, "cnstate_vars%leaf_prof_patch")[i]);
        w.Add("froot_prof", fp[j], rec.d2(ts, s2, "cnstate_vars%froot_prof_patch")[i]);
        w.Add("croot_prof", cp[j], rec.d2(ts, s2, "cnstate_vars%croot_prof_patch")[i]);
        w.Add("stem_prof", sp[j], rec.d2(ts, s2, "cnstate_vars%stem_prof_patch")[i]);
      }
    }
    for (size_t kc = 0; kc < soilc.size(); ++kc) {
      std::vector<double> nf(nfull), nd(nfull), pd(nfull);
      KELM::DecompVertProfilesColumn(vp, nlevbed[kc], alt[kc], nlevdecomp, nfull, zsoi.data(),
                                     dz.data(), col_rootfr[kc].data(), nf.data(), nd.data(), pd.data());
      (alt[kc] > 0 ? main_branch : fallback)++;
      for (int j = 0; j < nfull; ++j) {
        const size_t i = kc * nfull + j;
        w.Add("nfixation_prof", nf[j], rec.d2(ts, s2, "cnstate_vars%nfixation_prof_col")[i]);
        w.Add("ndep_prof", nd[j], rec.d2(ts, s2, "cnstate_vars%ndep_prof_col")[i]);
        w.Add("pdep_prof", pd[j], rec.d2(ts, s2, "cnstate_vars%pdep_prof_col")[i]);
      }
    }
  }
  w.Print(GetParam() + ": decomp_vertprofiles, column-steps with altmax_lastyear_indx > 0 " +
          std::to_string(main_branch) + " / fallback " + std::to_string(fallback));
  EXPECT_LE(w.Max(), RTOL);
}

TEST_P(BgcGroupB, Allocation1PlantNPDemand) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:pft%grperc") || rec.Steps("bgc_s1", "bgc_s2").empty())
    GTEST_SKIP() << "no Allocation1 records in " << GetParam();
  const auto steps = rec.Steps("bgc_s1", "bgc_s2");
  const double dayscrecover = rec.param("alloc%dayscrecover");
  Worst w;
  int xsmr_neg = 0, curmr_lim = 0, n = 0;
  for (int ts : steps) {
    const std::string s0 = "bgc_s0", s1 = "bgc_s1", s2 = "bgc_s2";
    const auto &itype = rec.i(ts, s1, "itype");
    const auto &pcol = rec.i(ts, s1, "patch_column");
    const auto &soilc = rec.i(ts, s1, "soilc");
    const auto &wtcol = rec.d(ts, s1, "wtcol");
    const double dt = rec.s(ts, s1, "dt");
    std::vector<double> ncol(soilc.size(), 0.0), pcolsum(soilc.size(), 0.0);
    for (size_t k = 0; k < itype.size(); ++k) {
      const int ivt = itype[k];
      auto vp = [&](const std::string &m) { return rec.param1("vp%" + m)[ivt]; };
      KELM::AllocPftParams f{vp("woody"), vp("froot_leaf"), vp("croot_stem"), vp("stem_leaf"),
                             vp("flivewd"), rec.param1("pft%grperc")[ivt], vp("leafcn"),
                             vp("frootcn"), vp("livewdcn"), vp("deadwdcn"), vp("leafcp"),
                             vp("frootcp"), vp("livewdcp"), vp("deadwdcp")};
      auto in = [&](const std::string &tag, const std::string &m) { return rec.d(ts, tag, m)[k]; };
      KELM::NPDemandPatch st{};
      st.psnsun = in(s0, "photosyns_vars%psnsun_patch");
      st.psnsha = in(s0, "photosyns_vars%psnsha_patch");
      st.laisun = in(s0, "canopystate_vars%laisun_patch");
      st.laisha = in(s0, "canopystate_vars%laisha_patch");
      st.leafc = in(s1, "veg_cs%leafc");
      st.xsmrpool = in(s1, "veg_cs%xsmrpool");
      st.leaf_mr = in(s1, "veg_cf%leaf_mr");
      st.froot_mr = in(s1, "veg_cf%froot_mr");
      st.livestem_mr = in(s1, "veg_cf%livestem_mr");
      st.livecroot_mr = in(s1, "veg_cf%livecroot_mr");
      st.grain_mr = in(s1, "veg_cf%grain_mr");
      st.annsum_npp = in(s1, "veg_cf%annsum_npp");
      st.retransn = in(s1, "veg_ns%retransn");
      st.retransp = in(s1, "veg_ps%retransp");
      st.annsum_potential_gpp = in(s1, "cnstate_vars%annsum_potential_gpp_patch");
      st.annmax_retransn = in(s1, "cnstate_vars%annmax_retransn_patch");
      st.annmax_retransp = in(s1, "cnstate_vars%annmax_retransp_patch");
      st.tempsum_potential_gpp = in(s1, "cnstate_vars%tempsum_potential_gpp_patch");
      st.tempmax_retransn = in(s1, "cnstate_vars%tempmax_retransn_patch");
      st.tempmax_retransp = in(s1, "cnstate_vars%tempmax_retransp_patch");
      st.xsmrpool_recover = in(s1, "veg_cf%xsmrpool_recover");
      st.cpool_to_xsmrpool = in(s1, "veg_cf%cpool_to_xsmrpool");
      KELM::TotalNPDemandPatch(f, dayscrecover, dt, st);
      ++n;
      if (st.xsmrpool < 0.0) ++xsmr_neg;
      if (st.leaf_xsmr != 0.0) ++curmr_lim;
      auto g = [&](const std::string &name, double a, const std::string &m) {
        w.Add(name, a, rec.d(ts, s2, m)[k]);
      };
      g("psnsun_to_cpool", st.psnsun_to_cpool, "veg_cf%psnsun_to_cpool");
      g("psnshade_to_cpool", st.psnshade_to_cpool, "veg_cf%psnshade_to_cpool");
      g("gpp", st.gpp, "veg_cf%gpp_before_downreg");
      g("benefit_pgpp_pleafc", st.benefit_pgpp_pleafc, "veg_ns%benefit_pgpp_pleafc");
      g("availc", st.availc, "veg_cf%availc");
      g("curmr", st.leaf_curmr, "veg_cf%leaf_curmr");
      g("curmr", st.froot_curmr, "veg_cf%froot_curmr");
      g("curmr", st.livestem_curmr, "veg_cf%livestem_curmr");
      g("curmr", st.livecroot_curmr, "veg_cf%livecroot_curmr");
      g("curmr", st.grain_curmr, "veg_cf%grain_curmr");
      g("xsmr", st.leaf_xsmr, "veg_cf%leaf_xsmr");
      g("xsmr", st.froot_xsmr, "veg_cf%froot_xsmr");
      g("xsmr", st.livestem_xsmr, "veg_cf%livestem_xsmr");
      g("xsmr", st.livecroot_xsmr, "veg_cf%livecroot_xsmr");
      g("xsmr", st.grain_xsmr, "veg_cf%grain_xsmr");
      g("xsmrpool_recover", st.xsmrpool_recover, "veg_cf%xsmrpool_recover");
      g("cpool_to_xsmrpool", st.cpool_to_xsmrpool, "veg_cf%cpool_to_xsmrpool");
      g("c_allometry", st.c_allometry, "cnstate_vars%c_allometry_patch");
      g("n_allometry", st.n_allometry, "cnstate_vars%n_allometry_patch");
      g("p_allometry", st.p_allometry, "cnstate_vars%p_allometry_patch");
      g("tempsum_potential_gpp", st.tempsum_potential_gpp, "cnstate_vars%tempsum_potential_gpp_patch");
      g("tempmax_retransn", st.tempmax_retransn, "cnstate_vars%tempmax_retransn_patch");
      g("tempmax_retransp", st.tempmax_retransp, "cnstate_vars%tempmax_retransp_patch");
      g("plant_ndemand", st.plant_ndemand, "veg_nf%plant_ndemand");
      g("plant_pdemand", st.plant_pdemand, "veg_pf%plant_pdemand");
      g("avail_retransn", st.avail_retransn, "veg_nf%avail_retransn");
      g("avail_retransp", st.avail_retransp, "veg_pf%avail_retransp");
      g("retransn_to_npool", st.retransn_to_npool, "veg_nf%retransn_to_npool");
      g("retransp_to_ppool", st.retransp_to_ppool, "veg_pf%retransp_to_ppool");
      size_t kc = 0;
      while (kc < soilc.size() && soilc[kc] != pcol[k]) ++kc;
      ASSERT_LT(kc, soilc.size());
      if (wtcol[k] > 0.0) {  // ELM: subgridAveMod :: p2c_1d_filter
        ncol[kc] = ncol[kc] + st.plant_ndemand * wtcol[k];
        pcolsum[kc] = pcolsum[kc] + st.plant_pdemand * wtcol[k];
      }
    }
    for (size_t kc = 0; kc < soilc.size(); ++kc) {
      w.Add("plant_ndemand_col", ncol[kc], rec.d(ts, s2, "col_nf%plant_ndemand")[kc]);
      w.Add("plant_pdemand_col", pcolsum[kc], rec.d(ts, s2, "col_pf%plant_pdemand")[kc]);
    }
  }
  w.Print(GetParam() + ": Allocation1, " + std::to_string(n) + " patch-steps, xsmrpool < 0 on " +
          std::to_string(xsmr_neg) + ", mr > gpp on " + std::to_string(curmr_lim));
  EXPECT_LE(w.Max(), RTOL);
}

/// Group (c), bgc_s2 -> bgc_s3: SoilLittDecompAlloc's own fluxes (its
/// potential part, then its actual part on ELM's fpi_vr/fpi_p_vr from
/// Allocation2). The decomposing pools do not change inside the span.
class BgcGroupC : public ::testing::TestWithParam<std::string> {};

struct DecompFluxOut {
  std::vector<double> pmnf, pmpf, ploss, cn, cp, pimm, pimm_p, gnmin, gpmin, phr;
  std::vector<double> hr, ctr, ntr, ptr, smn, smp, netn, netp, fphr;
};

/// SoilLittDecompAlloc's bgc_s2 inputs of soil column kc.
struct DecompColumnIn {
  KELM::DecompCascadeCon con{};
  int nlev = 0;
  std::vector<double> cp, np, pp, dk, rf, pf, wsc;
};

DecompColumnIn LoadDecompIn(const BgcRecording &rec, int ts, int kc, double cn_scale) {
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  DecompColumnIn d;
  KELM::DecompCascadeCon &con = d.con;
  KELM::SetDecompCascadeFlagsCN(con);
  const auto &donor = rec.r.get(rec.init_ts, "bgc_init:dcc%cascade_donor_pool").idata;
  const auto &recv = rec.r.get(rec.init_ts, "bgc_init:dcc%cascade_receiver_pool").idata;
  for (int k = 0; k < NT; ++k) {
    con.cascade_donor_pool[k] = donor.at(k);
    con.cascade_receiver_pool[k] = recv.at(k);
  }
  for (int l = 0; l <= NP; ++l) {
    con.initial_cn_ratio[l] = rec.param1("dcc%initial_cn_ratio")[l];
    con.initial_cp_ratio[l] = rec.param1("dcc%initial_cp_ratio")[l];
  }
  con.initial_cn_ratio[5] *= cn_scale;
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2";
  const int nfull = rec.n2(ts, s2, "col_cf%w_scalar");
  d.nlev = nlev;
  auto &cp = d.cp, &np = d.np, &pp = d.pp, &dk = d.dk, &rf = d.rf, &pf = d.pf, &wsc = d.wsc;
  for (auto *v : {&cp, &np, &pp, &dk}) v->assign(nlev * NP, 0.0);
  for (auto *v : {&rf, &pf}) v->assign(nlev * NT, 0.0);
  wsc.assign(nlev, 0.0);
  for (int j = 0; j < nlev; ++j) {
    for (int l = 1; l <= NP; ++l) {
      const std::string q = "#" + std::to_string(l);
      cp[j * NP + l - 1] = rec.d2(ts, s2, "col_cs%decomp_cpools_vr" + q)[kc * nfull + j];
      np[j * NP + l - 1] = rec.d2(ts, s2, "col_ns%decomp_npools_vr" + q)[kc * nfull + j];
      pp[j * NP + l - 1] = rec.d2(ts, s2, "col_ps%decomp_ppools_vr" + q)[kc * nfull + j];
      dk[j * NP + l - 1] = rec.d2(ts, s2, "col_cf%decomp_k" + q)[kc * nfull + j];
    }
    for (int k = 0; k < NT; ++k) {
      const std::string q = "#" + std::to_string(k + 1);
      rf[j * NT + k] = rec.d2(ts, s2, "cnstate_vars%rf_decomp_cascade_col" + q)[kc * nfull + j];
      pf[j * NT + k] = rec.d2(ts, s2, "cnstate_vars%pathfrac_decomp_cascade_col" + q)[kc * nfull + j];
    }
    wsc[j] = rec.d2(ts, s2, "col_cf%w_scalar")[kc * nfull + j];
  }
  return d;
}

DecompFluxOut ReplayDecompFlux(const BgcRecording &rec, int ts, int kc, double cn_scale) {
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  DecompColumnIn d = LoadDecompIn(rec, ts, kc, cn_scale);
  const KELM::DecompCascadeCon &con = d.con;
  const int nlev = d.nlev;
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  const int nfull = rec.n2(ts, s2, "col_cf%w_scalar");
  auto &cp = d.cp, &np = d.np, &pp = d.pp, &dk = d.dk, &rf = d.rf, &pf = d.pf, &wsc = d.wsc;
  std::vector<double> fpi(nlev), fpip(nlev);
  for (int j = 0; j < nlev; ++j) {
    fpi[j] = rec.d2(ts, s3, "cnstate_vars%fpi_vr_col")[kc * nfull + j];
    fpip[j] = rec.d2(ts, s3, "cnstate_vars%fpi_p_vr_col")[kc * nfull + j];
  }
  DecompFluxOut o;
  for (auto *v : {&o.pmnf, &o.pmpf, &o.ploss, &o.hr, &o.ctr, &o.ntr, &o.ptr, &o.smn, &o.smp})
    v->assign(nlev * NT, 0.0);
  for (auto *v : {&o.cn, &o.cp}) v->assign(nlev * NP, 0.0);
  for (auto *v : {&o.pimm, &o.pimm_p, &o.gnmin, &o.gpmin, &o.phr, &o.netn, &o.netp, &o.fphr})
    v->assign(nlev, 0.0);
  for (int j = 0; j < nlev; ++j) {
    o.netn[j] = rec.d2(ts, s2, "col_nf%net_nmin_vr")[kc * nfull + j];
    o.netp[j] = rec.d2(ts, s2, "col_pf%net_pmin_vr")[kc * nfull + j];
  }
  KELM::SoilLittDecompAllocPotentialColumn(con, nlev, cp.data(), np.data(), pp.data(), dk.data(),
                                           rf.data(), pf.data(), o.pmnf.data(), o.pmpf.data(),
                                           o.ploss.data(), o.cn.data(), o.cp.data(), o.pimm.data(),
                                           o.pimm_p.data(), o.gnmin.data(), o.gpmin.data(),
                                           o.phr.data());
  KELM::SoilLittDecompAllocActualColumn(
      con, nlev, cp.data(), np.data(), pp.data(), rf.data(), o.cn.data(), o.cp.data(), fpi.data(),
      fpip.data(), o.phr.data(), wsc.data(), o.ploss.data(), o.pmnf.data(), o.pmpf.data(),
      o.hr.data(), o.ctr.data(), o.ntr.data(), o.ptr.data(), o.smn.data(), o.smp.data(),
      o.netn.data(), o.netp.data(), o.gnmin.data(), o.gpmin.data(), o.fphr.data());
  return o;
}

TEST_P(BgcGroupC, SoilLittDecompAlloc) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:dcc%initial_cp_ratio") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no group (c) records in " << GetParam();
  constexpr int NT = KELM::DECOMP_CN_NTRANS;
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s3 = "bgc_s3";
  Worst w;
  int limited = 0, n = 0;
  for (int ts : steps) {
    const int nfull = rec.n2(ts, s3, "col_cf%phr_vr");
    const int nk = rec.n2(ts, s3, "col_nf%pmnf_decomp_cascade#1");
    const int nc = static_cast<int>(rec.i(ts, s3, "soilc").size());
    for (int kc = 0; kc < nc; ++kc) {
      const DecompFluxOut o = ReplayDecompFlux(rec, ts, kc, 1.0);
      for (int j = 0; j < nlev; ++j) {
        const int c = kc * nfull + j;
        ++n;
        if (rec.d2(ts, s3, "cnstate_vars%fpi_vr_col")[c] < 1.0 ||
            rec.d2(ts, s3, "cnstate_vars%fpi_p_vr_col")[c] < 1.0)
          ++limited;
        w.Add("potential_immob_vr", o.pimm[j], rec.d2(ts, s3, "col_nf%potential_immob_vr")[c]);
        w.Add("potential_immob_p_vr", o.pimm_p[j], rec.d2(ts, s3, "col_pf%potential_immob_p_vr")[c]);
        w.Add("phr_vr", o.phr[j], rec.d2(ts, s3, "col_cf%phr_vr")[c]);
        w.Add("net_nmin_vr", o.netn[j], rec.d2(ts, s3, "col_nf%net_nmin_vr")[c]);
        w.Add("net_pmin_vr", o.netp[j], rec.d2(ts, s3, "col_pf%net_pmin_vr")[c]);
        w.Add("gross_nmin_vr", o.gnmin[j], rec.d2(ts, s3, "col_nf%gross_nmin_vr")[c]);
        w.Add("gross_pmin_vr", o.gpmin[j], rec.d2(ts, s3, "col_pf%gross_pmin_vr")[c]);
        w.Add("fphr", o.fphr[j], rec.d2(ts, s3, "col_cf%fphr")[c]);
        for (int k = 0; k < NT; ++k) {
          const std::string q = "#" + std::to_string(k + 1);
          const int t = j * NT + k;
          w.Add("pmnf", o.pmnf[t], rec.d2(ts, s3, "col_nf%pmnf_decomp_cascade" + q)[kc * nk + j]);
          w.Add("pmpf", o.pmpf[t], rec.d2(ts, s3, "col_pf%pmpf_decomp_cascade" + q)[kc * nk + j]);
          w.Add("hr", o.hr[t], rec.d2(ts, s3, "col_cf%decomp_cascade_hr_vr" + q)[c]);
          w.Add("ctransfer", o.ctr[t], rec.d2(ts, s3, "col_cf%decomp_cascade_ctransfer_vr" + q)[c]);
          w.Add("ntransfer", o.ntr[t], rec.d2(ts, s3, "col_nf%decomp_cascade_ntransfer_vr" + q)[c]);
          w.Add("ptransfer", o.ptr[t], rec.d2(ts, s3, "col_pf%decomp_cascade_ptransfer_vr" + q)[c]);
          w.Add("sminn_flux", o.smn[t], rec.d2(ts, s3, "col_nf%decomp_cascade_sminn_flux_vr" + q)[c]);
          w.Add("sminp_flux", o.smp[t], rec.d2(ts, s3, "col_pf%decomp_cascade_sminp_flux_vr" + q)[c]);
        }
      }
    }
  }
  w.Print(GetParam() + ": SoilLittDecompAlloc, " + std::to_string(steps.size()) +
          " steps, layer-steps with fpi or fpi_p < 1: " + std::to_string(limited) + " / " +
          std::to_string(n));
  EXPECT_LE(w.Max(), RTOL);

  const int ts = steps[steps.size() / 2];
  const DecompFluxOut o = ReplayDecompFlux(rec, ts, 0, 1.0 + 1.0e-6);
  const int nk = rec.n2(ts, s3, "col_nf%pmnf_decomp_cascade#1");
  EXPECT_GT(RelErr(o.pmnf[0], rec.d2(ts, s3, "col_nf%pmnf_decomp_cascade#1")[0 * nk + 0]), 100.0 * RTOL)
      << "negative control (initial_cn_ratio of s1) did not move pmnf l1s1";
  (void)nk;
}

/// nitrif_denitrif on bgc_s0's biophysical state (unchanged up to s3),
/// bgc_s2's CH4, mineral-N and scalar members, and phr_vr from bgc_s3
/// (SoilLittDecompAlloc sets it just before). col_pp%dz is not recorded:
/// on soil columns it is dzsoi (initVertical), which equals dzsoi_decomp
/// on the decomposing layers.
std::vector<std::vector<double>> ReplayNitrif(const BgcRecording &rec, int ts, int kc, double a_scale,
                                              const std::vector<double> *phr_in = nullptr) {
  KELM::NitrifDenitrifParams p{};
  p.surface_tension_water = rec.param("nitr%surface_tension_water");
  p.rij_kro_a = rec.param("nitr%rij_kro_a") * a_scale;
  p.rij_kro_alpha = rec.param("nitr%rij_kro_alpha");
  p.rij_kro_beta = rec.param("nitr%rij_kro_beta");
  p.rij_kro_gamma = rec.param("nitr%rij_kro_gamma");
  p.rij_kro_delta = rec.param("nitr%rij_kro_delta");
  p.organic_max = rec.param("share%organic_max");
  p.anoxia_wtsat = rec.param("anoxia_wtsat") != 0.0;
  p.no_frozen_nitrif_denitrif = false;  // ELM namelist default; not set in the recording cases
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s0 = "bgc_s0", s2 = "bgc_s2", s3 = "bgc_s3";
  const int ng = rec.n2(ts, s0, "soilstate_vars%watsat_col");
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int nf = rec.n2(ts, s2, "col_cf%w_scalar");
  auto lay = [&](const std::string &tag, const std::string &m, int n, int off) {
    std::vector<double> v(nlev);
    for (int j = 0; j < nlev; ++j) v[j] = rec.d2(ts, tag, m)[kc * n + off + j];
    return v;
  };
  const auto watsat = lay(s0, "soilstate_vars%watsat_col", ng, 0), bd = lay(s0, "soilstate_vars%bd_col", ng, 0),
             watfc = lay(s0, "soilstate_vars%watfc_col", ng, 0), bsw = lay(s0, "soilstate_vars%bsw_col", ng, 0),
             cellorg = lay(s0, "soilstate_vars%cellorg_col", ng, 0),
             sucsat = lay(s0, "soilstate_vars%sucsat_col", ng, 0),
             soilpsi = lay(s0, "soilstate_vars%soilpsi_col", ng, 0),
             vol = lay(s0, "col_ws%h2osoi_vol", ng, 0), liq = lay(s0, "col_ws%h2osoi_liq", ntot, ntot - ng),
             tsoi = lay(s0, "col_es%t_soisno", ntot, ntot - ng),
             o2du = lay(s2, "ch4_vars%o2_decomp_depth_unsat_col", nf, 0),
             co2u = lay(s2, "ch4_vars%conc_o2_unsat_col", nf, 0),
             o2ds = lay(s2, "ch4_vars%o2_decomp_depth_sat_col", nf, 0),
             co2s = lay(s2, "ch4_vars%conc_o2_sat_col", nf, 0),
             phr = phr_in ? *phr_in : lay(s3, "col_cf%phr_vr", nf, 0),
             wsc = lay(s2, "col_cf%w_scalar", nf, 0), tsc = lay(s2, "col_cf%t_scalar", nf, 0),
             nh4 = lay(s2, "col_ns%smin_nh4_vr", nf, 0), no3 = lay(s2, "col_ns%smin_no3_vr", nf, 0);
  const std::vector<double> dz(rec.param1("dzsoi_decomp").begin(), rec.param1("dzsoi_decomp").begin() + nlev);
  KELM::NitrifDenitrifIn in{watsat.data(), bd.data(), watfc.data(), bsw.data(), cellorg.data(),
                            sucsat.data(), soilpsi.data(), vol.data(), liq.data(), tsoi.data(),
                            dz.data(), o2du.data(), co2u.data(), o2ds.data(), co2s.data(),
                            phr.data(), wsc.data(), tsc.data(), nh4.data(), no3.data(),
                            rec.d(ts, s2, "ch4_vars%finundated_col")[kc]};
  std::vector<std::vector<double>> out(20, std::vector<double>(nlev, 0.0));
  KELM::NitrifDenitrifOut o{out[0].data(),  out[1].data(),  out[2].data(),  out[3].data(),
                            out[4].data(),  out[5].data(),  out[6].data(),  out[7].data(),
                            out[8].data(),  out[9].data(),  out[10].data(), out[11].data(),
                            out[12].data(), out[13].data(), out[14].data(), out[15].data(),
                            out[16].data(), out[17].data(), out[18].data(), out[19].data()};
  KELM::NitrifDenitrifColumn(p, nlev, in, o);
  return out;
}

const char *const kNitrifOut[20] = {
    "r_psi", "anaerobic_frac", "smin_no3_massdens_vr", "k_nitr_t_vr", "k_nitr_ph_vr",
    "k_nitr_h2o_vr", "k_nitr_vr", "wfps_vr", "fmax_denit_carbonsubstrate_vr",
    "fmax_denit_nitrate_vr", "f_denit_base_vr", "diffus", "ratio_k1", "ratio_no3_co2",
    "soil_co2_prod", "fr_WFPS", "soil_bulkdensity", "pot_f_nit_vr", "pot_f_denit_vr",
    "n2_n2o_ratio_denit_vr"};

TEST_P(BgcGroupC, NitrifDenitrif) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:nitr%rij_kro_a") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no nitrif_denitrif records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  Worst w;
  int anaer = 0, n = 0;
  for (int ts : steps) {
    const int nf = rec.n2(ts, "bgc_s3", "col_nf%r_psi");
    const int nc = static_cast<int>(rec.i(ts, "bgc_s3", "soilc").size());
    for (int kc = 0; kc < nc; ++kc) {
      const auto out = ReplayNitrif(rec, ts, kc, 1.0);
      for (int j = 0; j < nlev; ++j) {
        ++n;
        if (out[1][j] > 0.0) ++anaer;
        for (int m = 0; m < 20; ++m) {
          const double e = rec.d2(ts, "bgc_s3", std::string("col_nf%") + kNitrifOut[m])[kc * nf + j];
          // anaerobic_frac is exp(-X) with X up to 725 on the cold start
          // (values to 8e-316): one ULP of X is 1.6e-13 of the value, so it
          // and pot_f_denit_vr (= f_denit_base * anaerobic_frac) are graded
          // on ln(value), i.e. on X.
          if ((m == 1 || m == 18) && out[m][j] > 0.0 && e > 0.0)
            w.Add(std::string(kNitrifOut[m]) + "(ln)", std::log(out[m][j]), std::log(e));
          else
            w.Add(kNitrifOut[m], out[m][j], e);
        }
      }
    }
  }
  w.Print(GetParam() + ": nitrif_denitrif, " + std::to_string(steps.size()) +
          " steps, layer-steps with anaerobic_frac > 0: " + std::to_string(anaer) + " / " + std::to_string(n));
  EXPECT_LE(w.Max(), RTOL);
  const int ts = steps[steps.size() / 2];
  const auto out = ReplayNitrif(rec, ts, 0, 1.0 + 1.0e-6);
  double moved = 0.0;
  const int nf = rec.n2(ts, "bgc_s3", "col_nf%anaerobic_frac");
  for (int j = 0; j < nlev; ++j)
    moved = std::max(moved, RelErr(out[1][j], rec.d2(ts, "bgc_s3", "col_nf%anaerobic_frac")[j + 0 * nf]));
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control (rij_kro_a) did not move anaerobic_frac";
}

/// Allocation2_ResolveNPLimit (RD) of soil column kc. pmnf/pmpf are the
/// potential values, which SoilLittDecompAlloc scales after this call, so
/// they come from SoilLittDecompAllocPotentialColumn on bgc_s2; the rest
/// from bgc_s2 (demand, mineral pools, nfixation_prof) and, unless given,
/// bgc_s3 (potential immobilization, nitrif_denitrif's outputs).
struct Alloc2Run {
  std::vector<double> lay[17];  // the Alloc2Out layer arrays, in its order
  KELM::Alloc2Out o{};
};

void ReplayAlloc2(const BgcRecording &rec, int ts, int kc, double nh4_scale,
                  const std::vector<double> &pmnf, const std::vector<double> &pmpf,
                  const std::vector<double> *pimm, const std::vector<double> *pimm_p,
                  const std::vector<double> *pfnit, const std::vector<double> *pfdenit,
                  const std::vector<double> *n2n2o, Alloc2Run &r) {
  KELM::Alloc2Params p{};
  p.compet_plant_nh4 = rec.param("alloc%compet_plant_nh4");
  p.compet_decomp_nh4 = rec.param("alloc%compet_decomp_nh4");
  p.compet_plant_no3 = rec.param("alloc%compet_plant_no3");
  p.compet_decomp_no3 = rec.param("alloc%compet_decomp_no3");
  p.compet_nit = rec.param("alloc%compet_nit");
  p.compet_denit = rec.param("alloc%compet_denit");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  const int nf = rec.n2(ts, s2, "col_ns%smin_nh4_vr");
  auto lay = [&](const std::string &tag, const std::string &m) {
    std::vector<double> v(nlev);
    for (int j = 0; j < nlev; ++j) v[j] = rec.d2(ts, tag, m)[kc * nf + j];
    return v;
  };
  static thread_local std::vector<double> nh4, no3, solp, nfix, pi, pip, fn, fd, nn;
  nh4 = lay(s2, "col_ns%smin_nh4_vr");
  for (double &x : nh4) x *= nh4_scale;
  no3 = lay(s2, "col_ns%smin_no3_vr");
  solp = lay(s2, "col_ps%solutionp_vr");
  nfix = lay(s2, "cnstate_vars%nfixation_prof_col");
  pi = pimm ? *pimm : lay(s3, "col_nf%potential_immob_vr");
  pip = pimm_p ? *pimm_p : lay(s3, "col_pf%potential_immob_p_vr");
  fn = pfnit ? *pfnit : lay(s3, "col_nf%pot_f_nit_vr");
  fd = pfdenit ? *pfdenit : lay(s3, "col_nf%pot_f_denit_vr");
  nn = n2n2o ? *n2n2o : lay(s3, "col_nf%n2_n2o_ratio_denit_vr");
  const auto &dz = rec.param1("dzsoi_decomp");
  KELM::Alloc2In in{rec.s(ts, s2, "dt"), dz.data(), rec.d(ts, s2, "col_nf%plant_ndemand")[kc],
                    rec.d(ts, s2, "col_pf%plant_pdemand")[kc], nh4.data(), no3.data(), solp.data(),
                    nfix.data(), pi.data(), pip.data(), fn.data(), fd.data(), nn.data(), pmnf.data(),
                    pmpf.data()};
  for (auto &v : r.lay) v.assign(nlev, 0.0);
  double **ptr[17] = {&r.o.col_plant_ndemand_vr, &r.o.col_plant_pdemand_vr, &r.o.actual_immob_nh4_vr,
                      &r.o.actual_immob_no3_vr, &r.o.smin_nh4_to_plant_vr, &r.o.smin_no3_to_plant_vr,
                      &r.o.f_nit_vr, &r.o.f_denit_vr, &r.o.f_n2o_nit_vr, &r.o.f_n2o_denit_vr,
                      &r.o.supplement_to_sminn_vr, &r.o.sminn_to_plant_vr, &r.o.actual_immob_vr,
                      &r.o.fpi_vr, &r.o.fpi_p_vr, &r.o.actual_immob_p_vr, &r.o.sminp_to_plant_vr};
  for (int m = 0; m < 17; ++m) *ptr[m] = r.lay[m].data();
  KELM::Allocation2ResolveNPLimitColumn(p, nlev, KELM::DECOMP_CN_NTRANS, in, r.o);
}

const char *const kAlloc2Lay[17] = {
    "col_nf%col_plant_ndemand_vr", "col_pf%col_plant_pdemand_vr", "col_nf%actual_immob_nh4_vr",
    "col_nf%actual_immob_no3_vr", "col_nf%smin_nh4_to_plant_vr", "col_nf%smin_no3_to_plant_vr",
    "col_nf%f_nit_vr", "col_nf%f_denit_vr", "col_nf%f_n2o_nit_vr", "col_nf%f_n2o_denit_vr",
    "col_nf%supplement_to_sminn_vr", "col_nf%sminn_to_plant_vr", "col_nf%actual_immob_vr",
    "cnstate_vars%fpi_vr_col", "cnstate_vars%fpi_p_vr_col", "col_pf%actual_immob_p_vr",
    "col_pf%sminp_to_plant_vr"};

/// Phase 3 (PlantCNPAlloc_RD, inside SoilLittDecompAlloc2, before bgc_s3)
/// rescales the plant uptake: sminn/sminp_to_plant and their _vr, and
/// smin_nh4/no3_to_plant_vr. Those are graded with phase 3, not here.
bool RescaledByPhase3(int m) { return m == 4 || m == 5 || m == 11 || m == 16; }

void GradeAlloc2(const BgcRecording &rec, int ts, int kc, const Alloc2Run &r, Worst &w,
                 bool ln_denit = false) {
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s3 = "bgc_s3";
  const int ni = rec.n2(ts, s3, "col_nf%potential_immob_vr");
  for (int m = 0; m < 17; ++m) {
    if (RescaledByPhase3(m)) continue;
    const int n = rec.n2(ts, s3, kAlloc2Lay[m]);
    for (int j = 0; j < nlev; ++j) {
      const double e = rec.d2(ts, s3, kAlloc2Lay[m])[kc * n + j];
      if (std::getenv("KELM_BGC_DEBUG") && RelErr(r.lay[m][j], e) > 1e-10)
        std::cout << "DBG ts " << ts << " " << kAlloc2Lay[m] << " j " << j << " kelm " << r.lay[m][j]
                  << " elm " << e << "\n";
      // The N immobilization of a P-limited layer is a difference of terms
      // of the size of potential_immob_vr (1e-8), which cancels to 1e-24 in
      // places: graded against that size.
      if (m == 2 || m == 3 || m == 12)
        w.AddScaled(kAlloc2Lay[m], r.lay[m][j], e, rec.d2(ts, s3, "col_nf%potential_immob_vr")[kc * ni + j]);
      else if (m == 13 || m == 14)  // fpi_vr, fpi_p_vr: fractions, graded absolutely
        w.AddScaled(kAlloc2Lay[m], r.lay[m][j], e, 1.0);
      else if (ln_denit && (m == 7 || m == 9) && r.lay[m][j] > 0.0 && e > 0.0)
        // f_denit_vr = pot_f_denit_vr (or its share): exp(-X) conditioned, as in NitrifDenitrif
        w.Add(std::string(kAlloc2Lay[m]) + "(ln)", std::log(r.lay[m][j]), std::log(e));
      else
        w.Add(kAlloc2Lay[m], r.lay[m][j], e);
    }
  }
  const std::pair<const char *, double> col[] = {
      {"col_nf%actual_immob", r.o.actual_immob},     {"col_nf%potential_immob", r.o.potential_immob},
      {"col_nf%actual_immob_no3", r.o.actual_immob_no3}, {"col_nf%actual_immob_nh4", r.o.actual_immob_nh4},
      {"col_pf%actual_immob_p", r.o.actual_immob_p}, {"col_pf%potential_immob_p", r.o.potential_immob_p},
      {"cnstate_vars%fpg_col", r.o.fpg},             {"cnstate_vars%fpi_col", r.o.fpi},
      {"cnstate_vars%fpg_p_col", r.o.fpg_p},         {"cnstate_vars%fpi_p_col", r.o.fpi_p}};
  for (const auto &c : col) {
    const std::string nm = c.first;
    if (nm.find("actual_immob") != std::string::npos && nm.find("_p") == std::string::npos)
      w.AddScaled(nm, c.second, rec.d(ts, s3, nm)[kc], rec.d(ts, s3, "col_nf%potential_immob")[kc]);
    else if (nm.find("cnstate_vars%fp") != std::string::npos)  // fpg, fpi, fpg_p, fpi_p: fractions
      w.AddScaled(nm, c.second, rec.d(ts, s3, nm)[kc], 1.0);
    else
      w.Add(nm, c.second, rec.d(ts, s3, nm)[kc]);
  }
}

TEST_P(BgcGroupC, Allocation2ResolveNPLimit) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:alloc%compet_nit") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no Allocation2 records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  Worst w;
  int nlim = 0, plim = 0, n = 0, nlim_nh4 = 0;
  auto potential = [&](int ts, int kc, std::vector<double> &pmnf, std::vector<double> &pmpf) {
    DecompColumnIn d = LoadDecompIn(rec, ts, kc, 1.0);
    std::vector<double> pl(nlev * NT), cn(nlev * NP), cp(nlev * NP), a(nlev), b(nlev), c(nlev), e(nlev), f(nlev);
    pmnf.assign(nlev * NT, 0.0);
    pmpf.assign(nlev * NT, 0.0);
    KELM::SoilLittDecompAllocPotentialColumn(d.con, nlev, d.cp.data(), d.np.data(), d.pp.data(),
                                             d.dk.data(), d.rf.data(), d.pf.data(), pmnf.data(),
                                             pmpf.data(), pl.data(), cn.data(), cp.data(), a.data(),
                                             b.data(), c.data(), e.data(), f.data());
  };
  for (int ts : steps) {
    const int nc = static_cast<int>(rec.i(ts, "bgc_s3", "soilc").size());
    for (int kc = 0; kc < nc; ++kc) {
      std::vector<double> pmnf, pmpf;
      potential(ts, kc, pmnf, pmpf);
      Alloc2Run r;
      ReplayAlloc2(rec, ts, kc, 1.0, pmnf, pmpf, nullptr, nullptr, nullptr, nullptr, nullptr, r);
      for (int j = 0; j < nlev; ++j) {
        ++n;
        if (r.lay[13][j] < 1.0) ++nlim;
        if (r.lay[13][j] < 1.0 &&
            rec.d2(ts, "bgc_s2", "col_ns%smin_nh4_vr")[kc * rec.n2(ts, "bgc_s2", "col_ns%smin_nh4_vr") + j] > 0.0)
          ++nlim_nh4;
        if (r.lay[14][j] < 1.0) ++plim;
      }
      GradeAlloc2(rec, ts, kc, r, w);
    }
  }
  w.Print(GetParam() + ": Allocation2, " + std::to_string(steps.size()) +
          " steps, layer-steps N-limited " + std::to_string(nlim) + ", P-limited " +
          std::to_string(plim) + " / " + std::to_string(n) + ", N-limited with NH4 > 0 " +
          std::to_string(nlim_nh4));
  EXPECT_LE(w.Max(), RTOL);
  // Negative control: smin_nh4_vr * (1 + 1e-6) must move the heterotrophs'
  // NH4 immobilization at some step with an N-limited layer. (A compet_*
  // factor cancels where the heterotrophs are the only NH4 competitor, as
  // on the cold start before plants and nitrification start.)
  double moved = 0.0;
  for (int ts : steps) {
    std::vector<double> pmnf, pmpf;
    potential(ts, 0, pmnf, pmpf);
    Alloc2Run r;
    ReplayAlloc2(rec, ts, 0, 1.0 + 1.0e-6, pmnf, pmpf, nullptr, nullptr, nullptr, nullptr, nullptr, r);
    const int ni = rec.n2(ts, "bgc_s3", "col_nf%actual_immob_nh4_vr");
    for (int j = 0; j < nlev; ++j)
      moved = std::max(moved, RelErr(r.lay[2][j], rec.d2(ts, "bgc_s3", "col_nf%actual_immob_nh4_vr")[j + 0 * ni]));
    if (moved > 100.0 * RTOL) break;
  }
  if (nlim_nh4 == 0)
    std::cout << GetParam() << ": no N-limited layer with NH4 > 0, smin_nh4_vr control not applicable\n";
  else
    EXPECT_GT(moved, 100.0 * RTOL) << "negative control (smin_nh4_vr) did not move actual_immob_nh4_vr";
}

/// All of SoilLittDecompAlloc chained on bgc_s2 (and bgc_s0's biophysics),
/// reading nothing from bgc_s3: potential fluxes, nitrif_denitrif,
/// Allocation2, actual fluxes.
TEST_P(BgcGroupC, SoilLittDecompAllocChained) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:alloc%compet_nit") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no group (c) records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  Worst w;
  for (int ts : steps) {
    const int nc = static_cast<int>(rec.i(ts, s3, "soilc").size());
    const int nfull = rec.n2(ts, s3, "col_cf%phr_vr");
    for (int kc = 0; kc < nc; ++kc) {
      DecompColumnIn d = LoadDecompIn(rec, ts, kc, 1.0);
      std::vector<double> pmnf(nlev * NT), pmpf(nlev * NT), pl(nlev * NT), cn(nlev * NP),
          cp(nlev * NP), pimm(nlev), pimmp(nlev), gn(nlev), gp(nlev), phr(nlev);
      KELM::SoilLittDecompAllocPotentialColumn(d.con, nlev, d.cp.data(), d.np.data(), d.pp.data(),
                                               d.dk.data(), d.rf.data(), d.pf.data(), pmnf.data(),
                                               pmpf.data(), pl.data(), cn.data(), cp.data(),
                                               pimm.data(), pimmp.data(), gn.data(), gp.data(), phr.data());
      const auto nit = ReplayNitrif(rec, ts, kc, 1.0, &phr);
      Alloc2Run r;
      ReplayAlloc2(rec, ts, kc, 1.0, pmnf, pmpf, &pimm, &pimmp, &nit[17], &nit[18], &nit[19], r);
      GradeAlloc2(rec, ts, kc, r, w, true);
      std::vector<double> hr(nlev * NT), ctr(nlev * NT), ntr(nlev * NT), ptr(nlev * NT), smn(nlev * NT),
          smp(nlev * NT), netn(nlev), netp(nlev), fphr(nlev);
      for (int j = 0; j < nlev; ++j) {
        netn[j] = rec.d2(ts, s2, "col_nf%net_nmin_vr")[kc * nfull + j];
        netp[j] = rec.d2(ts, s2, "col_pf%net_pmin_vr")[kc * nfull + j];
      }
      KELM::SoilLittDecompAllocActualColumn(
          d.con, nlev, d.cp.data(), d.np.data(), d.pp.data(), d.rf.data(), cn.data(), cp.data(),
          r.lay[13].data(), r.lay[14].data(), phr.data(), d.wsc.data(), pl.data(), pmnf.data(),
          pmpf.data(), hr.data(), ctr.data(), ntr.data(), ptr.data(), smn.data(), smp.data(),
          netn.data(), netp.data(), gn.data(), gp.data(), fphr.data());
      double nn, gn_c, np_c, gp_c;
      KELM::SoilLittDecompAlloc2SumsColumn(nlev, rec.param1("dzsoi_decomp").data(), netn.data(), gn.data(),
                                           netp.data(), gp.data(), nn, gn_c, np_c, gp_c);
      // net_nmin sums layers of either sign: graded against gross_nmin's size.
      w.AddScaled("net_nmin", nn, rec.d(ts, s3, "col_nf%net_nmin")[kc], rec.d(ts, s3, "col_nf%gross_nmin")[kc]);
      w.Add("gross_nmin", gn_c, rec.d(ts, s3, "col_nf%gross_nmin")[kc]);
      w.AddScaled("net_pmin", np_c, rec.d(ts, s3, "col_pf%net_pmin")[kc], rec.d(ts, s3, "col_pf%gross_pmin")[kc]);
      w.Add("gross_pmin", gp_c, rec.d(ts, s3, "col_pf%gross_pmin")[kc]);
      for (int j = 0; j < nlev; ++j) {
        const int c = kc * nfull + j;
        w.Add("net_nmin_vr", netn[j], rec.d2(ts, s3, "col_nf%net_nmin_vr")[c]);
        w.Add("net_pmin_vr", netp[j], rec.d2(ts, s3, "col_pf%net_pmin_vr")[c]);
        w.Add("gross_nmin_vr", gn[j], rec.d2(ts, s3, "col_nf%gross_nmin_vr")[c]);
        w.Add("gross_pmin_vr", gp[j], rec.d2(ts, s3, "col_pf%gross_pmin_vr")[c]);
        w.Add("fphr", fphr[j], rec.d2(ts, s3, "col_cf%fphr")[c]);
        for (int k = 0; k < NT; ++k) {
          const std::string q = "#" + std::to_string(k + 1);
          w.Add("hr", hr[j * NT + k], rec.d2(ts, s3, "col_cf%decomp_cascade_hr_vr" + q)[c]);
          w.Add("ntransfer", ntr[j * NT + k], rec.d2(ts, s3, "col_nf%decomp_cascade_ntransfer_vr" + q)[c]);
          w.Add("sminp_flux", smp[j * NT + k], rec.d2(ts, s3, "col_pf%decomp_cascade_sminp_flux_vr" + q)[c]);
        }
      }
    }
  }
  w.Print(GetParam() + ": SoilLittDecompAlloc chained, " + std::to_string(steps.size()) + " steps");
  EXPECT_LE(w.Max(), RTOL);
}

/// Phase 3: PlantCNPAlloc_RD on top of Allocation2 (replayed as in its own
/// test), then DistributeN_RD per soil patch and the column rescale.
/// Patch members not written for a PFT (woody fluxes of a non-woody PFT,
/// downreg where gpp <= 0) keep their bgc_s2 values, as in ELM.
using DnMember = std::pair<const char *, double KELM::DistributeNPatch::*>;
const DnMember kDnOut[] = {
    {"veg_nf%sminn_to_npool", &KELM::DistributeNPatch::sminn_to_npool},
    {"veg_pf%sminp_to_ppool", &KELM::DistributeNPatch::sminp_to_ppool},
    {"veg_nf%plant_nalloc", &KELM::DistributeNPatch::plant_nalloc},
    {"veg_pf%plant_palloc", &KELM::DistributeNPatch::plant_palloc},
    {"veg_cf%plant_calloc", &KELM::DistributeNPatch::plant_calloc},
    {"veg_cf%excess_cflux", &KELM::DistributeNPatch::excess_cflux},
    {"veg_nf%retransn_to_npool", &KELM::DistributeNPatch::retransn_to_npool},
    {"veg_pf%retransp_to_ppool", &KELM::DistributeNPatch::retransp_to_ppool},
    {"veg_cf%psnsun_to_cpool", &KELM::DistributeNPatch::psnsun_to_cpool},
    {"veg_cf%psnshade_to_cpool", &KELM::DistributeNPatch::psnshade_to_cpool},
    {"cnstate_vars%downreg_patch", &KELM::DistributeNPatch::downreg},
    {"veg_cf%cpool_to_leafc", &KELM::DistributeNPatch::cpool_to_leafc},
    {"veg_cf%cpool_to_leafc_storage", &KELM::DistributeNPatch::cpool_to_leafc_storage},
    {"veg_cf%cpool_to_frootc", &KELM::DistributeNPatch::cpool_to_frootc},
    {"veg_cf%cpool_to_frootc_storage", &KELM::DistributeNPatch::cpool_to_frootc_storage},
    {"veg_cf%cpool_to_livestemc", &KELM::DistributeNPatch::cpool_to_livestemc},
    {"veg_cf%cpool_to_livestemc_storage", &KELM::DistributeNPatch::cpool_to_livestemc_storage},
    {"veg_cf%cpool_to_deadstemc", &KELM::DistributeNPatch::cpool_to_deadstemc},
    {"veg_cf%cpool_to_deadstemc_storage", &KELM::DistributeNPatch::cpool_to_deadstemc_storage},
    {"veg_cf%cpool_to_livecrootc", &KELM::DistributeNPatch::cpool_to_livecrootc},
    {"veg_cf%cpool_to_livecrootc_storage", &KELM::DistributeNPatch::cpool_to_livecrootc_storage},
    {"veg_cf%cpool_to_deadcrootc", &KELM::DistributeNPatch::cpool_to_deadcrootc},
    {"veg_cf%cpool_to_deadcrootc_storage", &KELM::DistributeNPatch::cpool_to_deadcrootc_storage},
    {"veg_cf%cpool_to_gresp_storage", &KELM::DistributeNPatch::cpool_to_gresp_storage},
    {"veg_nf%npool_to_leafn", &KELM::DistributeNPatch::npool_to_leafn},
    {"veg_nf%npool_to_leafn_storage", &KELM::DistributeNPatch::npool_to_leafn_storage},
    {"veg_nf%npool_to_frootn", &KELM::DistributeNPatch::npool_to_frootn},
    {"veg_nf%npool_to_frootn_storage", &KELM::DistributeNPatch::npool_to_frootn_storage},
    {"veg_nf%npool_to_livestemn", &KELM::DistributeNPatch::npool_to_livestemn},
    {"veg_nf%npool_to_livestemn_storage", &KELM::DistributeNPatch::npool_to_livestemn_storage},
    {"veg_nf%npool_to_deadstemn", &KELM::DistributeNPatch::npool_to_deadstemn},
    {"veg_nf%npool_to_deadstemn_storage", &KELM::DistributeNPatch::npool_to_deadstemn_storage},
    {"veg_nf%npool_to_livecrootn", &KELM::DistributeNPatch::npool_to_livecrootn},
    {"veg_nf%npool_to_livecrootn_storage", &KELM::DistributeNPatch::npool_to_livecrootn_storage},
    {"veg_nf%npool_to_deadcrootn", &KELM::DistributeNPatch::npool_to_deadcrootn},
    {"veg_nf%npool_to_deadcrootn_storage", &KELM::DistributeNPatch::npool_to_deadcrootn_storage},
    {"veg_pf%ppool_to_leafp", &KELM::DistributeNPatch::ppool_to_leafp},
    {"veg_pf%ppool_to_leafp_storage", &KELM::DistributeNPatch::ppool_to_leafp_storage},
    {"veg_pf%ppool_to_frootp", &KELM::DistributeNPatch::ppool_to_frootp},
    {"veg_pf%ppool_to_frootp_storage", &KELM::DistributeNPatch::ppool_to_frootp_storage},
    {"veg_pf%ppool_to_livestemp", &KELM::DistributeNPatch::ppool_to_livestemp},
    {"veg_pf%ppool_to_livestemp_storage", &KELM::DistributeNPatch::ppool_to_livestemp_storage},
    {"veg_pf%ppool_to_deadstemp", &KELM::DistributeNPatch::ppool_to_deadstemp},
    {"veg_pf%ppool_to_deadstemp_storage", &KELM::DistributeNPatch::ppool_to_deadstemp_storage},
    {"veg_pf%ppool_to_livecrootp", &KELM::DistributeNPatch::ppool_to_livecrootp},
    {"veg_pf%ppool_to_livecrootp_storage", &KELM::DistributeNPatch::ppool_to_livecrootp_storage},
    {"veg_pf%ppool_to_deadcrootp", &KELM::DistributeNPatch::ppool_to_deadcrootp},
    {"veg_pf%ppool_to_deadcrootp_storage", &KELM::DistributeNPatch::ppool_to_deadcrootp_storage}};

TEST_P(BgcGroupC, PlantCNPAllocRD) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:pft%grpnow") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no phase-3 records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  int nstor_branch = 0, n_limited_alloc = 0, downreg_set = 0, np = 0;
  auto run = [&](double leafcn_scale, Worst &w) {
  for (int ts : steps) {
    const auto &itype = rec.i(ts, s2, "itype");
    const auto &pcol = rec.i(ts, s2, "patch_column");
    const auto &soilc = rec.i(ts, s2, "soilc");
    const auto &wtcol = rec.d(ts, s2, "wtcol");
    for (size_t kc = 0; kc < soilc.size(); ++kc) {
      DecompColumnIn d = LoadDecompIn(rec, ts, static_cast<int>(kc), 1.0);
      std::vector<double> pmnf(nlev * NT), pmpf(nlev * NT), pl(nlev * NT), cn(nlev * NP), cp(nlev * NP),
          a(nlev), b(nlev), c(nlev), e(nlev), f(nlev);
      KELM::SoilLittDecompAllocPotentialColumn(d.con, nlev, d.cp.data(), d.np.data(), d.pp.data(),
                                               d.dk.data(), d.rf.data(), d.pf.data(), pmnf.data(),
                                               pmpf.data(), pl.data(), cn.data(), cp.data(), a.data(),
                                               b.data(), c.data(), e.data(), f.data());
      Alloc2Run r;
      ReplayAlloc2(rec, ts, static_cast<int>(kc), 1.0, pmnf, pmpf, nullptr, nullptr, nullptr, nullptr,
                   nullptr, r);
      double nup = 0.0, pup = 0.0, n_new = 0.0, p_new = 0.0;
      for (size_t k = 0; k < itype.size(); ++k) {
        if (pcol[k] != soilc[kc]) continue;
        const int ivt = itype[k];
        auto vp = [&](const std::string &m) { return rec.param1("vp%" + m)[ivt]; };
        KELM::AllocPftParams fp{vp("woody"), vp("froot_leaf"), vp("croot_stem"), vp("stem_leaf"),
                                vp("flivewd"), rec.param1("pft%grperc")[ivt],
                                vp("leafcn") * leafcn_scale, vp("frootcn"), vp("livewdcn"),
                                vp("deadwdcn"), vp("leafcp"), vp("frootcp"), vp("livewdcp"),
                                vp("deadwdcp"), rec.param1("pft%grpnow")[ivt], vp("fcur"), vp("nstor"),
                                vp("br_xr")};
        auto in = [&](const std::string &m) { return rec.d(ts, s2, m)[k]; };
        KELM::DistributeNPatch st{};
        for (const auto &m : kDnOut) st.*(m.second) = in(m.first);  // unwritten members keep bgc_s2's
        st.annsum_npp = in("veg_cf%annsum_npp");
        st.plant_ndemand = in("veg_nf%plant_ndemand");
        st.plant_pdemand = in("veg_pf%plant_pdemand");
        st.fpg = r.o.fpg;
        st.fpg_p = r.o.fpg_p;
        st.c_allometry = in("cnstate_vars%c_allometry_patch");
        st.n_allometry = in("cnstate_vars%n_allometry_patch");
        st.p_allometry = in("cnstate_vars%p_allometry_patch");
        st.npool = in("veg_ns%npool");
        st.ppool = in("veg_ps%ppool");
        st.availc = in("veg_cf%availc");
        st.gpp = in("veg_cf%gpp_before_downreg");
        // PlantCNPAlloc_RD's column uptake, before DistributeN_RD (itype != noveg).
        if (ivt != 0) {
          nup = nup + st.plant_ndemand * r.o.fpg * wtcol[k];
          pup = pup + st.plant_pdemand * r.o.fpg_p * wtcol[k];
        }
        KELM::DistributeNRDPatch(fp, st);
        ++np;
        if (fp.nstor > 1e-6) ++nstor_branch;
        if (st.plant_nalloc * (st.c_allometry / st.n_allometry) <= st.plant_palloc * (st.c_allometry / st.p_allometry) + 0.0)
          ++n_limited_alloc;
        if (st.gpp > 0.0) ++downreg_set;
        if (wtcol[k] > 0.0) {  // p2c_1d_filter
          n_new = n_new + st.sminn_to_npool * wtcol[k];
          p_new = p_new + st.sminp_to_ppool * wtcol[k];
        }
        for (const auto &m : kDnOut) w.Add(m.first, st.*(m.second), rec.d(ts, s3, m.first)[k]);
      }
      w.Add("col_nf%plant_n_uptake_flux", nup, rec.d(ts, s3, "col_nf%plant_n_uptake_flux")[kc]);
      w.Add("col_pf%plant_p_uptake_flux", pup, rec.d(ts, s3, "col_pf%plant_p_uptake_flux")[kc]);
      double nto = r.o.sminn_to_plant, pto = r.o.sminp_to_plant;
      KELM::PlantCNPAllocRDRescaleColumn(nlev, n_new, p_new, nto, pto, r.lay[11].data(), r.lay[4].data(),
                                         r.lay[5].data(), r.lay[16].data());
      w.Add("col_nf%sminn_to_plant", nto, rec.d(ts, s3, "col_nf%sminn_to_plant")[kc]);
      w.Add("col_pf%sminp_to_plant", pto, rec.d(ts, s3, "col_pf%sminp_to_plant")[kc]);
      for (int m : {4, 5, 11, 16}) {
        const int n = rec.n2(ts, s3, kAlloc2Lay[m]);
        for (int j = 0; j < nlev; ++j)
          w.Add(kAlloc2Lay[m], r.lay[m][j], rec.d2(ts, s3, kAlloc2Lay[m])[kc * n + j]);
      }
    }
  }
  };
  Worst w;
  run(1.0, w);
  w.Print(GetParam() + ": PlantCNPAlloc_RD, " + std::to_string(np) + " patch-steps, nstor > 1e-6 on " +
          std::to_string(nstor_branch) + ", N-limited allocation on " + std::to_string(n_limited_alloc) +
          ", gpp > 0 on " + std::to_string(downreg_set) +
          " (nstor < 1e-6, which re-splits retranslocation, is not exercised when this is all)");
  EXPECT_LE(w.Max(), RTOL);
  // Negative control: leafcn * (1 + 1e-6) must move npool_to_leafn.
  Worst wc;
  run(1.0 + 1.0e-6, wc);
  double moved = 0.0;
  for (auto &kv : wc.v)
    if (kv.first == "veg_nf%npool_to_leafn") moved = kv.second;
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control (leafcn) did not move npool_to_leafn";
}

std::vector<std::string> Params() {
  auto p = BinaryPaths();
  if (p.empty()) p.push_back("");
  return p;
}

INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupA, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupB, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupC, ::testing::ValuesIn(Params()));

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
