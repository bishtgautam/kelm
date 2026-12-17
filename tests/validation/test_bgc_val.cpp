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

DecompFluxOut ReplayDecompFlux(const BgcRecording &rec, int ts, int kc, double cn_scale) {
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  KELM::DecompCascadeCon con{};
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
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  const int nfull = rec.n2(ts, s2, "col_cf%w_scalar");
  std::vector<double> cp(nlev * NP), np(nlev * NP), pp(nlev * NP), dk(nlev * NP), rf(nlev * NT),
      pf(nlev * NT), fpi(nlev), fpip(nlev), wsc(nlev);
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
    fpi[j] = rec.d2(ts, s3, "cnstate_vars%fpi_vr_col")[kc * nfull + j];
    fpip[j] = rec.d2(ts, s3, "cnstate_vars%fpi_p_vr_col")[kc * nfull + j];
    wsc[j] = rec.d2(ts, s2, "col_cf%w_scalar")[kc * nfull + j];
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
std::vector<std::vector<double>> ReplayNitrif(const BgcRecording &rec, int ts, int kc, double a_scale) {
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
             co2s = lay(s2, "ch4_vars%conc_o2_sat_col", nf, 0), phr = lay(s3, "col_cf%phr_vr", nf, 0),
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
