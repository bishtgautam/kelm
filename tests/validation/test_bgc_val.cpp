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
/// Since B3c every replay runs the container drivers (biogeochem/
/// EcosystemDyn.h): it fills bgcPatch / bgcColumn, the drivers' inputs and
/// parameters from the recording, and grades what the drivers leave in the
/// containers.
///
/// The binaries are KELM_BGC_DIAG_BINARY_PATHS, '|'-separated; by default
/// the in-repo cuts tests/data/bgc_ref_*.bin (tools/cut_bgc_binary.py).

#include "biogeochem/EcosystemDyn.h"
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
#include <stdexcept>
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

// ---------------------------------------------------------------------------
// The BGC containers in a test (B3c). Each replay fills bgcPatch/bgcColumn
// (and the drivers' inputs and parameters) from the recording, calls the
// container drivers (biogeochem/EcosystemDyn.h) and grades what they leave
// in the containers. Natural index = position in the record's soilp/soilc.
// Views are reached through host mirrors, so the test also builds for a
// device.

void Put(const KELM::Array1DReal &v, int i, double x) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  h(i) = x;
  Kokkos::deep_copy(v, h);
}
void PutI(const KELM::Array1DI4 &v, int i, int x) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  h(i) = x;
  Kokkos::deep_copy(v, h);
}
/// Row c of v from a[0 .. min(|a|, extent)).
void PutRow(const KELM::Array2DReal &v, int c, const std::vector<double> &a) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  const int n = std::min(static_cast<int>(a.size()), static_cast<int>(v.extent(1)));
  for (int j = 0; j < n; ++j) h(c, j) = a[j];
  Kokkos::deep_copy(v, h);
}
void Put3(const KELM::Array3DReal &v, int c, int j, int k, double x) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  h(c, j, k) = x;
  Kokkos::deep_copy(v, h);
}
double Get(const KELM::Array1DReal &v, int i) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  return h(i);
}
std::vector<double> GetRow(const KELM::Array2DReal &v, int c, int n) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<double> a(n);
  for (int j = 0; j < n; ++j) a[j] = h(c, j);
  return a;
}
double Get3(const KELM::Array3DReal &v, int c, int j, int k) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  return h(c, j, k);
}

/// n values of record tag:m, entity kc, row stride `stride`, from offset off.
std::vector<double> Row(const BgcRecording &rec, int ts, const std::string &tag, const std::string &m,
                        int kc, int stride, int off, int n) {
  const auto &a = rec.d2(ts, tag, m);
  std::vector<double> v(n);
  for (int j = 0; j < n; ++j) v[j] = a[kc * stride + off + j];
  return v;
}

/// The containers, inputs and parameters of one step, sized to the step's
/// soil filters, with the topology and parameters filled.
struct Bench {
  KELM::BgcDims dims;
  int np = 0, nc = 0;
  std::vector<int> pcol;  // natural column of each patch
  KELM::BgcPatchData pat;
  KELM::BgcColumnData col;
  KELM::BgcInputs in;
  KELM::BgcParams par;
  KELM::BgcClock clk;
  KELM::SoilLittDecompAllocData loc;

  Bench(const BgcRecording &rec, int ts, const std::string &tag) {
    const bool has_full = rec.Has(rec.init_ts, "bgc_init:nlevdecomp_full");
    dims.nlevdecomp_full = has_full ? static_cast<int>(rec.param("nlevdecomp_full")) : KELM::NLEVGRND;
    dims.nlevdecomp = rec.Has(rec.init_ts, "bgc_init:nlevdecomp") ? static_cast<int>(rec.param("nlevdecomp"))
                                                                   : dims.nlevdecomp_full;
    dims.ndecomp_pools = KELM::DECOMP_CN_NPOOLS;
    dims.ndecomp_cascade_transitions = KELM::DECOMP_CN_NTRANS;
    const auto &soilc = rec.i(ts, tag, "soilc");
    const auto &itype = rec.i(ts, tag, "itype");
    const auto &patch_column = rec.i(ts, tag, "patch_column");
    nc = static_cast<int>(soilc.size());
    np = static_cast<int>(itype.size());
    pat = KELM::BgcPatchData(np, dims);
    col = KELM::BgcColumnData(nc, dims);
    in = KELM::BgcInputs(np, nc);
    loc = KELM::SoilLittDecompAllocData(nc, dims);
    // Topology: a column's patches must be contiguous, as in ELM.
    pcol.assign(np, -1);
    std::vector<int> first(nc, -1), count(nc, 0);
    for (int k = 0; k < np; ++k) {
      for (int q = 0; q < nc; ++q)
        if (soilc[q] == patch_column[k]) pcol[k] = q;
      if (pcol[k] < 0) throw std::runtime_error("patch column not in soilc");
      const int c = pcol[k];
      if (first[c] < 0) first[c] = k;
      else if (first[c] + count[c] != k) throw std::runtime_error("patches of a column not contiguous");
      ++count[c];
    }
    for (int c = 0; c < nc; ++c) {
      PutI(in.col_pfirst, c, std::max(first[c], 0));
      PutI(in.col_npatches, c, count[c]);
    }
    const bool has_wt = rec.Has(ts, tag + ":wtcol");
    for (int k = 0; k < np; ++k) {
      PutI(in.patch_column, k, pcol[k]);
      PutI(in.itype, k, itype[k]);
      if (has_wt) Put(in.wtcol, k, rec.d(ts, tag, "wtcol")[k]);
    }
    FillParams(rec);
  }

  bool HasP(const BgcRecording &rec, const std::string &m) const { return rec.Has(rec.init_ts, "bgc_init:" + m); }

  void FillParams(const BgcRecording &rec) {
    const int npft = HasP(rec, "vp%woody") ? static_cast<int>(rec.param1("vp%woody").size()) : 1;
    par = KELM::BgcParams(dims.nlevdecomp_full, npft);
    par.br_mr = rec.param("br_mr_Inst");
    if (HasP(rec, "share%Q10_mr")) par.q10_mr = rec.param("share%Q10_mr");
    if (HasP(rec, "nfix_timeconst")) par.nfix_timeconst = rec.param("nfix_timeconst");
    if (HasP(rec, "alloc%dayscrecover")) par.dayscrecover = rec.param("alloc%dayscrecover");
    if (HasP(rec, "spinup_state")) par.spinup_state = static_cast<int>(rec.param("spinup_state"));
    if (HasP(rec, "dcn%k_l1_cn")) {
      KELM::DecompRateParamsCN &p = par.decomp;
      p.k_l1 = rec.param("dcn%k_l1_cn");
      p.k_l2 = rec.param("dcn%k_l2_cn");
      p.k_l3 = rec.param("dcn%k_l3_cn");
      p.k_s1 = rec.param("dcn%k_s1_cn");
      p.k_s2 = rec.param("dcn%k_s2_cn");
      p.k_s3 = rec.param("dcn%k_s3_cn");
      p.k_s4 = rec.param("dcn%k_s4_cn");
      p.k_frag = rec.param("dcn%k_frag_cn");
      p.minpsi = rec.param("dcn%minpsi_cn");
      p.q10 = rec.param("share%Q10_hr");
      p.froz_q10 = rec.param("share%froz_q10");
      p.decomp_depth_efolding = rec.param("share%decomp_depth_efolding");
      p.mino2lim = rec.param("share%mino2lim");
      for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q) {
        p.spinup_vector[q] = rec.param1("dcn%spinup_vector")[q];
        p.spinup_factor[q] = rec.param1("dcc%spinup_factor")[q + 1];  // ELM allocates 0:ndecomp_pools
      }
      p.anoxia = rec.param("anoxia") != 0.0;
      p.anoxia_wtsat = rec.param("anoxia_wtsat") != 0.0;
    }
    if (HasP(rec, "surfprof_exp")) {
      par.vert.surfprof_exp = rec.param("surfprof_exp");
      par.vert.rootprof_exp = rec.param("rootprof_exp");
      par.vert.exponential_rooting_profile = rec.param("exponential_rooting_profile") != 0.0;
      par.vert.pftspecific_rootingprofile = rec.param("pftspecific_rootingprofile") != 0.0;
    }
    if (HasP(rec, "dcc%initial_cp_ratio")) SetCon(rec, 1.0);
    if (HasP(rec, "alloc%compet_nit")) {
      KELM::Alloc2Params &p = par.alloc2;
      p.compet_plant_nh4 = rec.param("alloc%compet_plant_nh4");
      p.compet_decomp_nh4 = rec.param("alloc%compet_decomp_nh4");
      p.compet_plant_no3 = rec.param("alloc%compet_plant_no3");
      p.compet_decomp_no3 = rec.param("alloc%compet_decomp_no3");
      p.compet_nit = rec.param("alloc%compet_nit");
      p.compet_denit = rec.param("alloc%compet_denit");
    }
    if (HasP(rec, "nitr%rij_kro_a")) {
      KELM::NitrifDenitrifParams &p = par.nitr;
      p.surface_tension_water = rec.param("nitr%surface_tension_water");
      p.rij_kro_a = rec.param("nitr%rij_kro_a");
      p.rij_kro_alpha = rec.param("nitr%rij_kro_alpha");
      p.rij_kro_beta = rec.param("nitr%rij_kro_beta");
      p.rij_kro_gamma = rec.param("nitr%rij_kro_gamma");
      p.rij_kro_delta = rec.param("nitr%rij_kro_delta");
      p.organic_max = rec.param("share%organic_max");
      p.anoxia_wtsat = rec.param("anoxia_wtsat") != 0.0;
      p.no_frozen_nitrif_denitrif = false;  // ELM namelist default; not set in the recording cases
    }
    auto bulk = [&](const KELM::Array1DReal &v, const std::string &m) {
      if (!HasP(rec, m)) return;
      const auto &a = rec.param1(m);
      auto h = Kokkos::create_mirror_view(v);
      for (size_t j = 0; j < std::min(a.size(), static_cast<size_t>(v.extent(0))); ++j) h(j) = a[j];
      Kokkos::deep_copy(v, h);
    };
    bulk(par.zsoi, "zsoi");
    bulk(par.zisoi, "zisoi");  // ELM zisoi(0:), so index j is level j
    bulk(par.dzsoi_decomp, "dzsoi_decomp");
    bulk(par.rootprof_beta, "pft%rootprof_beta");  // ELM rootprof_beta(0:mxpft)
    SetPft(rec, 1.0);
  }

  /// decomp_cascade_con, with initial_cn_ratio of s1 (pool 5) scaled.
  void SetCon(const BgcRecording &rec, double cn_scale) {
    constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
    KELM::DecompCascadeCon &con = par.con;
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
  }

  /// The PFT table (veg_vp, pftvarcon), with leafcn scaled.
  void SetPft(const BgcRecording &rec, double leafcn_scale) {
    const int npft = static_cast<int>(par.pft.extent(0));
    auto col1 = [&](const std::string &m) {
      std::vector<double> v(npft, 0.0);
      if (HasP(rec, m)) {
        const auto &a = rec.param1(m);
        for (int i = 0; i < npft && i < static_cast<int>(a.size()); ++i) v[i] = a[i];
      }
      return v;
    };
    const auto woody = col1("vp%woody"), froot_leaf = col1("vp%froot_leaf"),
               croot_stem = col1("vp%croot_stem"), stem_leaf = col1("vp%stem_leaf"),
               flivewd = col1("vp%flivewd"), grperc = col1("pft%grperc"), leafcn = col1("vp%leafcn"),
               frootcn = col1("vp%frootcn"), livewdcn = col1("vp%livewdcn"),
               deadwdcn = col1("vp%deadwdcn"), leafcp = col1("vp%leafcp"), frootcp = col1("vp%frootcp"),
               livewdcp = col1("vp%livewdcp"), deadwdcp = col1("vp%deadwdcp"),
               grpnow = col1("pft%grpnow"), fcur = col1("vp%fcur"), nstor = col1("vp%nstor"),
               br_xr = col1("vp%br_xr");
    auto h = Kokkos::create_mirror_view(par.pft);
    for (int i = 0; i < npft; ++i)
      h(i) = KELM::AllocPftParams{woody[i],    froot_leaf[i], croot_stem[i], stem_leaf[i],
                                  flivewd[i],  grperc[i],     leafcn[i] * leafcn_scale,
                                  frootcn[i],  livewdcn[i],   deadwdcn[i],   leafcp[i],
                                  frootcp[i],  livewdcp[i],   deadwdcp[i],   grpnow[i],
                                  fcur[i],     nstor[i],      br_xr[i]};
    Kokkos::deep_copy(par.pft, h);
  }
};

// ----------------------------------------------------------------- group (a)

/// MaintenanceResp's bgc_s0 inputs, and CNZero's 0 on its outputs.
void FillMr(const BgcRecording &rec, int ts, Bench &b) {
  const std::string s0 = "bgc_s0";
  // t_soisno is (column, -nlevsno+1:nlevgrnd); rootfr_patch (patch, 1:nlevgrnd).
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int nlevgrnd = rec.n2(ts, s0, "soilstate_vars%rootfr_patch");
  if (nlevgrnd != KELM::NLEVGRND) throw std::runtime_error("rootfr_patch is not NLEVGRND wide");
  const int nlevsno = ntot - nlevgrnd;
  for (int kc = 0; kc < b.nc; ++kc)
    PutRow(b.in.t_soisno, kc, Row(rec, ts, s0, "col_es%t_soisno", kc, ntot, nlevsno, nlevgrnd));
  for (int k = 0; k < b.np; ++k) {
    PutRow(b.in.rootfr, k, Row(rec, ts, s0, "soilstate_vars%rootfr_patch", k, nlevgrnd, 0, nlevgrnd));
    PutI(b.in.frac_veg_nosno, k, rec.i(ts, s0, "canopystate_vars%frac_veg_nosno_patch")[k]);
    Put(b.in.laisun, k, rec.d(ts, s0, "canopystate_vars%laisun_patch")[k]);
    Put(b.in.laisha, k, rec.d(ts, s0, "canopystate_vars%laisha_patch")[k]);
    Put(b.in.lmrsun, k, rec.d(ts, s0, "photosyns_vars%lmrsun_patch")[k]);
    Put(b.in.lmrsha, k, rec.d(ts, s0, "photosyns_vars%lmrsha_patch")[k]);
    Put(b.in.t_ref2m, k, rec.d(ts, s0, "veg_es%t_ref2m")[k]);
    Put(b.pat.cs.base.pool, k, rec.d(ts, s0, "veg_cs%cpool")[k]);
    Put(b.pat.ns.base.froot, k, rec.d(ts, s0, "veg_ns%frootn")[k]);
    Put(b.pat.ns.base.livestem, k, rec.d(ts, s0, "veg_ns%livestemn")[k]);
    Put(b.pat.ns.base.livecroot, k, rec.d(ts, s0, "veg_ns%livecrootn")[k]);
    Put(b.pat.ns.base.grain, k, rec.d(ts, s0, "veg_ns%grainn")[k]);
    for (const auto &v : {b.pat.cf.leaf_mr, b.pat.cf.froot_mr, b.pat.cf.livestem_mr,
                          b.pat.cf.livecroot_mr, b.pat.cf.grain_mr, b.pat.cf.xr})
      Put(v, k, 0.0);  // CNZero
  }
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
    Bench b(rec, ts, "bgc_s0");
    // Columns.
    const double ndep = rec.d(ts, "bgc_s0", "atm2lnd_vars%forc_ndep_grc")[0];
    const double pdep = rec.d(ts, "bgc_s0", "atm2lnd_vars%forc_pdep_grc")[0];
    b.clk.dayspyr = rec.s(ts, "bgc_s0", "dayspyr");
    const auto &lag = rec.d(ts, "bgc_s0", "col_cf%lag_npp");
    const auto &ann = rec.d(ts, "bgc_s0", "col_cf%annsum_npp");
    ASSERT_EQ(static_cast<int>(lag.size()), b.nc);
    for (int kc = 0; kc < b.nc; ++kc) {
      Put(b.in.forc_ndep, kc, ndep);  // single-cell recordings: every column's gridcell
      Put(b.in.forc_pdep, kc, pdep);
      Put(b.col.cf.lag_npp, kc, lag[kc]);
      Put(b.col.cf.annsum_npp, kc, ann[kc]);
    }
    KELM::NitrogenDeposition(b.col, b.in);
    KELM::NitrogenFixation(b.col, b.par, b.clk);
    KELM::PhosphorusDeposition(b.col, b.in);
    for (int kc = 0; kc < b.nc; ++kc) {
      w.Add("ndep_to_sminn", Get(b.col.nf.nutrient.dep_to_smin, kc),
            rec.d(ts, "bgc_s1", "col_nf%ndep_to_sminn")[kc]);
      w.Add("pdep_to_sminp", Get(b.col.pf.nutrient.dep_to_smin, kc),
            rec.d(ts, "bgc_s1", "col_pf%pdep_to_sminp")[kc]);
      w.Add("nfix_to_sminn", Get(b.col.nf.nfix_to_sminn, kc), rec.d(ts, "bgc_s1", "col_nf%nfix_to_sminn")[kc]);
      (lag[kc] == KELM::SPVAL ? spval_branch : lag_branch)++;
    }
    // Patches.
    FillMr(rec, ts, b);
    KELM::MaintenanceResp(b.pat, b.col, b.in, b.par);
    const KELM::VegCarbonFlux &cf = b.pat.cf;
    for (int k = 0; k < b.np; ++k) {
      w.Add("leaf_mr", Get(cf.leaf_mr, k), rec.d(ts, "bgc_s1", "veg_cf%leaf_mr")[k]);
      w.Add("froot_mr", Get(cf.froot_mr, k), rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]);
      w.Add("livestem_mr", Get(cf.livestem_mr, k), rec.d(ts, "bgc_s1", "veg_cf%livestem_mr")[k]);
      w.Add("livecroot_mr", Get(cf.livecroot_mr, k), rec.d(ts, "bgc_s1", "veg_cf%livecroot_mr")[k]);
      w.Add("grain_mr", Get(cf.grain_mr, k), rec.d(ts, "bgc_s1", "veg_cf%grain_mr")[k]);
      w.Add("xr", Get(cf.xr, k), rec.d(ts, "bgc_s1", "veg_cf%xr")[k]);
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
    Bench b(rec, ts, "bgc_s0");
    FillMr(rec, ts, b);
    b.par.q10_mr = q10 * (1.0 + 1.0e-6);
    KELM::MaintenanceResp(b.pat, b.col, b.in, b.par);
    for (int k = 0; k < b.np; ++k)
      moved = std::max(moved, RelErr(Get(b.pat.cf.froot_mr, k), rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]));
    if (moved > 100.0 * RTOL) break;
  }
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control did not move froot_mr";
}

// ------------------------------------------------------------------ CNZero

/// One line of biogeochem/CNZero.inc.
struct CNZeroEntry {
  std::string name, label;
  int rank;
  bool zeroed;
};
std::vector<CNZeroEntry> CNZeroList() {
  std::vector<CNZeroEntry> out;
#define KELM_CNZERO_1(name, label, view) out.push_back({name, label, 1, true});
#define KELM_CNZERO_2(name, label, view, n) out.push_back({name, label, 2, true});
#define KELM_CNZERO_3(name, label, view, n, m) out.push_back({name, label, 3, true});
#define KELM_CNZERO_KEEP(name, label, view) out.push_back({name, label, 0, false});
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
  return out;
}

/// A distinct nonzero value in every element; counts the elements left at it.
double Mark(int view, int i) { return 1.0 + view + 1.0e-3 * i; }
void Fill(const KELM::Array1DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < h.size(); ++i) h.data()[i] = Mark(id, static_cast<int>(i));
  Kokkos::deep_copy(v, h);
}
void Fill(const KELM::Array2DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < h.size(); ++i) h.data()[i] = Mark(id, static_cast<int>(i));
  Kokkos::deep_copy(v, h);
}
void Fill(const KELM::Array3DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < h.size(); ++i) h.data()[i] = Mark(id, static_cast<int>(i));
  Kokkos::deep_copy(v, h);
}
/// {elements now 0, elements still at their mark, total}.
std::vector<size_t> Count(const KELM::Array1DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<size_t> c{0, 0, h.size()};
  for (size_t i = 0; i < h.size(); ++i) {
    c[0] += h.data()[i] == 0.0;
    c[1] += h.data()[i] == Mark(id, static_cast<int>(i));
  }
  return c;
}
std::vector<size_t> Count(const KELM::Array2DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<size_t> c{0, 0, h.size()};
  for (size_t i = 0; i < h.size(); ++i) {
    c[0] += h.data()[i] == 0.0;
    c[1] += h.data()[i] == Mark(id, static_cast<int>(i));
  }
  return c;
}
std::vector<size_t> Count(const KELM::Array3DReal &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<size_t> c{0, 0, h.size()};
  for (size_t i = 0; i < h.size(); ++i) {
    c[0] += h.data()[i] == 0.0;
    c[1] += h.data()[i] == Mark(id, static_cast<int>(i));
  }
  return c;
}

/// The driver zeroes every element of the listed views and touches no other
/// container view.
TEST(BgcCNZero, ZeroesExactlyTheList) {
  KELM::BgcDims dims;
  dims.nlevdecomp = 10;
  dims.nlevdecomp_full = KELM::NLEVGRND;
  dims.ndecomp_pools = KELM::DECOMP_CN_NPOOLS;
  dims.ndecomp_cascade_transitions = KELM::DECOMP_CN_NTRANS;
  KELM::BgcPatchData bgcPatch(5, dims);
  KELM::BgcColumnData bgcColumn(3, dims);
  int id = 0;
#define KELM_CNZERO_1(name, label, view) Fill(view, id++);
#define KELM_CNZERO_2(name, label, view, n) Fill(view, id++);
#define KELM_CNZERO_3(name, label, view, n, m) Fill(view, id++);
#define KELM_CNZERO_KEEP(name, label, view) Fill(view, id++);
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
  KELM::CNZero(bgcPatch, bgcColumn);
  id = 0;
  int nz = 0, nk = 0;
  auto zeroed = [&](const std::string &name, std::vector<size_t> c) {
    EXPECT_GT(c[2], 0u) << name;
    EXPECT_EQ(c[0], c[2]) << name << " not zeroed everywhere";
    ++nz;
  };
  auto kept = [&](const std::string &name, std::vector<size_t> c) {
    EXPECT_EQ(c[1], c[2]) << name << " changed";
    ++nk;
  };
#define KELM_CNZERO_1(name, label, view) zeroed(name, Count(view, id++));
#define KELM_CNZERO_2(name, label, view, n) zeroed(name, Count(view, id++));
#define KELM_CNZERO_3(name, label, view, n, m) zeroed(name, Count(view, id++));
#define KELM_CNZERO_KEEP(name, label, view) kept(name, Count(view, id++));
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
  std::cout << "CNZero: " << nz << " views zeroed, " << nk << " kept\n";
  EXPECT_GT(nz, 0);
  EXPECT_GT(nk, 0);
}

/// ELM agrees with the list: between bgc_s0 (just before CNZero) and bgc_s1
/// only CNZero and group (a) run, so a listed member group (a) does not
/// write is 0 at bgc_s1, and an unlisted one is unchanged.
TEST_P(BgcGroupA, CNZeroMatchesElm) {
  BgcRecording rec(GetParam());
  const auto steps = rec.Steps("bgc_s0", "bgc_s1");
  ASSERT_FALSE(steps.empty());
  // Written by group (a) (graded in DepositionFixationMaintenanceResp).
  const std::vector<std::string> group_a = {
      "col_nf%ndep_to_sminn", "col_pf%pdep_to_sminp", "col_nf%nfix_to_sminn", "veg_cf%leaf_mr",
      "veg_cf%froot_mr",      "veg_cf%livestem_mr",   "veg_cf%livecroot_mr",  "veg_cf%grain_mr",
      "veg_cf%xr"};
  const auto list = CNZeroList();
  // The in-repo cuts (tests/data/README.md) keep only the labels the tests
  // read; the full binaries record every member.
  int zero_checked = 0, keep_checked = 0, zero_nonzero_s0 = 0, missing = 0;
  for (int ts : steps) {
    for (const auto &e : list) {
      if (std::find(group_a.begin(), group_a.end(), e.label) != group_a.end()) continue;
      // A rank-3 member is recorded one slice per label, label#1, label#2, ...
      auto values = [&](const std::string &tag, std::vector<double> &out) {
        out.clear();
        auto add = [&](const std::string &l) {
          const auto &r = rec.r.get(ts, l);
          const auto &a = r.data2d.empty() ? r.data1d : r.data2d;
          out.insert(out.end(), a.begin(), a.end());
        };
        const std::string l = tag + ":" + e.label;
        if (rec.Has(ts, l)) { add(l); return true; }
        for (int q = 1; rec.Has(ts, l + "#" + std::to_string(q)); ++q) add(l + "#" + std::to_string(q));
        return !out.empty();
      };
      std::vector<double> a0, a1;
      if (!values("bgc_s0", a0) || !values("bgc_s1", a1)) {
        if (ts == steps.front()) std::cout << "  not recorded: " << e.label << "\n";
        ++missing;
        continue;
      }
      ASSERT_EQ(a0.size(), a1.size()) << e.label;
      for (size_t i = 0; i < a1.size(); ++i) {
        if (e.zeroed) {
          ASSERT_EQ(a1[i], 0.0) << e.label << " step " << ts << " element " << i;
          zero_nonzero_s0 += a0[i] != 0.0;
        } else {
          ASSERT_TRUE(a1[i] == a0[i] || (std::isnan(a0[i]) && std::isnan(a1[i])))
              << e.label << " step " << ts << " element " << i << ": " << a0[i] << " -> " << a1[i];
        }
      }
      (e.zeroed ? zero_checked : keep_checked)++;
    }
  }
  std::cout << GetParam() << ": CNZero list vs ELM over " << steps.size() << " steps: " << zero_checked
            << " zeroed and " << keep_checked << " kept member-steps checked, " << zero_nonzero_s0
            << " elements nonzero before CNZero, " << missing << " member-steps not in the recording\n";
  // The check is not vacuous: CNZero changed something ELM had left nonzero.
  EXPECT_GT(zero_nonzero_s0, 0);
}

// ----------------------------------------------------------------- group (b)

/// decomp_rate_constants_cn's inputs: biophysics from bgc_s0, CH4 stress,
/// scalaravg and the clock from bgc_s1.
void FillDecompRate(const BgcRecording &rec, int ts, Bench &b, double q10_scale) {
  b.par.decomp.q10 = rec.param("share%Q10_hr") * q10_scale;
  const int nfull = static_cast<int>(rec.param("nlevdecomp_full"));
  const std::string s0 = "bgc_s0", s1 = "bgc_s1";
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int ngrnd = rec.n2(ts, s0, "soilstate_vars%sucsat_col");
  const int nsoi = rec.n2(ts, s1, "ch4_vars%o2stress_unsat_col");
  for (int kc = 0; kc < b.nc; ++kc) {
    PutRow(b.in.t_soisno, kc, Row(rec, ts, s0, "col_es%t_soisno", kc, ntot, ntot - ngrnd, ngrnd));
    PutRow(b.in.sucsat, kc, Row(rec, ts, s0, "soilstate_vars%sucsat_col", kc, ngrnd, 0, ngrnd));
    PutRow(b.in.soilpsi, kc, Row(rec, ts, s0, "soilstate_vars%soilpsi_col", kc, ngrnd, 0, ngrnd));
    PutRow(b.in.o2stress_unsat, kc, Row(rec, ts, s1, "ch4_vars%o2stress_unsat_col", kc, nsoi, 0, nsoi));
    PutRow(b.in.o2stress_sat, kc, Row(rec, ts, s1, "ch4_vars%o2stress_sat_col", kc, nsoi, 0, nsoi));
    Put(b.in.finundated, kc, rec.d(ts, s1, "ch4_vars%finundated_col")[kc]);
    PutRow(b.col.cnstate.scalaravg, kc, Row(rec, ts, s1, "cnstate_vars%scalaravg_col", kc, nfull, 0, nfull));
  }
  b.clk.year = static_cast<int>(rec.s(ts, s1, "year"));
  b.clk.dt = rec.s(ts, s1, "dt");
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
    Bench b(rec, ts, "bgc_s1");
    FillDecompRate(rec, ts, b, 1.0);
    KELM::DecompRateConstantsCN(b.col, b.in, b.par, b.clk);
    const KELM::ColCarbonFlux &cf = b.col.cf;
    for (int kc = 0; kc < b.nc; ++kc) {
      const auto tsc = GetRow(cf.t_scalar, kc, nlevdecomp), wsc = GetRow(cf.w_scalar, kc, nlevdecomp),
                 osc = GetRow(cf.o_scalar, kc, nlevdecomp);
      for (int j = 0; j < nlevdecomp; ++j) {
        w.Add("t_scalar", tsc[j], rec.d2(ts, "bgc_s2", "col_cf%t_scalar")[kc * nfull + j]);
        w.Add("w_scalar", wsc[j], rec.d2(ts, "bgc_s2", "col_cf%w_scalar")[kc * nfull + j]);
        w.Add("o_scalar", osc[j], rec.d2(ts, "bgc_s2", "col_cf%o_scalar")[kc * nfull + j]);
        for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q)
          w.Add("decomp_k", Get3(cf.decomp_k, kc, j, q),
                rec.d2(ts, "bgc_s2", "col_cf%decomp_k#" + std::to_string(q + 1))[kc * nfull + j]);
      }
      const auto sav = GetRow(b.col.cnstate.scalaravg, kc, nfull);
      for (int j = 0; j < nfull; ++j)
        w.Add("scalaravg", sav[j], rec.d2(ts, "bgc_s2", "cnstate_vars%scalaravg_col")[kc * nfull + j]);
    }
  }
  w.Print(GetParam() + ": " + std::to_string(steps.size()) + " steps, spinup_state " +
          std::to_string(static_cast<int>(rec.param("spinup_state"))) + ", steps by AD year branch <20/20-39/>=40: " +
          std::to_string(years[0]) + "/" + std::to_string(years[1]) + "/" + std::to_string(years[2]));
  EXPECT_LE(w.Max(), RTOL);

  const int ts = steps[steps.size() / 2];
  Bench b(rec, ts, "bgc_s1");
  FillDecompRate(rec, ts, b, 1.0 + 1.0e-6);
  KELM::DecompRateConstantsCN(b.col, b.in, b.par, b.clk);
  EXPECT_GT(RelErr(Get3(b.col.cf.decomp_k, 0, 0, 4), rec.d2(ts, "bgc_s2", "col_cf%decomp_k#5")[0]), 100.0 * RTOL)
      << "negative control did not move decomp_k";
}

TEST_P(BgcGroupB, DecompVertProfiles) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:pft%rootprof_beta") || rec.Steps("bgc_s1", "bgc_s2").empty())
    GTEST_SKIP() << "no decomp_vertprofiles records in " << GetParam();
  const auto steps = rec.Steps("bgc_s1", "bgc_s2");
  const int nfull = static_cast<int>(rec.param("nlevdecomp_full"));
  Worst w;
  int main_branch = 0, fallback = 0;
  for (int ts : steps) {
    const std::string s0 = "bgc_s0", s1 = "bgc_s1", s2 = "bgc_s2";
    Bench b(rec, ts, s1);
    const auto &alt = rec.i(ts, s0, "canopystate_vars%altmax_lastyear_indx_col");
    const auto &nlevbed = rec.i(ts, s1, "nlevbed");
    const int ngrnd = rec.n2(ts, s0, "soilstate_vars%rootfr_patch");
    for (int kc = 0; kc < b.nc; ++kc) {
      PutI(b.in.nlevbed, kc, nlevbed[kc]);
      PutI(b.in.altmax_lastyear_indx, kc, alt[kc]);
    }
    for (int k = 0; k < b.np; ++k)
      PutRow(b.in.rootfr, k, Row(rec, ts, s0, "soilstate_vars%rootfr_patch", k, ngrnd, 0, ngrnd));
    KELM::DecompVertProfiles(b.pat, b.col, b.in, b.par);
    const KELM::CNStatePatch &cp = b.pat.cnstate;
    for (int k = 0; k < b.np; ++k) {
      const auto lp = GetRow(cp.leaf_prof, k, nfull), fp = GetRow(cp.froot_prof, k, nfull),
                 crp = GetRow(cp.croot_prof, k, nfull), sp = GetRow(cp.stem_prof, k, nfull);
      for (int j = 0; j < nfull; ++j) {
        const size_t i = k * nfull + j;
        w.Add("leaf_prof", lp[j], rec.d2(ts, s2, "cnstate_vars%leaf_prof_patch")[i]);
        w.Add("froot_prof", fp[j], rec.d2(ts, s2, "cnstate_vars%froot_prof_patch")[i]);
        w.Add("croot_prof", crp[j], rec.d2(ts, s2, "cnstate_vars%croot_prof_patch")[i]);
        w.Add("stem_prof", sp[j], rec.d2(ts, s2, "cnstate_vars%stem_prof_patch")[i]);
      }
    }
    const KELM::CNStateColumn &cc = b.col.cnstate;
    for (int kc = 0; kc < b.nc; ++kc) {
      const auto nf = GetRow(cc.nfixation_prof, kc, nfull), nd = GetRow(cc.ndep_prof, kc, nfull),
                 pd = GetRow(cc.pdep_prof, kc, nfull);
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
  Worst w;
  int xsmr_neg = 0, curmr_lim = 0, n = 0;
  for (int ts : steps) {
    const std::string s0 = "bgc_s0", s1 = "bgc_s1", s2 = "bgc_s2";
    Bench b(rec, ts, s1);
    b.clk.dt = rec.s(ts, s1, "dt");
    const KELM::BgcPatchData &p = b.pat;
    for (int k = 0; k < b.np; ++k) {
      auto in = [&](const std::string &tag, const std::string &m) { return rec.d(ts, tag, m)[k]; };
      Put(b.in.psnsun, k, in(s0, "photosyns_vars%psnsun_patch"));
      Put(b.in.psnsha, k, in(s0, "photosyns_vars%psnsha_patch"));
      Put(b.in.laisun, k, in(s0, "canopystate_vars%laisun_patch"));
      Put(b.in.laisha, k, in(s0, "canopystate_vars%laisha_patch"));
      Put(p.cs.base.leaf, k, in(s1, "veg_cs%leafc"));
      Put(p.cs.xsmrpool, k, in(s1, "veg_cs%xsmrpool"));
      Put(p.cf.leaf_mr, k, in(s1, "veg_cf%leaf_mr"));
      Put(p.cf.froot_mr, k, in(s1, "veg_cf%froot_mr"));
      Put(p.cf.livestem_mr, k, in(s1, "veg_cf%livestem_mr"));
      Put(p.cf.livecroot_mr, k, in(s1, "veg_cf%livecroot_mr"));
      Put(p.cf.grain_mr, k, in(s1, "veg_cf%grain_mr"));
      Put(p.cf.annsum_npp, k, in(s1, "veg_cf%annsum_npp"));
      Put(p.ns.nutrient.retrans, k, in(s1, "veg_ns%retransn"));
      Put(p.ps.nutrient.retrans, k, in(s1, "veg_ps%retransp"));
      Put(p.cnstate.annsum_potential_gpp, k, in(s1, "cnstate_vars%annsum_potential_gpp_patch"));
      Put(p.cnstate.annmax_retransn, k, in(s1, "cnstate_vars%annmax_retransn_patch"));
      Put(p.cnstate.annmax_retransp, k, in(s1, "cnstate_vars%annmax_retransp_patch"));
      Put(p.cnstate.tempsum_potential_gpp, k, in(s1, "cnstate_vars%tempsum_potential_gpp_patch"));
      Put(p.cnstate.tempmax_retransn, k, in(s1, "cnstate_vars%tempmax_retransn_patch"));
      Put(p.cnstate.tempmax_retransp, k, in(s1, "cnstate_vars%tempmax_retransp_patch"));
      Put(p.cf.xsmrpool_recover, k, in(s1, "veg_cf%xsmrpool_recover"));
      Put(p.cf.cpool_to_xsmrpool, k, in(s1, "veg_cf%cpool_to_xsmrpool"));
    }
    KELM::Allocation1PlantNPDemand(b.pat, b.col, b.in, b.par, b.clk);
    for (int k = 0; k < b.np; ++k) {
      ++n;
      if (Get(p.cs.xsmrpool, k) < 0.0) ++xsmr_neg;
      if (Get(p.cf.leaf_xsmr, k) != 0.0) ++curmr_lim;
      auto g = [&](const std::string &name, const KELM::Array1DReal &v, const std::string &m) {
        w.Add(name, Get(v, k), rec.d(ts, s2, m)[k]);
      };
      g("psnsun_to_cpool", p.cf.psnsun_to_cpool, "veg_cf%psnsun_to_cpool");
      g("psnshade_to_cpool", p.cf.psnshade_to_cpool, "veg_cf%psnshade_to_cpool");
      g("gpp", p.cf.gpp_before_downreg, "veg_cf%gpp_before_downreg");
      g("benefit_pgpp_pleafc", p.ns.benefit_pgpp_pleafc, "veg_ns%benefit_pgpp_pleafc");
      g("availc", p.cf.availc, "veg_cf%availc");
      g("curmr", p.cf.leaf_curmr, "veg_cf%leaf_curmr");
      g("curmr", p.cf.froot_curmr, "veg_cf%froot_curmr");
      g("curmr", p.cf.livestem_curmr, "veg_cf%livestem_curmr");
      g("curmr", p.cf.livecroot_curmr, "veg_cf%livecroot_curmr");
      g("curmr", p.cf.grain_curmr, "veg_cf%grain_curmr");
      g("xsmr", p.cf.leaf_xsmr, "veg_cf%leaf_xsmr");
      g("xsmr", p.cf.froot_xsmr, "veg_cf%froot_xsmr");
      g("xsmr", p.cf.livestem_xsmr, "veg_cf%livestem_xsmr");
      g("xsmr", p.cf.livecroot_xsmr, "veg_cf%livecroot_xsmr");
      g("xsmr", p.cf.grain_xsmr, "veg_cf%grain_xsmr");
      g("xsmrpool_recover", p.cf.xsmrpool_recover, "veg_cf%xsmrpool_recover");
      g("cpool_to_xsmrpool", p.cf.cpool_to_xsmrpool, "veg_cf%cpool_to_xsmrpool");
      g("c_allometry", p.cnstate.c_allometry, "cnstate_vars%c_allometry_patch");
      g("n_allometry", p.cnstate.n_allometry, "cnstate_vars%n_allometry_patch");
      g("p_allometry", p.cnstate.p_allometry, "cnstate_vars%p_allometry_patch");
      g("tempsum_potential_gpp", p.cnstate.tempsum_potential_gpp, "cnstate_vars%tempsum_potential_gpp_patch");
      g("tempmax_retransn", p.cnstate.tempmax_retransn, "cnstate_vars%tempmax_retransn_patch");
      g("tempmax_retransp", p.cnstate.tempmax_retransp, "cnstate_vars%tempmax_retransp_patch");
      g("plant_ndemand", p.nf.nutrient.plant_demand, "veg_nf%plant_ndemand");
      g("plant_pdemand", p.pf.nutrient.plant_demand, "veg_pf%plant_pdemand");
      g("avail_retransn", p.nf.nutrient.avail_retrans, "veg_nf%avail_retransn");
      g("avail_retransp", p.pf.nutrient.avail_retrans, "veg_pf%avail_retransp");
      g("retransn_to_npool", p.nf.nutrient.retrans_to_pool, "veg_nf%retransn_to_npool");
      g("retransp_to_ppool", p.pf.nutrient.retrans_to_pool, "veg_pf%retransp_to_ppool");
    }
    for (int kc = 0; kc < b.nc; ++kc) {
      w.Add("plant_ndemand_col", Get(b.col.nf.nutrient.plant_demand, kc), rec.d(ts, s2, "col_nf%plant_ndemand")[kc]);
      w.Add("plant_pdemand_col", Get(b.col.pf.nutrient.plant_demand, kc), rec.d(ts, s2, "col_pf%plant_pdemand")[kc]);
    }
  }
  w.Print(GetParam() + ": Allocation1, " + std::to_string(n) + " patch-steps, xsmrpool < 0 on " +
          std::to_string(xsmr_neg) + ", mr > gpp on " + std::to_string(curmr_lim));
  EXPECT_LE(w.Max(), RTOL);
}

// ----------------------------------------------------------------- group (c)

/// Group (c), bgc_s2 -> bgc_s3: SoilLittDecompAlloc's own fluxes (its
/// potential part, then its actual part on ELM's fpi_vr/fpi_p_vr from
/// Allocation2). The decomposing pools do not change inside the span.
class BgcGroupC : public ::testing::TestWithParam<std::string> {};

/// SoilLittDecompAlloc's bgc_s2 inputs: pools, decomp_k, the cascade
/// fractions, t_scalar and w_scalar; initial_cn_ratio of s1 scaled.
void FillDecompIn(const BgcRecording &rec, int ts, Bench &b, double cn_scale) {
  constexpr int NP = KELM::DECOMP_CN_NPOOLS, NT = KELM::DECOMP_CN_NTRANS;
  b.SetCon(rec, cn_scale);
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2";
  const int nfull = rec.n2(ts, s2, "col_cf%w_scalar");
  for (int kc = 0; kc < b.nc; ++kc) {
    for (int j = 0; j < nlev; ++j) {
      for (int l = 1; l <= NP; ++l) {
        const std::string q = "#" + std::to_string(l);
        Put3(b.col.cs.base.decomp_pools_vr, kc, j, l - 1, rec.d2(ts, s2, "col_cs%decomp_cpools_vr" + q)[kc * nfull + j]);
        Put3(b.col.ns.base.decomp_pools_vr, kc, j, l - 1, rec.d2(ts, s2, "col_ns%decomp_npools_vr" + q)[kc * nfull + j]);
        Put3(b.col.ps.base.decomp_pools_vr, kc, j, l - 1, rec.d2(ts, s2, "col_ps%decomp_ppools_vr" + q)[kc * nfull + j]);
        Put3(b.col.cf.decomp_k, kc, j, l - 1, rec.d2(ts, s2, "col_cf%decomp_k" + q)[kc * nfull + j]);
      }
      for (int k = 0; k < NT; ++k) {
        const std::string q = "#" + std::to_string(k + 1);
        Put3(b.col.cnstate.rf_decomp_cascade, kc, j, k,
             rec.d2(ts, s2, "cnstate_vars%rf_decomp_cascade_col" + q)[kc * nfull + j]);
        Put3(b.col.cnstate.pathfrac_decomp_cascade, kc, j, k,
             rec.d2(ts, s2, "cnstate_vars%pathfrac_decomp_cascade_col" + q)[kc * nfull + j]);
      }
    }
    PutRow(b.col.cf.w_scalar, kc, Row(rec, ts, s2, "col_cf%w_scalar", kc, nfull, 0, nlev));
    PutRow(b.col.cf.t_scalar, kc, Row(rec, ts, s2, "col_cf%t_scalar", kc, nfull, 0, nlev));
  }
}

/// The potential, then the actual fluxes on ELM's fpi_vr / fpi_p_vr
/// (bgc_s3); net_nmin_vr and net_pmin_vr start at bgc_s2's.
void RunDecompFlux(const BgcRecording &rec, int ts, Bench &b, double cn_scale) {
  FillDecompIn(rec, ts, b, cn_scale);
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  const int nfull = rec.n2(ts, s2, "col_cf%w_scalar");
  for (int kc = 0; kc < b.nc; ++kc) {
    PutRow(b.col.cnstate.fpi_vr, kc, Row(rec, ts, s3, "cnstate_vars%fpi_vr_col", kc, nfull, 0, nlev));
    PutRow(b.col.cnstate.fpi_p_vr, kc, Row(rec, ts, s3, "cnstate_vars%fpi_p_vr_col", kc, nfull, 0, nlev));
    PutRow(b.col.nf.nutrient.net_min_vr, kc, Row(rec, ts, s2, "col_nf%net_nmin_vr", kc, nfull, 0, nlev));
    PutRow(b.col.pf.nutrient.net_min_vr, kc, Row(rec, ts, s2, "col_pf%net_pmin_vr", kc, nfull, 0, nlev));
  }
  KELM::SoilLittDecompAllocPotential(b.col, b.loc, b.par);
  KELM::SoilLittDecompAllocActual(b.col, b.loc, b.par);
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
    Bench b(rec, ts, "bgc_s2");
    RunDecompFlux(rec, ts, b, 1.0);
    const KELM::BgcColumnData &v = b.col;
    for (int kc = 0; kc < b.nc; ++kc) {
      const auto pimm = GetRow(v.nf.nutrient.potential_immob_vr, kc, nlev),
                 pimmp = GetRow(v.pf.nutrient.potential_immob_vr, kc, nlev), phr = GetRow(v.cf.phr_vr, kc, nlev),
                 netn = GetRow(v.nf.nutrient.net_min_vr, kc, nlev), netp = GetRow(v.pf.nutrient.net_min_vr, kc, nlev),
                 gn = GetRow(v.nf.nutrient.gross_min_vr, kc, nlev), gp = GetRow(v.pf.nutrient.gross_min_vr, kc, nlev),
                 fphr = GetRow(v.cf.fphr, kc, nlev);
      for (int j = 0; j < nlev; ++j) {
        const int c = kc * nfull + j;
        ++n;
        if (rec.d2(ts, s3, "cnstate_vars%fpi_vr_col")[c] < 1.0 ||
            rec.d2(ts, s3, "cnstate_vars%fpi_p_vr_col")[c] < 1.0)
          ++limited;
        w.Add("potential_immob_vr", pimm[j], rec.d2(ts, s3, "col_nf%potential_immob_vr")[c]);
        w.Add("potential_immob_p_vr", pimmp[j], rec.d2(ts, s3, "col_pf%potential_immob_p_vr")[c]);
        w.Add("phr_vr", phr[j], rec.d2(ts, s3, "col_cf%phr_vr")[c]);
        w.Add("net_nmin_vr", netn[j], rec.d2(ts, s3, "col_nf%net_nmin_vr")[c]);
        w.Add("net_pmin_vr", netp[j], rec.d2(ts, s3, "col_pf%net_pmin_vr")[c]);
        w.Add("gross_nmin_vr", gn[j], rec.d2(ts, s3, "col_nf%gross_nmin_vr")[c]);
        w.Add("gross_pmin_vr", gp[j], rec.d2(ts, s3, "col_pf%gross_pmin_vr")[c]);
        w.Add("fphr", fphr[j], rec.d2(ts, s3, "col_cf%fphr")[c]);
        for (int k = 0; k < NT; ++k) {
          const std::string q = "#" + std::to_string(k + 1);
          w.Add("pmnf", Get3(v.nf.nutrient.pmf_decomp_cascade, kc, j, k),
                rec.d2(ts, s3, "col_nf%pmnf_decomp_cascade" + q)[kc * nk + j]);
          w.Add("pmpf", Get3(v.pf.nutrient.pmf_decomp_cascade, kc, j, k),
                rec.d2(ts, s3, "col_pf%pmpf_decomp_cascade" + q)[kc * nk + j]);
          w.Add("hr", Get3(v.cf.decomp_cascade_hr_vr, kc, j, k), rec.d2(ts, s3, "col_cf%decomp_cascade_hr_vr" + q)[c]);
          w.Add("ctransfer", Get3(v.cf.base.decomp_cascade_transfer_vr, kc, j, k),
                rec.d2(ts, s3, "col_cf%decomp_cascade_ctransfer_vr" + q)[c]);
          w.Add("ntransfer", Get3(v.nf.base.decomp_cascade_transfer_vr, kc, j, k),
                rec.d2(ts, s3, "col_nf%decomp_cascade_ntransfer_vr" + q)[c]);
          w.Add("ptransfer", Get3(v.pf.base.decomp_cascade_transfer_vr, kc, j, k),
                rec.d2(ts, s3, "col_pf%decomp_cascade_ptransfer_vr" + q)[c]);
          w.Add("sminn_flux", Get3(v.nf.nutrient.decomp_cascade_smin_flux_vr, kc, j, k),
                rec.d2(ts, s3, "col_nf%decomp_cascade_sminn_flux_vr" + q)[c]);
          w.Add("sminp_flux", Get3(v.pf.nutrient.decomp_cascade_smin_flux_vr, kc, j, k),
                rec.d2(ts, s3, "col_pf%decomp_cascade_sminp_flux_vr" + q)[c]);
        }
      }
    }
  }
  w.Print(GetParam() + ": SoilLittDecompAlloc, " + std::to_string(steps.size()) +
          " steps, layer-steps with fpi or fpi_p < 1: " + std::to_string(limited) + " / " +
          std::to_string(n));
  EXPECT_LE(w.Max(), RTOL);

  const int ts = steps[steps.size() / 2];
  Bench b(rec, ts, "bgc_s2");
  RunDecompFlux(rec, ts, b, 1.0 + 1.0e-6);
  const int nk = rec.n2(ts, s3, "col_nf%pmnf_decomp_cascade#1");
  EXPECT_GT(RelErr(Get3(b.col.nf.nutrient.pmf_decomp_cascade, 0, 0, 0),
                   rec.d2(ts, s3, "col_nf%pmnf_decomp_cascade#1")[0 * nk + 0]),
            100.0 * RTOL)
      << "negative control (initial_cn_ratio of s1) did not move pmnf l1s1";
}

/// nitrif_denitrif's inputs: bgc_s0's biophysical state (unchanged up to
/// s3), bgc_s2's CH4, mineral-N and scalar members, and, when phr_from_s3,
/// phr_vr from bgc_s3 (SoilLittDecompAlloc sets it just before). col_pp%dz
/// is not recorded: on soil columns it is dzsoi (initVertical), which
/// equals dzsoi_decomp on the decomposing layers.
void FillNitrifIn(const BgcRecording &rec, int ts, Bench &b, double a_scale, bool phr_from_s3) {
  b.par.nitr.rij_kro_a = rec.param("nitr%rij_kro_a") * a_scale;
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s0 = "bgc_s0", s2 = "bgc_s2", s3 = "bgc_s3";
  const int ng = rec.n2(ts, s0, "soilstate_vars%watsat_col");
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int nf = rec.n2(ts, s2, "col_cf%w_scalar");
  for (int kc = 0; kc < b.nc; ++kc) {
    auto lay = [&](const KELM::Array2DReal &v, const std::string &tag, const std::string &m, int n, int off) {
      PutRow(v, kc, Row(rec, ts, tag, m, kc, n, off, nlev));
    };
    lay(b.in.watsat, s0, "soilstate_vars%watsat_col", ng, 0);
    lay(b.in.bd, s0, "soilstate_vars%bd_col", ng, 0);
    lay(b.in.watfc, s0, "soilstate_vars%watfc_col", ng, 0);
    lay(b.in.bsw, s0, "soilstate_vars%bsw_col", ng, 0);
    lay(b.in.cellorg, s0, "soilstate_vars%cellorg_col", ng, 0);
    lay(b.in.sucsat, s0, "soilstate_vars%sucsat_col", ng, 0);
    lay(b.in.soilpsi, s0, "soilstate_vars%soilpsi_col", ng, 0);
    lay(b.in.h2osoi_vol, s0, "col_ws%h2osoi_vol", ng, 0);
    lay(b.in.h2osoi_liq, s0, "col_ws%h2osoi_liq", ntot, ntot - ng);
    lay(b.in.t_soisno, s0, "col_es%t_soisno", ntot, ntot - ng);
    lay(b.in.o2_decomp_depth_unsat, s2, "ch4_vars%o2_decomp_depth_unsat_col", nf, 0);
    lay(b.in.conc_o2_unsat, s2, "ch4_vars%conc_o2_unsat_col", nf, 0);
    lay(b.in.o2_decomp_depth_sat, s2, "ch4_vars%o2_decomp_depth_sat_col", nf, 0);
    lay(b.in.conc_o2_sat, s2, "ch4_vars%conc_o2_sat_col", nf, 0);
    if (phr_from_s3) lay(b.col.cf.phr_vr, s3, "col_cf%phr_vr", nf, 0);
    lay(b.col.cf.w_scalar, s2, "col_cf%w_scalar", nf, 0);
    lay(b.col.cf.t_scalar, s2, "col_cf%t_scalar", nf, 0);
    lay(b.col.ns.smin_nh4_vr, s2, "col_ns%smin_nh4_vr", nf, 0);
    lay(b.col.ns.smin_no3_vr, s2, "col_ns%smin_no3_vr", nf, 0);
    Put(b.in.finundated, kc, rec.d(ts, s2, "ch4_vars%finundated_col")[kc]);
  }
}

const char *const kNitrifOut[20] = {
    "r_psi", "anaerobic_frac", "smin_no3_massdens_vr", "k_nitr_t_vr", "k_nitr_ph_vr",
    "k_nitr_h2o_vr", "k_nitr_vr", "wfps_vr", "fmax_denit_carbonsubstrate_vr",
    "fmax_denit_nitrate_vr", "f_denit_base_vr", "diffus", "ratio_k1", "ratio_no3_co2",
    "soil_co2_prod", "fr_WFPS", "soil_bulkdensity", "pot_f_nit_vr", "pot_f_denit_vr",
    "n2_n2o_ratio_denit_vr"};

/// nitrif_denitrif's outputs of column kc, in kNitrifOut's order.
std::vector<std::vector<double>> NitrifOut(const Bench &b, int kc) {
  const KELM::ColNitrogenFlux &nf = b.col.nf;
  const KELM::Array2DReal v[20] = {nf.r_psi, nf.anaerobic_frac, nf.smin_no3_massdens_vr, nf.k_nitr_t_vr,
                                   nf.k_nitr_ph_vr, nf.k_nitr_h2o_vr, nf.k_nitr_vr, nf.wfps_vr,
                                   nf.fmax_denit_carbonsubstrate_vr, nf.fmax_denit_nitrate_vr,
                                   nf.f_denit_base_vr, nf.diffus, nf.ratio_k1, nf.ratio_no3_co2,
                                   nf.soil_co2_prod, nf.fr_WFPS, nf.soil_bulkdensity, nf.pot_f_nit_vr,
                                   nf.pot_f_denit_vr, nf.n2_n2o_ratio_denit_vr};
  std::vector<std::vector<double>> out(20);
  for (int m = 0; m < 20; ++m) out[m] = GetRow(v[m], kc, b.dims.nlevdecomp);
  return out;
}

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
    Bench b(rec, ts, "bgc_s2");
    FillNitrifIn(rec, ts, b, 1.0, true);
    KELM::NitrifDenitrif(b.col, b.in, b.par);
    for (int kc = 0; kc < b.nc; ++kc) {
      const auto out = NitrifOut(b, kc);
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
  Bench b(rec, ts, "bgc_s2");
  FillNitrifIn(rec, ts, b, 1.0 + 1.0e-6, true);
  KELM::NitrifDenitrif(b.col, b.in, b.par);
  const auto out = NitrifOut(b, 0);
  double moved = 0.0;
  const int nf = rec.n2(ts, "bgc_s3", "col_nf%anaerobic_frac");
  for (int j = 0; j < nlev; ++j)
    moved = std::max(moved, RelErr(out[1][j], rec.d2(ts, "bgc_s3", "col_nf%anaerobic_frac")[j + 0 * nf]));
  EXPECT_GT(moved, 100.0 * RTOL) << "negative control (rij_kro_a) did not move anaerobic_frac";
}

/// Allocation2_ResolveNPLimit's inputs besides the potential pmnf/pmpf
/// (which SoilLittDecompAllocPotential leaves in the containers): bgc_s2's
/// demand, mineral pools and nfixation_prof (smin_nh4_vr scaled), and, when
/// from_s3, bgc_s3's potential immobilization and nitrif_denitrif outputs.
void FillAlloc2In(const BgcRecording &rec, int ts, Bench &b, double nh4_scale, bool from_s3) {
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  const int nf = rec.n2(ts, s2, "col_ns%smin_nh4_vr");
  for (int kc = 0; kc < b.nc; ++kc) {
    auto lay = [&](const std::string &tag, const std::string &m) { return Row(rec, ts, tag, m, kc, nf, 0, nlev); };
    auto nh4 = lay(s2, "col_ns%smin_nh4_vr");
    for (double &x : nh4) x *= nh4_scale;
    PutRow(b.col.ns.smin_nh4_vr, kc, nh4);
    PutRow(b.col.ns.smin_no3_vr, kc, lay(s2, "col_ns%smin_no3_vr"));
    PutRow(b.col.ps.solutionp_vr, kc, lay(s2, "col_ps%solutionp_vr"));
    PutRow(b.col.cnstate.nfixation_prof, kc, lay(s2, "cnstate_vars%nfixation_prof_col"));
    if (from_s3) {
      PutRow(b.col.nf.nutrient.potential_immob_vr, kc, lay(s3, "col_nf%potential_immob_vr"));
      PutRow(b.col.pf.nutrient.potential_immob_vr, kc, lay(s3, "col_pf%potential_immob_p_vr"));
      PutRow(b.col.nf.pot_f_nit_vr, kc, lay(s3, "col_nf%pot_f_nit_vr"));
      PutRow(b.col.nf.pot_f_denit_vr, kc, lay(s3, "col_nf%pot_f_denit_vr"));
      PutRow(b.col.nf.n2_n2o_ratio_denit_vr, kc, lay(s3, "col_nf%n2_n2o_ratio_denit_vr"));
    }
    Put(b.col.nf.nutrient.plant_demand, kc, rec.d(ts, s2, "col_nf%plant_ndemand")[kc]);
    Put(b.col.pf.nutrient.plant_demand, kc, rec.d(ts, s2, "col_pf%plant_pdemand")[kc]);
  }
  b.clk.dt = rec.s(ts, s2, "dt");
}

/// Allocation2's outputs of one column: the layer arrays, in kAlloc2Lay's
/// order, and the column scalars.
struct Alloc2Run {
  std::vector<double> lay[17];
  KELM::Alloc2Out o{};
};

const char *const kAlloc2Lay[17] = {
    "col_nf%col_plant_ndemand_vr", "col_pf%col_plant_pdemand_vr", "col_nf%actual_immob_nh4_vr",
    "col_nf%actual_immob_no3_vr", "col_nf%smin_nh4_to_plant_vr", "col_nf%smin_no3_to_plant_vr",
    "col_nf%f_nit_vr", "col_nf%f_denit_vr", "col_nf%f_n2o_nit_vr", "col_nf%f_n2o_denit_vr",
    "col_nf%supplement_to_sminn_vr", "col_nf%sminn_to_plant_vr", "col_nf%actual_immob_vr",
    "cnstate_vars%fpi_vr_col", "cnstate_vars%fpi_p_vr_col", "col_pf%actual_immob_p_vr",
    "col_pf%sminp_to_plant_vr"};

/// The containers' views behind kAlloc2Lay.
void Alloc2Views(const Bench &b, KELM::Array2DReal v[17]) {
  const KELM::ColNitrogenFlux &nf = b.col.nf;
  const KELM::ColPhosphorusFlux &pf = b.col.pf;
  const KELM::Array2DReal a[17] = {nf.nutrient.col_plant_demand_vr, pf.nutrient.col_plant_demand_vr,
                                   nf.actual_immob_nh4_vr, nf.actual_immob_no3_vr, nf.smin_nh4_to_plant_vr,
                                   nf.smin_no3_to_plant_vr, nf.f_nit_vr, nf.f_denit_vr, nf.f_n2o_nit_vr,
                                   nf.f_n2o_denit_vr, nf.nutrient.supplement_to_smin_vr,
                                   nf.nutrient.smin_to_plant_vr, nf.nutrient.actual_immob_vr,
                                   b.col.cnstate.fpi_vr, b.col.cnstate.fpi_p_vr, pf.nutrient.actual_immob_vr,
                                   pf.nutrient.smin_to_plant_vr};
  for (int m = 0; m < 17; ++m) v[m] = a[m];
}

void ReadAlloc2(const Bench &b, int kc, Alloc2Run &r) {
  KELM::Array2DReal v[17];
  Alloc2Views(b, v);
  for (int m = 0; m < 17; ++m) r.lay[m] = GetRow(v[m], kc, b.dims.nlevdecomp);
  const KELM::BgcColumnData &c = b.col;
  r.o.sminn_to_plant = Get(c.nf.nutrient.smin_to_plant, kc);
  r.o.sminp_to_plant = Get(c.pf.nutrient.smin_to_plant, kc);
  r.o.actual_immob = Get(c.nf.nutrient.actual_immob, kc);
  r.o.potential_immob = Get(c.nf.nutrient.potential_immob, kc);
  r.o.actual_immob_no3 = Get(c.nf.actual_immob_no3, kc);
  r.o.actual_immob_nh4 = Get(c.nf.actual_immob_nh4, kc);
  r.o.actual_immob_p = Get(c.pf.nutrient.actual_immob, kc);
  r.o.potential_immob_p = Get(c.pf.nutrient.potential_immob, kc);
  r.o.fpg = Get(c.cnstate.fpg, kc);
  r.o.fpi = Get(c.cnstate.fpi, kc);
  r.o.fpg_p = Get(c.cnstate.fpg_p, kc);
  r.o.fpi_p = Get(c.cnstate.fpi_p, kc);
}

/// Allocation2 as its own test replays it: the potential fluxes on bgc_s2,
/// then Allocation2 on bgc_s2 / bgc_s3.
void RunAlloc2(const BgcRecording &rec, int ts, Bench &b, double nh4_scale) {
  FillDecompIn(rec, ts, b, 1.0);
  KELM::SoilLittDecompAllocPotential(b.col, b.loc, b.par);
  FillAlloc2In(rec, ts, b, nh4_scale, true);
  KELM::Allocation2ResolveNPLimit(b.col, b.par, b.clk);
}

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
  Worst w;
  int nlim = 0, plim = 0, n = 0, nlim_nh4 = 0;
  for (int ts : steps) {
    Bench b(rec, ts, "bgc_s2");
    RunAlloc2(rec, ts, b, 1.0);
    for (int kc = 0; kc < b.nc; ++kc) {
      Alloc2Run r;
      ReadAlloc2(b, kc, r);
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
    Bench b(rec, ts, "bgc_s2");
    RunAlloc2(rec, ts, b, 1.0 + 1.0e-6);
    Alloc2Run r;
    ReadAlloc2(b, 0, r);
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
/// Allocation2, actual fluxes; then SoilLittDecompAlloc2's column sums.
TEST_P(BgcGroupC, SoilLittDecompAllocChained) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:alloc%compet_nit") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no group (c) records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  constexpr int NT = KELM::DECOMP_CN_NTRANS;
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  Worst w;
  for (int ts : steps) {
    const int nfull = rec.n2(ts, s3, "col_cf%phr_vr");
    Bench b(rec, ts, s2);
    FillDecompIn(rec, ts, b, 1.0);
    FillNitrifIn(rec, ts, b, 1.0, false);
    FillAlloc2In(rec, ts, b, 1.0, false);
    for (int kc = 0; kc < b.nc; ++kc) {
      PutRow(b.col.nf.nutrient.net_min_vr, kc, Row(rec, ts, s2, "col_nf%net_nmin_vr", kc, nfull, 0, nlev));
      PutRow(b.col.pf.nutrient.net_min_vr, kc, Row(rec, ts, s2, "col_pf%net_pmin_vr", kc, nfull, 0, nlev));
    }
    KELM::SoilLittDecompAlloc(b.col, b.loc, b.in, b.par, b.clk);
    KELM::SoilLittDecompAlloc2Sums(b.col, b.par);
    const KELM::BgcColumnData &v = b.col;
    for (int kc = 0; kc < b.nc; ++kc) {
      Alloc2Run r;
      ReadAlloc2(b, kc, r);
      GradeAlloc2(rec, ts, kc, r, w, true);
      // net_nmin sums layers of either sign: graded against gross_nmin's size.
      w.AddScaled("net_nmin", Get(v.nf.nutrient.net_min, kc), rec.d(ts, s3, "col_nf%net_nmin")[kc],
                  rec.d(ts, s3, "col_nf%gross_nmin")[kc]);
      w.Add("gross_nmin", Get(v.nf.nutrient.gross_min, kc), rec.d(ts, s3, "col_nf%gross_nmin")[kc]);
      w.AddScaled("net_pmin", Get(v.pf.nutrient.net_min, kc), rec.d(ts, s3, "col_pf%net_pmin")[kc],
                  rec.d(ts, s3, "col_pf%gross_pmin")[kc]);
      w.Add("gross_pmin", Get(v.pf.nutrient.gross_min, kc), rec.d(ts, s3, "col_pf%gross_pmin")[kc]);
      const auto netn = GetRow(v.nf.nutrient.net_min_vr, kc, nlev), netp = GetRow(v.pf.nutrient.net_min_vr, kc, nlev),
                 gn = GetRow(v.nf.nutrient.gross_min_vr, kc, nlev), gp = GetRow(v.pf.nutrient.gross_min_vr, kc, nlev),
                 fphr = GetRow(v.cf.fphr, kc, nlev);
      for (int j = 0; j < nlev; ++j) {
        const int c = kc * nfull + j;
        w.Add("net_nmin_vr", netn[j], rec.d2(ts, s3, "col_nf%net_nmin_vr")[c]);
        w.Add("net_pmin_vr", netp[j], rec.d2(ts, s3, "col_pf%net_pmin_vr")[c]);
        w.Add("gross_nmin_vr", gn[j], rec.d2(ts, s3, "col_nf%gross_nmin_vr")[c]);
        w.Add("gross_pmin_vr", gp[j], rec.d2(ts, s3, "col_pf%gross_pmin_vr")[c]);
        w.Add("fphr", fphr[j], rec.d2(ts, s3, "col_cf%fphr")[c]);
        for (int k = 0; k < NT; ++k) {
          const std::string q = "#" + std::to_string(k + 1);
          w.Add("hr", Get3(v.cf.decomp_cascade_hr_vr, kc, j, k), rec.d2(ts, s3, "col_cf%decomp_cascade_hr_vr" + q)[c]);
          w.Add("ntransfer", Get3(v.nf.base.decomp_cascade_transfer_vr, kc, j, k),
                rec.d2(ts, s3, "col_nf%decomp_cascade_ntransfer_vr" + q)[c]);
          w.Add("sminp_flux", Get3(v.pf.nutrient.decomp_cascade_smin_flux_vr, kc, j, k),
                rec.d2(ts, s3, "col_pf%decomp_cascade_sminp_flux_vr" + q)[c]);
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
using DnMember = std::pair<const char *, KELM::Array1DReal>;
std::vector<DnMember> DnViews(const KELM::BgcPatchData &p) {
  const KELM::VegElementFlux &c = p.cf.base, &n = p.nf.base, &q = p.pf.base;
  return {{"veg_nf%sminn_to_npool", p.nf.nutrient.smin_to_pool},
          {"veg_pf%sminp_to_ppool", p.pf.nutrient.smin_to_pool},
          {"veg_nf%plant_nalloc", n.plant_alloc},
          {"veg_pf%plant_palloc", q.plant_alloc},
          {"veg_cf%plant_calloc", c.plant_alloc},
          {"veg_cf%excess_cflux", p.cf.excess_cflux},
          {"veg_nf%retransn_to_npool", p.nf.nutrient.retrans_to_pool},
          {"veg_pf%retransp_to_ppool", p.pf.nutrient.retrans_to_pool},
          {"veg_cf%psnsun_to_cpool", p.cf.psnsun_to_cpool},
          {"veg_cf%psnshade_to_cpool", p.cf.psnshade_to_cpool},
          {"cnstate_vars%downreg_patch", p.cnstate.downreg},
          {"veg_cf%cpool_to_leafc", c.pool_to_leaf},
          {"veg_cf%cpool_to_leafc_storage", c.pool_to_leaf_storage},
          {"veg_cf%cpool_to_frootc", c.pool_to_froot},
          {"veg_cf%cpool_to_frootc_storage", c.pool_to_froot_storage},
          {"veg_cf%cpool_to_livestemc", c.pool_to_livestem},
          {"veg_cf%cpool_to_livestemc_storage", c.pool_to_livestem_storage},
          {"veg_cf%cpool_to_deadstemc", c.pool_to_deadstem},
          {"veg_cf%cpool_to_deadstemc_storage", c.pool_to_deadstem_storage},
          {"veg_cf%cpool_to_livecrootc", c.pool_to_livecroot},
          {"veg_cf%cpool_to_livecrootc_storage", c.pool_to_livecroot_storage},
          {"veg_cf%cpool_to_deadcrootc", c.pool_to_deadcroot},
          {"veg_cf%cpool_to_deadcrootc_storage", c.pool_to_deadcroot_storage},
          {"veg_cf%cpool_to_gresp_storage", p.cf.cpool_to_gresp_storage},
          {"veg_nf%npool_to_leafn", n.pool_to_leaf},
          {"veg_nf%npool_to_leafn_storage", n.pool_to_leaf_storage},
          {"veg_nf%npool_to_frootn", n.pool_to_froot},
          {"veg_nf%npool_to_frootn_storage", n.pool_to_froot_storage},
          {"veg_nf%npool_to_livestemn", n.pool_to_livestem},
          {"veg_nf%npool_to_livestemn_storage", n.pool_to_livestem_storage},
          {"veg_nf%npool_to_deadstemn", n.pool_to_deadstem},
          {"veg_nf%npool_to_deadstemn_storage", n.pool_to_deadstem_storage},
          {"veg_nf%npool_to_livecrootn", n.pool_to_livecroot},
          {"veg_nf%npool_to_livecrootn_storage", n.pool_to_livecroot_storage},
          {"veg_nf%npool_to_deadcrootn", n.pool_to_deadcroot},
          {"veg_nf%npool_to_deadcrootn_storage", n.pool_to_deadcroot_storage},
          {"veg_pf%ppool_to_leafp", q.pool_to_leaf},
          {"veg_pf%ppool_to_leafp_storage", q.pool_to_leaf_storage},
          {"veg_pf%ppool_to_frootp", q.pool_to_froot},
          {"veg_pf%ppool_to_frootp_storage", q.pool_to_froot_storage},
          {"veg_pf%ppool_to_livestemp", q.pool_to_livestem},
          {"veg_pf%ppool_to_livestemp_storage", q.pool_to_livestem_storage},
          {"veg_pf%ppool_to_deadstemp", q.pool_to_deadstem},
          {"veg_pf%ppool_to_deadstemp_storage", q.pool_to_deadstem_storage},
          {"veg_pf%ppool_to_livecrootp", q.pool_to_livecroot},
          {"veg_pf%ppool_to_livecrootp_storage", q.pool_to_livecroot_storage},
          {"veg_pf%ppool_to_deadcrootp", q.pool_to_deadcroot},
          {"veg_pf%ppool_to_deadcrootp_storage", q.pool_to_deadcroot_storage}};
}

TEST_P(BgcGroupC, PlantCNPAllocRD) {
  BgcRecording rec(GetParam());
  if (!rec.Has(rec.init_ts, "bgc_init:pft%grpnow") || rec.Steps("bgc_s2", "bgc_s3").empty())
    GTEST_SKIP() << "no phase-3 records in " << GetParam();
  const auto steps = rec.Steps("bgc_s2", "bgc_s3");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const std::string s2 = "bgc_s2", s3 = "bgc_s3";
  int nstor_branch = 0, n_limited_alloc = 0, downreg_set = 0, np = 0;
  auto run = [&](double leafcn_scale, Worst &w) {
  for (int ts : steps) {
    Bench b(rec, ts, s2);
    RunAlloc2(rec, ts, b, 1.0);
    b.SetPft(rec, leafcn_scale);
    const KELM::BgcPatchData &p = b.pat;
    const auto dn = DnViews(p);
    for (int k = 0; k < b.np; ++k) {
      auto in = [&](const std::string &m) { return rec.d(ts, s2, m)[k]; };
      for (const auto &m : dn) Put(m.second, k, in(m.first));  // unwritten members keep bgc_s2's
      Put(p.cf.annsum_npp, k, in("veg_cf%annsum_npp"));
      Put(p.nf.nutrient.plant_demand, k, in("veg_nf%plant_ndemand"));
      Put(p.pf.nutrient.plant_demand, k, in("veg_pf%plant_pdemand"));
      Put(p.cnstate.c_allometry, k, in("cnstate_vars%c_allometry_patch"));
      Put(p.cnstate.n_allometry, k, in("cnstate_vars%n_allometry_patch"));
      Put(p.cnstate.p_allometry, k, in("cnstate_vars%p_allometry_patch"));
      Put(p.ns.base.pool, k, in("veg_ns%npool"));
      Put(p.ps.base.pool, k, in("veg_ps%ppool"));
      Put(p.cf.availc, k, in("veg_cf%availc"));
      Put(p.cf.gpp_before_downreg, k, in("veg_cf%gpp_before_downreg"));
    }
    KELM::PlantCNPAllocRD(b.pat, b.col, b.in, b.par);
    const auto &itype = rec.i(ts, s2, "itype");
    const auto &nstor = rec.param1("vp%nstor");
    for (int kc = 0; kc < b.nc; ++kc) {
      for (int k = 0; k < b.np; ++k) {
        if (b.pcol[k] != kc) continue;
        ++np;
        if (nstor[itype[k]] > 1e-6) ++nstor_branch;
        const double ca = Get(p.cnstate.c_allometry, k), na = Get(p.cnstate.n_allometry, k),
                     pa = Get(p.cnstate.p_allometry, k);
        if (Get(p.nf.base.plant_alloc, k) * (ca / na) <= Get(p.pf.base.plant_alloc, k) * (ca / pa) + 0.0)
          ++n_limited_alloc;
        if (Get(p.cf.gpp_before_downreg, k) > 0.0) ++downreg_set;
        for (const auto &m : dn) w.Add(m.first, Get(m.second, k), rec.d(ts, s3, m.first)[k]);
      }
      w.Add("col_nf%plant_n_uptake_flux", Get(b.col.nf.nutrient.plant_uptake_flux, kc),
            rec.d(ts, s3, "col_nf%plant_n_uptake_flux")[kc]);
      w.Add("col_pf%plant_p_uptake_flux", Get(b.col.pf.nutrient.plant_uptake_flux, kc),
            rec.d(ts, s3, "col_pf%plant_p_uptake_flux")[kc]);
      w.Add("col_nf%sminn_to_plant", Get(b.col.nf.nutrient.smin_to_plant, kc), rec.d(ts, s3, "col_nf%sminn_to_plant")[kc]);
      w.Add("col_pf%sminp_to_plant", Get(b.col.pf.nutrient.smin_to_plant, kc), rec.d(ts, s3, "col_pf%sminp_to_plant")[kc]);
      Alloc2Run r;
      ReadAlloc2(b, kc, r);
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
