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
#include "biogeophys/HydrologyNoDrainageCNImpl.h"
#include "biogeophys/SoilMoistStressImpl.h"
#include "biogeophys/ActiveLayerImpl.h"
#include "biogeochem/BgcInputsGather.h"
#include "biogeochem/BgcParamsByName.h"
#include "main/SnowIndexing.h"
#include "biogeophys/DaylengthImpl.h"
#include "main/AccumulImpl.h"
#include "utils/DiagnosticReader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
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
  std::vector<std::string> changed;  // views whose expected value differs from the input
  int n = 0;
  void Changed(const std::string &name) {
    if (std::find(changed.begin(), changed.end(), name) == changed.end()) changed.push_back(name);
  }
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
  KELM::CropBgcRef crop;  // on; its branches are taken where the PFT is iscft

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
    crop.on = true;
    crop.patch = KELM::CropPatchData(np);
    crop.column = KELM::CropColumnData(nc);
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
    Put(b.crop.patch.ns.base.grain, k, rec.d(ts, s0, "veg_ns%grainn")[k]);
    for (const auto &v : {b.pat.cf.leaf_mr, b.pat.cf.froot_mr, b.pat.cf.livestem_mr,
                          b.pat.cf.livecroot_mr, b.crop.patch.cf.grain_mr, b.pat.cf.xr})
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
    KELM::MaintenanceResp(b.pat, b.col, b.in, b.par, b.crop);
    const KELM::VegCarbonFlux &cf = b.pat.cf;
    for (int k = 0; k < b.np; ++k) {
      w.Add("leaf_mr", Get(cf.leaf_mr, k), rec.d(ts, "bgc_s1", "veg_cf%leaf_mr")[k]);
      w.Add("froot_mr", Get(cf.froot_mr, k), rec.d(ts, "bgc_s1", "veg_cf%froot_mr")[k]);
      w.Add("livestem_mr", Get(cf.livestem_mr, k), rec.d(ts, "bgc_s1", "veg_cf%livestem_mr")[k]);
      w.Add("livecroot_mr", Get(cf.livecroot_mr, k), rec.d(ts, "bgc_s1", "veg_cf%livecroot_mr")[k]);
      w.Add("grain_mr", Get(b.crop.patch.cf.grain_mr, k), rec.d(ts, "bgc_s1", "veg_cf%grain_mr")[k]);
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
    KELM::MaintenanceResp(b.pat, b.col, b.in, b.par, b.crop);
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
int MarkI(int view, int i) { return 1000000 * (1 + view) + i; }  // an ELM integer's mark
void Fill(const KELM::Array1DI4 &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < h.size(); ++i) h.data()[i] = MarkI(id, static_cast<int>(i));
  Kokkos::deep_copy(v, h);
}
/// {elements now 0, elements still at their mark, total}.
std::vector<size_t> Count(const KELM::Array1DI4 &v, int id) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<size_t> c{0, 0, h.size()};
  for (size_t i = 0; i < h.size(); ++i) {
    c[0] += h.data()[i] == 0;
    c[1] += h.data()[i] == MarkI(id, static_cast<int>(i));
  }
  return c;
}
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
  // ELM zeroes these only on the first step, which gives the same values as
  // kELM's every-step zeroing for what reads them (gen_bgc_cnzero.py,
  // FIRST_STEP_AS_EVERY_STEP); between steps ELM keeps the last values.
  const std::vector<std::string> first_step_only = {"col_nf%decomp_npools_transport_tendency",
                                                    "col_nf%m_decomp_npools_to_fire_vr"};
  const auto list = CNZeroList();
  // The in-repo cuts (tests/data/README.md) keep only the labels the tests
  // read; the full binaries record every member.
  int zero_checked = 0, keep_checked = 0, zero_nonzero_s0 = 0, missing = 0;
  for (int ts : steps) {
    for (const auto &e : list) {
      if (std::find(group_a.begin(), group_a.end(), e.label) != group_a.end()) continue;
      if (std::find(first_step_only.begin(), first_step_only.end(), e.label) != first_step_only.end()) continue;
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
      Put(b.crop.patch.cf.grain_mr, k, in(s1, "veg_cf%grain_mr"));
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
    KELM::Allocation1PlantNPDemand(b.pat, b.col, b.in, b.par, b.clk, b.crop);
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
      g("curmr", b.crop.patch.cf.grain_curmr, "veg_cf%grain_curmr");
      g("xsmr", p.cf.leaf_xsmr, "veg_cf%leaf_xsmr");
      g("xsmr", p.cf.froot_xsmr, "veg_cf%froot_xsmr");
      g("xsmr", p.cf.livestem_xsmr, "veg_cf%livestem_xsmr");
      g("xsmr", p.cf.livecroot_xsmr, "veg_cf%livecroot_xsmr");
      g("xsmr", b.crop.patch.cf.grain_xsmr, "veg_cf%grain_xsmr");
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

// ----------------------------------------------------------------- group (d)
//
// Group (d) reads and writes a large share of the containers, so it is
// replayed generically: every container view is filled from bgc_s3 by the
// ELM label CNZero.inc gives it, the group runs, and every view is compared
// with bgc_s4. A view ELM changes in this span and kELM does not, or the
// reverse, fails the comparison like a wrong value does.

/// The record of `label` at tag, as rows: rank 1 -> one row of n1 values;
/// rank 2 -> n1 rows of n2; rank 3 -> slices label#1.. (each n1 x n2),
/// appended. Returns false if not recorded.
bool Record(const BgcRecording &rec, int ts, const std::string &tag, const std::string &label,
            std::vector<double> &out, int &n2, int &nq) {
  out.clear();
  n2 = 0;
  nq = 0;
  const std::string l = tag + ":" + label;
  auto add = [&](const std::string &x) {
    const auto &r = rec.r.get(ts, x);
    if (r.data2d.empty() && r.data1d.empty() && !r.idata.empty()) {
      out.insert(out.end(), r.idata.begin(), r.idata.end());  // an ELM integer, held exactly
      n2 = 1;
    } else if (r.data2d.empty()) {
      out.insert(out.end(), r.data1d.begin(), r.data1d.end());
      n2 = 1;
    } else {
      out.insert(out.end(), r.data2d.begin(), r.data2d.end());
      n2 = r.n2;
    }
    ++nq;
  };
  if (rec.Has(ts, l)) { add(l); return true; }
  for (int q = 1; rec.Has(ts, l + "#" + std::to_string(q)); ++q) add(l + "#" + std::to_string(q));
  return nq > 0;
}

/// Copy a record into a view (overloads by rank); counts the copied values.
size_t Load(const KELM::Array1DReal &v, const std::vector<double> &a, int, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  const size_t n = std::min(a.size(), static_cast<size_t>(h.extent(0)));
  for (size_t i = 0; i < n; ++i) h(i) = a[i];
  Kokkos::deep_copy(v, h);
  return n;
}
size_t Load(const KELM::Array2DReal &v, const std::vector<double> &a, int n2, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  const int n1 = static_cast<int>(a.size()) / n2, m = std::min(n2, static_cast<int>(h.extent(1)));
  size_t c = 0;
  for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i)
    for (int j = 0; j < m; ++j, ++c) h(i, j) = a[i * n2 + j];
  Kokkos::deep_copy(v, h);
  return c;
}
size_t Load(const KELM::Array3DReal &v, const std::vector<double> &a, int n2, int nq) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  const int per = static_cast<int>(a.size()) / nq, n1 = per / n2;
  const int m = std::min(n2, static_cast<int>(h.extent(1)));
  size_t c = 0;
  for (int q = 0; q < std::min(nq, static_cast<int>(h.extent(2))); ++q)
    for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i)
      for (int j = 0; j < m; ++j, ++c) h(i, j, q) = a[q * per + i * n2 + j];
  Kokkos::deep_copy(v, h);
  return c;
}

size_t Load(const KELM::Array1DI4 &v, const std::vector<double> &a, int, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  const size_t n = std::min(a.size(), static_cast<size_t>(h.extent(0)));
  for (size_t i = 0; i < n; ++i) h(i) = static_cast<int>(a[i]);
  Kokkos::deep_copy(v, h);
  return n;
}

/// The view's values in the record's order (the inverse of Load), for the
/// elements Load would write.
std::vector<double> Unload(const KELM::Array1DI4 &v, int n1, int, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<double> o;
  for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i) o.push_back(h(i));
  return o;
}
std::vector<double> Unload(const KELM::Array1DReal &v, int n1, int, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<double> o;
  for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i) o.push_back(h(i));
  return o;
}
std::vector<double> Unload(const KELM::Array2DReal &v, int n1, int n2, int) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<double> o;
  for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i)
    for (int j = 0; j < std::min(n2, static_cast<int>(h.extent(1))); ++j) o.push_back(h(i, j));
  return o;
}
std::vector<double> Unload(const KELM::Array3DReal &v, int n1, int n2, int nq) {
  auto h = Kokkos::create_mirror_view(v);
  Kokkos::deep_copy(h, v);
  std::vector<double> o;
  for (int q = 0; q < std::min(nq, static_cast<int>(h.extent(2))); ++q)
    for (int i = 0; i < std::min(n1, static_cast<int>(h.extent(0))); ++i)
      for (int j = 0; j < std::min(n2, static_cast<int>(h.extent(1))); ++j) o.push_back(h(i, j, q));
  return o;
}
/// The record's values in Load's order and coverage.
std::vector<double> Expected(const std::vector<double> &a, int n2, int nq, int e0, int e1, int e2) {
  const int per = static_cast<int>(a.size()) / nq, n1 = per / n2;
  std::vector<double> o;
  for (int q = 0; q < std::min(nq, e2); ++q)
    for (int i = 0; i < std::min(n1, e0); ++i)
      for (int j = 0; j < std::min(n2, e1); ++j) o.push_back(a[q * per + i * n2 + j]);
  return o;
}
int Ext(const KELM::Array1DReal &v, int d) { return d == 0 ? static_cast<int>(v.extent(0)) : 1; }
int Ext(const KELM::Array1DI4 &v, int d) { return d == 0 ? static_cast<int>(v.extent(0)) : 1; }
int Ext(const KELM::Array2DReal &v, int d) { return d < 2 ? static_cast<int>(v.extent(d)) : 1; }
int Ext(const KELM::Array3DReal &v, int d) { return static_cast<int>(v.extent(d)); }

/// Every container view from tag's records. Returns the labels not recorded.
std::vector<std::string> LoadContainers(const BgcRecording &rec, int ts, const std::string &tag, Bench &b) {
  std::vector<std::string> missing;
  KELM::BgcPatchData &bgcPatch = b.pat;
  KELM::BgcColumnData &bgcColumn = b.col;
  std::vector<double> a;
  int n2 = 0, nq = 0;
  auto one = [&](const std::string &label, auto &view) {
    if (!Record(rec, ts, tag, label, a, n2, nq)) { missing.push_back(label); return; }
    Load(view, a, n2, nq);
  };
#define KELM_CNZERO_1(name, label, view) one(label, view);
#define KELM_CNZERO_2(name, label, view, n) one(label, view);
#define KELM_CNZERO_3(name, label, view, n, m) one(label, view);
#define KELM_CNZERO_KEEP(name, label, view) one(label, view);
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
  return missing;
}

/// Every container view against tag's records: worst error per view,
/// relative to max(|ELM|, |value at bgc_s3|) so a pool that is a small
/// difference of large terms is graded on the terms' scale.
/// `scale`, by label, gives an element's own scale where the value is a
/// small residual of larger terms (in Expected's order).
void CompareContainers(const BgcRecording &rec, int ts, const std::string &tag, const std::string &tag0,
                       const Bench &b, Worst &w, std::vector<std::string> &failed, double tol,
                       const std::map<std::string, std::vector<double>> &scale = {}) {
  const KELM::BgcPatchData &bgcPatch = b.pat;
  const KELM::BgcColumnData &bgcColumn = b.col;
  std::vector<double> a, a0;
  int n2 = 0, nq = 0, m2 = 0, mq = 0;
  auto one = [&](const std::string &name, const std::string &label, const auto &view) {
    if (!Record(rec, ts, tag, label, a, n2, nq)) return;
    if (!Record(rec, ts, tag0, label, a0, m2, mq)) return;
    const int n1 = static_cast<int>(a.size()) / nq / n2;
    const auto got = Unload(view, n1, n2, nq);
    const auto exp = Expected(a, n2, nq, Ext(view, 0), Ext(view, 1), Ext(view, 2));
    const auto old = Expected(a0, n2, nq, Ext(view, 0), Ext(view, 1), Ext(view, 2));
    const auto sc = scale.find(label);
    auto sca = [&](size_t i) {
      const double x = std::abs(old[i]);
      return sc == scale.end() ? x : std::max(x, std::abs(sc->second.at(i)));
    };
    double worst = 0.0;
    bool changed = false;
    for (size_t i = 0; i < exp.size(); ++i) changed = changed || !(exp[i] == old[i] || (std::isnan(exp[i]) && std::isnan(old[i])));
    if (changed) w.Changed(name);
    for (size_t i = 0; i < exp.size(); ++i) {
      if (std::isnan(exp[i]) && std::isnan(got[i])) continue;
      if (got[i] == exp[i]) { w.AddScaled(name, 0.0, 0.0, 1.0); continue; }
      const double r = std::abs(got[i] - exp[i]) / std::max({1.0e-300, std::abs(exp[i]), sca(i)});
      w.AddScaled(name, got[i], exp[i], sca(i));
      worst = std::max(worst, r);
    }
    if (worst > tol && std::find(failed.begin(), failed.end(), name) == failed.end()) {
      failed.push_back(name);
      std::cout << "  step " << ts << " " << name << " (" << label << "): worst " << worst << "\n";
    }
  };
#define KELM_CNZERO_1(name, label, view) one(name, label, view);
#define KELM_CNZERO_2(name, label, view, n) one(name, label, view);
#define KELM_CNZERO_3(name, label, view, n, m) one(name, label, view);
#define KELM_CNZERO_KEEP(name, label, view) one(name, label, view);
#include "biogeochem/CNZero.inc"
#undef KELM_CNZERO_1
#undef KELM_CNZERO_2
#undef KELM_CNZERO_3
#undef KELM_CNZERO_KEEP
}

/// Group (d)'s parameters and inputs from outside the containers.
void FillGroupD(const BgcRecording &rec, int ts, Bench &b, double fstor2tran_scale) {
  KELM::PhenologyParams &ph = b.par.phen;
  ph.crit_dayl = rec.param("phen%crit_dayl");
  ph.crit_dayl_stress = rec.param("phen%crit_dayl_stress");
  ph.cumprec_onset = rec.param("phen%cumprec_onset");
  ph.ndays_on = rec.param("phen%ndays_on");
  ph.ndays_off = rec.param("phen%ndays_off");
  ph.fstor2tran = rec.param("phen%fstor2tran") * fstor2tran_scale;
  ph.crit_onset_fdd = rec.param("phen%crit_onset_fdd");
  ph.crit_onset_swi = rec.param("phen%crit_onset_swi");
  ph.soilpsi_on = rec.param("phen%soilpsi_on");
  ph.crit_offset_fdd = rec.param("phen%crit_offset_fdd");
  ph.crit_offset_swi = rec.param("phen%crit_offset_swi");
  ph.soilpsi_off = rec.param("phen%soilpsi_off");
  ph.lwtop = rec.param("phen%lwtop");
  const int npft = static_cast<int>(b.par.phen_pft.extent(0));
  // veg_vp where recorded, else pftvarcon (both indexed by itype).
  auto col1 = [&](const std::string &m) {
    std::vector<double> v(npft, 0.0);
    const std::string k = b.HasP(rec, "vp%" + m) ? "vp%" + m : "pft%" + m;
    if (!b.HasP(rec, k)) throw std::runtime_error("bgc_init:" + k + " not recorded");
    const auto &a = rec.param1(k);
    for (int i = 0; i < npft && i < static_cast<int>(a.size()); ++i) v[i] = a[i];
    return v;
  };
  const auto evergreen = col1("evergreen"), season_decid = col1("season_decid"),
             stress_decid = col1("stress_decid"), leaf_long = col1("leaf_long"),
             froot_long = col1("froot_long"), lflitcn = col1("lflitcn"), lflitcp = col1("lflitcp"),
             lf_flab = col1("lf_flab"), lf_fcel = col1("lf_fcel"), lf_flig = col1("lf_flig"),
             fr_flab = col1("fr_flab"), fr_fcel = col1("fr_fcel"), fr_flig = col1("fr_flig");
  auto h = Kokkos::create_mirror_view(b.par.phen_pft);
  for (int i = 0; i < npft; ++i)
    h(i) = KELM::PhenologyPftParams{evergreen[i], season_decid[i], stress_decid[i], leaf_long[i],
                                    froot_long[i], lflitcn[i],      lflitcp[i],      lf_flab[i],
                                    lf_fcel[i],    lf_flig[i],      fr_flab[i],      fr_fcel[i],
                                    fr_flig[i]};
  Kokkos::deep_copy(b.par.phen_pft, h);
  b.clk.dt = rec.s(ts, "bgc_s3", "dt");
  b.clk.dayspyr = rec.s(ts, "bgc_s3", "dayspyr");
  b.clk.year = static_cast<int>(rec.s(ts, "bgc_s3", "year"));
  // Biophysics: recorded at bgc_s0 of the same step (nothing in between
  // changes them); dayl, prev_dayl, prec10d at every boundary.
  const std::string s0 = "bgc_s0", s3 = "bgc_s3";
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int ngrnd = rec.n2(ts, s0, "soilstate_vars%soilpsi_col");
  for (int kc = 0; kc < b.nc; ++kc) {
    PutRow(b.in.t_soisno, kc, Row(rec, ts, s0, "col_es%t_soisno", kc, ntot, ntot - ngrnd, ngrnd));
    PutRow(b.in.soilpsi, kc, Row(rec, ts, s0, "soilstate_vars%soilpsi_col", kc, ngrnd, 0, ngrnd));
  }
  for (int k = 0; k < b.np; ++k) {
    Put(b.in.t_ref2m, k, rec.d(ts, s0, "veg_es%t_ref2m")[k]);
    Put(b.in.dayl, k, rec.d(ts, s3, "grc_pp%dayl")[k]);
    Put(b.in.prev_dayl, k, rec.d(ts, s3, "grc_pp%prev_dayl")[k]);
    Put(b.in.prec10, k, rec.d(ts, s3, "top_af%prec10d")[k]);
  }
}

/// Scales of group (d)'s residual quantities, in Expected's order:
/// - cpool: photosynthesis adds (psnsun + psnshade)*dt and allocation takes
///   nearly all of it back (2.8e-20 left of 1e-4 on the cold start);
/// - decomp_*pools_sourcesink: litterfall minus cascade losses, a change to
///   the pool, graded on the pool's size at bgc_s3.
std::map<std::string, std::vector<double>> GroupDScales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  const std::string s3 = "bgc_s3";
  const double dt = rec.s(ts, s3, "dt");
  std::vector<double> psn(b.np);
  for (int k = 0; k < b.np; ++k)
    psn[k] = (rec.d(ts, s3, "veg_cf%psnsun_to_cpool")[k] + rec.d(ts, s3, "veg_cf%psnshade_to_cpool")[k]) * dt;
  m["veg_cs%cpool"] = psn;
  const auto &v = b.col.cf.base.decomp_pools_sourcesink;
  for (const char *e : {"c", "n", "p"}) {
    std::vector<double> a;
    int n2 = 0, nq = 0;
    const std::string pools = std::string("col_") + e + "s%decomp_" + e + "pools_vr";
    if (!Record(rec, ts, s3, pools, a, n2, nq)) continue;
    m[std::string("col_") + e + "f%decomp_" + e + "pools_sourcesink"] =
        Expected(a, n2, nq, Ext(v, 0), Ext(v, 1), Ext(v, 2));
  }
  return m;
}

/// One replayed span of the step, bgc t0 -> t1, graded on every container
/// view. `fill` sets the parameters and inputs (and applies the negative
/// control when `control` is true); `run` calls the drivers.
struct Span {
  std::string t0, t1, what;
  std::function<void(const BgcRecording &, int, Bench &, bool control)> fill;
  std::function<void(Bench &)> run;
  std::function<std::map<std::string, std::vector<double>>(const BgcRecording &, int, const Bench &)> scales;
  double tol;              // bound on the worst error (measured worst noted at the call)
  std::string control;     // a view the negative control must move ...
  double control_min;      // ... by at least this
};

void ReplaySpan(const std::string &path, const Span &sp) {
  BgcRecording rec(path);
  const auto steps = rec.Steps(sp.t0, sp.t1);
  if (steps.empty() || !rec.Has(steps.front(), "bgc_s3:grc_pp%dayl"))
    GTEST_SKIP() << "no " << sp.t0 << "/" << sp.t1 << " (with grc_pp%dayl) in " << path;
  auto scales = [&](int ts, const Bench &b) {
    return sp.scales ? sp.scales(rec, ts, b) : std::map<std::string, std::vector<double>>{};
  };
  auto one = [&](int ts, bool control, Worst &w, std::vector<std::string> &failed, double tol, bool first) {
    Bench b(rec, ts, sp.t0);
    const auto missing = LoadContainers(rec, ts, sp.t0, b);
    if (first)
      for (const auto &m : missing) std::cout << "  not recorded: " << m << "\n";
    b.clk.dt = rec.s(ts, sp.t0, "dt");
    b.clk.dayspyr = rec.s(ts, sp.t0, "dayspyr");
    b.clk.year = static_cast<int>(rec.s(ts, sp.t0, "year"));
    b.clk.month = static_cast<int>(rec.s(ts, sp.t0, "mon"));
    b.clk.day = static_cast<int>(rec.s(ts, sp.t0, "day"));
    b.clk.secs = static_cast<int>(rec.s(ts, sp.t0, "tod"));
    b.clk.nstep = static_cast<int>(rec.s(ts, sp.t0, "nstep"));
    sp.fill(rec, ts, b, control);
    sp.run(b);
    CompareContainers(rec, ts, sp.t1, sp.t0, b, w, failed, tol, scales(ts, b));
  };
  Worst w;
  std::vector<std::string> failed;
  for (int ts : steps) one(ts, false, w, failed, sp.tol, ts == steps.front());
  std::cout << path << ": " << sp.what << " over " << steps.size() << " steps, " << w.n << " values, "
            << w.v.size() << " views graded, " << w.changed.size() << " changed by ELM in the span, worst "
            << w.Max() << "\n";
  for (auto &kv : w.v)
    if (kv.second > 1.0e-14) std::cout << "  " << kv.first << " " << kv.second << "\n";
  EXPECT_TRUE(failed.empty()) << failed.size() << " views differ from ELM's " << sp.t1;
  EXPECT_LT(w.Max(), sp.tol);
  Worst wc;
  std::vector<std::string> fc;
  for (int ts : steps) one(ts, true, wc, fc, 1.0e300, false);
  double moved = 0.0;
  for (auto &kv : wc.v)
    if (kv.first == sp.control) moved = kv.second;
  EXPECT_GT(moved, sp.control_min) << "negative control did not move " << sp.control;
}

class BgcGroupD : public ::testing::TestWithParam<std::string> {};

/// Phenology .. PhosphorusStateUpdate1 (EcosystemDynNoLeaching2), bgc_s3 ->
/// bgc_s4, on every container view.
TEST_P(BgcGroupD, PhenologyGrowthRespStateUpdate1) {
  Span sp;
  sp.t0 = "bgc_s3";
  sp.t1 = "bgc_s4";
  sp.what = "group (d)";
  // Negative control: fstor2tran moves the storage-to-transfer fluxes at
  // onset only; lwtop moves live wood turnover at every step of a woody
  // patch, so the control perturbs it.
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillGroupD(rec, ts, b, 1.0);
    if (control) b.par.phen.lwtop *= 1.0 + 1.0e-6;
  };
  sp.run = [](Bench &b) { KELM::EcosystemDynGroupD(b.pat, b.col, b.in, b.par, b.clk); };
  sp.scales = GroupDScales;
  // Measured worst over the six 2-day windows: 6.5e-16 (residuals graded
  // on their terms' scale, GroupDScales).
  sp.tol = 1.0e-14;
  sp.control = "bgcpatch:cf.base.livestem_to_deadstem";
  sp.control_min = 1.0e-7;
  ReplaySpan(GetParam(), sp);
}

// ----------------------------------------------------------------- group (e)

void FillGroupE(const BgcRecording &rec, int ts, Bench &b, double diffus_scale) {
  b.par.svt.som_diffus = rec.param("svt%som_diffus") * diffus_scale;
  b.par.svt.cryoturb_diffusion_k = rec.param("svt%cryoturb_diffusion_k");
  b.par.svt.max_altdepth_cryoturbation = rec.param("svt%max_altdepth_cryoturbation");
  for (int kc = 0; kc < b.nc; ++kc) {
    Put(b.in.altmax, kc, rec.d(ts, "bgc_s0", "canopystate_vars%altmax_col")[kc]);
    Put(b.in.altmax_lastyear, kc, rec.d(ts, "bgc_s0", "canopystate_vars%altmax_lastyear_col")[kc]);
  }
}

/// The transport tendency is (new - old - sourcesink)/dt, a residual of the
/// pool: graded on |pool at bgc_s4|/dt.
std::map<std::string, std::vector<double>> GroupEScales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  const double dt = rec.s(ts, "bgc_s4", "dt");
  const auto &v = b.col.cf.base.decomp_pools_transport_tendency;
  for (const char *e : {"c", "n", "p"}) {
    std::vector<double> a;
    int n2 = 0, nq = 0;
    if (!Record(rec, ts, "bgc_s4", std::string("col_") + e + "s%decomp_" + e + "pools_vr", a, n2, nq)) continue;
    auto x = Expected(a, n2, nq, Ext(v, 0), Ext(v, 1), Ext(v, 2));
    for (auto &y : x) y /= dt;
    m[std::string("col_") + e + "f%decomp_" + e + "pools_transport_tendency"] = x;
  }
  return m;
}

class BgcGroupE : public ::testing::TestWithParam<std::string> {};

/// SoilLittVertTransp, bgc_s4 -> bgc_s5, on every container view.
TEST_P(BgcGroupE, SoilLittVertTransp) {
  Span sp;
  sp.t0 = "bgc_s4";
  sp.t1 = "bgc_s5";
  sp.what = "group (e)";
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillGroupE(rec, ts, b, control ? 1.0 + 1.0e-3 : 1.0);
  };
  sp.run = [](Bench &b) { KELM::SoilLittVertTransp(b.col, b.in, b.par, b.clk); };
  sp.scales = GroupEScales;
  // Measured worst over the six 2-day windows: 1.6e-14 (the N transport
  // tendency, a residual graded on |pool|/dt).
  sp.tol = 1.0e-13;
  sp.control = "bgccol:cf.base.decomp_pools_transport_tendency";
  sp.control_min = 1.0e-8;
  ReplaySpan(GetParam(), sp);
}

// ----------------------------------------------------------------- group (f)

void FillGroupF(const BgcRecording &rec, int ts, Bench &b, double rmort_scale) {
  FillGroupD(rec, ts, b, 1.0);  // the litter split (phen_pft)
  KELM::GapMortalityParams &g = b.par.gapm;
  g.am = rec.param("gapm%am");
  g.spinup_mortality_factor = rec.param("spinup_mortality_factor");
  const auto &r = rec.param1("r_mort_soilorder");  // (0:nsoilorder)
  if (r.size() > static_cast<size_t>(KELM::GAPM_MAX_SOILORDER)) throw std::runtime_error("too many soil orders");
  for (size_t i = 0; i < r.size(); ++i) g.r_mort_soilorder[i] = r[i] * rmort_scale;
  const int npft = static_cast<int>(b.par.gapm_pft.extent(0));
  auto col1 = [&](const std::string &m) {
    std::vector<double> v(npft, 0.0);
    const std::string k = b.HasP(rec, "vp%" + m) ? "vp%" + m : "pft%" + m;
    const auto &a = rec.param1(k);
    for (int i = 0; i < npft && i < static_cast<int>(a.size()); ++i) v[i] = a[i];
    return v;
  };
  const auto woody = col1("woody"), needleleaf = col1("needleleaf"), climatezone = col1("climatezone");
  auto h = Kokkos::create_mirror_view(b.par.gapm_pft);
  for (int i = 0; i < npft; ++i) h(i) = KELM::GapMortalityPftParams{woody[i], needleleaf[i], climatezone[i]};
  Kokkos::deep_copy(b.par.gapm_pft, h);
  for (int kc = 0; kc < b.nc; ++kc) PutI(b.in.isoilorder, kc, rec.i(ts, "bgc_s0", "cnstate_vars%isoilorder")[kc]);
}

class BgcGroupF : public ::testing::TestWithParam<std::string> {};

/// GapMortality, StateUpdate2 (C, N, P), WoodProducts, CropHarvestPools,
/// bgc_s5 -> bgc_s6, on every container view (StateUpdate2h, not ported, is
/// the identity: the harvest fluxes are 0, which this comparison checks).
TEST_P(BgcGroupF, GapMortalityStateUpdate2WoodProducts) {
  Span sp;
  sp.t0 = "bgc_s5";
  sp.t1 = "bgc_s6";
  sp.what = "group (f)";
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillGroupF(rec, ts, b, control ? 1.0 + 1.0e-6 : 1.0);
  };
  sp.run = [](Bench &b) { KELM::EcosystemDynGroupF(b.pat, b.col, b.in, b.par, b.clk); };
  // Measured worst over the six 2-day windows: 4.2e-16.
  sp.tol = 1.0e-14;
  sp.control = "bgcpatch:cf.base.m_leaf_to_litter";
  sp.control_min = 1.0e-7;
  ReplaySpan(GetParam(), sp);
}

// ----------------------------------------------------------------- group (g)

/// Fire's parameters and inputs. The gridcell and topounit values are
/// recorded per soil patch; a column takes its first patch's. forc_lnfm is
/// not recorded (private to ELM's FireMod): it is read only on the natural
/// fire branch, which brazil never takes, so it is left 0. `peatf` > 0
/// replaces the surface peat fraction (the negative control).
void FillGroupG(const BgcRecording &rec, int ts, Bench &b, double peatf) {
  b.par.fire.spinup_mortality_factor = rec.param("spinup_mortality_factor");
  b.par.fire.use_nofire = 0;
  const int npft = static_cast<int>(b.par.fire_pft.extent(0));
  auto col1 = [&](const std::string &m) {
    std::vector<double> v(npft, 0.0);
    const std::string k = b.HasP(rec, "vp%" + m) ? "vp%" + m : "pft%" + m;
    const auto &a = rec.param1(k);
    for (int i = 0; i < npft && i < static_cast<int>(a.size()); ++i) v[i] = a[i];
    return v;
  };
  const char *names[] = {"woody",    "needleleaf", "evergreen", "climatezone", "graminoid", "crop",
                         "fsr_pft",  "fd_pft",     "cc_leaf",   "cc_lstem",    "cc_dstem",  "cc_other",
                         "fm_leaf",  "fm_lstem",   "fm_lroot",  "fm_root",     "fm_droot",  "fm_other",
                         "lf_flab",  "lf_fcel",    "lf_flig",   "fr_flab",     "fr_fcel",   "fr_flig"};
  std::vector<std::vector<double>> c;
  for (const char *n : names) c.push_back(col1(n));
  auto h = Kokkos::create_mirror_view(b.par.fire_pft);
  for (int i = 0; i < npft; ++i) {
    KELM::FirePftParams &q = h(i);
    double *f[] = {&q.woody,   &q.needleleaf, &q.evergreen, &q.climatezone, &q.graminoid, &q.crop,
                   &q.fsr_pft, &q.fd_pft,     &q.cc_leaf,   &q.cc_lstem,    &q.cc_dstem,  &q.cc_other,
                   &q.fm_leaf, &q.fm_lstem,   &q.fm_lroot,  &q.fm_root,     &q.fm_droot,  &q.fm_other,
                   &q.lf_flab, &q.lf_fcel,    &q.lf_flig,   &q.fr_flab,     &q.fr_fcel,   &q.fr_flig};
    for (size_t m = 0; m < c.size(); ++m) *f[m] = c[m][i];
  }
  Kokkos::deep_copy(b.par.fire_pft, h);
  const std::string t0 = "bgc_s6";
  const auto &pc = rec.i(ts, t0, "patch_column");
  std::vector<int> first(b.nc, -1);
  for (int k = static_cast<int>(pc.size()) - 1; k >= 0; --k) first[pc[k] - 1] = k;
  auto fill = [&](const KELM::Array1DReal &v, const std::string &label) {
    const auto &a = rec.d(ts, t0, label);
    for (int kc = 0; kc < b.nc; ++kc) Put(v, kc, a[first[kc]]);
  };
  fill(b.in.forc_t, "top_as%tbot");
  fill(b.in.forc_rh, "top_as%rhbot");
  fill(b.in.forc_wind, "top_as%windbot");
  fill(b.in.forc_rain, "top_af%rain");
  fill(b.in.forc_snow, "top_af%snow");
  fill(b.in.prec60, "top_af%prec60d");
  fill(b.in.forc_hdm, "fire%forc_hdm");
  fill(b.in.lat, "grc_pp%lat");
  fill(b.in.latdeg, "grc_pp%latdeg");
  fill(b.in.wttopounit, "col_pp%wttopounit");
  for (int kc = 0; kc < b.nc; ++kc) {
    Put(b.in.forc_lnfm, kc, 0.0);
    Put(b.in.fsat, kc, rec.d(ts, t0, "soilhydrology%fsat_col")[kc]);
    Put(b.in.wf, kc, rec.d(ts, "bgc_s0", "col_ws%wf")[kc]);
    Put(b.in.wf2, kc, rec.d(ts, "bgc_s0", "col_ws%wf2")[kc]);
    Put(b.in.t_soi17cm, kc, rec.d(ts, "bgc_s0", "col_es%t_soi17cm")[kc]);
    if (peatf > 0.0) Put(b.col.cnstate.peatf_lf, kc, peatf);
  }
  const auto &bt = rec.d(ts, t0, "energyflux%btran2");
  for (size_t k = 0; k < bt.size(); ++k) Put(b.in.btran2, static_cast<int>(k), bt[k]);
}

class BgcGroupG : public ::testing::TestWithParam<std::string> {};

/// FireArea, FireFluxes, CarbonStateUpdate3, veg/col_cf_summary_for_ch4,
/// bgc_s6 -> bgc_s7, on every container view. On brazil the burned area is
/// 0 (tropical trees > 0.6, no crop, no peat), so the fire fluxes are 0;
/// FireArea's column factors (lgdp, lpop, fsr, fd, trotr) are not.
TEST_P(BgcGroupG, FireStateUpdate3SummaryForCh4) {
  Span sp;
  sp.t0 = "bgc_s6";
  sp.t1 = "bgc_s7";
  sp.what = "group (g)";
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillGroupG(rec, ts, b, control ? 0.01 : 0.0);
  };
  sp.run = [](Bench &b) { KELM::EcosystemDynGroupG(b.pat, b.col, b.in, b.par, b.clk); };
  sp.tol = 1.0e-14;
  sp.control = "bgccol:cnstate.farea_burned";
  sp.control_min = 1.0;
  ReplaySpan(GetParam(), sp);
}

// ----------------------------------------------------------------- group (h)

/// EcosystemDynLeaching's parameters and inputs. The biophysical inputs
/// (soil water, drainage, runoff) are recorded at bgc_s10, after
/// HydrologyDrainage. `sf_scale` scales sf_no3 (the negative control).
void FillGroupH(const BgcRecording &rec, int ts, Bench &b, double sf_scale) {
  b.par.sf_no3 = rec.param("ndyn%sf_no3") * sf_scale;
  KELM::SoilorderConParams &so = b.par.so;
  auto order = [&](double *dst, const std::string &m) {
    const auto &a = rec.param1("soc%" + m);  // (0:nsoilorder)
    if (a.size() > static_cast<size_t>(KELM::GAPM_MAX_SOILORDER)) throw std::runtime_error("too many soil orders");
    for (size_t i = 0; i < a.size(); ++i) dst[i] = a[i];
  };
  order(so.r_weather, "r_weather");
  order(so.r_adsorp, "r_adsorp");
  order(so.r_desorp, "r_desorp");
  order(so.r_occlude, "r_occlude");
  order(so.k_s1_biochem, "k_s1_biochem");
  order(so.smax, "smax");
  order(so.ks_sorption, "ks_sorption");
  const std::string s10 = "bgc_s10";
  const int ng = static_cast<int>(b.in.h2osoi_liq.extent(1));
  const int ntot = rec.n2(ts, s10, "col_ws%h2osoi_liq");
  for (int kc = 0; kc < b.nc; ++kc) {
    PutI(b.in.isoilorder, kc, rec.i(ts, s10, "cnstate_vars%isoilorder")[kc]);
    PutI(b.in.nlevbed, kc, rec.i(ts, s10, "nlevbed")[kc]);
    Put(b.in.qflx_drain, kc, rec.d(ts, s10, "col_wf%qflx_drain")[kc]);
    Put(b.in.qflx_surf, kc, rec.d(ts, s10, "col_wf%qflx_surf")[kc]);
    PutRow(b.in.h2osoi_liq, kc, Row(rec, ts, s10, "col_ws%h2osoi_liq", kc, ntot, ntot - ng, ng));
  }
}

/// The leached integrals and the Langmuir adsorption/desorption rates are
/// sums whose terms cancel (the transport tendency integrates to ~1e-21
/// from terms of ~1e-17), so each is graded on the size of its terms: the
/// integral of |tendency| for leaching, and the sum of |terms| of the net
/// mineral-P rate, times a/(1+a) or 1/(1+a), for adsorption and desorption
/// (and their depth integrals for the column totals). nep = gpp - er and
/// the balances built on it are graded on |gpp| + |er|.
std::map<std::string, std::vector<double>> GroupHScales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  const std::string s10 = "bgc_s10", s11 = "bgc_s11";
  const int nc = b.nc, nlev = b.dims.nlevdecomp, nfull = b.dims.nlevdecomp_full, npools = b.dims.ndecomp_pools;
  const auto &dz = rec.param1("dzsoi_decomp");
  std::vector<double> a;
  int n2 = 0, nq = 0;
  for (const char *e : {"n", "p"}) {
    const std::string tt = std::string("col_") + e + "f%decomp_" + e + "pools_transport_tendency";
    if (!Record(rec, ts, s10, tt, a, n2, nq)) continue;
    const int per = static_cast<int>(a.size()) / nq;
    std::vector<double> pools(nc * npools, 0.0), som(nc, 0.0);
    for (int c = 0; c < nc; ++c)
      for (int l = 0; l < std::min(nq, npools); ++l) {
        double x = 0.0;
        for (int j = 0; j < nlev; ++j) x += std::abs(a[l * per + c * n2 + j] * dz[j]);
        pools[c * npools + l] = x;
        som[c] += x;
      }
    m[std::string("col_") + e + "f%decomp_" + e + "pools_leached"] = pools;
    m[std::string("col_") + e + "f%som_" + e + "_leached"] = som;
  }
  std::vector<double> terms(nc * nfull, 0.0);
  auto add2 = [&](const std::string &label) {
    if (!Record(rec, ts, s11, label, a, n2, nq)) return;
    const int per = static_cast<int>(a.size()) / nq;
    for (int q = 0; q < nq; ++q)
      for (int c = 0; c < nc; ++c)
        for (int j = 0; j < std::min(n2, nfull); ++j) terms[c * nfull + j] += std::abs(a[q * per + c * n2 + j]);
  };
  for (const char *t : {"col_pf%decomp_cascade_sminp_flux_vr", "col_pf%biochem_pmin_vr", "col_pf%primp_to_labilep_vr",
                        "col_pf%secondp_to_labilep_vr", "col_pf%supplement_to_sminp_vr", "col_pf%sminp_to_plant_vr",
                        "col_pf%labilep_to_secondp_vr", "col_pf%sminp_leached_vr"})
    add2(t);
  const auto &smax = rec.param1("soc%smax");
  const auto &ks = rec.param1("soc%ks_sorption");
  const auto &iso = rec.i(ts, s10, "cnstate_vars%isoilorder");
  const int ns = rec.n2(ts, s10, "col_ps%solutionp_vr");
  const auto &sol0 = rec.d2(ts, s10, "col_ps%solutionp_vr");
  const auto &sol1 = rec.d2(ts, s11, "col_ps%solutionp_vr");
  std::vector<double> ads(nc * nfull, 0.0), des(nc * nfull, 0.0);
  for (int c = 0; c < nc; ++c)
    for (int j = 0; j < nlev; ++j) {
      const double sm = smax[iso[c]], k = ks[iso[c]];
      const double k0 = k + sol0[c * ns + j], k1 = k + sol1[c * ns + j];
      const double a0 = sm * k / (k0 * k0), a1 = sm * k / (k1 * k1);
      ads[c * nfull + j] = terms[c * nfull + j] * a0 / (1.0 + a0);
      des[c * nfull + j] = terms[c * nfull + j] / (1.0 + a1);
    }
  std::vector<double> ads_c(nc, 0.0), des_c(nc, 0.0);
  for (int c = 0; c < nc; ++c)
    for (int j = 0; j < nlev; ++j) {
      ads_c[c] += ads[c * nfull + j] * dz[j];
      des_c[c] += des[c * nfull + j] * dz[j];
    }
  m["col_pf%adsorb_to_labilep_vr"] = ads;
  m["col_pf%desorb_to_solutionp_vr"] = des;
  m["col_pf%adsorb_to_labilep"] = ads_c;
  m["col_pf%desorb_to_solutionp"] = des_c;
  std::vector<double> ce(nc);
  for (int c = 0; c < nc; ++c) ce[c] = std::abs(rec.d(ts, s11, "col_cf%gpp")[c]) + std::abs(rec.d(ts, s11, "col_cf%er")[c]);
  for (const char *v : {"col_cf%nep", "col_cf%nbp", "col_cf%nee", "col_cf%landuptake"}) m[v] = ce;
  return m;
}

class BgcGroupH : public ::testing::TestWithParam<std::string> {};

/// EcosystemDynLeaching, bgc_s10 -> bgc_s11: the mineral-P transforms, N and
/// P leaching, N and P StateUpdate3, PrecisionControl and the twelve
/// summaries, on every container view. Negative control: sf_no3 * (1 + 1e-6).
TEST_P(BgcGroupH, EcosystemDynLeaching) {
  Span sp;
  sp.t0 = "bgc_s10";
  sp.t1 = "bgc_s11";
  sp.what = "group (h)";
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillGroupH(rec, ts, b, control ? 1.0 + 1.0e-6 : 1.0);
  };
  sp.run = [](Bench &b) { KELM::EcosystemDynLeaching(b.pat, b.col, b.in, b.par, b.clk); };
  sp.scales = GroupHScales;
  // Measured worst over the seven windows: 5.6e-16 (ad_y11_dec30).
  sp.tol = 1.0e-14;
  sp.control = "bgccol:nf.smin_no3_leached_vr";
  sp.control_min = 1.0e-7;
  ReplaySpan(GetParam(), sp);
}

// ----------------------------------------------------------- VegStructUpdate

/// VegStructUpdate's PFT columns, its inputs at step ts and the old LAI/SAI.
/// `sla_scale` scales slatop (the negative control). With `set_state`
/// false, leafc and deadstemc are left as they are (a chained replay).
void FillVegStruct(const BgcRecording &rec, int ts, Bench &b, double sla_scale, bool set_state = true) {
  b.par.fire.spinup_mortality_factor = rec.param("spinup_mortality_factor");
  b.clk.dt = rec.s(ts, "bgc_s11", "dt");
  const int npft = static_cast<int>(b.par.vegstruct_pft.extent(0));
  auto col1 = [&](const std::string &m) {
    std::vector<double> v(npft, 0.0);
    const std::string k = b.HasP(rec, "vp%" + m) ? "vp%" + m : "pft%" + m;
    const auto &a = rec.param1(k);
    for (int i = 0; i < npft && i < static_cast<int>(a.size()); ++i) v[i] = a[i];
    return v;
  };
  const char *names[] = {"slatop",   "dsladlai", "z0mr",  "displar", "dwood", "bendresist",
                         "vegshape", "stocking", "taper", "woody",   "crop"};
  std::vector<std::vector<double>> c;
  for (const char *n : names) c.push_back(col1(n));
  auto h = Kokkos::create_mirror_view(b.par.vegstruct_pft);
  for (int i = 0; i < npft; ++i) {
    KELM::VegStructPftParams &q = h(i);
    double *f[] = {&q.slatop,   &q.dsladlai, &q.z0mr,  &q.displar, &q.dwood, &q.bendresist,
                   &q.vegshape, &q.stocking, &q.taper, &q.woody,   &q.crop};
    for (size_t m = 0; m < c.size(); ++m) *f[m] = c[m][i];
    q.slatop *= sla_scale;
  }
  Kokkos::deep_copy(b.par.vegstruct_pft, h);
  const std::string s10 = "bgc_s10", s11 = "bgc_s11";
  const auto &soilp = rec.i(ts, s11, "soilp");
  const auto &hgt = rec.d(ts, "cantemp_out", "forc_hgt_u_patch");
  for (int k = 0; k < b.np; ++k) {
    if (set_state) {
      Put(b.pat.cs.base.leaf, k, rec.d(ts, s11, "veg_cs%leafc")[k]);
      Put(b.pat.cs.base.deadstem, k, rec.d(ts, s11, "veg_cs%deadstemc")[k]);
    }
    Put(b.pat.canopy.tlai, k, rec.d(ts, s10, "canopystate_vars%tlai_patch")[k]);
    Put(b.pat.canopy.tsai, k, rec.d(ts, s10, "canopystate_vars%tsai_patch")[k]);
    Put(b.in.forc_hgt_u_patch, k, hgt[soilp[k] - 1]);
  }
  for (int kc = 0; kc < b.nc; ++kc) Put(b.in.snow_depth, kc, rec.d(ts, s10, "col_ws%snow_depth")[kc]);
}

class BgcVegStruct : public ::testing::TestWithParam<std::string> {};

/// VegStructUpdate, bgc_s11 -> bgc_s12. canopystate_vars is recorded only
/// with the biophysics (bgc_s0, bgc_s10), and nothing between VegStructUpdate
/// and the next step's EcosystemDynNoLeaching1 writes these members, so the
/// expected values are step ts+1's bgc_s0 (checked: equal to its bgc_s10).
/// hbot and esai are not recorded: they are checked only through elai+esai's
/// frac_veg_nosno_alb. Negative control: slatop * (1 + 1e-6).
TEST_P(BgcVegStruct, VegStructUpdate) {
  BgcRecording rec(GetParam());
  std::vector<int> steps;
  for (int ts : rec.Steps("bgc_s11", "bgc_s12"))
    if (rec.Has(ts + 1, "bgc_s0:canopystate_vars%tlai_patch") && rec.Has(ts, "cantemp_out:forc_hgt_u_patch"))
      steps.push_back(ts);
  ASSERT_GT(steps.size(), 10u);
  Worst w;
  double moved = 0.0, ctl = 0.0;
  const char *real_names[] = {"tlai", "tsai", "htop", "elai"};
  for (int ts : steps) {
    const std::string s0n = "bgc_s0";
    for (int pass = 0; pass < 2; ++pass) {
      Bench b(rec, ts, "bgc_s11");
      FillVegStruct(rec, ts, b, pass == 0 ? 1.0 : 1.0 + 1.0e-6);
      KELM::VegStructUpdate(b.pat, b.col, b.in, b.par, b.clk);
      const KELM::Array1DReal views[] = {b.pat.canopy.tlai, b.pat.canopy.tsai, b.pat.canopy.htop, b.pat.canopy.elai};
      for (int m = 0; m < 4; ++m) {
        const auto a = Unload(views[m], b.np, 1, 1);
        const std::string lab = std::string("canopystate_vars%") + real_names[m] + "_patch";
        const auto &e = rec.d(ts + 1, s0n, lab);
        const auto &old = rec.d(ts, "bgc_s10", lab);
        // the expected values are the next step's bgc_s0 only if its bgc_s10 agrees
        ASSERT_EQ(e, rec.d(ts + 1, "bgc_s10", lab)) << lab << " changed inside step " << ts + 1;
        for (int k = 0; k < b.np; ++k) {
          if (pass == 0) {
            w.Add(real_names[m], a[k], e[k]);
            moved = std::max(moved, RelErr(old[k], e[k]));
          } else if (m == 0) {
            ctl = std::max(ctl, RelErr(a[k], e[k]));
          }
        }
      }
      if (pass == 0) {
        const auto fv = Unload(b.pat.canopy.frac_veg_nosno_alb, b.np, 1, 1);
        const auto &e = rec.i(ts + 1, s0n, "canopystate_vars%frac_veg_nosno_alb_patch");
        for (int k = 0; k < b.np; ++k) w.Add("frac_veg_nosno_alb", fv[k], e[k]);
      }
    }
  }
  w.Print(GetParam() + ": VegStructUpdate over " + std::to_string(steps.size()) + " steps, LAI/SAI/height moved by " +
          std::to_string(moved) + ", control " + std::to_string(ctl));
  // Measured worst over the seven windows: see the commit.
  EXPECT_LT(w.Max(), 1.0e-14);
  EXPECT_GT(moved, 0.0) << "the canopy never changed: nothing was tested";
  EXPECT_GT(ctl, 1.0e-7) << "the negative control did not move tlai";
}

/// The CN canopy hand-off (B5): VegStructUpdate at step ts, then
/// CanopyStateToBiophysics, graded against what ELM's biophysics READ at step
/// ts+1 (canhydro, canflx, cantemp, surfrad, sunshade, dust, bgflux, soilflx
/// inputs), at the BGC patches. Measured first from the recordings alone: those
/// inputs equal the next step's canopystate_vars exactly, every step, nine
/// windows -- nothing transforms the canopy between VegStructUpdate and the
/// biophysics. Negative control: slatop * (1 + 1e-6) moves canhydro's elai.
TEST_P(BgcVegStruct, CanopyHandOffToBiophysics) {
  BgcRecording rec(GetParam());
  std::vector<int> steps;
  for (int ts : rec.Steps("bgc_s11", "bgc_s12"))
    if (rec.Has(ts + 1, "canhydro_in:elai") && rec.Has(ts + 1, "bgc_s0:soilp") &&
        rec.Has(ts, "cantemp_out:forc_hgt_u_patch"))
      steps.push_back(ts);
  ASSERT_GT(steps.size(), 10u);
  struct Pair { const char *tag, *name; int which; };  // which: 0 elai 1 esai 2 tlai 3 tsai 4 htop
  const Pair reals[] = {{"canhydro_in", "elai", 0}, {"canhydro_in", "esai", 1}, {"canflx_in", "elai", 0},
                        {"canflx_in", "esai", 1},   {"canflx_in", "htop", 4},   {"cantemp_in", "elai", 0},
                        {"cantemp_in", "esai", 1},  {"cantemp_in", "htop", 4},  {"surfrad_in", "elai", 0},
                        {"sunshade_in", "elai", 0}, {"dust_in", "tlai", 2},     {"dust_in", "tsai", 3}};
  const char *flags[] = {"canhydro_in", "canflx_in", "cantemp_in", "bgflux_in", "soilflx_in"};
  Worst w;
  double ctl = 0.0;
  int graded = 0;
  for (int ts : steps) {
    const auto &soilp = rec.i(ts + 1, "bgc_s0", "soilp");
    for (int pass = 0; pass < 2; ++pass) {
      Bench b(rec, ts, "bgc_s11");
      FillVegStruct(rec, ts, b, pass == 0 ? 1.0 : 1.0 + 1.0e-6);
      KELM::VegStructUpdate(b.pat, b.col, b.in, b.par, b.clk);
      KELM::CanopyBiophysicsViews v;
      v.elai = KELM::Array1DReal("elai", b.np);
      v.esai = KELM::Array1DReal("esai", b.np);
      v.tlai = KELM::Array1DReal("tlai", b.np);
      v.tsai = KELM::Array1DReal("tsai", b.np);
      v.htop = KELM::Array1DReal("htop", b.np);
      v.frac_veg_nosno = KELM::Array1DI4("fvn", b.np);
      v.active = KELM::Array1DI4("active", b.np);
      Kokkos::deep_copy(v.active, 1);  // every BGC patch is an active soil patch
      KELM::CanopyStateToBiophysics(b.pat.canopy, v);
      const std::vector<double> got[] = {Unload(v.elai, b.np, 1, 1), Unload(v.esai, b.np, 1, 1),
                                         Unload(v.tlai, b.np, 1, 1), Unload(v.tsai, b.np, 1, 1),
                                         Unload(v.htop, b.np, 1, 1)};
      const auto fvn = Unload(v.frac_veg_nosno, b.np, 1, 1);
      ASSERT_EQ(static_cast<int>(soilp.size()), b.np);
      for (const auto &q : reals) {
        const auto &e = rec.d(ts + 1, q.tag, q.name);
        for (int k = 0; k < b.np; ++k) {
          const double ek = e[soilp[k] - 1];
          if (pass == 0) { w.Add(std::string(q.tag) + ":" + q.name, got[q.which][k], ek); ++graded; }
          else if (q.which == 0 && std::string(q.tag) == "canhydro_in") ctl = std::max(ctl, RelErr(got[0][k], ek));
        }
      }
      if (pass == 0)
        for (const char *t : flags) {
          const auto &e = rec.i(ts + 1, t, "frac_veg_nosno");
          for (int k = 0; k < b.np; ++k) w.Add(std::string(t) + ":frac_veg_nosno", fvn[k], e[soilp[k] - 1]);
        }
    }
  }
  w.Print(GetParam() + ": canopy hand-off over " + std::to_string(steps.size()) + " steps, " +
          std::to_string(graded) + " values, control " + std::to_string(ctl));
  EXPECT_LT(w.Max(), 1.0e-14);
  EXPECT_GT(ctl, 1.0e-7) << "the negative control did not move elai";
}

// ------------------------------------------------------------ spinup transition

/// B8: ELM's AD exit, applied when an AD restart is read into a normal run.
/// tests/data/spinup_exit_ad50.bin (tools/cut_spinup_transition.py) holds the
/// year-50 AD restart's pools (spinup_before) and ELM's pools at the normal
/// startup's first record (spinup_after, bgc_s0 of step 0), with the
/// parameters. Checked by hand first: the restart's pools times ELM's
/// multipliers equal spinup_after exactly. Not covered by the reference:
/// spinup_mortality_factor is 1 there, so the dead-wood scaling is checked
/// against a hand value (factor 3) instead; entering AD has no ELM reference
/// and is checked as exit's inverse. Negative control: scalaravg * (1+1e-6).
namespace {
struct SpinupRef {
  kelm::DiagnosticReader r;
  explicit SpinupRef(const std::string &path) : r(path) {}
  const kelm::DiagRecord &g(const std::string &l) const { return r.get(0, l); }
  std::vector<double> v(const std::string &l) const {
    const auto &x = g(l);
    if (!x.data1d.empty()) return x.data1d;
    if (!x.data2d.empty()) return x.data2d;
    if (!x.idata.empty()) return std::vector<double>(x.idata.begin(), x.idata.end());
    return {x.scalar};
  }
};

struct SpinupBench {
  KELM::BgcDims d;
  int np = 0, nc = 0, nlev = 0;
  KELM::BgcPatchData pat;
  KELM::BgcColumnData col;
  KELM::BgcInputs in;
  KELM::BgcParams par;
  SpinupBench(const SpinupRef &R, double scalaravg_scale) {
    nc = static_cast<int>(R.v("spinup_after:soilc").size());
    np = static_cast<int>(R.v("spinup_after:soilp").size());
    nlev = static_cast<int>(R.v("spinup_before:col_cs%decomp_cpools_vr#1").size()) / nc;
    d.nlevdecomp_full = nlev;
    d.nlevdecomp = static_cast<int>(R.v("bgc_init:nlevdecomp")[0]);
    d.ndecomp_pools = KELM::DECOMP_CN_NPOOLS;
    d.ndecomp_cascade_transitions = KELM::DECOMP_CN_NTRANS;
    pat = KELM::BgcPatchData(np, d);
    col = KELM::BgcColumnData(nc, d);
    in = KELM::BgcInputs(np, nc);
    par = KELM::BgcParams(nlev, 1);
    const auto sf = R.v("bgc_init:dcc%spinup_factor");
    for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q) par.decomp.spinup_factor[q] = sf[q + 1];
    const auto smax = R.v("bgc_init:soc%smax"), ks = R.v("bgc_init:soc%ks_sorption");
    for (size_t o = 0; o < smax.size(); ++o) { par.so.smax[o] = smax[o]; par.so.ks_sorption[o] = ks[o]; }
    par.fire.spinup_mortality_factor = R.v("bgc_init:spinup_mortality_factor")[0];
    par.spinup_state = static_cast<int>(R.v("bgc_init:spinup_state")[0]);
    const auto sa = R.v("spinup_after:cnstate_vars%scalaravg_col");
    for (int c = 0; c < nc; ++c) {
      std::vector<double> row(nlev);
      for (int j = 0; j < nlev; ++j) row[j] = sa[c * nlev + j] * scalaravg_scale;
      PutRow(col.cnstate.scalaravg, c, row);
      PutI(in.isoilorder, c, static_cast<int>(R.v("spinup_after:cnstate_vars%isoilorder")[c]));
      Put(in.labp, c, R.v("spinup_after:cnstate_vars%labp_col")[c]);
      Put(in.secp, c, R.v("spinup_after:cnstate_vars%secp_col")[c]);
      Put(in.occp, c, R.v("spinup_after:cnstate_vars%occp_col")[c]);
      Put(in.prip, c, R.v("spinup_after:cnstate_vars%prip_col")[c]);
    }
    const KELM::Array3DReal pools[3] = {col.cs.base.decomp_pools_vr, col.ns.base.decomp_pools_vr,
                                        col.ps.base.decomp_pools_vr};
    for (int e = 0; e < 3; ++e)
      for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q) {
        const char el = "cnp"[e];
        const auto a = R.v(std::string("spinup_before:col_") + el + "s%decomp_" + el + "pools_vr#" +
                           std::to_string(q + 1));
        for (int c = 0; c < nc; ++c)
          for (int j = 0; j < nlev; ++j) Put3(pools[e], c, j, q, a[c * nlev + j]);
      }
    const KELM::Array2DReal minp[5] = {col.ps.solutionp_vr, col.ps.labilep_vr, col.ps.secondp_vr,
                                       col.ps.occlp_vr, col.ps.primp_vr};
    const char *mn[5] = {"solutionp_vr", "labilep_vr", "secondp_vr", "occlp_vr", "primp_vr"};
    for (int m = 0; m < 5; ++m) {
      const auto a = R.v(std::string("spinup_before:col_ps%") + mn[m]);
      for (int c = 0; c < nc; ++c)
        PutRow(minp[m], c, std::vector<double>(a.begin() + c * nlev, a.begin() + (c + 1) * nlev));
    }
    const KELM::Array1DReal ds[3] = {pat.cs.base.deadstem, pat.ns.base.deadstem, pat.ps.base.deadstem};
    const KELM::Array1DReal dc[3] = {pat.cs.base.deadcroot, pat.ns.base.deadcroot, pat.ps.base.deadcroot};
    const char *vt[3] = {"veg_cs%", "veg_ns%", "veg_ps%"};
    for (int e = 0; e < 3; ++e) {
      const char el = "cnp"[e];
      const auto s = R.v(std::string("spinup_before:") + vt[e] + "deadstem" + el);
      const auto r = R.v(std::string("spinup_before:") + vt[e] + "deadcroot" + el);
      for (int k = 0; k < np; ++k) { Put(ds[e], k, s[k]); Put(dc[e], k, r[k]); }
    }
    const auto pp = R.v("spinup_before:veg_ps%ppool"), lp = R.v("spinup_before:veg_ps%leafp"),
               ls = R.v("spinup_before:veg_ps%leafp_storage");
    for (int k = 0; k < np; ++k) {
      Put(pat.ps.base.pool, k, pp[k]);
      Put(pat.ps.base.leaf, k, lp[k]);
      Put(pat.ps.base.leaf_storage, k, ls[k]);
    }
  }
};
}  // namespace

TEST(BgcSpinupTransition, ExitMatchesELM) {
  const std::string path = KELM_SPINUP_EXIT_REF;
  std::ifstream probe(path);
  if (!probe) GTEST_SKIP() << "no " << path;
  SpinupRef R(path);
  Worst w;
  double ctl = 0.0;
  for (int pass = 0; pass < 2; ++pass) {
    SpinupBench b(R, pass == 0 ? 1.0 : 1.0 + 1.0e-6);
    ASSERT_EQ(b.par.spinup_state, 0);
    ASSERT_EQ(KELM::SpinupTransition(b.pat, b.col, b.in, b.par, 1), 1);
    const KELM::Array3DReal pools[3] = {b.col.cs.base.decomp_pools_vr, b.col.ns.base.decomp_pools_vr,
                                        b.col.ps.base.decomp_pools_vr};
    for (int e = 0; e < 3; ++e) {
      const auto got = Unload(pools[e], b.nc, b.nlev, KELM::DECOMP_CN_NPOOLS);  // q, c, j
      for (int q = 0; q < KELM::DECOMP_CN_NPOOLS; ++q) {
        const char el = "cnp"[e];
        const std::string lab = std::string("col_") + el + "s%decomp_" + el + "pools_vr#" + std::to_string(q + 1);
        const auto exp = R.v("spinup_after:" + lab);
        for (int c = 0; c < b.nc; ++c)
          for (int j = 0; j < b.nlev; ++j) {
            const double a = got[(q * b.nc + c) * b.nlev + j], x = exp[c * b.nlev + j];
            if (pass == 0) w.Add(lab, a, x);
            else ctl = std::max(ctl, RelErr(a, x));
          }
      }
    }
    if (pass == 1) continue;
    const KELM::Array2DReal minp[5] = {b.col.ps.solutionp_vr, b.col.ps.labilep_vr, b.col.ps.secondp_vr,
                                       b.col.ps.occlp_vr, b.col.ps.primp_vr};
    const char *mn[5] = {"solutionp_vr", "labilep_vr", "secondp_vr", "occlp_vr", "primp_vr"};
    for (int m = 0; m < 5; ++m) {
      const auto got = Unload(minp[m], b.nc, b.nlev, 1);
      const auto exp = R.v(std::string("spinup_after:col_ps%") + mn[m]);
      for (int c = 0; c < b.nc; ++c)
        for (int j = 0; j < b.nlev; ++j) w.Add(mn[m], got[c * b.nlev + j], exp[c * b.nlev + j]);
    }
    const KELM::Array1DReal vv[9] = {b.pat.cs.base.deadstem, b.pat.cs.base.deadcroot, b.pat.ns.base.deadstem,
                                     b.pat.ns.base.deadcroot, b.pat.ps.base.deadstem, b.pat.ps.base.deadcroot,
                                     b.pat.ps.base.pool,      b.pat.ps.base.leaf,     b.pat.ps.base.leaf_storage};
    const char *vl[9] = {"veg_cs%deadstemc", "veg_cs%deadcrootc", "veg_ns%deadstemn", "veg_ns%deadcrootn",
                         "veg_ps%deadstemp", "veg_ps%deadcrootp", "veg_ps%ppool",     "veg_ps%leafp",
                         "veg_ps%leafp_storage"};
    for (int m = 0; m < 9; ++m) {
      const auto got = Unload(vv[m], b.np, 1, 1);
      const auto exp = R.v(std::string("spinup_after:") + vl[m]);
      for (int k = 0; k < b.np; ++k) w.Add(vl[m], got[k], exp[k]);
    }
  }
  w.Print("AD exit (year-50 restart -> normal startup)");
  EXPECT_LT(w.Max(), 1.0e-15);
  EXPECT_GT(ctl, 1.0e-7) << "the negative control did not move the soil pools";
}

TEST(BgcSpinupTransition, DeadWoodFactorAndEnterInverse) {
  const std::string path = KELM_SPINUP_EXIT_REF;
  std::ifstream probe(path);
  if (!probe) GTEST_SKIP() << "no " << path;
  SpinupRef R(path);
  SpinupBench b(R, 1.0);
  b.par.fire.spinup_mortality_factor = 3.0;
  const auto s0 = Unload(b.pat.cs.base.deadstem, b.np, 1, 1);
  const auto p0 = Unload(b.col.cs.base.decomp_pools_vr, b.nc, b.nlev, KELM::DECOMP_CN_NPOOLS);
  ASSERT_EQ(KELM::SpinupTransition(b.pat, b.col, b.in, b.par, 1), 1);  // exit
  const auto s1 = Unload(b.pat.cs.base.deadstem, b.np, 1, 1);
  for (int k = 0; k < b.np; ++k) EXPECT_EQ(s1[k], s0[k] * 3.0) << "deadstemc " << k;
  b.par.spinup_state = 1;
  ASSERT_EQ(KELM::SpinupTransition(b.pat, b.col, b.in, b.par, 0), 2);  // enter
  const auto s2 = Unload(b.pat.cs.base.deadstem, b.np, 1, 1);
  const auto p2 = Unload(b.col.cs.base.decomp_pools_vr, b.nc, b.nlev, KELM::DECOMP_CN_NPOOLS);
  double worst = 0.0;
  for (int k = 0; k < b.np; ++k) worst = std::max(worst, RelErr(s2[k], s0[k]));
  for (size_t i = 0; i < p0.size(); ++i) worst = std::max(worst, RelErr(p2[i], p0[i]));
  std::printf("enter(exit(x)) worst rel %.3g\n", worst);
  EXPECT_LT(worst, 1.0e-15);
  EXPECT_EQ(KELM::SpinupTransition(b.pat, b.col, b.in, b.par, 1), 0);  // equal states: nothing
  b.par.spinup_state = 2;
  EXPECT_EQ(KELM::SpinupTransition(b.pat, b.col, b.in, b.par, 0), -1);  // ELM endruns
}

// ------------------------------------------------------------ balance checks

/// errb is the residual of the step's inputs and its change in the column
/// total (~800 gC/m2): graded on |begb| + |endb|.
std::map<std::string, std::vector<double>> BalanceScales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  for (const char *e : {"c", "n", "p"}) {
    const std::string pre = std::string("col_") + e + "s%";
    const auto &beg = rec.d(ts, "bgc_s13", pre + "beg" + e + "b");
    const auto &end = rec.d(ts, "bgc_s13", pre + "end" + e + "b");
    std::vector<double> v(b.nc);
    for (int c = 0; c < b.nc; ++c) v[c] = std::abs(beg[c]) + std::abs(end[c]);
    m[pre + "err" + e + "b"] = v;
  }
  return m;
}

class BgcBalance : public ::testing::TestWithParam<std::string> {};

/// ColC/N/PBalanceCheck, bgc_s12 -> bgc_s13 (begb comes from bgc_s12, set
/// at the top of the step). ELM did not abort, so no column may fail.
/// Negative control: col gpp * (1 + 1e-6).
TEST_P(BgcBalance, ColBalanceCheck) {
  static int nfail = 0;
  static bool in_control = false;
  nfail = 0;
  Span sp;
  sp.t0 = "bgc_s12";
  sp.t1 = "bgc_s13";
  sp.what = "balance checks";
  sp.fill = [](const BgcRecording &, int, Bench &b, bool control) {
    in_control = control;
    if (!control) return;
    auto h = Kokkos::create_mirror_view(b.col.cf.gpp);
    Kokkos::deep_copy(h, b.col.cf.gpp);
    for (size_t c = 0; c < h.extent(0); ++c) h(c) *= 1.0 + 1.0e-6;
    Kokkos::deep_copy(b.col.cf.gpp, h);
  };
  sp.run = [](Bench &b) {
    const KELM::BgcBalanceErrors e = KELM::ColBalanceCheck(b.pat, b.col, b.in, b.clk);
    if (!in_control) nfail += e.ncol_c + e.ncol_n + e.ncol_p;
  };
  sp.scales = BalanceScales;
  // Measured worst over the seven windows: see the commit.
  sp.tol = 1.0e-14;
  sp.control = "bgccol:cf.base.inputs";
  sp.control_min = 1.0e-7;
  ReplaySpan(GetParam(), sp);
  EXPECT_EQ(nfail, 0) << "columns over the balance tolerance (ELM did not abort)";
}

/// BeginColBalance: begb at step ts (recorded with bgc_s0, after it ran)
/// is the column total the previous step ended with (bgc_s13 of ts-1).
TEST_P(BgcBalance, BeginColBalance) {
  BgcRecording rec(GetParam());
  int n = 0;
  Worst w;
  for (int ts : rec.Steps("bgc_s0", "bgc_s1")) {
    if (!rec.Has(ts - 1, "bgc_s13:col_cs%totcolc") || !rec.Has(ts, "bgc_s0:col_cs%begcb")) continue;
    Bench b(rec, ts, "bgc_s0");
    for (const char *e : {"c", "n", "p"}) {
      const std::string pre = std::string("col_") + e + "s%";
      const KELM::ColElementState &s = e[0] == 'c' ? b.col.cs.base : e[0] == 'n' ? b.col.ns.base : b.col.ps.base;
      for (int c = 0; c < b.nc; ++c) Put(s.totcol, c, rec.d(ts - 1, "bgc_s13", pre + "totcol" + e)[c]);
    }
    KELM::BeginColBalance(b.col);
    for (const char *e : {"c", "n", "p"}) {
      const std::string pre = std::string("col_") + e + "s%";
      const KELM::ColElementState &s = e[0] == 'c' ? b.col.cs.base : e[0] == 'n' ? b.col.ns.base : b.col.ps.base;
      const auto a = Unload(s.begb, b.nc, 1, 1);
      for (int c = 0; c < b.nc; ++c) w.Add(std::string("beg") + e + "b", a[c], rec.d(ts, "bgc_s0", pre + "beg" + e + "b")[c]);
    }
    ++n;
  }
  w.Print(GetParam() + ": BeginColBalance over " + std::to_string(n) + " steps");
  ASSERT_GT(n, 10);
  EXPECT_EQ(w.Max(), 0.0);
}

// ----------------------------------------------------------------- group (i)

class BgcGroupIAnnual : public ::testing::TestWithParam<std::string> {};

/// AnnualUpdate, bgc_s7 -> bgc_s8. It rolls the running sums over only at
/// the year's end: the ad_y11_dec30 window crosses it, the others only
/// advance the counter. Negative control: the counter + 1e-3 s.
TEST_P(BgcGroupIAnnual, AnnualUpdate) {
  Span sp;
  sp.t0 = "bgc_s7";
  sp.t1 = "bgc_s8";
  sp.what = "group (i) AnnualUpdate";
  sp.fill = [](const BgcRecording &, int, Bench &b, bool control) {
    if (!control) return;
    auto h = Kokkos::create_mirror_view(b.col.cnstate.annsum_counter);
    Kokkos::deep_copy(h, b.col.cnstate.annsum_counter);
    for (size_t i = 0; i < h.extent(0); ++i) h(i) += 1.0e-3;
    Kokkos::deep_copy(b.col.cnstate.annsum_counter, h);
  };
  sp.run = [](Bench &b) { KELM::AnnualUpdate(b.pat, b.col, b.in, b.clk); };
  sp.tol = 1.0e-15;
  sp.control = "bgccol:cnstate.annsum_counter";
  sp.control_min = 1.0e-12;
  ReplaySpan(GetParam(), sp);
}


// ----------------------------------------------------------------- group (k)

/// CH4's parameters, PFT flags and inputs at step ts. The biophysics is
/// read at bgc_s0 (nothing between EcosystemDynNoLeaching1 and CH4 changes
/// it), the water table at drainage_in (right after CH4, over every column:
/// indexed by soilc), the forcing from the gridcell atm2lnd values (top_as
/// pbot, po2bot and pco2bot are not recorded; on one topounit per cell they
/// are the not-downscaled gridcell values). Snow layers are not recorded
/// (drainage_in holds soil only): the steps used have snl == 0. Patch
/// transpiration is rootwu_in's, over every patch (indexed by soilp).
/// `fch4_scale` scales f_ch4 (the negative control).
void FillCH4(const BgcRecording &rec, int ts, Bench &b, double fch4_scale) {
  KELM::CH4Params &q = b.par.ch4;
  auto P = [&](const char *m) { return rec.param(std::string("ch4p%") + m); };
  q.nlevsoi = KELM::NLEVSOI;
  q.q10ch4 = P("q10ch4");
  q.q10ch4base = P("q10ch4base");
  q.f_ch4 = P("f_ch4") * fch4_scale;
  q.rootlitfrac = P("rootlitfrac");
  q.cnscalefactor = P("cnscalefactor");
  q.redoxlag = P("redoxlag");
  q.redoxlag_vertical = P("redoxlag_vertical");
  q.oxinhib = P("oxinhib");
  q.vmax_ch4_oxid = P("vmax_ch4_oxid");
  q.k_m = P("k_m");
  q.q10_ch4oxid = P("q10_ch4oxid");
  q.smp_crit = P("smp_crit");
  q.k_m_o2 = P("k_m_o2");
  q.k_m_unsat = P("k_m_unsat");
  q.vmax_oxid_unsat = P("vmax_oxid_unsat");
  q.aereoxid = P("aereoxid");  // NaN: read only when use_aereoxid_prog is false
  q.scale_factor_aere = P("scale_factor_aere");
  q.nongrassporosratio = P("nongrassporosratio");
  q.unsat_aere_ratio = P("unsat_aere_ratio");
  q.porosmin = P("porosmin");
  q.rob = P("rob");
  q.vgc_max = P("vgc_max");
  q.satpow = P("satpow");
  q.scale_factor_gasdiff = P("scale_factor_gasdiff");
  q.scale_factor_liqdiff = P("scale_factor_liqdiff");
  q.capthick = P("capthick");
  q.f_sat = P("f_sat");
  q.qflxlagd = P("qflxlagd");
  q.highlatfact = P("highlatfact");
  q.atmch4 = P("atmch4");
  q.mino2lim = rec.param("share%mino2lim");
  q.organic_max = rec.param("share%organic_max");
  // the namelist of the recorded case (ch4par_in, elm_varctl)
  q.anoxia = true;
  q.fin_use_fsat = true;
  q.use_aereoxid_prog = true;
  const int npft = static_cast<int>(b.par.ch4_pft.extent(0));
  auto h = Kokkos::create_mirror_view(b.par.ch4_pft);
  const auto &gram = rec.param1(b.HasP(rec, "vp%graminoid") ? "vp%graminoid" : "pft%graminoid");
  const auto &crop = rec.param1("pft%crop");
  for (int i = 0; i < npft; ++i) {
    h(i).graminoid = i < static_cast<int>(gram.size()) ? gram[i] : 0.0;
    h(i).crop = i < static_cast<int>(crop.size()) ? crop[i] : 0.0;
  }
  Kokkos::deep_copy(b.par.ch4_pft, h);

  const std::string s0 = "bgc_s0", s8 = "bgc_s8", dr = "drainage_in";
  const auto &soilc = rec.i(ts, s8, "soilc");
  const int ng = KELM::NLEVGRND;
  const int nsno = rec.n2(ts, s0, "col_es%t_soisno") - ng;  // 5 snow slots before the soil
  const auto &snl = rec.i(ts, dr, "snl");
  for (int kc = 0; kc < b.nc; ++kc) {
    const int c = soilc[kc] - 1;
    if (snl[c] != 0) throw std::runtime_error("FillCH4: a step with snow layers (snow dz is not recorded)");
    const int nt = nsno + ng;
    PutRow(b.in.t_soisno, kc, Row(rec, ts, s0, "col_es%t_soisno", kc, nt, nsno, ng));
    PutRow(b.in.h2osoi_liq, kc, Row(rec, ts, s0, "col_ws%h2osoi_liq", kc, nt, nsno, ng));
    PutRow(b.in.h2osoi_ice, kc, Row(rec, ts, s0, "col_ws%h2osoi_ice", kc, nt, nsno, ng));
    PutRow(b.in.h2osoi_vol, kc, Row(rec, ts, s0, "col_ws%h2osoi_vol", kc, ng, 0, ng));
    PutRow(b.in.watsat, kc, Row(rec, ts, s0, "soilstate_vars%watsat_col", kc, ng, 0, ng));
    PutRow(b.in.bsw, kc, Row(rec, ts, s0, "soilstate_vars%bsw_col", kc, ng, 0, ng));
    PutRow(b.in.cellorg, kc, Row(rec, ts, s0, "soilstate_vars%cellorg_col", kc, ng, 0, ng));
    PutRow(b.in.smp_l, kc, Row(rec, ts, s0, "soilstate_vars%smp_l_col", kc, ng, 0, ng));
    PutI(b.in.snl, kc, snl[c]);
    Put(b.in.t_grnd, kc, rec.d(ts, s0, "col_es%t_grnd")[kc]);
    Put(b.in.t_h2osfc, kc, rec.d(ts, s0, "col_es%t_h2osfc")[kc]);
    Put(b.in.frac_h2osfc, kc, rec.d(ts, s0, "col_ws%frac_h2osfc")[kc]);
    Put(b.in.h2osfc, kc, rec.d(ts, s0, "col_ws%h2osfc")[kc]);
    Put(b.in.qflx_surf, kc, rec.d(ts, s0, "col_wf%qflx_surf")[kc]);
    Put(b.in.zwt, kc, rec.d(ts, dr, "zwt")[c]);
    Put(b.in.zwt_perched, kc, rec.d(ts, dr, "zwt_perched")[c]);
    Put(b.in.forc_pbot, kc, rec.d(ts, s0, "atm2lnd_vars%forc_pbot_not_downscaled_grc")[0]);
    Put(b.in.forc_po2, kc, rec.d(ts, s0, "atm2lnd_vars%forc_po2_grc")[0]);
    Put(b.in.forc_pco2, kc, rec.d(ts, s0, "atm2lnd_vars%forc_pco2_grc")[0]);
    const std::vector<double> nosnow(KELM::NLEVSNO, 0.0);
    PutRow(b.in.t_soisno_sno_elm, kc, nosnow);
    PutRow(b.in.h2osoi_ice_sno_elm, kc, nosnow);
    PutRow(b.in.h2osoi_liq_sno_elm, kc, nosnow);
    PutRow(b.in.dz_sno_elm, kc, nosnow);
  }
  const auto &pc = rec.i(ts, s8, "patch_column");
  std::vector<int> first(b.nc, -1);
  for (int k = static_cast<int>(pc.size()) - 1; k >= 0; --k) first[pc[k] - 1] = k;
  const auto &tb = rec.d(ts, s8, "top_as%tbot");
  const auto &lat = rec.d(ts, s8, "grc_pp%latdeg");
  for (int kc = 0; kc < b.nc; ++kc) {
    Put(b.in.forc_t, kc, tb[first[kc]]);
    Put(b.in.latdeg, kc, lat[first[kc]]);
  }
  // veg_wf%qflx_tran_veg is recorded over every patch at rootwu_in
  const auto &soilp = rec.i(ts, s8, "soilp");
  const auto &ptran = rec.d(ts, "rootwu_in", "qflx_tran_veg_patch");
  for (int k = 0; k < b.np; ++k) {
    PutRow(b.in.rootfr, k, Row(rec, ts, s0, "soilstate_vars%rootfr_patch", k, ng, 0, ng));
    PutRow(b.in.rootr, k, Row(rec, ts, s0, "soilstate_vars%rootr_patch", k, ng, 0, ng));
    Put(b.in.grnd_ch4_cond_patch, k, rec.d(ts, s8, "ch4_vars%grnd_ch4_cond_patch")[k]);
    Put(b.pat.canopy.elai, k, rec.d(ts, s0, "canopystate_vars%elai_patch")[k]);
    Put(b.in.qflx_tran_veg, k, ptran[soilp[k] - 1]);
  }
}

/// Near-zero CH4 quantities are graded on the size of their terms. The O2
/// and CH4 profiles span eleven orders of magnitude down a column (the deep
/// inundated O2 sits at its 1e-12 floor), so each layer is graded on the
/// column's largest concentration, the scale of the tridiagonal solve. The
/// diffusive surface flux closes the column budget, so it is graded on the
/// budget's terms: sum over layers of (|prod| + |oxid| + |aere| + |ebul|) dz
/// and (|conc before| + |conc after|) dz / dt, plus itself; the total flux
/// is graded on both fractions' scales.
std::map<std::string, std::vector<double>> CH4Scales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  const std::string s8 = "bgc_s8", s9 = "bgc_s9";
  const int nc = b.nc, ng = KELM::NLEVGRND, nl = KELM::NLEVSOI;
  const auto &dz = rec.param1("dzsoi_decomp");
  const double dt = rec.s(ts, s8, "dt");
  std::vector<double> tot(nc, 0.0);
  for (const char *f : {"sat", "unsat"}) {
    const std::string sf = std::string("_") + f + "_col";
    for (const char *g : {"conc_o2", "conc_ch4"}) {
      const auto &a = rec.d2(ts, s9, "ch4_vars%" + std::string(g) + sf);
      std::vector<double> v(a.size());
      for (int c = 0; c < nc; ++c) {
        double mx = 0.0;
        for (int j = 0; j < ng; ++j) mx = std::max(mx, std::abs(a[c * ng + j]));
        for (int j = 0; j < ng; ++j) v[c * ng + j] = mx;
      }
      m["ch4_vars%" + std::string(g) + sf] = v;
    }
    const auto &d = rec.d(ts, s9, "ch4_vars%ch4_surf_diff" + sf);
    const auto &c0 = rec.d2(ts, s8, "ch4_vars%conc_ch4" + sf);
    const auto &c1 = rec.d2(ts, s9, "ch4_vars%conc_ch4" + sf);
    std::vector<double> v(nc);
    for (int c = 0; c < nc; ++c) {
      double t = std::abs(d[c]);
      for (int j = 0; j < nl; ++j) {
        for (const char *q : {"ch4_prod_depth", "ch4_oxid_depth", "ch4_aere_depth", "ch4_ebul_depth"})
          t += std::abs(rec.d2(ts, s9, "ch4_vars%" + std::string(q) + sf)[c * ng + j]) * dz[j];
        t += (std::abs(c0[c * ng + j]) + std::abs(c1[c * ng + j])) * dz[j] / dt;
      }
      v[c] = t;
      tot[c] += t * KELM::ch4::CATOMW / 1000.0;
    }
    m["ch4_vars%ch4_surf_diff" + sf] = v;
  }
  m["ch4_vars%ch4_surf_flux_tot_col"] = tot;
  return m;
}

class BgcGroupKCH4 : public ::testing::TestWithParam<std::string> {};

/// CH4, bgc_s8 -> bgc_s9, on every container view: finundated and its lags,
/// the annual HR/NPP means, both fractions' production, oxidation,
/// aerenchyma, ebullition and Crank-Nicolson transport, the surface fluxes
/// and totcolch4. ELM's endrun conditions must not fire. Negative control:
/// f_ch4 * (1 + 1e-6).
TEST_P(BgcGroupKCH4, CH4) {
  static int nerr = 0;
  Span sp;
  sp.t0 = "bgc_s8";
  sp.t1 = "bgc_s9";
  sp.what = "group (k) CH4";
  sp.fill = [](const BgcRecording &rec, int ts, Bench &b, bool control) {
    FillCH4(rec, ts, b, control ? 1.0 + 1.0e-6 : 1.0);
  };
  sp.run = [](Bench &b) {
    const auto n = KELM::CH4(b.pat, b.col, b.in, b.par, b.clk);
    nerr += n.ntran + n.nbal;
  };
  sp.scales = CH4Scales;
  sp.tol = 1.0e-12;
  sp.control = "bgccol:ch4.sat.ch4_prod_depth";
  sp.control_min = 1.0e-7;
  ReplaySpan(GetParam(), sp);
  EXPECT_EQ(nerr, 0) << "ELM's CH4 endrun conditions fired";
}


// ------------------------------------------------------ chained bgc_s3..s13

/// One step of the BGC after the CNZero/decomposition block, chained:
/// groups (d) (e) (f) (g), AnnualUpdate, CH4, then (after ELM's
/// HydrologyDrainage, which touches no BGC member) EcosystemDynLeaching,
/// VegStructUpdate (on doalb steps, those with bgc_s12) and the balance
/// checks, from bgc_s3's containers alone, graded at bgc_s13 on every view.
/// Inputs from outside the containers are each group's, refilled before the
/// Leaching block (its soil water is after drainage, CH4's before).
/// Residuals are graded with the groups' scales and ChainScales. Negative control: lwtop *
/// (1 + 1e-6) at the start of the chain.
/// Scales the chained replay adds to the groups'. Two quantities are round-
/// off residues once the inputs are kELM's own rather than ELM's:
/// - The transport tendency is a difference of pools of ~1e3 over one step,
///   and the leached integrals sum it to ~1e-21 from terms of ~1e-17. Each
///   is graded on the pools' own scale, sum_j (|pool_vr| before and after
///   the transport) dz / dt (per pool, and over every pool for som_leached
///   and the column outputs): on a cold start pools appear within the step.
/// - On a cold start, cpool is the residue of ~1e-8 inflow and outflow
///   (2.8e-20). Its mortality flux is graded on ELM's mortality rate times
///   the photosynthate inflow psn * dt (GroupDScales' cpool scale), and
///   ctrunc, which receives it, on psn * dt.
std::map<std::string, std::vector<double>> ChainScales(const BgcRecording &rec, int ts, const Bench &b) {
  std::map<std::string, std::vector<double>> m;
  const std::string s3 = "bgc_s3", s4 = "bgc_s4", s5 = "bgc_s5", s6 = "bgc_s6";
  const double dt = rec.s(ts, s3, "dt");
  const auto &dz = rec.param1("dzsoi_decomp");
  for (const char *e : {"n", "p"}) {
    std::vector<double> a, a5;
    int n2 = 0, nq = 0, m2 = 0, mq = 0;
    const std::string pools = std::string("col_") + e + "s%decomp_" + e + "pools_vr";
    if (!Record(rec, ts, s4, pools, a, n2, nq) || !Record(rec, ts, s5, pools, a5, m2, mq)) continue;
    const int nc = static_cast<int>(a.size()) / n2 / nq;
    std::vector<double> per(nc * nq, 0.0), all(nc, 0.0);
    for (int c = 0; c < nc; ++c)
      for (int j = 0; j < n2 && j < static_cast<int>(dz.size()); ++j)
        for (int q = 0; q < nq; ++q) {
          const int i = (c * n2 + j) * nq + q;
          const double x = (std::abs(a[i]) + std::abs(a5[i])) * dz[j] / dt;
          per[c * nq + q] += x;
          all[c] += x;
        }
    const std::string f = std::string("col_") + e + "f%";
    m[f + "decomp_" + e + "pools_leached"] = per;
    m[f + "som_" + e + "_leached"] = all;
    m[f + e + "outputs"] = all;
  }
  const auto &ps = rec.d(ts, s3, "veg_cf%psnsun_to_cpool"), &ph = rec.d(ts, s3, "veg_cf%psnshade_to_cpool");
  const auto &cp = rec.d(ts, s5, "veg_cs%cpool"), &mc = rec.d(ts, s6, "veg_cf%m_cpool_to_litter");
  std::vector<double> psn(b.np), mort(b.np);
  for (int k = 0; k < b.np; ++k) {
    psn[k] = (ps[k] + ph[k]) * dt;
    mort[k] = cp[k] != 0.0 ? std::abs(mc[k] / cp[k]) * psn[k] : 0.0;
  }
  m["veg_cs%ctrunc"] = psn;
  m["veg_cf%m_cpool_to_litter"] = mort;
  return m;
}

class BgcChain : public ::testing::TestWithParam<std::string> {};

TEST_P(BgcChain, S3ToS13) {
  BgcRecording rec(GetParam());
  const std::string t0 = "bgc_s3", t1 = "bgc_s13";
  const auto steps = rec.Steps(t0, t1);
  if (steps.empty() || !rec.Has(steps.front(), "bgc_s3:grc_pp%dayl"))
    GTEST_SKIP() << "no " << t0 << "/" << t1 << " in " << GetParam();
  auto one = [&](int ts, bool control, Worst &w, std::vector<std::string> &failed, double tol, int &nerr) {
    Bench b(rec, ts, t0);
    LoadContainers(rec, ts, t0, b);
    b.clk.dt = rec.s(ts, t0, "dt");
    b.clk.dayspyr = rec.s(ts, t0, "dayspyr");
    b.clk.year = static_cast<int>(rec.s(ts, t0, "year"));
    b.clk.month = static_cast<int>(rec.s(ts, t0, "mon"));
    b.clk.day = static_cast<int>(rec.s(ts, t0, "day"));
    b.clk.secs = static_cast<int>(rec.s(ts, t0, "tod"));
    b.clk.nstep = static_cast<int>(rec.s(ts, t0, "nstep"));
    FillGroupD(rec, ts, b, 1.0);
    if (control) b.par.phen.lwtop *= 1.0 + 1.0e-6;
    KELM::EcosystemDynGroupD(b.pat, b.col, b.in, b.par, b.clk);
    FillGroupE(rec, ts, b, 1.0);
    KELM::SoilLittVertTransp(b.col, b.in, b.par, b.clk);
    FillGroupF(rec, ts, b, 1.0);
    KELM::EcosystemDynGroupF(b.pat, b.col, b.in, b.par, b.clk);
    FillGroupG(rec, ts, b, 0.0);
    KELM::EcosystemDynGroupG(b.pat, b.col, b.in, b.par, b.clk);
    KELM::AnnualUpdate(b.pat, b.col, b.in, b.clk);
    FillCH4(rec, ts, b, 1.0);
    const auto n = KELM::CH4(b.pat, b.col, b.in, b.par, b.clk);
    nerr += n.ntran + n.nbal;
    FillGroupH(rec, ts, b, 1.0);
    KELM::EcosystemDynLeaching(b.pat, b.col, b.in, b.par, b.clk);
    if (rec.Has(ts, "bgc_s12:soilp")) {
      FillVegStruct(rec, ts, b, 1.0, false);
      KELM::VegStructUpdate(b.pat, b.col, b.in, b.par, b.clk);
    }
    const auto e = KELM::ColBalanceCheck(b.pat, b.col, b.in, b.clk);
    nerr += e.ncol_c + e.ncol_n + e.ncol_p;
    std::map<std::string, std::vector<double>> sc;
    for (const auto &m : {GroupDScales(rec, ts, b), GroupEScales(rec, ts, b), GroupHScales(rec, ts, b),
                          BalanceScales(rec, ts, b), CH4Scales(rec, ts, b), ChainScales(rec, ts, b)})
      for (const auto &kv : m) {
        auto &v = sc[kv.first];
        if (v.empty()) v = kv.second;
        else
          for (size_t i = 0; i < v.size() && i < kv.second.size(); ++i)
            v[i] = std::max(std::abs(v[i]), std::abs(kv.second[i]));
      }
    CompareContainers(rec, ts, t1, t0, b, w, failed, tol, sc);
  };
  // Measured worst over the seven windows: see the commit.
  const double tol = 1.0e-12;
  Worst w;
  std::vector<std::string> failed;
  int nerr = 0;
  for (int ts : steps) one(ts, false, w, failed, tol, nerr);
  std::cout << GetParam() << ": chained bgc_s3..s13 over " << steps.size() << " steps, " << w.n << " values, "
            << w.v.size() << " views graded, worst " << w.Max() << "\n";
  for (auto &kv : w.v)
    if (kv.second > 1.0e-14) std::cout << "  " << kv.first << " " << kv.second << "\n";
  EXPECT_TRUE(failed.empty()) << failed.size() << " views differ from ELM's " << t1;
  EXPECT_LT(w.Max(), tol);
  EXPECT_EQ(nerr, 0) << "ELM's endrun conditions fired";
  Worst wc;
  std::vector<std::string> fc;
  int nc = 0;
  for (int ts : steps) one(ts, true, wc, fc, 1.0e300, nc);
  double moved = 0.0;
  for (auto &kv : wc.v)
    if (kv.first == "bgcpatch:cf.base.livestem_to_deadstem") moved = kv.second;
  EXPECT_GT(moved, 1.0e-7) << "negative control did not move livestem_to_deadstem";
}

/// Groups (a), (b), (c)'s inputs from outside the containers, all as ELM
/// held them at bgc_s0 (nothing in bgc_s0..s3 changes them), and the two
/// parameters their group tests set. Writes no container member.
void FillGroupsABC(const BgcRecording &rec, int ts, Bench &b) {
  const std::string s0 = "bgc_s0";
  b.par.decomp.q10 = rec.param("share%Q10_hr");
  b.par.nitr.rij_kro_a = rec.param("nitr%rij_kro_a");
  const int nlev = static_cast<int>(rec.param("nlevdecomp"));
  const int ntot = rec.n2(ts, s0, "col_es%t_soisno");
  const int ng = rec.n2(ts, s0, "soilstate_vars%watsat_col");
  const int nsoi = rec.n2(ts, s0, "ch4_vars%o2stress_unsat_col");
  const int nf = rec.n2(ts, s0, "ch4_vars%conc_o2_sat_col");
  const double ndep = rec.d(ts, s0, "atm2lnd_vars%forc_ndep_grc")[0];
  const double pdep = rec.d(ts, s0, "atm2lnd_vars%forc_pdep_grc")[0];
  const auto &nlevbed = rec.i(ts, s0, "nlevbed");
  const auto &alt = rec.i(ts, s0, "canopystate_vars%altmax_lastyear_indx_col");
  for (int kc = 0; kc < b.nc; ++kc) {
    Put(b.in.forc_ndep, kc, ndep);  // single-cell recordings
    Put(b.in.forc_pdep, kc, pdep);
    PutI(b.in.nlevbed, kc, nlevbed[kc]);
    PutI(b.in.altmax_lastyear_indx, kc, alt[kc]);
    PutRow(b.in.t_soisno, kc, Row(rec, ts, s0, "col_es%t_soisno", kc, ntot, ntot - ng, ng));
    PutRow(b.in.h2osoi_liq, kc, Row(rec, ts, s0, "col_ws%h2osoi_liq", kc, ntot, ntot - ng, ng));
    for (const auto &[v, m] : std::vector<std::pair<KELM::Array2DReal, std::string>>{
             {b.in.sucsat, "soilstate_vars%sucsat_col"}, {b.in.soilpsi, "soilstate_vars%soilpsi_col"},
             {b.in.watsat, "soilstate_vars%watsat_col"}, {b.in.bd, "soilstate_vars%bd_col"},
             {b.in.watfc, "soilstate_vars%watfc_col"}, {b.in.bsw, "soilstate_vars%bsw_col"},
             {b.in.cellorg, "soilstate_vars%cellorg_col"}, {b.in.h2osoi_vol, "col_ws%h2osoi_vol"}})
      PutRow(v, kc, Row(rec, ts, s0, m, kc, ng, 0, ng));
    PutRow(b.in.o2stress_unsat, kc, Row(rec, ts, s0, "ch4_vars%o2stress_unsat_col", kc, nsoi, 0, nsoi));
    PutRow(b.in.o2stress_sat, kc, Row(rec, ts, s0, "ch4_vars%o2stress_sat_col", kc, nsoi, 0, nsoi));
    for (const auto &[v, m] : std::vector<std::pair<KELM::Array2DReal, std::string>>{
             {b.in.o2_decomp_depth_unsat, "ch4_vars%o2_decomp_depth_unsat_col"},
             {b.in.conc_o2_unsat, "ch4_vars%conc_o2_unsat_col"},
             {b.in.o2_decomp_depth_sat, "ch4_vars%o2_decomp_depth_sat_col"},
             {b.in.conc_o2_sat, "ch4_vars%conc_o2_sat_col"}})
      PutRow(v, kc, Row(rec, ts, s0, m, kc, nf, 0, nlev));
    Put(b.in.finundated, kc, rec.d(ts, s0, "ch4_vars%finundated_col")[kc]);
  }
  const int nlevgrnd = rec.n2(ts, s0, "soilstate_vars%rootfr_patch");
  for (int k = 0; k < b.np; ++k) {
    auto in = [&](const std::string &m) { return rec.d(ts, s0, m)[k]; };
    PutRow(b.in.rootfr, k, Row(rec, ts, s0, "soilstate_vars%rootfr_patch", k, nlevgrnd, 0, nlevgrnd));
    PutI(b.in.frac_veg_nosno, k, rec.i(ts, s0, "canopystate_vars%frac_veg_nosno_patch")[k]);
    Put(b.in.laisun, k, in("canopystate_vars%laisun_patch"));
    Put(b.in.laisha, k, in("canopystate_vars%laisha_patch"));
    Put(b.in.lmrsun, k, in("photosyns_vars%lmrsun_patch"));
    Put(b.in.lmrsha, k, in("photosyns_vars%lmrsha_patch"));
    Put(b.in.psnsun, k, in("photosyns_vars%psnsun_patch"));
    Put(b.in.psnsha, k, in("photosyns_vars%psnsha_patch"));
    Put(b.in.t_ref2m, k, in("veg_es%t_ref2m"));
  }
}

/// Scales the s0 chain adds to S3ToS13's, for quantities whose upstream
/// round-off (bgc_s0..s3, ~1e-13 relative) the later groups amplify:
/// - the N immobilization of a P-limited layer, a difference of terms of
///   potential_immob_vr's size that cancels to 1e-24 (as GradeAlloc2);
/// - the transport tendency, a difference of pools over one step: graded on
///   (|pool| before + after the transport) / dt.
std::map<std::string, std::vector<double>> S0ChainScales(const BgcRecording &rec, int ts) {
  std::map<std::string, std::vector<double>> m;
  std::vector<double> pi;
  int n2 = 0, nq = 0;
  if (Record(rec, ts, "bgc_s3", "col_nf%potential_immob_vr", pi, n2, nq))
    for (const char *l : {"col_nf%actual_immob_vr", "col_nf%actual_immob_no3_vr", "col_nf%actual_immob_nh4_vr"})
      m[l] = pi;
  const double dt = rec.s(ts, "bgc_s3", "dt");
  for (const char *e : {"c", "n", "p"}) {
    std::vector<double> a4, a5;
    int m2 = 0, mq = 0;
    const std::string pools = std::string("col_") + e + "s%decomp_" + e + "pools_vr";
    if (!Record(rec, ts, "bgc_s4", pools, a4, n2, nq) || !Record(rec, ts, "bgc_s5", pools, a5, m2, mq)) continue;
    std::vector<double> sc(a4.size());
    for (size_t i = 0; i < a4.size(); ++i) sc[i] = (std::abs(a4[i]) + std::abs(a5[i])) / dt;
    m[std::string("col_") + e + "f%decomp_" + e + "pools_transport_tendency"] = sc;
  }
  return m;
}

/// B7b: the step's BGC sequence through the composites kELMRunStep calls
/// (EcosystemDynNoLeaching1, EcosystemDynNoLeaching2, AnnualUpdate, CH4,
/// EcosystemDynLeaching, VegStructUpdate on doalb steps, ColBalanceCheck),
/// from bgc_s0's containers alone (before CNZero), graded at bgc_s13 on
/// every view. Inputs as in S3ToS13, plus FillGroupsABC. Negative control:
/// Q10_mr * (1 + 1e-6).
/// Every BGC parameter by name (kELMSetBgcParam's path): each bgc_init
/// label through SetBgcParam, then the recorded case's namelist settings
/// ELM does not record. Unknown labels are returned (dimensions, crop and
/// other parameters no ported kernel reads).
KELM::BgcParams ParamsByName(const BgcRecording &rec, int nfull, std::vector<std::string> &unknown) {
  KELM::BgcParams p(nfull, 51);  // ELM: 0:mxpft with mxpft = 50, crops too
  for (const std::string &l : rec.r.labels()) {
    if (l.compare(0, 9, "bgc_init:") != 0) continue;
    const std::string name = l.substr(9);
    const auto &r = rec.r.get(rec.init_ts, l);
    std::vector<double> v;
    if (r.ndims == 0) v.push_back(r.scalar);
    else if (r.ndims == 1) v = r.data1d;
    else if (r.ndims == -1) v.assign(r.idata.begin(), r.idata.end());
    else v = r.data2d;
    const auto st = KELM::SetBgcParam(p, name, v.data(), static_cast<int>(v.size()));
    if (st == KELM::BGC_PARAM_UNKNOWN) unknown.push_back(name);
    if (st == KELM::BGC_PARAM_SIZE) throw std::runtime_error("size of bgc_init:" + name);
  }
  // The recorded case's namelist (elm_varctl, ch4par_in): not recorded.
  for (const auto &kv : std::vector<std::pair<const char *, double>>{{"use_nofire", 0.0},
                                                                     {"no_frozen_nitrif_denitrif", 0.0},
                                                                     {"fin_use_fsat", 1.0},
                                                                     {"use_aereoxid_prog", 1.0}})
    if (KELM::SetBgcParam(p, kv.first, &kv.second, 1) != KELM::BGC_PARAM_OK)
      throw std::runtime_error(std::string("namelist ") + kv.first);
  KELM::FinishBgcParams(p);
  return p;
}

/// The chain below, with parameters from the test's fills (S0ToS13) or by
/// name only (S0ToS13ParamsByName: every fill's parameter writes replaced).
void ChainS0ToS13(const std::string &path, bool by_name) {
  BgcRecording rec(path);
  const std::string t0 = "bgc_s0", t1 = "bgc_s13";
  const auto steps = rec.Steps(t0, t1);
  if (steps.empty() || !rec.Has(steps.front(), "bgc_s3:grc_pp%dayl"))
    GTEST_SKIP() << "no " << t0 << "/" << t1 << " in " << path;
  std::vector<std::string> unknown;
  KELM::BgcParams named;
  if (by_name) {
    named = ParamsByName(rec, static_cast<int>(rec.param("nlevdecomp_full")), unknown);
    // Dimensions, crop, photosynthesis and other parameters no BGC kernel
    // reads; KELM_BGC_DEBUG lists them.
    std::cout << path << ": " << unknown.size() << " bgc_init labels are not BGC parameters\n";
    if (std::getenv("KELM_BGC_DEBUG"))
      for (const auto &u : unknown) std::cout << "  " << u << "\n";
  }
  auto one = [&](int ts, bool control, Worst &w, std::vector<std::string> &failed, double tol, int &nerr) {
    Bench b(rec, ts, t0);
    LoadContainers(rec, ts, t0, b);
    b.clk.dt = rec.s(ts, t0, "dt");
    b.clk.dayspyr = rec.s(ts, t0, "dayspyr");
    b.clk.year = static_cast<int>(rec.s(ts, t0, "year"));
    b.clk.month = static_cast<int>(rec.s(ts, t0, "mon"));
    b.clk.day = static_cast<int>(rec.s(ts, t0, "day"));
    b.clk.secs = static_cast<int>(rec.s(ts, t0, "tod"));
    b.clk.nstep = static_cast<int>(rec.s(ts, t0, "nstep"));
    FillGroupsABC(rec, ts, b);
    FillGroupD(rec, ts, b, 1.0);
    FillGroupE(rec, ts, b, 1.0);
    FillGroupF(rec, ts, b, 1.0);
    FillGroupG(rec, ts, b, 0.0);
    if (by_name) b.par = named;  // shares named's views: q10_mr below is a scalar copy
    if (control) b.par.q10_mr *= 1.0 + 1.0e-6;
    KELM::EcosystemDynNoLeaching1(b.pat, b.col, b.loc, b.in, b.par, b.clk);
    KELM::EcosystemDynNoLeaching2(b.pat, b.col, b.in, b.par, b.clk);
    KELM::AnnualUpdate(b.pat, b.col, b.in, b.clk);
    const KELM::BgcParams keep = b.par;
    FillCH4(rec, ts, b, 1.0);
    if (by_name) b.par = keep;
    const auto n = KELM::CH4(b.pat, b.col, b.in, b.par, b.clk);
    nerr += n.ntran + n.nbal;
    FillGroupH(rec, ts, b, 1.0);
    if (by_name) b.par = keep;
    KELM::EcosystemDynLeaching(b.pat, b.col, b.in, b.par, b.clk);
    if (rec.Has(ts, "bgc_s12:soilp")) {
      FillVegStruct(rec, ts, b, 1.0, false);
      if (by_name) b.par = keep;
      KELM::VegStructUpdate(b.pat, b.col, b.in, b.par, b.clk);
    }
    const auto e = KELM::ColBalanceCheck(b.pat, b.col, b.in, b.clk);
    nerr += e.ncol_c + e.ncol_n + e.ncol_p;
    std::map<std::string, std::vector<double>> sc;
    for (const auto &m : {GroupDScales(rec, ts, b), GroupEScales(rec, ts, b), GroupHScales(rec, ts, b),
                          BalanceScales(rec, ts, b), CH4Scales(rec, ts, b), ChainScales(rec, ts, b),
                          S0ChainScales(rec, ts)})
      for (const auto &kv : m) {
        auto &v = sc[kv.first];
        if (v.empty()) v = kv.second;
        else
          for (size_t i = 0; i < v.size() && i < kv.second.size(); ++i)
            v[i] = std::max(std::abs(v[i]), std::abs(kv.second[i]));
      }
    CompareContainers(rec, ts, t1, t0, b, w, failed, tol, sc);
  };
  const double tol = 1.0e-12;
  Worst w;
  std::vector<std::string> failed;
  int nerr = 0;
  for (int ts : steps) one(ts, false, w, failed, tol, nerr);
  std::cout << path << ": chained bgc_s0..s13 over " << steps.size() << " steps, " << w.n << " values, "
            << w.v.size() << " views graded, worst " << w.Max() << "\n";
  for (auto &kv : w.v)
    if (kv.second > 1.0e-14) std::cout << "  " << kv.first << " " << kv.second << "\n";
  for (auto &f : failed) std::cout << "  FAILED " << f << "\n";
  EXPECT_TRUE(failed.empty()) << failed.size() << " views differ from ELM's " << t1;
  EXPECT_LT(w.Max(), tol);
  EXPECT_EQ(nerr, 0) << "ELM's endrun conditions fired";
  Worst wc;
  std::vector<std::string> fc;
  int nc = 0;
  for (int ts : steps) one(ts, true, wc, fc, 1.0e300, nc);
  EXPECT_GT(wc.Max(), 1.0e-9) << "negative control (Q10_mr) moved nothing";
}

TEST_P(BgcChain, S0ToS13) { ChainS0ToS13(GetParam(), false); }

/// B7c: the same chain with every parameter set by name, as the host sets
/// them (kELMSetBgcParam), proving the name map covers what the kernels read.
TEST_P(BgcChain, S0ToS13ParamsByName) { ChainS0ToS13(GetParam(), true); }

/// B7e: ELM's top-of-step state summaries (elm_drv cnpvegsumm/begcnpbal).
/// From ELM's bgc_s0 pools with every state total zeroed, BgcStateSummary
/// must give back ELM's bgc_s0 totals -- which is also how a kELM start
/// from an ELM restart (which holds none of them) gets them.
TEST_P(BgcChain, StateSummaryAtS0) {
  BgcRecording rec(GetParam());
  const auto steps = rec.Steps("bgc_s0", "bgc_s13");
  if (steps.empty() || !rec.Has(steps.front(), "bgc_s3:grc_pp%dayl")) GTEST_SKIP() << "no bgc_s0/s13";
  std::vector<std::string> unknown;
  const KELM::BgcParams named = ParamsByName(rec, static_cast<int>(rec.param("nlevdecomp_full")), unknown);
  auto zero = [](const KELM::Array1DReal &v) { Kokkos::deep_copy(v, 0.0); };
  auto run = [&](int ts, double scale, Worst &w, std::vector<std::string> &failed, double tol) {
    Bench b(rec, ts, "bgc_s0");
    LoadContainers(rec, ts, "bgc_s0", b);
    b.par = named;
    for (const KELM::VegElementState *v : {&b.pat.cs.base, &b.pat.ns.base, &b.pat.ps.base}) {
      zero(v->totveg); zero(v->dispveg); zero(v->storveg); zero(v->totpft);
    }
    zero(b.pat.cs.totvegc_abg);
    zero(b.pat.cs.woodc);
    for (const KELM::ColElementState *v : {&b.col.cs.base, &b.col.ns.base, &b.col.ps.base}) {
      zero(v->totveg); zero(v->totlit); zero(v->totsom); zero(v->cwd); zero(v->totpft); zero(v->totcol);
    }
    zero(b.col.cs.totvegc_abg);
    zero(b.col.ns.sminn);
    if (scale != 1.0) {  // negative control: one leaf pool off by `scale`
      auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), b.pat.cs.base.leaf);
      for (size_t k = 0; k < h.extent(0); ++k) h(k) *= scale;
      Kokkos::deep_copy(b.pat.cs.base.leaf, h);
    }
    KELM::BgcStateSummary(b.pat, b.col, b.in, b.par);
    CompareContainers(rec, ts, "bgc_s0", "bgc_s0", b, w, failed, tol);
  };
  const double tol = 1.0e-13;
  Worst w;
  std::vector<std::string> failed;
  for (int ts : steps) run(ts, 1.0, w, failed, tol);
  std::cout << GetParam() << ": state summary at bgc_s0 over " << steps.size() << " steps, worst " << w.Max()
            << "\n";
  for (auto &f : failed) std::cout << "  FAILED " << f << "\n";
  EXPECT_TRUE(failed.empty());
  EXPECT_LT(w.Max(), tol);
  Worst wc;
  std::vector<std::string> fc;
  for (int ts : steps) run(ts, 1.0 + 1.0e-6, wc, fc, 1.0e300);
  EXPECT_GT(wc.Max(), 1.0e-9) << "negative control (leaf C) moved no total";
}

// ------------------------------------------------- B7a: CN-only biophysics

/// Copy a host vector into a 1-D view (its first v.extent(0) values).
static void PutAll(const KELM::Array1DReal &v, const std::vector<double> &x) {
  auto h = Kokkos::create_mirror_view(v);
  for (size_t i = 0; i < h.extent(0); ++i) h(i) = x[i];
  Kokkos::deep_copy(v, h);
}

/// alt_calc's coverage: the bottom soil layer thawed (ELM's first branch).
static bool h_bottom_thawed(const std::vector<double> &T, int k, int ntot) {
  return T[k * ntot + ntot - 1] > KELM::TFRZ;
}

class BgcBiophysicsCN : public ::testing::TestWithParam<std::string> {};

/// HydrologyNoDrainage's CN tail (t_soi17cm, soilpsi, wf, wf2), replayed on
/// ELM's own end-of-HydrologyNoDrainage state: bgc_s0 holds the soil
/// temperature and water as HydrologyNoDrainage left them (nothing between
/// it and EcosystemDynNoLeaching1 touches a soil column's), and the outputs.
/// Layer geometry from drainage_in (all columns; ELM column soilc), node
/// depths from bgc_init:zsoi. Negative control: watsat * (1 + 1e-6).
TEST_P(BgcBiophysicsCN, HydrologyNoDrainageTail) {
  BgcRecording rec(GetParam());
  std::vector<int> steps;
  for (int ts : rec.r.timesteps())
    if (rec.Has(ts, "bgc_s0:soilstate_vars%soilpsi_col") && rec.Has(ts, "drainage_in:dz")) steps.push_back(ts);
  ASSERT_GT(steps.size(), 10u);
  const auto &zsoi = rec.param1("zsoi");
  Worst w;
  double ctl = 0.0, t17abs = 0.0;
  for (int ts : steps) {
    const std::string t = "bgc_s0";
    const auto &soilc = rec.i(ts, t, "soilc");
    const int nc = static_cast<int>(soilc.size()), ng = KELM::NLEVGRND;
    const int nsno = KELM::NLEVSNO;
    for (int pass = 0; pass < 2; ++pass) {
      KELM::HydrologyNoDrainageCNData d;
      d.t_soisno = KELM::Array2DReal("t", nc, ng);
      d.dz = KELM::Array2DReal("dz", nc, ng);
      d.zi = KELM::Array2DReal("zi", nc, ng + 1);
      d.zc = KELM::Array2DReal("z", nc, ng);
      d.h2osoi_liq = KELM::Array2DReal("liq", nc, ng);
      d.h2osoi_vol = KELM::Array2DReal("vol", nc, ng);
      d.watsat = KELM::Array2DReal("watsat", nc, ng);
      d.sucsat = KELM::Array2DReal("sucsat", nc, ng);
      d.bsw = KELM::Array2DReal("bsw", nc, ng);
      d.nlevbed = KELM::Array1DI4("nlevbed", nc);
      d.t_soi17cm = KELM::Array1DReal("t17", nc);
      d.soilpsi = KELM::Array2DReal("psi", nc, ng);
      d.wf = KELM::Array1DReal("wf", nc);
      d.wf2 = KELM::Array1DReal("wf2", nc);
      auto ht = Kokkos::create_mirror_view(d.t_soisno);
      auto hdz = Kokkos::create_mirror_view(d.dz);
      auto hzi = Kokkos::create_mirror_view(d.zi);
      auto hzc = Kokkos::create_mirror_view(d.zc);
      auto hl = Kokkos::create_mirror_view(d.h2osoi_liq);
      auto hv = Kokkos::create_mirror_view(d.h2osoi_vol);
      auto hws = Kokkos::create_mirror_view(d.watsat);
      auto hsu = Kokkos::create_mirror_view(d.sucsat);
      auto hb = Kokkos::create_mirror_view(d.bsw);
      auto hn = Kokkos::create_mirror_view(d.nlevbed);
      const auto &T = rec.d2(ts, t, "col_es%t_soisno");
      const auto &L = rec.d2(ts, t, "col_ws%h2osoi_liq");
      const auto &V = rec.d2(ts, t, "col_ws%h2osoi_vol");
      const auto &WS = rec.d2(ts, t, "soilstate_vars%watsat_col");
      const auto &SU = rec.d2(ts, t, "soilstate_vars%sucsat_col");
      const auto &B = rec.d2(ts, t, "soilstate_vars%bsw_col");
      const auto &DZ = rec.d2(ts, "drainage_in", "dz");
      const auto &ZI = rec.d2(ts, "drainage_in", "zi");
      const int ntot = rec.n2(ts, t, "col_es%t_soisno");
      ASSERT_EQ(ntot, nsno + ng);
      ASSERT_EQ(rec.n2(ts, "drainage_in", "zi"), ng + 1);
      const auto &nb = rec.i(ts, t, "nlevbed");
      for (int k = 0; k < nc; ++k) {
        const int ec = soilc[k] - 1;  // ELM column, 0-based, in drainage_in's rows
        hn(k) = nb[k];
        for (int j = 0; j <= ng; ++j) hzi(k, j) = ZI[ec * (ng + 1) + j];
        for (int j = 0; j < ng; ++j) {
          ht(k, j) = T[k * ntot + nsno + j];
          hl(k, j) = L[k * ntot + nsno + j];
          hv(k, j) = V[k * ng + j];
          hws(k, j) = WS[k * ng + j] * (pass == 1 ? 1.0 + 1.0e-6 : 1.0);
          hsu(k, j) = SU[k * ng + j];
          hb(k, j) = B[k * ng + j];
          hdz(k, j) = DZ[ec * ng + j];
          hzc(k, j) = zsoi[j];
        }
      }
      Kokkos::deep_copy(d.t_soisno, ht); Kokkos::deep_copy(d.dz, hdz); Kokkos::deep_copy(d.zi, hzi);
      Kokkos::deep_copy(d.zc, hzc); Kokkos::deep_copy(d.h2osoi_liq, hl); Kokkos::deep_copy(d.h2osoi_vol, hv);
      Kokkos::deep_copy(d.watsat, hws); Kokkos::deep_copy(d.sucsat, hsu); Kokkos::deep_copy(d.bsw, hb);
      Kokkos::deep_copy(d.nlevbed, hn);
      Kokkos::parallel_for("HydrologyNoDrainageCN", nc,
                           KOKKOS_LAMBDA(const int c) { KELM::HydrologyNoDrainageCNColumn(c, d); });
      Kokkos::fence();
      const auto t17 = Unload(d.t_soi17cm, nc, 1, 1);
      const auto psi = Unload(d.soilpsi, nc, ng, 1);
      const auto wf = Unload(d.wf, nc, 1, 1);
      const auto wf2 = Unload(d.wf2, nc, 1, 1);
      const auto &E17 = rec.d(ts, t, "col_es%t_soi17cm");
      const auto &EPSI = rec.d2(ts, t, "soilstate_vars%soilpsi_col");
      const auto &EWF = rec.d(ts, t, "col_ws%wf");
      const auto &EWF2 = rec.d(ts, t, "col_ws%wf2");
      for (int k = 0; k < nc; ++k) {
        if (pass == 0) {
          // A temperature: absolutely, in kelvin (CLAUDE.md).
          t17abs = std::max(t17abs, std::abs(t17[k] - E17[k]));
          w.Add("wf", wf[k], EWF[k]);
          w.Add("wf2", wf2[k], EWF2[k]);
          for (int j = 0; j < ng; ++j) w.Add("soilpsi", psi[k * ng + j], EPSI[k * ng + j]);
        } else {
          ctl = std::max(ctl, RelErr(wf[k], EWF[k]));
        }
      }
    }
  }
  w.Print(GetParam() + ": HydrologyNoDrainage CN tail over " + std::to_string(steps.size()) + " steps, control " +
          std::to_string(ctl) + ", t_soi17cm worst " + std::to_string(t17abs) + " K");
  EXPECT_LT(w.Max(), 1.0e-13);
  EXPECT_LT(t17abs, 1.0e-10);
  EXPECT_GT(ctl, 1.0e-8) << "the negative control did not move wf";
}

/// btran2 (B7a): CanopyFluxes' root stress with BGC's second index, run on
/// the soil state CanopyFluxes reads at step ts: the end of step ts-1
/// (bgc_s10 of ts-1; nothing between there and CanopyFluxes touches a soil
/// column's water or temperature), graded at step ts's bgc_s0 (btran2 and
/// rootr, which nothing after CanopyFluxes writes). frac_veg_nosno from
/// canflx_in, layer thickness from drainage_in. Negative control:
/// h2osoi_vol * (1 + 1e-6), which moves btran2 and not rootr.
TEST_P(BgcBiophysicsCN, RootStressBtran2) {
  BgcRecording rec(GetParam());
  std::vector<int> steps;
  for (int ts : rec.r.timesteps())
    if (rec.Has(ts, "bgc_s0:energyflux%btran2") && rec.Has(ts - 1, "bgc_s10:col_ws%h2osoi_vol") &&
        rec.Has(ts, "canflx_in:frac_veg_nosno") && rec.Has(ts - 1, "drainage_in:dz"))
      steps.push_back(ts);
  ASSERT_GT(steps.size(), 10u);
  const auto &smpsc = rec.param1("pft%smpsc");
  const auto &smpso = rec.param1("pft%smpso");
  const double tc_stress = rec.param("vp%tc_stress");
  Worst w;
  double ctl = 0.0, b2min = 1e300, b2max = -1e300;
  int graded = 0;
  for (int ts : steps) {
    const std::string t = "bgc_s10";
    const int tp = ts - 1;
    const auto &soilc = rec.i(tp, t, "soilc");
    const auto &soilp = rec.i(tp, t, "soilp");
    ASSERT_EQ(soilp, rec.i(ts, "bgc_s0", "soilp"));
    const auto &pcol = rec.i(tp, t, "patch_column");
    const auto &itype = rec.i(tp, t, "itype");
    const int nc = static_cast<int>(soilc.size()), np = static_cast<int>(soilp.size());
    const int ng = KELM::NLEVGRND, nsno = KELM::NLEVSNO, ntot = nsno + ng;
    for (int pass = 0; pass < 2; ++pass) {
      KELM::RootStressData d;
      d.numPatches = np;
      d.tc_stress = tc_stress;
      d.btran0 = 0.0;
      d.patch_column = KELM::Array1DI4("pc", np);
      d.patch_itype = KELM::Array1DI4("it", np);
      d.frac_veg_nosno = KELM::Array1DI4("fvn", np);
      d.rootfr = KELM::Array2DReal("rootfr", np, ng);
      d.smpsc = KELM::Array1DReal("smpsc", np);
      d.smpso = KELM::Array1DReal("smpso", np);
      d.h2osoi_liq = KELM::Array2DReal("liq", nc, ng);
      d.h2osoi_ice = KELM::Array2DReal("ice", nc, ng);
      d.dz = KELM::Array2DReal("dz", nc, ng);
      d.t_soisno = KELM::Array2DReal("t", nc, ntot);
      d.watsat = KELM::Array2DReal("watsat", nc, ng);
      d.bsw = KELM::Array2DReal("bsw", nc, ng);
      d.sucsat = KELM::Array2DReal("sucsat", nc, ng);
      d.nlevbed = KELM::Array1DI4("nlevbed", nc);
      d.rootr = KELM::Array2DReal("rootr", np, ng);
      d.btran = KELM::Array1DReal("btran", np);
      d.h2osoi_vol = KELM::Array2DReal("vol", nc, ng);
      d.btran2 = KELM::Array1DReal("btran2", np);
      auto hpc = Kokkos::create_mirror_view(d.patch_column);
      auto hit = Kokkos::create_mirror_view(d.patch_itype);
      auto hfv = Kokkos::create_mirror_view(d.frac_veg_nosno);
      auto hrf = Kokkos::create_mirror_view(d.rootfr);
      auto hsc = Kokkos::create_mirror_view(d.smpsc);
      auto hso = Kokkos::create_mirror_view(d.smpso);
      const auto &RF = rec.d2(tp, t, "soilstate_vars%rootfr_patch");
      const auto &fvn = rec.i(ts, "canflx_in", "frac_veg_nosno");
      for (int k = 0; k < np; ++k) {
        int kc = -1;
        for (int q = 0; q < nc; ++q) if (soilc[q] == pcol[k]) kc = q;
        ASSERT_GE(kc, 0);
        hpc(k) = kc;
        hit(k) = itype[k];
        hfv(k) = fvn[soilp[k] - 1];
        hsc(k) = smpsc[itype[k]];
        hso(k) = smpso[itype[k]];
        for (int j = 0; j < ng; ++j) hrf(k, j) = RF[k * ng + j];
      }
      Kokkos::deep_copy(d.patch_column, hpc); Kokkos::deep_copy(d.patch_itype, hit);
      Kokkos::deep_copy(d.frac_veg_nosno, hfv); Kokkos::deep_copy(d.rootfr, hrf);
      Kokkos::deep_copy(d.smpsc, hsc); Kokkos::deep_copy(d.smpso, hso);
      auto hl = Kokkos::create_mirror_view(d.h2osoi_liq);
      auto hi = Kokkos::create_mirror_view(d.h2osoi_ice);
      auto hdz = Kokkos::create_mirror_view(d.dz);
      auto ht = Kokkos::create_mirror_view(d.t_soisno);
      auto hws = Kokkos::create_mirror_view(d.watsat);
      auto hb = Kokkos::create_mirror_view(d.bsw);
      auto hsu = Kokkos::create_mirror_view(d.sucsat);
      auto hn = Kokkos::create_mirror_view(d.nlevbed);
      auto hv = Kokkos::create_mirror_view(d.h2osoi_vol);
      const auto &L = rec.d2(tp, t, "col_ws%h2osoi_liq");
      const auto &I = rec.d2(tp, t, "col_ws%h2osoi_ice");
      const auto &T = rec.d2(tp, t, "col_es%t_soisno");
      const auto &V = rec.d2(tp, t, "col_ws%h2osoi_vol");
      const auto &WS = rec.d2(tp, t, "soilstate_vars%watsat_col");
      const auto &SU = rec.d2(tp, t, "soilstate_vars%sucsat_col");
      const auto &B = rec.d2(tp, t, "soilstate_vars%bsw_col");
      const auto &DZ = rec.d2(tp, "drainage_in", "dz");
      const auto &nb = rec.i(tp, t, "nlevbed");
      for (int k = 0; k < nc; ++k) {
        const int ec = soilc[k] - 1;
        hn(k) = nb[k];
        for (int j = 0; j < ntot; ++j) ht(k, j) = T[k * ntot + j];
        for (int j = 0; j < ng; ++j) {
          hl(k, j) = L[k * ntot + nsno + j];
          hi(k, j) = I[k * ntot + nsno + j];
          hv(k, j) = V[k * ng + j] * (pass == 1 ? 1.0 + 1.0e-6 : 1.0);
          hws(k, j) = WS[k * ng + j];
          hsu(k, j) = SU[k * ng + j];
          hb(k, j) = B[k * ng + j];
          hdz(k, j) = DZ[ec * ng + j];
        }
      }
      Kokkos::deep_copy(d.h2osoi_liq, hl); Kokkos::deep_copy(d.h2osoi_ice, hi); Kokkos::deep_copy(d.dz, hdz);
      Kokkos::deep_copy(d.t_soisno, ht); Kokkos::deep_copy(d.watsat, hws); Kokkos::deep_copy(d.bsw, hb);
      Kokkos::deep_copy(d.sucsat, hsu); Kokkos::deep_copy(d.nlevbed, hn); Kokkos::deep_copy(d.h2osoi_vol, hv);
      // A patch outside CanopyFluxes' filter keeps its old btran2, as in ELM.
      auto hb2 = Kokkos::create_mirror_view(d.btran2);
      const auto &old = rec.d(tp, t, "energyflux%btran2");
      for (int k = 0; k < np; ++k) hb2(k) = old[k];
      Kokkos::deep_copy(d.btran2, hb2);
      KELM::CalcRootMoistStress(d);
      const auto b2 = Unload(d.btran2, np, 1, 1);
      const auto rr = Unload(d.rootr, np, ng, 1);
      const auto &E2 = rec.d(ts, "bgc_s0", "energyflux%btran2");
      const auto &ER = rec.d2(ts, "bgc_s0", "soilstate_vars%rootr_patch");
      for (int k = 0; k < np; ++k) {
        if (pass == 0) {
          w.Add("btran2", b2[k], E2[k]);
          if (E2[k] < 1.0e30) { b2min = std::min(b2min, E2[k]); b2max = std::max(b2max, E2[k]); }
          for (int j = 0; j < ng; ++j) w.AddScaled("rootr", rr[k * ng + j], ER[k * ng + j], 1.0);
          ++graded;
        } else {
          ctl = std::max(ctl, RelErr(b2[k], E2[k]));
        }
      }
    }
  }
  w.Print(GetParam() + ": root stress btran2 over " + std::to_string(steps.size()) + " steps, " +
          std::to_string(graded) + " patch values, btran2 in [" + std::to_string(b2min) + ", " +
          std::to_string(b2max) + "], control " + std::to_string(ctl));
  EXPECT_LT(w.Max(), 1.0e-13);
  // Spun-up brazil soil is wet enough that btran2 sits on its cap (1) at
  // every step: the formula is then exercised only by the cold start.
  if (b2min < 1.0 - 1.0e-6)
    EXPECT_GT(ctl, 1.0e-9) << "the negative control did not move btran2";
  else
    std::cout << "  btran2 = 1 (capped) at every step: the stress formula is not exercised here\n";
}

/// alt_calc (B7a): runs at the top of the step on the soil temperature and
/// active-layer state the previous step left (bgc_s10 of ts-1), graded at
/// bgc_s0 of ts (nothing between them writes canopystate_vars%alt*). The
/// date and spinup state come from the recording; the reset flags follow
/// ELM's test (1 Jan / 1 Jul, tod/dtime == 1). Negative control: soil
/// temperature -> TFRZ - 1 everywhere, which must move alt.
TEST_P(BgcBiophysicsCN, ActiveLayer) {
  BgcRecording rec(GetParam());
  const auto &zsoi = rec.param1("zsoi");
  const int spinup = rec.Has(rec.init_ts, "bgc_init:spinup_state") ? static_cast<int>(rec.param("spinup_state")) : 0;
  Worst w;
  int steps = 0, resets = 0, thawed_bottom = 0, ctl_moved = 0;
  for (int ts : rec.r.timesteps()) {
    if (!rec.Has(ts, "bgc_s0:canopystate_vars%alt_col") || !rec.Has(ts - 1, "bgc_s10:canopystate_vars%alt_col"))
      continue;
    const std::string t = "bgc_s10";
    const int tp = ts - 1, ng = KELM::NLEVGRND, nsno = KELM::NLEVSNO, ntot = nsno + ng;
    const auto &soilc = rec.i(tp, t, "soilc");
    const int nc = static_cast<int>(soilc.size());
    const double dt = rec.s(ts, "bgc_s0", "dt");
    const int mon = static_cast<int>(rec.s(ts, "bgc_s0", "mon"));
    const int day = static_cast<int>(rec.s(ts, "bgc_s0", "day"));
    const int tod = static_cast<int>(rec.s(ts, "bgc_s0", "tod"));
    const bool first = (tod / static_cast<int>(dt)) == 1;
    const auto &lat = rec.d(ts, "bgc_s0", "grc_pp%lat");
    for (double v : lat) ASSERT_EQ(v, lat[0]) << "one gridcell expected";
    for (int pass = 0; pass < 2; ++pass) {
      KELM::AltCalcData d;
      d.spinup_state = spinup;
      d.reset_north = first && mon == 1 && day == 1;
      d.reset_south = first && mon == 7 && day == 1;
      d.t_soisno = KELM::Array2DReal("t", nc, ng);
      d.zsoi = KELM::Array1DReal("zsoi", ng);
      d.lat = KELM::Array1DReal("lat", nc);
      d.alt = KELM::Array1DReal("alt", nc);
      d.altmax = KELM::Array1DReal("altmax", nc);
      d.altmax_lastyear = KELM::Array1DReal("altmaxly", nc);
      d.altmax_ever = KELM::Array1DReal("altmaxev", nc);
      d.alt_indx = KELM::Array1DI4("alti", nc);
      d.altmax_indx = KELM::Array1DI4("altmaxi", nc);
      d.altmax_lastyear_indx = KELM::Array1DI4("altmaxlyi", nc);
      d.altmax_ever_indx = KELM::Array1DI4("altmaxevi", nc);
      PutAll(d.zsoi, zsoi);
      PutAll(d.lat, std::vector<double>(nc, lat[0]));
      const auto &T = rec.d2(tp, t, "col_es%t_soisno");
      std::vector<double> tv(static_cast<size_t>(nc) * ng);
      auto ht = Kokkos::create_mirror_view(d.t_soisno);
      for (int k = 0; k < nc; ++k)
        for (int j = 0; j < ng; ++j) ht(k, j) = (pass == 1) ? KELM::TFRZ - 1.0 : T[k * ntot + nsno + j];
      Kokkos::deep_copy(d.t_soisno, ht);
      PutAll(d.alt, rec.d(tp, t, "canopystate_vars%alt_col"));
      PutAll(d.altmax, rec.d(tp, t, "canopystate_vars%altmax_col"));
      PutAll(d.altmax_lastyear, rec.d(tp, t, "canopystate_vars%altmax_lastyear_col"));
      PutAll(d.altmax_ever, rec.d(tp, t, "canopystate_vars%altmax_ever_col"));
      auto puti = [&](const KELM::Array1DI4 &v, const char *lab) {
        auto h = Kokkos::create_mirror_view(v);
        const auto &src = rec.i(tp, t, lab);
        for (int k = 0; k < nc; ++k) h(k) = src[k];
        Kokkos::deep_copy(v, h);
      };
      puti(d.alt_indx, "canopystate_vars%alt_indx_col");
      puti(d.altmax_indx, "canopystate_vars%altmax_indx_col");
      puti(d.altmax_lastyear_indx, "canopystate_vars%altmax_lastyear_indx_col");
      puti(d.altmax_ever_indx, "canopystate_vars%altmax_ever_indx_col");
      Kokkos::parallel_for("AltCalc", nc, KOKKOS_LAMBDA(const int c) { KELM::AltCalcColumn(c, d); });
      Kokkos::fence();
      const auto alt = Unload(d.alt, nc, 1, 1);
      const auto &Ealt = rec.d(ts, "bgc_s0", "canopystate_vars%alt_col");
      if (pass == 1) {
        for (int k = 0; k < nc; ++k) if (std::abs(alt[k] - Ealt[k]) > 1.0e-3) ++ctl_moved;
        continue;
      }
      if (d.reset_north || d.reset_south) ++resets;
      const struct { const char *lab; KELM::Array1DReal v; } rs[] = {
          {"canopystate_vars%alt_col", d.alt}, {"canopystate_vars%altmax_col", d.altmax},
          {"canopystate_vars%altmax_lastyear_col", d.altmax_lastyear},
          {"canopystate_vars%altmax_ever_col", d.altmax_ever}};
      for (const auto &r : rs) {
        const auto got = Unload(r.v, nc, 1, 1);
        const auto &e = rec.d(ts, "bgc_s0", r.lab);
        for (int k = 0; k < nc; ++k) w.Add(r.lab, got[k], e[k]);
      }
      const struct { const char *lab; KELM::Array1DI4 v; } is[] = {
          {"canopystate_vars%alt_indx_col", d.alt_indx}, {"canopystate_vars%altmax_indx_col", d.altmax_indx},
          {"canopystate_vars%altmax_lastyear_indx_col", d.altmax_lastyear_indx},
          {"canopystate_vars%altmax_ever_indx_col", d.altmax_ever_indx}};
      for (const auto &r : is) {
        auto h = Kokkos::create_mirror_view(r.v);
        Kokkos::deep_copy(h, r.v);
        const auto &e = rec.i(ts, "bgc_s0", r.lab);
        for (int k = 0; k < nc; ++k) EXPECT_EQ(h(k), e[k]) << r.lab << " ts " << ts;
      }
      for (int k = 0; k < nc; ++k) if (h_bottom_thawed(T, k, ntot)) ++thawed_bottom;
    }
    ++steps;
  }
  ASSERT_GT(steps, 10);
  w.Print(GetParam() + ": alt_calc over " + std::to_string(steps) + " steps (spinup_state " +
          std::to_string(spinup) + "), " + std::to_string(resets) + " reset steps, bottom layer thawed at " +
          std::to_string(thawed_bottom) + ", control moved alt at " + std::to_string(ctl_moved));
  EXPECT_LT(w.Max(), 1.0e-14);
  EXPECT_EQ(ctl_moved, steps) << "the frozen-soil control did not move alt";
}

/// The BGC accumulators and day length (B7a). UpdateAccVars runs at the end
/// of step ts on that step's topounit rain + snow, so bgc_s0 of ts+1 holds
/// the means bgc_s0 of ts held, updated once: replayed through
/// RunMeanUpdate (periods 10 and 60 days in steps). Day length: ELM's
/// prev_dayl at ts+1 is its dayl at ts (UpdateDaylength's roll), replayed
/// through UpdateDaylengthCell with the declination that reproduces dayl
/// at ts+1 -- the recording has no declination, so this grades the roll,
/// not Daylength (graded by the photosynthesis forcing replays). Negative
/// control: precipitation * (1 + 1e-6).
TEST_P(BgcBiophysicsCN, AccumulatorsAndDaylength) {
  BgcRecording rec(GetParam());
  Worst w;
  int steps = 0, wet = 0;
  double ctl = 0.0;
  for (int ts : rec.r.timesteps()) {
    if (!rec.Has(ts, "bgc_s0:top_af%prec10d") || !rec.Has(ts + 1, "bgc_s0:top_af%prec10d")) continue;
    const std::string t = "bgc_s0";
    const double dt = rec.s(ts, t, "dt");
    const int nstep = static_cast<int>(rec.s(ts, t, "nstep"));
    const double prec = rec.d(ts, t, "atm2lnd_vars%forc_rain_not_downscaled_grc")[0] +
                        rec.d(ts, t, "atm2lnd_vars%forc_snow_not_downscaled_grc")[0];
    if (prec > 0.0 && nstep > 0) ++wet;
    const int p10 = static_cast<int>(10.0 * 86400.0 / dt), p60 = static_cast<int>(60.0 * 86400.0 / dt);
    const double a10 = KELM::RunMeanUpdate(rec.d(ts, t, "top_af%prec10d")[0], prec, nstep, p10);
    const double a60 = KELM::RunMeanUpdate(rec.d(ts, t, "top_af%prec60d")[0], prec, nstep, p60);
    w.Add("prec10d", a10, rec.d(ts + 1, t, "top_af%prec10d")[0]);
    w.Add("prec60d", a60, rec.d(ts + 1, t, "top_af%prec60d")[0]);
    ctl = std::max(ctl, RelErr(KELM::RunMeanUpdate(rec.d(ts, t, "top_af%prec10d")[0], prec * (1.0 + 1.0e-6), nstep, p10),
                               rec.d(ts + 1, t, "top_af%prec10d")[0]));

    // Day length roll, on the device.
    const double lat = rec.d(ts, t, "grc_pp%lat")[0];
    const double dnext = rec.d(ts + 1, t, "grc_pp%dayl")[0];
    // The declination whose day length is dnext (the inverse of Daylength).
    const double decl = std::atan(-std::cos(dnext / (2.0 * 13750.9871)) / std::tan(lat));
    KELM::Array1DReal vlat("lat", 1), vd("dayl", 1), vp("prev", 1);
    PutAll(vlat, {lat});
    PutAll(vd, {rec.d(ts, t, "grc_pp%dayl")[0]});
    PutAll(vp, {rec.d(ts, t, "grc_pp%prev_dayl")[0]});
    Kokkos::parallel_for("UpdateDaylength", 1, KOKKOS_LAMBDA(const int g) {
      KELM::UpdateDaylengthCell(g, vlat, decl, false, vd, vp);
    });
    Kokkos::fence();
    w.Add("prev_dayl", Unload(vp, 1, 1, 1)[0], rec.d(ts + 1, t, "grc_pp%prev_dayl")[0]);
    w.AddScaled("dayl [s abs]", Unload(vd, 1, 1, 1)[0], dnext, 1.0e9);
    ++steps;
  }
  ASSERT_GT(steps, 10);
  w.Print(GetParam() + ": accumulators over " + std::to_string(steps) + " steps (" + std::to_string(wet) +
          " with precipitation), control " + std::to_string(ctl));
  EXPECT_LT(w.Max(), 1.0e-14);
  if (wet > 0) EXPECT_GT(ctl, 1.0e-12) << "the precipitation control did not move prec10d";
}

std::vector<std::string> Params() {
  auto p = BinaryPaths();
  if (p.empty()) p.push_back("");
  return p;
}

INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupA, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupB, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupC, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupD, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupE, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupF, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupG, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupH, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcVegStruct, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcBalance, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupIAnnual, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcGroupKCH4, ::testing::ValuesIn(Params()));
INSTANTIATE_TEST_SUITE_P(Recordings, BgcChain, ::testing::ValuesIn(Params()));
/// GatherBgcInputs (B7a), wiring: every copied source gets a distinct mark
/// (Fill) and must arrive, unchanged, in its own BgcInputs member, so a
/// crossed wire or a member left out fails. The snow layers must arrive
/// reversed into ELM order, the cell forcing by the column's gridcell, and
/// the per-column day length and precipitation means by the patch's column.
/// Synthetic: 3 columns on 2 cells, 5 patches; no recording needed.
TEST(BgcInputsGather, EveryMemberFromItsSource) {
  const int nc = 3, np = 5, ng = KELM::NLEVGRND, nsno = KELM::NLEVSNO;
  KELM::NaturalColumnData col(nc);
  KELM::NaturalPatchData pat(np);
  pat.photoCN.Allocate(np);
  pat.ch4cond.Allocate(np);
  KELM::CellData cell(2);
  KELM::BgcDims dims;
  dims.nlevdecomp = dims.nlevdecomp_full = ng;
  dims.ndecomp_pools = 7;
  dims.ndecomp_cascade_transitions = 10;
  KELM::BgcColumnData bc(nc, dims);
  KELM::BgcInputs in(np, nc);
  const auto &bp = bc.biophys;

  struct R1 { KELM::Array1DReal src, dst; const char *name; };
  struct I1 { KELM::Array1DI4 src, dst; const char *name; };
  struct R2 { KELM::Array2DReal src, dst; const char *name; };
  const R1 r1[] = {
      {pat.wtcol, in.wtcol, "wtcol"}, {col.fsat, in.fsat, "fsat"},
      {col.qflx_drain, in.qflx_drain, "qflx_drain"}, {col.qflx_surf, in.qflx_surf, "qflx_surf"},
      {col.snowsoil.snow_depth, in.snow_depth, "snow_depth"}, {col.t_grnd, in.t_grnd, "t_grnd"},
      {col.t_h2osfc, in.t_h2osfc, "t_h2osfc"}, {col.frac_h2osfc, in.frac_h2osfc, "frac_h2osfc"},
      {col.h2osfc, in.h2osfc, "h2osfc"}, {col.zwt, in.zwt, "zwt"},
      {col.zwt_perched, in.zwt_perched, "zwt_perched"},
      {bp.altmax, in.altmax, "altmax"}, {bp.altmax_lastyear, in.altmax_lastyear, "altmax_lastyear"},
      {bp.prec60d, in.prec60, "prec60"}, {bp.labp, in.labp, "labp"}, {bp.secp, in.secp, "secp"},
      {bp.occp, in.occp, "occp"}, {bp.prip, in.prip, "prip"}, {bp.wttopounit, in.wttopounit, "wttopounit"},
      {bc.ch4.finundated, in.finundated, "finundated"},
      {pat.laisun, in.laisun, "laisun"}, {pat.laisha, in.laisha, "laisha"},
      {pat.t_ref2m, in.t_ref2m, "t_ref2m"}, {pat.qflx_tran_veg, in.qflx_tran_veg, "qflx_tran_veg"},
      {pat.forc_hgt_u_patch, in.forc_hgt_u_patch, "forc_hgt_u_patch"},
      {pat.photoCN.psnsun, in.psnsun, "psnsun"}, {pat.photoCN.psnsha, in.psnsha, "psnsha"},
      {pat.photoCN.lmrsun, in.lmrsun, "lmrsun"}, {pat.photoCN.lmrsha, in.lmrsha, "lmrsha"},
      {pat.ch4cond.grnd_ch4_cond, in.grnd_ch4_cond_patch, "grnd_ch4_cond_patch"}};
  const I1 i1[] = {
      {col.col_pfti, in.col_pfirst, "col_pfirst"}, {col.col_npfts, in.col_npatches, "col_npatches"},
      {pat.patch_itype, in.itype, "itype"}, {col.nlevbed, in.nlevbed, "nlevbed"},
      {col.snowsoil.snl, in.snl, "snl"}, {bp.altmax_lastyear_indx, in.altmax_lastyear_indx, "altmax_lastyear_indx"},
      {bp.isoilorder, in.isoilorder, "isoilorder"}, {pat.frac_veg_nosno, in.frac_veg_nosno, "frac_veg_nosno"}};
  const R2 r2[] = {
      {col.thermal.t_soisno_soi, in.t_soisno, "t_soisno"}, {col.snowsoil.h2osoi_liq_soi, in.h2osoi_liq, "h2osoi_liq"},
      {col.snowsoil.h2osoi_ice_soi, in.h2osoi_ice, "h2osoi_ice"}, {col.h2osoi_vol, in.h2osoi_vol, "h2osoi_vol"},
      {col.watsat, in.watsat, "watsat"}, {col.watfc, in.watfc, "watfc"}, {col.bsw, in.bsw, "bsw"},
      {col.sucsat, in.sucsat, "sucsat"}, {col.smp, in.smp_l, "smp_l"}, {bp.bd, in.bd, "bd"},
      {bp.cellorg, in.cellorg, "cellorg"},
      {bc.ch4.unsat.o2stress, in.o2stress_unsat, "o2stress_unsat"}, {bc.ch4.sat.o2stress, in.o2stress_sat, "o2stress_sat"},
      {bc.ch4.unsat.o2_decomp_depth, in.o2_decomp_depth_unsat, "o2_decomp_depth_unsat"},
      {bc.ch4.sat.o2_decomp_depth, in.o2_decomp_depth_sat, "o2_decomp_depth_sat"},
      {bc.ch4.unsat.conc_o2, in.conc_o2_unsat, "conc_o2_unsat"}, {bc.ch4.sat.conc_o2, in.conc_o2_sat, "conc_o2_sat"},
      {pat.rootfr, in.rootfr, "rootfr"}, {pat.rootr_patch, in.rootr, "rootr"}};
  int id = 0;
  for (const auto &r : r1) Fill(r.src, ++id);
  for (const auto &r : i1) Fill(r.src, ++id);
  for (const auto &r : r2) Fill(r.src, ++id);
  // Topology the gather indexes with: real values.
  const std::vector<int> pcol = {0, 0, 1, 2, 2}, gcell = {0, 1, 1};
  for (int p = 0; p < np; ++p) PutI(pat.patch_column, p, pcol[p]);
  for (int c = 0; c < nc; ++c) PutI(col.col_gridcell, c, gcell[c]);
  // Snow in kELM order (slot s = ELM layer -s), distinct per column and slot.
  for (int c = 0; c < nc; ++c)
    for (int s = 0; s < nsno; ++s) {
      auto put = [&](const KELM::Array2DReal &v, double base) {
        auto h = Kokkos::create_mirror_view(v);
        Kokkos::deep_copy(h, v);
        h(c, s) = base + 10.0 * c + s;
        Kokkos::deep_copy(v, h);
      };
      put(col.snowsoil.t_soisno_sno, 250.0);
      put(col.snowsoil.h2osoi_liq_sno, 1.0);
      put(col.snowsoil.h2osoi_ice_sno, 2.0);
      put(col.snowsoil.dz_sno, 3.0);
    }
  // Cells: forcing at a warm and a frozen cell; the day length per column.
  const double T[2] = {296.7, 263.2}, Q[2] = {0.017, 0.0011}, P[2] = {98300.0, 85100.0},
               U[2] = {0.5, -3.0}, V[2] = {0.5, 4.0}, RAIN[2] = {3.0e-5, 0.0},
               SNOW[2] = {0.0, 1.0e-5}, LAT[2] = {-0.1221730476396031, 1.0};
  for (int g = 0; g < 2; ++g) {
    Put(cell.forc_t, g, T[g]); Put(cell.forc_q, g, Q[g]); Put(cell.forc_pbot, g, P[g]);
    Put(cell.forc_u, g, U[g]); Put(cell.forc_v, g, V[g]); Put(cell.lat_rad, g, LAT[g]);
    auto hr = Kokkos::create_mirror_view(cell.forc_rain);
    auto hs = Kokkos::create_mirror_view(cell.forc_snow);
    Kokkos::deep_copy(hr, cell.forc_rain); Kokkos::deep_copy(hs, cell.forc_snow);
    hr(g) = RAIN[g]; hs(g) = SNOW[g];
    Kokkos::deep_copy(cell.forc_rain, hr); Kokkos::deep_copy(cell.forc_snow, hs);
  }
  for (int c = 0; c < nc; ++c) {
    Put(bp.dayl, c, 40000.0 + c); Put(bp.prev_dayl, c, 39000.0 + c); Put(bp.prec10d, c, 1.0e-5 * (c + 1));
  }
  const double co2 = 284.7;

  KELM::GatherBgcInputs(in, col, pat, cell, bc, co2);

  int checked = 0;
  auto same = [&](const std::vector<double> &a, const std::vector<double> &b, const char *name) {
    ASSERT_EQ(a.size(), b.size()) << name;
    for (size_t i = 0; i < a.size(); ++i) ASSERT_EQ(a[i], b[i]) << name << " element " << i;
    ++checked;
  };
  for (const auto &r : r1) {
    const int n = static_cast<int>(r.src.extent(0));
    same(Unload(r.dst, n, 1, 1), Unload(r.src, n, 1, 1), r.name);
  }
  for (const auto &r : i1) {
    const int n = static_cast<int>(r.src.extent(0));
    same(Unload(r.dst, n, 1, 1), Unload(r.src, n, 1, 1), r.name);
  }
  for (const auto &r : r2) {
    const int n = static_cast<int>(r.src.extent(0));
    same(Unload(r.dst, n, ng, 1), Unload(r.src, n, ng, 1), r.name);
  }
  same(Unload(in.patch_column, np, 1, 1), std::vector<double>(pcol.begin(), pcol.end()), "patch_column");
  // Snow: BgcInputs slot k is ELM layer k-4, kELM slot 4-k.
  {
    const struct { KELM::Array2DReal v; double base; const char *name; } sn[] = {
        {in.t_soisno_sno_elm, 250.0, "t_soisno_sno_elm"}, {in.h2osoi_liq_sno_elm, 1.0, "h2osoi_liq_sno_elm"},
        {in.h2osoi_ice_sno_elm, 2.0, "h2osoi_ice_sno_elm"}, {in.dz_sno_elm, 3.0, "dz_sno_elm"}};
    for (const auto &x : sn) {
      std::vector<double> e;
      for (int c = 0; c < nc; ++c)
        for (int k = 0; k < nsno; ++k) e.push_back(x.base + 10.0 * c + KELM::ElmSnowSlot(k));
      same(Unload(x.v, nc, nsno, 1), e, x.name);
    }
  }
  // Forcing by gridcell, with ELM's import derivations written out here.
  {
    auto esat = [](double t) {  // ELM lnd_import_export, the polynomial in deg C
      const double tc = std::min(50.0, std::max(-50.0, t - KELM::TFRZ));
      const double *a;
      static const double w[7] = {6.107799961, 4.436518521e-01, 1.428945805e-02, 2.650648471e-04,
                                  3.031240396e-06, 2.034080948e-08, 6.136820929e-11};
      static const double ice[7] = {6.109177956, 5.034698970e-01, 1.886013408e-02, 4.176223716e-04,
                                    5.824720280e-06, 4.838803174e-08, 1.838826904e-10};
      a = (t > KELM::TFRZ) ? w : ice;
      return 100.0 * (a[0] + tc * (a[1] + tc * (a[2] + tc * (a[3] + tc * (a[4] + tc * (a[5] + tc * a[6]))))));
    };
    std::vector<double> et, erh, ewind, erain, esnow, epbot, epo2, epco2, elat, elatdeg;
    for (int c = 0; c < nc; ++c) {
      const int g = gcell[c];
      const double e = esat(T[g]), qsat = 0.622 * e / (P[g] - 0.378 * e);
      et.push_back(T[g]); erh.push_back(100.0 * (Q[g] / qsat));
      ewind.push_back(std::sqrt(U[g] * U[g] + V[g] * V[g]));
      erain.push_back(RAIN[g]); esnow.push_back(SNOW[g]); epbot.push_back(P[g]);
      epo2.push_back(0.209 * P[g]); epco2.push_back(co2 * 1.e-6 * P[g]);
      elat.push_back(LAT[g]); elatdeg.push_back(LAT[g] * 180.0 / KELM::RPI);
    }
    same(Unload(in.forc_t, nc, 1, 1), et, "forc_t");
    same(Unload(in.forc_rh, nc, 1, 1), erh, "forc_rh");
    same(Unload(in.forc_wind, nc, 1, 1), ewind, "forc_wind");
    same(Unload(in.forc_rain, nc, 1, 1), erain, "forc_rain");
    same(Unload(in.forc_snow, nc, 1, 1), esnow, "forc_snow");
    same(Unload(in.forc_pbot, nc, 1, 1), epbot, "forc_pbot");
    same(Unload(in.forc_po2, nc, 1, 1), epo2, "forc_po2");
    same(Unload(in.forc_pco2, nc, 1, 1), epco2, "forc_pco2");
    same(Unload(in.lat, nc, 1, 1), elat, "lat");
    same(Unload(in.latdeg, nc, 1, 1), elatdeg, "latdeg");
  }
  // Per patch, by its column.
  {
    std::vector<double> ed, ep, e10;
    for (int p = 0; p < np; ++p) {
      ed.push_back(40000.0 + pcol[p]); ep.push_back(39000.0 + pcol[p]); e10.push_back(1.0e-5 * (pcol[p] + 1));
    }
    same(Unload(in.dayl, np, 1, 1), ed, "dayl");
    same(Unload(in.prev_dayl, np, 1, 1), ep, "prev_dayl");
    same(Unload(in.prec10, np, 1, 1), e10, "prec10");
  }
  std::cout << "GatherBgcInputs: " << checked << " BgcInputs members from their sources; not gathered "
            << "(written into BgcInputs by others): btran2, soilpsi, wf, wf2, t_soi17cm (B7a kernels), "
            << "forc_ndep, forc_pdep, forc_hdm, forc_lnfm (host streams, B7d)\n";
}

/// GatherBgcInputs (B7a) against ELM: the forcing ELM derives on import
/// (rhbot, windbot, po2bot, pco2bot) and the column/patch maps, from the
/// atm2lnd_vars forcing recorded at bgc_s0, graded against top_as/top_af and
/// atm2lnd_vars at the same boundary; the soil layers of col_es%t_soisno,
/// col_ws%h2osoi_liq/ice placed in kELM's split views and read back at
/// ELM's soil offsets. CO2 is I1850's 284.7 ppmv.
TEST_P(BgcBiophysicsCN, GatherBgcInputs) {
  BgcRecording rec(GetParam());
  const std::string s0 = "bgc_s0";
  const int ng = KELM::NLEVGRND, nsno = KELM::NLEVSNO, ntot = nsno + ng;
  Worst w;
  int steps = 0;
  for (int ts : rec.r.timesteps()) {
    if (!rec.Has(ts, s0 + ":top_as%rhbot")) continue;
    const auto &soilc = rec.i(ts, s0, "soilc");
    const auto &pc = rec.i(ts, s0, "patch_column");
    const int nc = static_cast<int>(soilc.size()), np = static_cast<int>(pc.size());
    KELM::NaturalColumnData col(nc);
    KELM::NaturalPatchData pat(np);
    pat.photoCN.Allocate(np);
    pat.ch4cond.Allocate(np);
    KELM::CellData cell(1);
    KELM::BgcDims dims;
    dims.nlevdecomp = dims.nlevdecomp_full = ng;
    dims.ndecomp_pools = 7;
    dims.ndecomp_cascade_transitions = 10;
    KELM::BgcColumnData bc(nc, dims);
    KELM::BgcInputs in(np, nc);
    for (int k = 0; k < np; ++k) PutI(pat.patch_column, k, pc[k] - 1);
    auto g1 = [&](const char *lab) { return rec.d(ts, s0, lab)[0]; };
    Put(cell.forc_t, 0, g1("atm2lnd_vars%forc_t_not_downscaled_grc"));
    Put(cell.forc_q, 0, g1("atm2lnd_vars%forc_q_not_downscaled_grc"));
    Put(cell.forc_pbot, 0, g1("atm2lnd_vars%forc_pbot_not_downscaled_grc"));
    Put(cell.forc_u, 0, g1("atm2lnd_vars%forc_u_grc"));
    Put(cell.forc_v, 0, g1("atm2lnd_vars%forc_v_grc"));
    Put(cell.lat_rad, 0, rec.d(ts, s0, "grc_pp%lat")[0]);
    {
      auto hr = Kokkos::create_mirror_view(cell.forc_rain);
      auto hs = Kokkos::create_mirror_view(cell.forc_snow);
      hr(0) = g1("atm2lnd_vars%forc_rain_not_downscaled_grc");
      hs(0) = g1("atm2lnd_vars%forc_snow_not_downscaled_grc");
      Kokkos::deep_copy(cell.forc_rain, hr);
      Kokkos::deep_copy(cell.forc_snow, hs);
    }
    // Soil layers into kELM's split views (ELM layer j -> index j-1).
    const auto &Tv = rec.d2(ts, s0, "col_es%t_soisno");
    const auto &Lv = rec.d2(ts, s0, "col_ws%h2osoi_liq");
    const auto &Iv = rec.d2(ts, s0, "col_ws%h2osoi_ice");
    for (int kc = 0; kc < nc; ++kc) {
      std::vector<double> t(ng), l(ng), ic(ng);
      for (int j = 0; j < ng; ++j) {
        t[j] = Tv[kc * ntot + nsno + j]; l[j] = Lv[kc * ntot + nsno + j]; ic[j] = Iv[kc * ntot + nsno + j];
      }
      PutRow(col.thermal.t_soisno_soi, kc, t);
      PutRow(col.snowsoil.h2osoi_liq_soi, kc, l);
      PutRow(col.snowsoil.h2osoi_ice_soi, kc, ic);
      Put(bc.biophys.dayl, kc, rec.d(ts, s0, "grc_pp%dayl")[0]);
      Put(bc.biophys.prev_dayl, kc, rec.d(ts, s0, "grc_pp%prev_dayl")[0]);
    }
    // prec10d/prec60d are per topounit in ELM; recorded per patch.
    {
      std::vector<int> first(nc, -1);
      for (int k = np - 1; k >= 0; --k) first[pc[k] - 1] = k;
      for (int kc = 0; kc < nc; ++kc) {
        Put(bc.biophys.prec10d, kc, rec.d(ts, s0, "top_af%prec10d")[first[kc]]);
        Put(bc.biophys.prec60d, kc, rec.d(ts, s0, "top_af%prec60d")[first[kc]]);
      }
    }
    KELM::GatherBgcInputs(in, col, pat, cell, bc, 284.7);
    ++steps;
    // Column forcing vs ELM's topounit values (recorded per patch: the column's first).
    const auto tb = Unload(in.forc_t, nc, 1, 1), rh = Unload(in.forc_rh, nc, 1, 1),
               wind = Unload(in.forc_wind, nc, 1, 1), rain = Unload(in.forc_rain, nc, 1, 1),
               snow = Unload(in.forc_snow, nc, 1, 1), pbot = Unload(in.forc_pbot, nc, 1, 1),
               po2 = Unload(in.forc_po2, nc, 1, 1), pco2 = Unload(in.forc_pco2, nc, 1, 1),
               latdeg = Unload(in.latdeg, nc, 1, 1), prec60 = Unload(in.prec60, nc, 1, 1);
    for (int kc = 0; kc < nc; ++kc) {
      int k0 = -1;
      for (int k = 0; k < np && k0 < 0; ++k) if (pc[k] - 1 == kc) k0 = k;
      ASSERT_GE(k0, 0);
      w.Add("forc_t", tb[kc], rec.d(ts, s0, "top_as%tbot")[k0]);
      w.Add("forc_rh", rh[kc], rec.d(ts, s0, "top_as%rhbot")[k0]);
      w.Add("forc_wind", wind[kc], rec.d(ts, s0, "top_as%windbot")[k0]);
      w.AddScaled("forc_rain", rain[kc], rec.d(ts, s0, "top_af%rain")[k0], 1.0e-12);
      w.AddScaled("forc_snow", snow[kc], rec.d(ts, s0, "top_af%snow")[k0], 1.0e-12);
      w.Add("forc_pbot", pbot[kc], g1("atm2lnd_vars%forc_pbot_not_downscaled_grc"));
      w.Add("forc_po2", po2[kc], g1("atm2lnd_vars%forc_po2_grc"));
      w.Add("forc_pco2", pco2[kc], g1("atm2lnd_vars%forc_pco2_grc"));
      w.Add("latdeg", latdeg[kc], rec.d(ts, s0, "grc_pp%latdeg")[k0]);
      w.Add("prec60", prec60[kc], rec.d(ts, s0, "top_af%prec60d")[k0]);
    }
    // Patch values by the patch's column.
    const auto dayl = Unload(in.dayl, np, 1, 1), prev = Unload(in.prev_dayl, np, 1, 1),
               p10 = Unload(in.prec10, np, 1, 1);
    for (int k = 0; k < np; ++k) {
      w.Add("dayl", dayl[k], rec.d(ts, s0, "grc_pp%dayl")[k]);
      w.Add("prev_dayl", prev[k], rec.d(ts, s0, "grc_pp%prev_dayl")[k]);
      w.Add("prec10", p10[k], rec.d(ts, s0, "top_af%prec10d")[k]);
    }
    // Soil layers at ELM's offsets.
    const auto T = Unload(in.t_soisno, nc, ng, 1), L = Unload(in.h2osoi_liq, nc, ng, 1),
               I = Unload(in.h2osoi_ice, nc, ng, 1);
    for (int kc = 0; kc < nc; ++kc)
      for (int j = 0; j < ng; ++j) {
        w.Add("t_soisno", T[kc * ng + j], Tv[kc * ntot + nsno + j]);
        w.AddScaled("h2osoi_liq", L[kc * ng + j], Lv[kc * ntot + nsno + j], 1.0);
        w.AddScaled("h2osoi_ice", I[kc * ng + j], Iv[kc * ntot + nsno + j], 1.0);
      }
  }
  ASSERT_GT(steps, 0) << "no step with bgc_s0 forcing";
  w.Print(GetParam() + ": GatherBgcInputs over " + std::to_string(steps) + " steps");
  EXPECT_LT(w.Max(), 1.0e-13);
}

INSTANTIATE_TEST_SUITE_P(Recordings, BgcBiophysicsCN, ::testing::ValuesIn(Params()));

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
