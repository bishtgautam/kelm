/// @file test_dust_val.cpp
/// Replay of ELM's DustEmission and DustDryDep (DUSTMod) against recorded
/// reference binaries (dust_in / dust_out records, ELM_DIAG).
///
/// Every input comes from ELM's own records, including the patch topology
/// (patch -> landunit, active, wtlunit, the nolake filter), so the replay
/// grades every surface ELM ran: natural, glacier, lake and urban patches
/// for dry deposition, soil patches for emission. It calls the same
/// DUSTImpl.h functions the step runs (DUST.cpp).
///
/// Graded:
///   - InitDustVars' constants, against the recorded module variables;
///   - lnd_frc_mbl, flx_mss_vrt_dst1..4 and _tot on every nolake patch;
///   - vlc_trb1..4 on every active patch;
///   - a negative control: mss_frc_cly_vld + 1e-3 must change the emission
///     (clay enters both schemes' flux; gwc_thr matters only on soil
///     wetter than the threshold, which the Pamir cells never are).
///
/// The binaries are KELM_DUST_DIAG_BINARY_PATHS, '|'-separated; by default
/// the in-repo cuts tests/data/dust_ref_*.bin.

#include "biogeochem/DUSTImpl.h"
#include "utils/DiagnosticReader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#ifndef KELM_DUST_DIAG_BINARY_PATHS
#define KELM_DUST_DIAG_BINARY_PATHS ""
#endif

namespace {

constexpr double RTOL = 1.0e-12;

std::vector<std::string> BinaryPaths() {
  std::vector<std::string> out;
  std::stringstream ss(KELM_DUST_DIAG_BINARY_PATHS);
  std::string p;
  while (std::getline(ss, p, '|'))
    if (!p.empty() && std::ifstream(p).good()) out.push_back(p);
  return out;
}

double RelErr(double a, double e) {
  if (a == e) return 0.0;
  return std::abs(a - e) / std::max(1.0e-300, std::abs(e));
}

/// One recorded step's dust inputs and outputs, as flat arrays.
struct DustStep {
  const kelm::DiagnosticReader &r;
  int ts;
  const std::vector<double> &d(const std::string &v) const { return r.get(ts, v).data1d; }
  const std::vector<int32_t> &i(const std::string &v) const { return r.get(ts, v).idata; }
  double s(const std::string &v) const { return r.get(ts, v).scalar; }
};

/// The constants ELM recorded, in DustConstants form.
KELM::DustConstants RecordedConstants(const DustStep &st) {
  KELM::DustConstants k;
  k.dust_emis_scheme = static_cast<int>(st.s("dust_in:dust_emis_scheme"));
  k.tmp1 = st.s("dust_in:tmp1");
  k.dns_aer = st.s("dust_in:dns_aer");
  for (int n = 0; n < KELM::NDST; ++n) {
    k.dmt_vwr[n] = st.s("dust_in:dmt_vwr" + std::to_string(n + 1));
    k.stk_crc[n] = st.s("dust_in:stk_crc" + std::to_string(n + 1));
    for (int m = 0; m < KELM::DST_SRC_NBR; ++m)
      k.ovr_src_snk_mss[m][n] = st.s("dust_in:ovr_src_snk_mss" + std::to_string(m + 1) +
                                     std::to_string(n + 1));
  }
  return k;
}

/// What one step's replay found.
struct StepResult {
  double worst_emis = 0.0, worst_lnd = 0.0, worst_vlc = 0.0;
  int n_emitting = 0, n_patches_emis = 0, n_patches_vlc = 0;
  std::map<int, int> vlc_by_itype;  // ELM lun_itype -> patches graded
  std::string first_bad;
};

/// Replay one step with kELM's DUSTImpl functions. clay_shift perturbs
/// mss_frc_cly_vld (the negative control).
StepResult ReplayStep(const DustStep &st, const KELM::DustConstants &k, double clay_shift = 0.0) {
  StepResult res;
  const auto &nolake = st.i("dust_in:nolake");
  const auto &active = st.i("dust_in:active");
  const auto &soilcrop = st.i("dust_in:soilcrop");
  const auto &lun_itype = st.i("dust_in:lun_itype");
  const auto &pcol = st.i("dust_in:patch_column");
  const auto &plun = st.i("dust_in:patch_landunit");
  const auto &ptop = st.i("dust_in:patch_topounit");
  const auto &wtlunit = st.d("dust_in:wtlunit");
  const auto &tlai = st.d("dust_in:tlai");
  const auto &tsai = st.d("dust_in:tsai");
  const auto &fv = st.d("dust_in:fv");
  const auto &u10 = st.d("dust_in:u10");
  const auto &ram1 = st.d("dust_in:ram1");
  const auto &frac_sno = st.d("dust_in:frac_sno");
  const auto &vol1 = st.d("dust_in:h2osoi_vol1");
  const auto &liq1 = st.d("dust_in:h2osoi_liq1");
  const auto &ice1 = st.d("dust_in:h2osoi_ice1");
  const auto &watsat1 = st.d("dust_in:watsat1");
  const auto &gwc_thr = st.d("dust_in:gwc_thr");
  const auto &clay = st.d("dust_in:mss_frc_cly_vld");
  const auto &bsn = st.d("dust_in:mbl_bsn_fct");
  const auto &rho = st.d("dust_in:forc_rho");
  const auto &pbot = st.d("dust_in:forc_pbot");
  const auto &tbot = st.d("dust_in:forc_t");
  const int np = static_cast<int>(nolake.size());

  // Landunit mean VAI, in ELM's patch order (ttlai = 0 off the filter).
  std::map<int, double> tl, sw;
  for (int p = 0; p < np; ++p) {
    if (!tl.count(plun[p])) { tl[plun[p]] = KELM::SPVAL; sw[plun[p]] = 0.0; }
    const double vai = nolake[p] ? tlai[p] + tsai[p] : 0.0;
    KELM::DustVaiAccumulate(active[p] != 0, wtlunit[p], vai, tl[plun[p]], sw[plun[p]]);
  }
  for (auto &kv : tl) {
    if (!KELM::DustVaiFinish(sw[kv.first], kv.second)) {
      res.first_bad = "sumwt > 1 on landunit " + std::to_string(kv.first);
      return res;
    }
  }

  const auto &e_lnd = st.d("dust_out:lnd_frc_mbl");
  const auto &e_tot = st.d("dust_out:flx_mss_vrt_dst_tot");
  std::vector<const std::vector<double> *> e_flx, e_vlc;
  for (int n = 1; n <= KELM::NDST; ++n) {
    e_flx.push_back(&st.d("dust_out:flx_mss_vrt_dst" + std::to_string(n)));
    e_vlc.push_back(&st.d("dust_out:vlc_trb" + std::to_string(n)));
  }

  auto note = [&](double err, double &worst, const std::string &what, int p) {
    worst = std::max(worst, err);
    if (err >= RTOL && res.first_bad.empty())
      res.first_bad = what + " at patch " + std::to_string(p) + " (lun_itype " +
                      std::to_string(lun_itype[p]) + "): relerr " + std::to_string(err);
  };

  for (int p = 0; p < np; ++p) {
    const int c = pcol[p] - 1, t = ptop[p] - 1;
    if (nolake[p]) {
      ++res.n_patches_emis;
      const double lnd = KELM::DustMobilizableFraction(soilcrop[p] != 0, tl[plun[p]], frac_sno[c]);
      note(RelErr(lnd, e_lnd[p]), res.worst_lnd, "lnd_frc_mbl", p);
      double flx[KELM::NDST] = {0.0, 0.0, 0.0, 0.0}, tot = 0.0;
      if (lnd > 0.0) {
        const double ttl = KELM::DustEmissionTotal(k, lnd, rho[t], watsat1[c], vol1[c], liq1[c],
                                                   ice1[c], gwc_thr[c], clay[c] + clay_shift,
                                                   bsn[c], fv[p], u10[p]);
        KELM::DustEmissionBins(k, ttl, flx, tot);
      }
      if (e_tot[p] > 0.0) ++res.n_emitting;
      note(RelErr(tot, e_tot[p]), res.worst_emis, "flx_mss_vrt_dst_tot", p);
      for (int n = 0; n < KELM::NDST; ++n)
        note(RelErr(flx[n], (*e_flx[n])[p]), res.worst_emis,
             "flx_mss_vrt_dst" + std::to_string(n + 1), p);
    }
    if (active[p]) {
      ++res.n_patches_vlc;
      ++res.vlc_by_itype[lun_itype[p]];
      double v[KELM::NDST];
      KELM::DustDryDepVelocity(k, tbot[t], pbot[t], rho[t], fv[p], ram1[p], v);
      for (int n = 0; n < KELM::NDST; ++n)
        note(RelErr(v[n], (*e_vlc[n])[p]), res.worst_vlc, "vlc_trb" + std::to_string(n + 1), p);
    }
  }
  return res;
}

class DustValidation : public ::testing::TestWithParam<std::string> {
protected:
  static inline std::map<std::string, std::shared_ptr<kelm::DiagnosticReader>> readers_;
  const kelm::DiagnosticReader &reader() {
    auto &r = readers_[GetParam()];
    if (!r) r = std::make_shared<kelm::DiagnosticReader>(GetParam());
    return *r;
  }
  std::vector<int> DustSteps() {
    std::vector<int> ts;
    for (int t : reader().timesteps())
      if (reader().count(t, "dust_in:nolake") > 0) ts.push_back(t);
    return ts;
  }
};

// InitDustVars, computed by kELM, against the module variables ELM recorded.
TEST_P(DustValidation, InitDustVarsConstants) {
  const auto ts = DustSteps();
  ASSERT_FALSE(ts.empty()) << "no dust records in " << GetParam();
  const DustStep st{reader(), ts.front()};
  const auto e = RecordedConstants(st);
  const auto a = KELM::InitDustVars(e.dust_emis_scheme);
  double worst = 0.0;
  worst = std::max(worst, RelErr(a.tmp1, e.tmp1));
  worst = std::max(worst, RelErr(a.dns_aer, e.dns_aer));
  for (int n = 0; n < KELM::NDST; ++n) {
    worst = std::max(worst, RelErr(a.dmt_vwr[n], e.dmt_vwr[n]));
    worst = std::max(worst, RelErr(a.stk_crc[n], e.stk_crc[n]));
    for (int m = 0; m < KELM::DST_SRC_NBR; ++m)
      worst = std::max(worst, RelErr(a.ovr_src_snk_mss[m][n], e.ovr_src_snk_mss[m][n]));
  }
  std::printf("  InitDustVars: worst relerr %.3e (scheme %d)\n", worst, e.dust_emis_scheme);
  EXPECT_LT(worst, 1.0e-14);
}

// Every recorded step, with kELM's own constants.
TEST_P(DustValidation, SweepAllTimesteps) {
  const auto ts = DustSteps();
  ASSERT_FALSE(ts.empty());
  const auto k = KELM::InitDustVars(
      static_cast<int>(DustStep{reader(), ts.front()}.s("dust_in:dust_emis_scheme")));
  double we = 0.0, wl = 0.0, wv = 0.0;
  long emitting = 0, pe = 0, pv = 0;
  std::map<int, long> by_itype;
  for (int t : ts) {
    const auto r = ReplayStep(DustStep{reader(), t}, k);
    ASSERT_TRUE(r.first_bad.empty()) << "step " << t << ": " << r.first_bad;
    we = std::max(we, r.worst_emis);
    wl = std::max(wl, r.worst_lnd);
    wv = std::max(wv, r.worst_vlc);
    emitting += r.n_emitting;
    pe += r.n_patches_emis;
    pv += r.n_patches_vlc;
    for (const auto &kv : r.vlc_by_itype) by_itype[kv.first] += kv.second;
  }
  std::printf("  %zu steps (scheme %d): emission %ld patch-steps (%ld emitting) worst %.3e, "
              "lnd_frc_mbl worst %.3e; dry deposition %ld patch-steps worst %.3e\n",
              ts.size(), k.dust_emis_scheme, pe, emitting, we, wl, pv, wv);
  for (const auto &kv : by_itype)
    std::printf("    dry deposition on lun_itype %d: %ld patch-steps\n", kv.first, kv.second);
  EXPECT_GT(emitting, 0) << "no step emits: the threshold branch is not graded";
}

// Negative control: a wrong clay fraction must be caught on an emitting step.
TEST_P(DustValidation, NegativeControlClay) {
  const auto ts = DustSteps();
  const auto k = KELM::InitDustVars(
      static_cast<int>(DustStep{reader(), ts.front()}.s("dust_in:dust_emis_scheme")));
  for (int t : ts) {
    const DustStep st{reader(), t};
    if (ReplayStep(st, k).n_emitting == 0) continue;
    const auto r = ReplayStep(st, k, 1.0e-3);
    EXPECT_GT(r.worst_emis, RTOL) << "perturbed mss_frc_cly_vld went unnoticed at step " << t;
    return;
  }
  GTEST_SKIP() << "no emitting step";
}

std::vector<std::string> Params() {
  auto p = BinaryPaths();
  if (p.empty()) p.push_back("");
  return p;
}

std::string ParamName(const ::testing::TestParamInfo<std::string> &info) {
  std::string n = info.param.substr(info.param.find_last_of('/') + 1);
  for (char &ch : n)
    if (!std::isalnum(static_cast<unsigned char>(ch))) ch = '_';
  return n.empty() ? "none" : n;
}

INSTANTIATE_TEST_SUITE_P(Binaries, DustValidation, ::testing::ValuesIn(Params()), ParamName);

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  if (BinaryPaths().empty()) {
    std::cout << "test_dust_val: no reference binary (KELM_DUST_DIAG_BINARY_PATHS)\n";
    return 77;
  }
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
