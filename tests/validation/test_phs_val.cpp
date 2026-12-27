/// @file test_phs_val.cpp
/// Replay of ELM's plant hydraulics (use_hydrstress).
///
/// Feeds the recorded inputs of the first PhotosynthesisHydraulicStress call
/// of each step to kELM's port, and the recorded inputs of the root sink
/// (Compute_EffecRootFrac_And_VertTranSink_HydStress) to
/// RootWaterUpdateHydStress, and compares with what ELM returned.
///
/// Two kinds of recording. One uses ELM's parameter file, where kmax and ck
/// have one value and psi50 does not vary along the plant; the "synth" one
/// has different values in each segment, which is what shows that ELM's
/// segment indices are kept, and curves steep enough to stress the plants.

#include "utils/DiagnosticReader.h"
#include "biogeophys/PhotosynthesisHydraulicStressImpl.h"
#include "biogeophys/RootWaterUpdateData.h"
#include "biogeophys/RootWaterUpdateImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using namespace kelm;
using namespace KELM;

namespace {

std::vector<std::string> Paths() {
  std::vector<std::string> out;
  std::stringstream ss(KELM_PHS_DIAG_BINARY_PATHS);
  std::string p;
  while (std::getline(ss, p, '|'))
    if (!p.empty()) out.push_back(p);
  if (out.empty()) out.push_back("");
  return out;
}

bool Has(const DiagnosticReader &R, int ts, const std::string &label) {
  try { (void)R.get(ts, label); return true; } catch (const std::exception &) { return false; }
}

/// Largest difference seen for one output, relative to max(|ELM|, floor).
struct Worst {
  double rel = 0.0, ref = 0.0, got = 0.0;
  int ts = -1, p = -1;
  void Add(double g, double r, double floor, int t, int patch) {
    const double d = std::fabs(g - r) / std::max(std::fabs(r), floor);
    if (!(d <= rel)) { rel = d; ref = r; got = g; ts = t; p = patch; }
  }
};

class PhsValidation : public ::testing::TestWithParam<std::string> {};

TEST_P(PhsValidation, Solver) {
  const std::string path = GetParam();
  if (path.empty()) GTEST_SKIP() << "no plant hydraulics recording";
  ASSERT_TRUE(std::ifstream(path).good()) << path;
  DiagnosticReader R(path);
  std::map<std::string, Worst> worst;
  int n = 0, day = 0, c4 = 0, stressed = 0, closed = 0;

  for (int ts : R.timesteps()) {
    if (!Has(R, ts, "phs_out:btran")) continue;
    auto in1 = [&](const char *v) -> const std::vector<double> & { return R.get(ts, std::string("phs_in:") + v).data1d; };
    auto par = [&](const char *v) -> const std::vector<double> & { return R.get(ts, std::string("phs_par:") + v).data1d; };
    auto ref = [&](const char *v) -> const DiagRecord & { return R.get(ts, std::string("phs_out:") + v); };
    auto at2 = [](const DiagRecord &r, int i, int j) { return r.data2d[i * r.n2 + j]; };
    // The leaf arrays are (patch, canopy layer) in ELM, one layer.
    auto at = [](const DiagRecord &r, int i) { return r.ndims == 2 ? r.data2d[i * r.n2] : r.data1d[i]; };
    const auto &filterp = R.get(ts, "phs_in:filterp").idata;
    const auto &rootfr = R.get(ts, "phs_in:rootfr"), &smp = R.get(ts, "phs_in:smp"),
               &hk = R.get(ts, "phs_in:hk"), &hksat = R.get(ts, "phs_in:hksat"),
               &z = R.get(ts, "phs_in:z"), &dz = R.get(ts, "phs_in:dz"),
               &wp0 = R.get(ts, "phs_in:vegwp");
    const auto &kmax = R.get(ts, "phs_par:kmax"), &psi50 = R.get(ts, "phs_par:psi50"),
               &ck = R.get(ts, "phs_par:ck");

    for (int p = 0; p < static_cast<int>(filterp.size()); ++p) {
      if (filterp[p] == 0) continue;
      PhotoPftParams pft{par("c3psn")[p], par("leafcn")[p], par("flnr")[p], par("fnitr")[p],
                         par("slatop")[p], par("qe")[p], par("theta_cj")[p], par("bbbopt")[p],
                         par("mbbopt")[p]};
      PhotoUniform u{};
      u.fnr = par("fnr")[p]; u.act25 = par("act25")[p]; u.kcha = par("kcha")[p];
      u.koha = par("koha")[p]; u.cpha = par("cpha")[p]; u.vcmaxha = par("vcmaxha")[p];
      u.jmaxha = par("jmaxha")[p]; u.tpuha = par("tpuha")[p]; u.lmrha = par("lmrha")[p];
      u.vcmaxhd = par("vcmaxhd")[p]; u.jmaxhd = par("jmaxhd")[p]; u.tpuhd = par("tpuhd")[p];
      u.lmrhd = par("lmrhd")[p]; u.lmrse = par("lmrse")[p];
      EXPECT_EQ(par("root_radius")[p], PhsCon::ROOT_RADIUS);
      EXPECT_EQ(par("root_density")[p], PhsCon::ROOT_DENSITY);

      PhsPlant v;
      double vegwp[NVEGWCS];
      for (int i = 0; i < NVEGWCS; ++i) {
        v.par.kmax[i] = at2(kmax, p, i);
        v.par.psi50[i] = at2(psi50, p, i);
        v.par.ck[i] = at2(ck, p, i);
        vegwp[i] = at2(wp0, p, i);
      }
      v.laisun = in1("laisun")[p]; v.laisha = in1("laisha")[p];
      v.elai = in1("elai")[p]; v.esai = in1("esai")[p]; v.tsai = in1("tsai")[p];
      v.htop = in1("htop")[p]; v.fdry = in1("fdry")[p];
      v.forc_pbot = in1("forc_pbot")[p]; v.forc_rho = in1("forc_rho")[p];
      v.tgcm = in1("tgcm")[p]; v.qsatl = in1("qsatl")[p]; v.qaf = in1("qaf")[p];
      for (int j = 0; j < NLEVSOI; ++j) {
        v.smp[j] = at2(smp, p, j);
        v.z[j] = at2(z, p, j);
        v.k_soil_root[j] = SoilRootConductance(
            j, in1("tlai")[p], v.tsai, pft.slatop, par("froot_leaf")[p], par("krmax")[p],
            at2(rootfr, p, j), at2(dz, p, j), v.z[j], at2(hksat, p, j), at2(hk, p, j),
            v.smp[j], v.par.psi50[PhsCon::ROOT], v.par.ck[PhsCon::ROOT]);
        worst["k_soil_root"].Add(v.k_soil_root[j], at2(ref("k_soil_root"), p, j), 1e-16, ts, p);
      }
      PhsInput in{in1("t_veg")[p], in1("t10")[p], in1("rb")[p], in1("dayl_factor")[p],
                  in1("esat_tv")[p], in1("eair")[p], in1("oair")[p], in1("cair")[p],
                  at(R.get(ts, "phs_in:parsun_z"), p), at(R.get(ts, "phs_in:parsha_z"), p),
                  at(R.get(ts, "phs_in:laisun_z"), p), at(R.get(ts, "phs_in:laisha_z"), p),
                  in1("vcmaxcintsun")[p], in1("vcmaxcintsha")[p]};
      PhsOutput out{};
      PhotosynthesisHydraulicStressPatch(in, v, pft, u, vegwp, out);

      ++n;
      if (in.parsun_z > 0.0) ++day;
      if (pft.c3psn < 0.5) ++c4;
      if (at(ref("btran"), p) < 0.9) ++stressed;
      if (at(ref("btran"), p) == 0.0) ++closed;
      for (int i = 0; i < NVEGWCS; ++i)
        worst["vegwp"].Add(vegwp[i], at2(ref("vegwp"), p, i), 1.0, ts, p);
      auto cmp = [&](const char *name, double got, double floor) {
        worst[name].Add(got, at(ref(name), p), floor, ts, p);
      };
      cmp("bsun", out.bsun, 1e-2);
      cmp("bsha", out.bsha, 1e-2);
      cmp("btran", out.btran, 1e-2);
      cmp("qflx_tran_veg", out.qflx_tran_veg, 1e-9);
      cmp("rssun", out.sun.rs, 1.0);
      cmp("rssha", out.sha.rs, 1.0);
      cmp("psnsun", out.sun.psn, 1e-2);
      cmp("psnsha", out.sha.psn, 1e-2);
      cmp("lmrsun", out.sun.lmr, 1e-2);
      cmp("lmrsha", out.sha.lmr, 1e-2);
      cmp("cisun_z", out.sun.ci, 1.0);
      cmp("cisha_z", out.sha.ci, 1.0);
      cmp("an_sun", out.sun.an, 1e-2);
      cmp("an_sha", out.sha.an, 1e-2);
      if (in.parsun_z > 0.0) {  // ELM leaves gs_mol unset at night
        cmp("gs_mol_sun", out.sun.gs_mol, 1.0);
        cmp("gs_mol_sha", out.sha.gs_mol, 1.0);
      }
    }
  }
  std::cout << path << "\n  " << n << " patch-steps: " << day << " day, " << n - day
            << " night, " << c4 << " C4, " << stressed << " with btran < 0.9, "
            << closed << " with btran = 0\n";
  for (const auto &[name, w] : worst) {
    std::cout << "  " << name << ": worst " << w.rel << " at step " << w.ts << " patch "
              << w.p << " (ELM " << w.ref << ", kELM " << w.got << ")\n";
    EXPECT_LT(w.rel, 1.0e-9) << name;
  }
  ASSERT_GT(day, 0);
  ASSERT_GT(n - day, 0);
  ASSERT_GT(c4, 0);
}

TEST_P(PhsValidation, RootSink) {
  const std::string path = GetParam();
  if (path.empty()) GTEST_SKIP() << "no plant hydraulics recording";
  DiagnosticReader R(path);
  Worst wsink, wrootr;
  int n = 0, reverse = 0;
  auto fill = [](auto view, const std::vector<double> &a) {
    auto h = Kokkos::create_mirror_view(view);
    for (size_t i = 0; i < a.size(); ++i) h(i) = a[i];
    Kokkos::deep_copy(view, h);
  };
  auto filli = [](auto view, const std::vector<int32_t> &a, int shift) {
    auto h = Kokkos::create_mirror_view(view);
    for (size_t i = 0; i < a.size(); ++i) h(i) = a[i] - shift;
    Kokkos::deep_copy(view, h);
  };
  auto fill2 = [](auto view, const DiagRecord &r) {
    auto h = Kokkos::create_mirror_view(view);
    for (int i = 0; i < r.n1; ++i)
      for (int j = 0; j < r.n2; ++j) h(i, j) = r.data2d[i * r.n2 + j];
    Kokkos::deep_copy(view, h);
  };
  for (int ts : R.timesteps()) {
    if (!Has(R, ts, "phssink_in:vegwp") || !Has(R, ts, "phs_out:btran")) continue;
    const auto &mask = R.get(ts, "phssink_in:filterc").idata;
    const int nc = static_cast<int>(mask.size());
    const auto &wt = R.get(ts, "rootwu_in:patch_wtcol").data1d;
    const int np = static_cast<int>(wt.size());
    std::vector<int32_t> filter;
    for (int c = 0; c < nc; ++c)
      if (mask[c]) filter.push_back(c);
    RootWaterUpdateData d(nc, np, static_cast<int>(filter.size()));
    d.k_soil_root = decltype(d.k_soil_root)("k_soil_root", np, NLEVSOI);
    d.vegwp = decltype(d.vegwp)("vegwp", np, NVEGWCS);
    d.frac_veg_nosno = decltype(d.frac_veg_nosno)("frac_veg_nosno", np);
    d.smp = decltype(d.smp)("smp", nc, NLEVSOI);
    d.z = decltype(d.z)("z", nc, NLEVSOI);
    filli(d.filter_hydrologyc, filter, 0);
    filli(d.npfts, R.get(ts, "rootwu_in:npfts").idata, 0);
    filli(d.pfti, R.get(ts, "rootwu_in:pfti").idata, 1);
    filli(d.patch_active, R.get(ts, "phssink_in:patch_active").idata, 0);
    filli(d.frac_veg_nosno, R.get(ts, "phssink_in:frac_veg_nosno").idata, 0);
    fill(d.patch_wtcol, wt);
    fill2(d.k_soil_root, R.get(ts, "phssink_in:k_soil_root"));
    fill2(d.vegwp, R.get(ts, "phssink_in:vegwp"));
    fill2(d.smp, R.get(ts, "phssink_in:smp"));
    fill2(d.z, R.get(ts, "phssink_in:z"));
    RootWaterUpdateHydStress(d);
    auto sink = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d.qflx_rootsoi);
    auto rootr = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), d.rootr_col);
    const auto &rsink = R.get(ts, "rootwu_out:qflx_rootsoi"), &rrootr = R.get(ts, "rootwu_out:rootr_col");
    for (int c : filter)
      for (int j = 0; j < NLEVSOI; ++j) {
        ++n;
        const double r = rsink.data2d[c * rsink.n2 + j];
        if (r < 0.0) ++reverse;
        wsink.Add(sink(c, j), r, 1e-9, ts, c);
        wrootr.Add(rootr(c, j), rrootr.data2d[c * rrootr.n2 + j], 1e-3, ts, c);
      }
  }
  std::cout << "  root sink: " << n << " column layers, " << reverse
            << " gaining water; worst sink " << wsink.rel << ", rootr " << wrootr.rel << "\n";
  ASSERT_GT(n, 0);
  EXPECT_LT(wsink.rel, 1.0e-9);
  EXPECT_LT(wrootr.rel, 1.0e-9);
}

INSTANTIATE_TEST_SUITE_P(Recordings, PhsValidation, ::testing::ValuesIn(Paths()));

} // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  const int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
