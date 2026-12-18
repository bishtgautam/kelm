/// @file test_photosyn_val.cpp
/// Data-driven validation for the Photosynthesis leaf model.
///
/// Replays ELM's own recorded inputs through PhotosynthesisPatch and compares
/// against ELM's own outputs. Nothing about kELM's state is involved: the
/// kernel is argument-only, so this grades the physics and nothing else.
///
/// The records come from PhotosynthesisMod.F90, instrumented for this. Note
/// that ELM calls Photosynthesis from INSIDE the CanopyFluxes Newton loop, so
/// only the first call of each phase in each timestep is captured -- see the
/// diag_last_ts_* gate there. Inputs and outputs in one record set therefore
/// belong to the same call, which is what makes the replay meaningful.
///
/// Both phases are graded. They exercise different regimes: the sunlit leaf
/// sees direct PAR and a low resistance, the shaded leaf sees diffuse PAR and
/// often sits at the Ball-Berry intercept.

#include "utils/DiagnosticReader.h"
#include "biogeophys/PhotosynthesisImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>
#include <string>
#include <vector>

#ifndef KELM_DIAG_BINARY_PATH
#define KELM_DIAG_BINARY_PATH ""
#endif
#ifndef KELM_BGC_DIAG_BINARY_PATHS
#define KELM_BGC_DIAG_BINARY_PATHS ""
#endif

using namespace kelm;
using namespace KELM;

/// Grade one phase across every timestep the binary holds. `use_cn` and
/// `q10_mr` select ELM's CN branch (a BGC recording).
void ValidatePhase(const DiagnosticReader &R, const std::string &pfx, bool use_cn = false, double q10_mr = 1.5) {
  auto d1 = [&](int ts, const std::string &label) -> const std::vector<double> & {
    return R.get(ts, label).data1d;
  };

  double worst_rs = 0.0, worst_psn = 0.0, worst_lmr = 0.0, worst_ci = 0.0;
  int worst_ts = -1, worst_p = -1;
  double worst_ref = 0.0, worst_got = 0.0;
  int compared = 0, day = 0, night = 0;
  double uniform_spread = 0.0;

  for (int ts : R.timesteps()) {
    std::vector<double> rs_ref;
    try {
      rs_ref = d1(ts, pfx + "_out:rs");
    } catch (const std::exception &) {
      continue;    // step without a captured call for this phase
    }
    const auto &fvn = R.get(ts, "canflx_in:frac_veg_nosno").idata;

    const auto &esat = d1(ts, pfx + "_in:esat_tv");
    const auto &eair = d1(ts, pfx + "_in:eair");
    const auto &oair = d1(ts, pfx + "_in:oair");
    const auto &cair = d1(ts, pfx + "_in:cair");
    const auto &rb   = d1(ts, pfx + "_in:rb");
    const auto &btr  = d1(ts, pfx + "_in:btran");
    const auto &dayl = d1(ts, pfx + "_in:dayl_factor");
    const auto &tveg = d1(ts, pfx + "_in:t_veg");
    const auto &t10  = d1(ts, pfx + "_in:t10");
    const auto &tgcm = d1(ts, pfx + "_in:tgcm");
    const auto &pbot = d1(ts, pfx + "_in:forc_pbot");
    const auto &parz = d1(ts, pfx + "_in:par_z");
    const auto &laiz = d1(ts, pfx + "_in:lai_z");
    const auto &tlai = d1(ts, pfx + "_in:tlai_z");
    const auto &vcint= d1(ts, pfx + "_in:vcmaxcint");

    const auto &psn_ref = d1(ts, pfx + "_out:psn");
    const auto &lmr_ref = d1(ts, pfx + "_out:lmr");
    const auto &ci_ref  = d1(ts, pfx + "_out:ci_z");

    // PFT parameters, captured per patch so no parameter file is needed.
    const auto &c3psn = d1(ts, pfx + "_par:c3psn");
    const auto &leafcn= d1(ts, pfx + "_par:leafcn");
    const auto &flnr  = d1(ts, pfx + "_par:flnr");
    const auto &fnitr = d1(ts, pfx + "_par:fnitr");
    const auto &slatop= d1(ts, pfx + "_par:slatop");
    const auto &qe    = d1(ts, pfx + "_par:qe");
    const auto &thcj  = d1(ts, pfx + "_par:theta_cj");
    const auto &bbbo  = d1(ts, pfx + "_par:bbbopt");
    const auto &mbbo  = d1(ts, pfx + "_par:mbbopt");

    // The fourteen that are claimed uniform across PFTs. Captured per patch
    // precisely so the claim can be checked instead of trusted; the spread
    // is asserted below.
    const char *uni[] = {"fnr","act25","kcha","koha","cpha","vcmaxha",
                         "jmaxha","tpuha","lmrha","vcmaxhd","jmaxhd",
                         "tpuhd","lmrhd","lmrse"};
    PhotoUniform u{};
    u.use_cn = use_cn;
    u.q10_mr = q10_mr;
    double *uslot[] = {&u.fnr,&u.act25,&u.kcha,&u.koha,&u.cpha,&u.vcmaxha,
                       &u.jmaxha,&u.tpuha,&u.lmrha,&u.vcmaxhd,&u.jmaxhd,
                       &u.tpuhd,&u.lmrhd,&u.lmrse};
    for (int k = 0; k < 14; ++k) {
      const auto &v = d1(ts, pfx + std::string("_par:") + uni[k]);
      double lo = v[0], hi = v[0];
      for (size_t i = 0; i < v.size(); ++i) {
        if (fvn[i] == 0) continue;      // unfiltered patches carry junk
        lo = std::min(lo, v[i]); hi = std::max(hi, v[i]);
      }
      uniform_spread = std::max(uniform_spread, std::fabs(hi - lo));
      *uslot[k] = v[0];
    }

    for (size_t p = 0; p < rs_ref.size(); ++p) {
      if (fvn[p] == 0) continue;   // ELM's filterp: vegetated patches only
      if (std::fabs(rs_ref[p]) >= 1.0e35) continue;  // spval: never written
      PhotoInput in;
      in.t_veg = tveg[p];  in.t10 = t10[p];  in.tgcm = tgcm[p];
      in.forc_pbot = pbot[p];  in.btran = btr[p];  in.rb = rb[p];
      in.dayl_factor = dayl[p];  in.esat_tv = esat[p];  in.eair = eair[p];
      in.oair = oair[p];  in.cair = cair[p];  in.par_z = parz[p];
      in.tlai_z = tlai[p];  in.lai_z = laiz[p];  in.vcmaxcint = vcint[p];

      PhotoPftParams pft;
      pft.c3psn = c3psn[p];  pft.leafcn = leafcn[p];  pft.flnr = flnr[p];
      pft.fnitr = fnitr[p];  pft.slatop = slatop[p];  pft.qe = qe[p];
      pft.theta_cj = thcj[p];  pft.bbbopt = bbbo[p];  pft.mbbopt = mbbo[p];

      PhotoOutput out{};
      PhotosynthesisPatch(in, pft, u, out);

      (parz[p] > 0.0) ? ++day : ++night;
      ++compared;

      const double drs = std::fabs(out.rs - rs_ref[p]);
      if (drs > worst_rs) {
        worst_rs = drs; worst_ts = ts; worst_p = static_cast<int>(p);
        worst_ref = rs_ref[p]; worst_got = out.rs;
      }
      worst_psn = std::max(worst_psn, std::fabs(out.psn - psn_ref[p]));
      worst_lmr = std::max(worst_lmr, std::fabs(out.lmr - lmr_ref[p]));
      worst_ci  = std::max(worst_ci,  std::fabs(out.ci  - ci_ref[p]));
    }
  }

  std::cout << "  " << pfx << ": " << compared << " patch-steps ("
            << day << " day, " << night << " night)\n"
            << "    worst |d rs|  " << worst_rs << " s/m   at step "
            << worst_ts << " patch " << worst_p
            << " (ELM " << worst_ref << ", kELM " << worst_got << ")\n"
            << "    worst |d psn| " << worst_psn << " umol/m2/s\n"
            << "    worst |d lmr| " << worst_lmr << " umol/m2/s\n"
            << "    worst |d ci|  " << worst_ci << " Pa\n"
            << "    spread of the 'uniform' PFT parameters: "
            << uniform_spread << "\n";

  ASSERT_GT(compared, 0) << "no patch-steps were compared";
  ASSERT_GT(day, 0) << "no DAYTIME patch-steps -- the solve was never exercised";
  // The fourteen must actually be uniform, or the scalar treatment planned
  // for the Fortran side is wrong.
  EXPECT_EQ(uniform_spread, 0.0) << "a 'uniform' PFT parameter varies";

  // rs spans 0 to 2e4 s/m, so an ABSOLUTE criterion in s/m is the one that
  // means the same thing across the range -- the same lesson as errsoi and
  // the soil temperature profile.
  //
  // These bounds sit just above the measured worst (1.5e-11 s/m on rs) and
  // are regression bounds, not physics ones. They were 1.2e-6 until the gas
  // constant was derived from AVOGAD*BOLTZ instead of transcribed; that is
  // what a 9.4e-7 error in a constant looks like from the outside, and it
  // would have been dismissed as solver convergence noise at a looser
  // tolerance.
  EXPECT_LT(worst_rs, 1.0e-9) << "stomatal resistance";
  EXPECT_LT(worst_psn, 1.0e-12) << "gross photosynthesis";
  EXPECT_LT(worst_lmr, 1.0e-12) << "leaf maintenance respiration";
  EXPECT_LT(worst_ci, 1.0e-12) << "intracellular CO2";
}

class PhotosynValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;

  static void SetUpTestSuite() {
    std::string path = KELM_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();
    reader_ = std::make_unique<DiagnosticReader>(path);
    // A binary produced before PhotosynthesisMod was instrumented has none of
    // these records; skip rather than fail, but say so loudly.
    //
    // Do NOT probe a fixed timestep: CanopyFluxes does not call Photosynthesis
    // until step 3 here, so probing step 1 reports "absent" for a binary that
    // is in fact fully instrumented.
    bool found = false;
    for (int ts : reader_->timesteps()) {
      try { (void)reader_->get(ts, "photosun_out:rs"); found = true; break; }
      catch (const std::exception &) { continue; }
    }
    if (!found) {
      std::cout << "  photosun records absent -- this binary predates the "
                   "Photosynthesis instrumentation; NOTHING WAS GRADED\n";
      reader_.reset();
    }
  }

  static void TearDownTestSuite() { reader_.reset(); }

  static const std::vector<double> &d1(int ts, const std::string &label) {
    return reader_->get(ts, label).data1d;
  }

};

TEST_F(PhotosynValidation, SunlitAllTimesteps) {
  ASSERT_NE(reader_, nullptr);
  ValidatePhase(*reader_, "photosun");
}
TEST_F(PhotosynValidation, ShadedAllTimesteps) {
  ASSERT_NE(reader_, nullptr);
  ValidatePhase(*reader_, "photosha");
}

/// B5: the CN branch (use_cn, nu_com 'RD'), on each BGC recording that holds
/// the Photosynthesis records: vcmax25top without fnitr and lmr25top from
/// leaf N, with Q10_mr as recorded in bgc_init.
class PhotosynBgcValidation : public ::testing::TestWithParam<std::string> {};

TEST_P(PhotosynBgcValidation, CNBranchBothPhases) {
  const std::string path = GetParam();
  if (path.empty() || !std::ifstream(path).good()) GTEST_SKIP() << "no BGC recording";
  DiagnosticReader R(path);
  bool found = false;
  double q10_mr = 0.0;
  for (int ts : R.timesteps()) {
    try { (void)R.get(ts, "photosun_out:rs"); found = true; } catch (const std::exception &) {}
    try { q10_mr = R.get(ts, "bgc_init:share%Q10_mr").scalar; } catch (const std::exception &) {}
    if (found && q10_mr > 0.0) break;
  }
  if (!found || q10_mr <= 0.0) GTEST_SKIP() << "no photosun records or bgc_init:share%Q10_mr in " << path;
  std::cout << path << " (Q10_mr " << q10_mr << ")\n";
  ValidatePhase(R, "photosun", true, q10_mr);
  ValidatePhase(R, "photosha", true, q10_mr);
}

std::vector<std::string> BgcPaths() {
  std::vector<std::string> out;
  std::stringstream ss(KELM_BGC_DIAG_BINARY_PATHS);
  std::string p;
  while (std::getline(ss, p, '|'))
    if (!p.empty()) out.push_back(p);
  if (out.empty()) out.push_back("");
  return out;
}

INSTANTIATE_TEST_SUITE_P(Recordings, PhotosynBgcValidation, ::testing::ValuesIn(BgcPaths()));

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
