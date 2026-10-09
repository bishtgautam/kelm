/// @file test_urbanalb_val.cpp
/// Data-driven validation of UrbanAlbedo against ELM (plan Stage 6.7, U3).
///
/// Reads ELM's `urbanalb_in:`/`urbanalb_out:` records from the urban twin's
/// diagnostics binary (ELMXX_URBAN_DIAG_BINARY_PATH, `brazil_urban100` or
/// `nhcell_urban`), feeds every input through the C API and compares every
/// output, absolutely, at EVERY recorded step: a fixed-step replay never
/// reaches the night branch, the dawn/dusk landunits, or snow.
///
/// Outputs are per unit incident flux, O(1), so the bound is absolute.
/// Coverage (sunlit / dark / snowy landunit-steps) is printed and asserted
/// non-empty where the binary can supply it.

#include "utils/DiagnosticReader.h"
#include "ELMxx.h"
#include "TestUtils.h"
#include "main/Topology.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifndef ELMXX_URBAN_DIAG_BINARY_PATH
#define ELMXX_URBAN_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;

namespace {

constexpr double ATOL = 1.0e-12;

std::unique_ptr<DiagnosticReader> g_reader;

const char *SURF_NAME[NUM_URBAN_SURF] = {"roof", "sunwall", "shadewall",
                                         "improad", "perroad"};
// ELM's base-albedo label per surface: one wall albedo serves both walls.
const char *ALB_NAME[NUM_URBAN_SURF] = {"alb_roof", "alb_wall", "alb_wall",
                                        "alb_improad", "alb_perroad"};

struct Worst {
  double err = 0.0;
  std::string where;
  void update(double e, const std::string &w) {
    if (e > err) { err = e; where = w; }
  }
};

} // namespace

class UrbanAlbedoValidation : public ::testing::Test {
protected:
  static void SetUpTestSuite() {
    const std::string path = ELMXX_URBAN_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    g_reader = std::make_unique<DiagnosticReader>(path);
  }
  static void TearDownTestSuite() { g_reader.reset(); }

  void SetUp() override {
    if (!g_reader) GTEST_SKIP() << "ELMXX_URBAN_DIAG_BINARY_PATH not set or missing";
  }
};

TEST_F(UrbanAlbedoValidation, EveryRecordedStep) {
  const auto &reader = *g_reader;

  int nSteps = 0, nSunlit = 0, nDark = 0, nSnowy = 0;
  Worst worst;

  for (int ts : reader.timesteps()) {
    auto in  = reader.get_inputs("urbanalb", ts);
    auto out = reader.get_outputs("urbanalb", ts);
    if (in.empty() || out.empty()) continue;

    const auto urb = UrbanTopology::discover(reader, ts, "urbanalb");
    const int nLU = urb.numLandunits;
    if (nLU == 0) continue;
    ++nSteps;

    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;
    ELMxxCreate(1, 1, nLU, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    auto lu1d = [&](const char *name) {
      const auto full = get_1d(in, name);
      std::vector<double> v(nLU);
      for (int l = 0; l < nLU; ++l) v[l] = full.at(urb.lunIdx[l]);
      return v;
    };
    auto lu2d = [&](const std::string &name) {
      int n1, n2;
      const auto full = get_2d(in, name, n1, n2);
      std::vector<double> v(nLU * n2);
      for (int l = 0; l < nLU; ++l)
        for (int b = 0; b < n2; ++b) v[l * n2 + b] = full.at(urb.lunIdx[l] * n2 + b);
      return to_layout_left(v, nLU, n2);
    };
    auto col1d = [&](const char *name, int surf) {
      const auto full = get_1d(in, name);
      const auto idx = urb.colForSurf(surf);
      std::vector<double> v(nLU);
      for (int l = 0; l < nLU; ++l) v[l] = full.at(idx[l]);
      return v;
    };

    const auto coszen = lu1d("coszen");
    ELMxxSetUrbanCoszen(elm, coszen.data(), nLU, &ierr);              ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanCanyonHWR(elm, lu1d("canyon_hwr").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanWtRoadPerv(elm, lu1d("wtroad_perv").data(), nLU, &ierr); ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanViewFactorSR(elm, lu1d("vf_sr").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanViewFactorWR(elm, lu1d("vf_wr").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanViewFactorSW(elm, lu1d("vf_sw").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanViewFactorRW(elm, lu1d("vf_rw").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanViewFactorWW(elm, lu1d("vf_ww").data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);

    const int sz[2] = {nLU, 2};
    for (int s = 0; s < NUM_URBAN_SURF; ++s) {
      ELMxxSetUrbanBaseAlbedo(elm, s, 0, lu2d(std::string(ALB_NAME[s]) + "_dir").data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
      ELMxxSetUrbanBaseAlbedo(elm, s, 1, lu2d(std::string(ALB_NAME[s]) + "_dif").data(), sz, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    const auto fsRoof = col1d("frac_sno", SURF_ROOF);
    const auto fsImp  = col1d("frac_sno", SURF_IMPROAD);
    const auto fsPer  = col1d("frac_sno", SURF_PERROAD);
    ELMxxSetUrbanFracSnoRoof(elm, fsRoof.data(), nLU, &ierr);    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanFracSnoImpRoad(elm, fsImp.data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ELMxxSetUrbanFracSnoPerRoad(elm, fsPer.data(), nLU, &ierr);  ASSERT_EQ(ierr, ELMXX_SUCCESS);
    for (int s : {SURF_ROOF, SURF_IMPROAD, SURF_PERROAD}) {
      ELMxxSetUrbanH2osno(elm, s, col1d("h2osno", s).data(), nLU, &ierr);
      ASSERT_EQ(ierr, ELMXX_SUCCESS);
    }

    for (int l = 0; l < nLU; ++l) {
      if (coszen[l] > 0.0) ++nSunlit; else ++nDark;
      if (fsRoof[l] > 0.0 || fsImp[l] > 0.0 || fsPer[l] > 0.0) ++nSnowy;
    }

    ELMxxComputeUrbanAlbedo(elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);

    // Compare: sabs per landunit; albgrd/albgri at the surface's column;
    // albd/albi at its patch.
    std::vector<double> got(nLU * 2);
    for (int s = 0; s < NUM_URBAN_SURF; ++s) {
      const auto colIdx   = urb.colForSurf(s);
      const auto patchIdx = urb.patchForSurf(s);
      for (int beam = 0; beam < 2; ++beam) {
        const char *bn = beam == 0 ? "dir" : "dif";
        int n1, n2;

        ELMxxGetUrbanSabs(elm, s, beam, got.data(), sz, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        const auto sabs = get_2d(out, std::string("sabs_") + SURF_NAME[s] + "_" + bn, n1, n2);
        ASSERT_FALSE(sabs.empty());
        for (int l = 0; l < nLU; ++l)
          for (int b = 0; b < 2; ++b) {
            const double e = std::fabs(got[l + b * nLU] - sabs[urb.lunIdx[l] * n2 + b]);
            worst.update(e, "ts " + std::to_string(ts) + " sabs_" + SURF_NAME[s] + "_" + bn +
                                " l" + std::to_string(l) + " b" + std::to_string(b));
            EXPECT_LT(e, ATOL) << "ts " << ts << " sabs_" << SURF_NAME[s] << "_" << bn
                               << " l" << l << " b" << b;
          }

        ELMxxGetUrbanGrndAlbedo(elm, s, beam, got.data(), sz, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        const auto albg = get_2d(out, beam == 0 ? "albgrd" : "albgri", n1, n2);
        for (int l = 0; l < nLU; ++l)
          for (int b = 0; b < 2; ++b) {
            const double e = std::fabs(got[l + b * nLU] - albg[colIdx[l] * n2 + b]);
            worst.update(e, "ts " + std::to_string(ts) + " albg " + SURF_NAME[s]);
            EXPECT_LT(e, ATOL) << "ts " << ts << " albg" << bn << " " << SURF_NAME[s] << " l" << l;
          }

        ELMxxGetUrbanSurfAlbedo(elm, s, beam, got.data(), sz, &ierr);
        ASSERT_EQ(ierr, ELMXX_SUCCESS);
        const auto albp = get_2d(out, beam == 0 ? "albd" : "albi", n1, n2);
        for (int l = 0; l < nLU; ++l)
          for (int b = 0; b < 2; ++b) {
            const double e = std::fabs(got[l + b * nLU] - albp[patchIdx[l] * n2 + b]);
            worst.update(e, "ts " + std::to_string(ts) + " alb " + SURF_NAME[s]);
            EXPECT_LT(e, ATOL) << "ts " << ts << " alb" << bn << " " << SURF_NAME[s] << " l" << l;
          }
      }
    }

    ELMxxDestroy(&elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    if (HasFailure()) break;  // one step's report is enough
  }

  std::printf("UrbanAlbedo replay: %d steps; landunit-steps sunlit %d, dark %d, "
              "snowy %d; worst |err| %.3e (%s)\n",
              nSteps, nSunlit, nDark, nSnowy, worst.err, worst.where.c_str());
  ASSERT_GT(nSteps, 0) << "binary has no urbanalb records";
  EXPECT_GT(nSunlit, 0);
  EXPECT_GT(nDark, 0);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  ELMxxKokkosInitialize();
  int result = RUN_ALL_TESTS();
  ELMxxKokkosFinalize();
  return result;
}
