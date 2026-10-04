/// @file test_snicar_val.cpp
/// Validate the SNICAR-AD port against ELM, band for band.
///
/// WHY THIS COMPARES AGAINST albsnd_pur AND NOT albsnd.
///
/// The port is clean-snow: it carries no black carbon, organic carbon or
/// dust. Comparing it against ELM's albsnd -- which does carry them -- would
/// force a tolerance of ~0.03 to absorb exactly the physics that was
/// deliberately left out, and a tolerance that loose cannot tell a correct
/// solver from a subtly wrong one. ELM already computes the zero-aerosol
/// answer for its radiative-forcing diagnostic (albsnd_pur / albsni_pur,
/// gated behind use_snicar_frc), driven by the same coszen, snw_rds, albsfc
/// and layer masses as the real call. That is an exact reference for what
/// this port is supposed to reproduce, so the tolerance can stay tight.
///
/// The reference binary is therefore NOT the ordinary one: it comes from a
/// run with use_snicar_frc = .true., and is pointed at by
/// ELMXX_SNICAR_DIAG_BINARY_PATH.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/SnowSnicarRTData.h"
#include "biogeophys/SnowSnicarRTImpl.h"
#include "utils/SnowSnicarTablesLoader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifndef ELMXX_SNICAR_DIAG_BINARY_PATH
#define ELMXX_SNICAR_DIAG_BINARY_PATH ""
#endif
#ifndef ELMXX_SNICAR_OPTICS_PATH
#define ELMXX_SNICAR_OPTICS_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

/// Absolute tolerance on albedo. This is a reflectance in [0,1] built from an
/// 8-point Gaussian quadrature and a layer-by-layer adding recursion, so a
/// relative tolerance against a value that can legitimately be ~1e-3 would be
/// the wrong instrument; absolute is what matters physically.
static constexpr double ATOL = 1.0e-9;

class SnicarValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline SnicarOptics optics_;
  static inline bool optics_ok_ = false;

  static void SetUpTestSuite() {
    const std::string path = ELMXX_SNICAR_DIAG_BINARY_PATH;
    const std::string opt_path = ELMXX_SNICAR_OPTICS_PATH;
    if (path.empty() || opt_path.empty()) return;
    { std::ifstream c(path);     if (!c) return; }
    { std::ifstream c(opt_path); if (!c) return; }

    reader_ = std::make_unique<DiagnosticReader>(path);
    LoadSnicarOptics(opt_path, optics_);
    optics_ok_ = true;
  }

  /// Release the device views explicitly. They are static, so without this
  /// they outlive Kokkos::finalize and Kokkos aborts on the late free.
  static void TearDownTestSuite() {
    reader_.reset();
    optics_ = SnicarOptics{};
    optics_ok_ = false;
  }

  void SetUp() override {
    if (!reader_ || !optics_ok_)
      GTEST_SKIP() << "SNICAR reference binary or optics fixture not available";
  }

  /// Seed one timestep's columns and run both incident-flux flavours.
  ///
  /// Returns false when the timestep carries no snicar records at all, which
  /// happens on steps where SurfaceAlbedo did not run.
  bool run_timestep(int ts, std::vector<double> &albd,
                    std::vector<double> &albi, int &ncol) {
    if (reader_->count(ts, "snicar_in:cosinc") == 0) return false;
    const auto &cosz = reader_->get(ts, "snicar_in:cosinc");
    if (cosz.data1d.empty()) return false;

    ncol = static_cast<int>(cosz.data1d.size());

    const auto &liq  = reader_->get(ts, "snicar_in:h2osno_liq");
    const auto &ice  = reader_->get(ts, "snicar_in:h2osno_ice");
    const auto &rds  = reader_->get(ts, "snicar_in:snw_rds");
    const auto &asfc = reader_->get(ts, "snicar_in:albsfc");
    const auto &snl  = reader_->get(ts, "snicar_in:snl");
    const auto &hsno = reader_->get(ts, "snicar_in:h2osno");

    albd.assign(ncol * NUMRAD, 0.0);
    albi.assign(ncol * NUMRAD, 0.0);

    for (int flg : {FLG_SLR_DIRECT, FLG_SLR_DIFFUSE}) {
      SnicarData d(ncol, flg, SNOW_SHAPE_HEXAGONAL_PLATE);

      auto h_snl  = Kokkos::create_mirror_view(d.snl);
      auto h_cos  = Kokkos::create_mirror_view(d.coszen);
      auto h_hsno = Kokkos::create_mirror_view(d.h2osno);
      auto h_liq  = Kokkos::create_mirror_view(d.h2osno_liq);
      auto h_ice  = Kokkos::create_mirror_view(d.h2osno_ice);
      auto h_rds  = Kokkos::create_mirror_view(d.snw_rds);
      auto h_asfc = Kokkos::create_mirror_view(d.albsfc);

      for (int c = 0; c < ncol; ++c) {
        h_snl(c)  = snl.idata.empty() ? 0 : snl.idata[c];
        h_cos(c)  = cosz.data1d[c];
        h_hsno(c) = hsno.data1d.empty() ? 0.0 : hsno.data1d[c];
        for (int j = 0; j < NLEVSNO; ++j) {
          h_liq(c, j) = liq.data2d[c * liq.n2 + j];
          h_ice(c, j) = ice.data2d[c * ice.n2 + j];
          h_rds(c, j) = rds.data2d[c * rds.n2 + j];
        }
        for (int b = 0; b < NUMRAD; ++b)
          h_asfc(c, b) = asfc.data2d[c * asfc.n2 + b];
      }
      Kokkos::deep_copy(d.snl, h_snl);
      Kokkos::deep_copy(d.coszen, h_cos);
      Kokkos::deep_copy(d.h2osno, h_hsno);
      Kokkos::deep_copy(d.h2osno_liq, h_liq);
      Kokkos::deep_copy(d.h2osno_ice, h_ice);
      Kokkos::deep_copy(d.snw_rds, h_rds);
      Kokkos::deep_copy(d.albsfc, h_asfc);

      SnicarAdRt(d, optics_);

      auto h_out = Kokkos::create_mirror_view(d.albout);
      Kokkos::deep_copy(h_out, d.albout);
      auto &dst = (flg == FLG_SLR_DIRECT) ? albd : albi;
      for (int c = 0; c < ncol; ++c)
        for (int b = 0; b < NUMRAD; ++b) dst[c * NUMRAD + b] = h_out(c, b);
    }
    return true;
  }
};

/// Sweep every recorded timestep.
///
/// Reports the worst error over the samples that actually exercise the solver
/// -- snow present and sun up -- separately from the trivial ones, because a
/// port that returned 0.0 everywhere would pass a whole-array comparison on a
/// binary where most samples are dark or bare.
TEST_F(SnicarValidation, SweepAllTimesteps) {
  const auto steps = reader_->timesteps();
  ASSERT_FALSE(steps.empty());

  double worst_d[NUMRAD] = {0.0, 0.0};
  double worst_i[NUMRAD] = {0.0, 0.0};
  int worst_step = -1, worst_col = -1, worst_band = -1;
  double worst_any = 0.0, worst_act = 0.0, worst_exp = 0.0;
  long n_active = 0, n_total = 0;

  std::vector<double> albd, albi;
  int ncol = 0;

  for (int ts : steps) {
    if (!run_timestep(ts, albd, albi, ncol)) continue;

    if (reader_->count(ts, "snicar_out:albsnd_pur") == 0 ||
        reader_->count(ts, "snicar_out:albsni_pur") == 0) continue;
    const auto &rd = reader_->get(ts, "snicar_out:albsnd_pur");
    const auto &ri = reader_->get(ts, "snicar_out:albsni_pur");
    if (rd.data2d.empty() || ri.data2d.empty()) continue;

    const auto &cosz = reader_->get(ts, "snicar_in:cosinc");
    const auto &hsno = reader_->get(ts, "snicar_in:h2osno");

    for (int c = 0; c < ncol; ++c) {
      const bool active = cosz.data1d[c] > 0.0 &&
                          (hsno.data1d.empty() ? true : hsno.data1d[c] > 0.0);
      ++n_total;
      if (active) ++n_active;
      for (int b = 0; b < NUMRAD; ++b) {
        const double ad = albd[c * NUMRAD + b], ed = rd.data2d[c * rd.n2 + b];
        const double ai = albi[c * NUMRAD + b], ei = ri.data2d[c * ri.n2 + b];
        const double dd = std::fabs(ad - ed), di = std::fabs(ai - ei);
        if (dd > worst_d[b]) worst_d[b] = dd;
        if (di > worst_i[b]) worst_i[b] = di;
        if (dd > worst_any) {
          worst_any = dd; worst_step = ts; worst_col = c; worst_band = b;
          worst_act = ad; worst_exp = ed;
        }
        if (di > worst_any) {
          worst_any = di; worst_step = ts; worst_col = c; worst_band = b;
          worst_act = ai; worst_exp = ei;
        }
      }
    }
  }

  std::cout << "\n=== SNICAR-AD vs ELM (clean snow) ===\n"
            << "  samples: " << n_total << " total, " << n_active
            << " with snow and sun\n"
            << "  direct  vis " << worst_d[0] << "   nir " << worst_d[1] << "\n"
            << "  diffuse vis " << worst_i[0] << "   nir " << worst_i[1] << "\n"
            << "  worst at ts=" << worst_step << " col=" << worst_col
            << " band=" << worst_band
            << " actual=" << worst_act << " expected=" << worst_exp << "\n";

  // Guard against the degenerate pass: if nothing had snow and sun, the
  // comparison above is vacuous and the test proves nothing.
  EXPECT_GT(n_active, 0) << "no sample exercised the solver";

  EXPECT_LT(worst_any, ATOL)
      << "worst albedo error " << worst_any << " at ts=" << worst_step
      << " col=" << worst_col << " band=" << worst_band;
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
