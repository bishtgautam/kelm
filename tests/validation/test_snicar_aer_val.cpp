/// @file test_snicar_aer_val.cpp
/// Validate SNICAR-AD WITH aerosol against ELM's real albedo call.
///
/// WHY THIS EXISTS ALONGSIDE test_snicar_val.
///
/// test_snicar_val grades the clean-snow answer (albsnd_pur), which needs a
/// use_snicar_frc run and cannot see anything aerosol-specific. The coupled
/// model never runs clean: SurfaceAlbedo feeds SNICAR the pack's black carbon
/// and dust. Two defects lived in exactly that path, invisible to the clean
/// test (G35, 2026-10-04): organic carbon was shown to the radiation (ELM's
/// DO_SNO_OC = .false. keeps it out), and aerosol was applied in the two
/// deepest NIR bands (ELM zeroes it there). Together they moved snow albedo by
/// up to 9e-4 on identical inputs.
///
/// This replays every SNICAR call in an ordinary diagnostic binary. The
/// aerosol comes from snowlayer_out:mss_* at the same timestep -- the pack
/// after hydrology, which is what AerosolMasses turns into the concentrations
/// SurfaceAlbedo passes -- with ALL EIGHT species seeded, OC included, so the
/// DO_SNO_OC rule is exercised inside SnicarAdRt rather than assumed.
///
/// Reference: KELM_SNICAR_AER_DIAG_BINARY_PATH, by default
/// tests/data/snicar_aer_ref.bin -- 1x1_glc's 04-01 probe (first April ponds)
/// cut to these records and the vegetated column. Any ordinary ELM binary with
/// snow, sun and aerosol works. Aerosol Mie tables:
/// tests/data/snicar_optics_aerosol_5bnd.bin. Exits 77 (CTest: Skipped) if a
/// reference file is missing, so absent data is never reported as Passed.
///
/// FINETOP. A second reference, KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH
/// (tests/data/snicar_aer_finetop_ref.bin: region05 natural cell 37, 5.24 deg
/// slope, use_finetop_rad on, ts 490-530), is replayed with fineTOP on. ELM
/// scales the snow mass by cos(slope) and its aerosol path L_snw*mss_cnc
/// follows; kELM once scaled the snow but not the aerosol mass, a 6.6e-7 albedo
/// bias that left kELM's snow shallower (2026-11-26).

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

#ifndef KELM_SNICAR_AER_DIAG_BINARY_PATH
#define KELM_SNICAR_AER_DIAG_BINARY_PATH ""
#endif
#ifndef KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH
#define KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH ""
#endif
#ifndef KELM_SNICAR_OPTICS_PATH
#define KELM_SNICAR_OPTICS_PATH ""
#endif
#ifndef KELM_SNICAR_AEROSOL_OPTICS_PATH
#define KELM_SNICAR_AEROSOL_OPTICS_PATH ""
#endif

using namespace kelm;
using namespace KELM;

/// Measured 1.7e-14 (albedo) and 2.1e-14 (absorbed flux) on the 04-01 probe;
/// the G35 defects were 1e-4..9e-4, so this cannot miss either.
static constexpr double ATOL = 1.0e-12;

class SnicarAerosolValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline std::unique_ptr<DiagnosticReader> finetop_reader_;
  /// The binary run() and the helpers read; swapped per test.
  static inline DiagnosticReader *cur_ = nullptr;
  static inline SnicarOptics optics_;
  static inline bool ok_ = false;

  static void SetUpTestSuite() {
    const std::string path = KELM_SNICAR_AER_DIAG_BINARY_PATH;
    const std::string snw = KELM_SNICAR_OPTICS_PATH;
    const std::string aer = KELM_SNICAR_AEROSOL_OPTICS_PATH;
    if (path.empty() || snw.empty() || aer.empty()) return;
    for (const auto &p : {path, snw, aer}) {
      std::ifstream c(p);
      if (!c) return;
    }
    reader_ = std::make_unique<DiagnosticReader>(path);
    const std::string ft = KELM_SNICAR_AER_FINETOP_DIAG_BINARY_PATH;
    if (!ft.empty() && std::ifstream(ft))
      finetop_reader_ = std::make_unique<DiagnosticReader>(ft);
    LoadSnicarOptics(snw, optics_);
    LoadSnicarAerosolOptics(aer, optics_);
    ok_ = true;
  }

  static void TearDownTestSuite() {
    reader_.reset();
    finetop_reader_.reset();
    cur_ = nullptr;
    optics_ = SnicarOptics{};
    ok_ = false;
  }

  void SetUp() override {
    if (!ok_)
      GTEST_SKIP() << "SNICAR aerosol reference binary or optics fixtures not available";
  }

  static bool has(int ts, const char *label) {
    return cur_->count(ts, label) > 0 && !cur_->get(ts, label).data2d.empty();
  }

  /// The step's capping flag and column capped ice (after hydrology).
  bool capped(int ts, int c) const {
    if (!has1(ts, "canhydro_in:do_capsnow")) return false;
    return cur_->get(ts, "canhydro_in:do_capsnow").idata[c] != 0;
  }
  double snwcp_ice(int ts, int c) const {
    if (!has1(ts, "snowage_in:qflx_snwcp_ice")) return 0.0;
    return cur_->get(ts, "snowage_in:qflx_snwcp_ice").data1d[c];
  }
  bool has1(int ts, const char *label) const {
    return cur_->count(ts, label) > 0;
  }

  /// One incident-flux flavour at one timestep; fills albedo (ncol, NUMRAD)
  /// and absorbed flux (ncol, NLEVSNO+1, NUMRAD), both ELM-ordered.
  void run(int ts, int flg, int ncol, bool finetop, std::vector<double> &alb,
           std::vector<double> &flx) {
    static const char *species[NAER_SNW] = {
        "snowlayer_out:mss_bcphi", "snowlayer_out:mss_bcpho",
        "snowlayer_out:mss_ocphi", "snowlayer_out:mss_ocpho",
        "snowlayer_out:mss_dst1",  "snowlayer_out:mss_dst2",
        "snowlayer_out:mss_dst3",  "snowlayer_out:mss_dst4"};
    const auto &cosz = cur_->get(ts, "snicar_in:cosinc");
    const auto &liq  = cur_->get(ts, "snicar_in:h2osno_liq");
    const auto &ice  = cur_->get(ts, "snicar_in:h2osno_ice");
    const auto &rds  = cur_->get(ts, "snicar_in:snw_rds");
    const auto &asfc = cur_->get(ts, "snicar_in:albsfc");
    const auto &snl  = cur_->get(ts, "snicar_in:snl");
    const auto &hsno = cur_->get(ts, "snicar_in:h2osno");

    SnicarData d(ncol, flg, SNOW_SHAPE_HEXAGONAL_PLATE);
    auto h_snl  = Kokkos::create_mirror_view(d.snl);
    auto h_cos  = Kokkos::create_mirror_view(d.coszen);
    auto h_hsno = Kokkos::create_mirror_view(d.h2osno);
    auto h_liq  = Kokkos::create_mirror_view(d.h2osno_liq);
    auto h_ice  = Kokkos::create_mirror_view(d.h2osno_ice);
    auto h_rds  = Kokkos::create_mirror_view(d.snw_rds);
    auto h_asfc = Kokkos::create_mirror_view(d.albsfc);
    auto h_aer  = Kokkos::create_mirror_view(d.mss_aer);
    for (int c = 0; c < ncol; ++c) {
      h_snl(c)  = snl.idata.empty() ? 0 : snl.idata[c];
      h_cos(c)  = cosz.data1d[c];
      h_hsno(c) = hsno.data1d.empty() ? 0.0 : hsno.data1d[c];
      for (int j = 0; j < NLEVSNO; ++j) {
        h_liq(c, j) = liq.data2d[c * liq.n2 + j];
        h_ice(c, j) = ice.data2d[c * ice.n2 + j];
        h_rds(c, j) = rds.data2d[c * rds.n2 + j];
        for (int a = 0; a < NAER_SNW; ++a) {
          const auto &m = cur_->get(ts, species[a]);
          h_aer(c, j, a) = m.data2d[c * m.n2 + j];
        }
      }
      for (int b = 0; b < NUMRAD; ++b) h_asfc(c, b) = asfc.data2d[c * asfc.n2 + b];
      // snowlayer_out is recorded before AerosolMasses, which on a capped
      // column scales the top layer's aerosol by snowmass/(snowmass +
      // qflx_snwcp_ice*dtime) before SNICAR sees it (a glacier cold-starts
      // at h2osno_max, so it is capped for months). Apply the same here.
      if (capped(ts, c) && h_snl(c) < 0) {
        const int jt = NLEVSNO + h_snl(c);   // ELM layer snl+1, ELM-ordered slot
        const double mass = h_ice(c, jt) + h_liq(c, jt);
        const double scl = mass / (mass + snwcp_ice(ts, c) * 1800.0);
        for (int a = 0; a < NAER_SNW; ++a) h_aer(c, jt, a) *= scl;
      }
    }
    Kokkos::deep_copy(d.snl, h_snl);
    Kokkos::deep_copy(d.coszen, h_cos);
    Kokkos::deep_copy(d.h2osno, h_hsno);
    Kokkos::deep_copy(d.h2osno_liq, h_liq);
    Kokkos::deep_copy(d.h2osno_ice, h_ice);
    Kokkos::deep_copy(d.snw_rds, h_rds);
    Kokkos::deep_copy(d.albsfc, h_asfc);
    Kokkos::deep_copy(d.mss_aer, h_aer);
    if (finetop) {
      // ELM: cos(grc_pp%slope_deg * deg2rad), the slope the soilflx records show.
      const auto &sl = cur_->get(ts, "soilflx_in:slope_deg");
      d.use_finetop = true;
      d.cos_slope = decltype(d.cos_slope)("cos_slope", ncol);
      auto h_cs = Kokkos::create_mirror_view(d.cos_slope);
      for (int c = 0; c < ncol; ++c)
        h_cs(c) = std::cos(sl.data1d[c] * (M_PI / 180.0));
      Kokkos::deep_copy(d.cos_slope, h_cs);
    }

    SnicarAdRt(d, optics_);

    auto h_out = Kokkos::create_mirror_view(d.albout);
    auto h_flx = Kokkos::create_mirror_view(d.flx_abs);
    Kokkos::deep_copy(h_out, d.albout);
    Kokkos::deep_copy(h_flx, d.flx_abs);
    alb.assign(ncol * NUMRAD, 0.0);
    flx.assign(ncol * (NLEVSNO + 1) * NUMRAD, 0.0);
    for (int c = 0; c < ncol; ++c)
      for (int b = 0; b < NUMRAD; ++b) {
        alb[c * NUMRAD + b] = h_out(c, b);
        for (int j = 0; j <= NLEVSNO; ++j)
          flx[(c * (NLEVSNO + 1) + j) * NUMRAD + b] = h_flx(c, j, b);
      }
  }

  void sweep(bool finetop);
};

TEST_F(SnicarAerosolValidation, SweepAllTimesteps) {
  cur_ = reader_.get();
  sweep(false);
}

/// fineTOP on: the aerosol path must carry cos(slope) like the snow mass.
TEST_F(SnicarAerosolValidation, SweepFinetop) {
  if (!finetop_reader_) GTEST_SKIP() << "fineTOP reference binary not available";
  cur_ = finetop_reader_.get();
  sweep(true);
}

/// Sweep every recorded SNICAR call in cur_. Only samples with snow and sun
/// count as exercising the solver, and the test fails if there are none or if
/// none carries aerosol -- a dark, bare or aerosol-free binary proves nothing.
void SnicarAerosolValidation::sweep(bool finetop) {
  double worst_alb = 0.0, worst_flx = 0.0;
  int worst_ts = -1, worst_c = -1;
  long n_active = 0, n_aer = 0;
  std::vector<double> alb, flx;

  for (int ts : cur_->timesteps()) {
    if (!has(ts, "snicar_in:h2osno_ice") || !has(ts, "snicar_out:albsnd") ||
        !has(ts, "snowlayer_out:mss_dst1"))
      continue;
    const auto &cosz = cur_->get(ts, "snicar_in:cosinc");
    const auto &hsno = cur_->get(ts, "snicar_in:h2osno");
    const auto &dst1 = cur_->get(ts, "snowlayer_out:mss_dst1");
    const int ncol = static_cast<int>(cosz.data1d.size());

    for (int flg : {FLG_SLR_DIRECT, FLG_SLR_DIFFUSE}) {
      run(ts, flg, ncol, finetop, alb, flx);
      const bool dir = (flg == FLG_SLR_DIRECT);
      const auto &ra = cur_->get(ts, dir ? "snicar_out:albsnd" : "snicar_out:albsni");
      const auto &rv = cur_->get(ts, dir ? "snicar_out:flx_absd_vis" : "snicar_out:flx_absi_vis");
      const auto &rn = cur_->get(ts, dir ? "snicar_out:flx_absd_nir" : "snicar_out:flx_absi_nir");
      for (int c = 0; c < ncol; ++c) {
        if (!(cosz.data1d[c] > 0.0 && hsno.data1d[c] > 0.0)) continue;
        if (dir) {
          ++n_active;
          for (int j = 0; j < NLEVSNO; ++j)
            if (dst1.data2d[c * dst1.n2 + j] > 0.0) { ++n_aer; break; }
        }
        for (int b = 0; b < NUMRAD; ++b) {
          const double e = std::fabs(alb[c * NUMRAD + b] - ra.data2d[c * ra.n2 + b]);
          if (e > worst_alb) { worst_alb = e; worst_ts = ts; worst_c = c; }
          const auto &rf = (b == 0) ? rv : rn;
          for (int j = 0; j <= NLEVSNO; ++j)
            worst_flx = std::max(worst_flx,
                std::fabs(flx[(c * (NLEVSNO + 1) + j) * NUMRAD + b] - rf.data2d[c * rf.n2 + j]));
        }
      }
    }
  }

  std::cout << "\n=== SNICAR-AD with aerosol vs ELM"
            << (finetop ? " (fineTOP)" : "") << " ===\n"
            << "  sunlit snow samples: " << n_active << " (" << n_aer
            << " carrying dust)\n"
            << "  worst |albedo| " << worst_alb << " at ts=" << worst_ts
            << " col=" << worst_c << "\n"
            << "  worst |flx_abs| " << worst_flx << "\n";

  EXPECT_GT(n_active, 0) << "no sample exercised the solver";
  EXPECT_GT(n_aer, 0) << "no sample carried aerosol -- wrong reference binary";
  EXPECT_LT(worst_alb, ATOL) << "with-aerosol snow albedo";
  EXPECT_LT(worst_flx, ATOL) << "with-aerosol absorbed flux";
}

int main(int argc, char **argv) {
  for (const char *p : {KELM_SNICAR_AER_DIAG_BINARY_PATH, KELM_SNICAR_OPTICS_PATH,
                        KELM_SNICAR_AEROSOL_OPTICS_PATH}) {
    std::ifstream c(p);
    if (std::string(p).empty() || !c) {
      std::cout << "SKIP: reference not found: '" << p << "'\n";
      return 77;   // SKIP_RETURN_CODE
    }
  }
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
