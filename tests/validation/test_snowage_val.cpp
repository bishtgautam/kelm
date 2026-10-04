/// @file test_snowage_val.cpp
/// Validate the snow grain-aging port against ELM, layer by layer.
///
/// Replays ELM's own snowage_in records through SnowAgeGrain and compares the
/// updated snw_rds -- plus the four top-layer diagnostics -- against
/// snowage_out. Every input the kernel reads is seeded from the binary, so a
/// failure here is the kernel and not its inputs.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/SnowSnicarAgeData.h"
#include "biogeophys/SnowSnicarAgeImpl.h"
#include "utils/SnowSnicarTablesLoader.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifndef ELMXX_DIAG_BINARY_PATH
#define ELMXX_DIAG_BINARY_PATH ""
#endif
#ifndef ELMXX_SNICAR_AGING_PATH
#define ELMXX_SNICAR_AGING_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

/// Absolute tolerance in microns. Grain radius runs 54.5 to 1500, so 1e-9 um
/// is far below anything physically meaningful and still leaves room for the
/// pow() in the dry-growth term to differ in the last bits.
static constexpr double ATOL = 1.0e-9;

/// ELM timestep for these cases [s].
static constexpr double DTIME = 1800.0;

class SnowAgeValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline SnowAgeTables tables_;
  static inline bool ready_ = false;

  static void SetUpTestSuite() {
    const std::string path = ELMXX_DIAG_BINARY_PATH;
    const std::string tbl  = ELMXX_SNICAR_AGING_PATH;
    if (path.empty() || tbl.empty()) return;
    { std::ifstream c(path); if (!c) return; }
    { std::ifstream c(tbl);  if (!c) return; }
    reader_ = std::make_unique<DiagnosticReader>(path);
    LoadSnowAgeTables(tbl, tables_);
    ready_ = true;
  }

  /// Static device views must be released before Kokkos::finalize.
  static void TearDownTestSuite() {
    reader_.reset();
    tables_ = SnowAgeTables{};
    ready_ = false;
  }

  void SetUp() override {
    if (!ready_) GTEST_SKIP() << "diagnostic binary or aging fixture missing";
  }
};

TEST_F(SnowAgeValidation, SweepAllTimesteps) {
  const auto steps = reader_->timesteps();
  ASSERT_FALSE(steps.empty());

  double worst_rds = 0.0, worst_snot = 0.0, worst_dtdz = 0.0;
  double worst_rdstop = 0.0, worst_liqtop = 0.0;
  int worst_step = -1, worst_col = -1, worst_lyr = -1;
  double worst_act = 0.0, worst_exp = 0.0;
  long n_layers = 0, n_cols_snow = 0;

  for (int ts : steps) {
    // SnowAge_grain runs TWICE per timestep, from two call sites in
    // elm_driver: once for the LAKE snow filter and once for the non-lake
    // one. Taking only the first record replays the lake call, which on
    // 1x1_glc covers no columns at all, so every occurrence is replayed as
    // its own case.
    const int nocc = reader_->count(ts, "snowage_in:snl");
    if (nocc == 0) continue;
    if (reader_->count(ts, "snowage_out:snw_rds") != nocc) continue;

    for (int occ = 0; occ < nocc; ++occ) {

    const auto &flag  = reader_->get_nth(ts, "snowage_in:filt_flag", occ);
    const auto &snl   = reader_->get_nth(ts, "snowage_in:snl", occ);
    const auto &cap   = reader_->get_nth(ts, "snowage_in:do_capsnow", occ);
    const auto &fsno  = reader_->get_nth(ts, "snowage_in:frac_sno", occ);
    const auto &hsno  = reader_->get_nth(ts, "snowage_in:h2osno", occ);
    const auto &qsg   = reader_->get_nth(ts, "snowage_in:qflx_snow_grnd", occ);
    const auto &qcp   = reader_->get_nth(ts, "snowage_in:qflx_snwcp_ice", occ);
    const auto &dz    = reader_->get_nth(ts, "snowage_in:dz", occ);
    const auto &tsoi  = reader_->get_nth(ts, "snowage_in:t_soisno", occ);
    const auto &liq   = reader_->get_nth(ts, "snowage_in:h2osoi_liq", occ);
    const auto &ice   = reader_->get_nth(ts, "snowage_in:h2osoi_ice", occ);
    const auto &frz   = reader_->get_nth(ts, "snowage_in:qflx_snofrz_lyr", occ);
    const auto &rds0  = reader_->get_nth(ts, "snowage_in:snw_rds", occ);

    const auto &rds1  = reader_->get_nth(ts, "snowage_out:snw_rds", occ);
    const auto &snot  = reader_->get_nth(ts, "snowage_out:snot_top", occ);
    const auto &dtdz  = reader_->get_nth(ts, "snowage_out:dTdz_top", occ);
    const auto &rtop  = reader_->get_nth(ts, "snowage_out:snw_rds_top", occ);
    const auto &ltop  = reader_->get_nth(ts, "snowage_out:sno_liq_top", occ);

    const int ncol = static_cast<int>(snl.idata.size());
    if (ncol == 0) continue;

    SnowAgeData d(ncol, DTIME);

    auto h_flag = Kokkos::create_mirror_view(d.filt_flag);
    auto h_snl  = Kokkos::create_mirror_view(d.snl);
    auto h_cap  = Kokkos::create_mirror_view(d.do_capsnow);
    auto h_fs   = Kokkos::create_mirror_view(d.frac_sno);
    auto h_hs   = Kokkos::create_mirror_view(d.h2osno);
    auto h_qsg  = Kokkos::create_mirror_view(d.qflx_snow_grnd);
    auto h_qcp  = Kokkos::create_mirror_view(d.qflx_snwcp_ice);
    auto h_dz   = Kokkos::create_mirror_view(d.dz);
    auto h_ts   = Kokkos::create_mirror_view(d.t_soisno);
    auto h_liq  = Kokkos::create_mirror_view(d.h2osoi_liq);
    auto h_ice  = Kokkos::create_mirror_view(d.h2osoi_ice);
    auto h_frz  = Kokkos::create_mirror_view(d.qflx_snofrz_lyr);
    auto h_rds  = Kokkos::create_mirror_view(d.snw_rds);

    for (int c = 0; c < ncol; ++c) {
      h_flag(c) = flag.idata[c];
      h_snl(c) = snl.idata[c];
      h_cap(c) = cap.idata[c];
      h_fs(c)  = fsno.data1d[c];
      h_hs(c)  = hsno.data1d[c];
      h_qsg(c) = qsg.data1d[c];
      h_qcp(c) = qcp.data1d[c];
      for (int j = 0; j < NLEVSNO; ++j) {
        h_liq(c, j) = liq.data2d[c * liq.n2 + j];
        h_ice(c, j) = ice.data2d[c * ice.n2 + j];
        h_frz(c, j) = frz.data2d[c * frz.n2 + j];
        h_rds(c, j) = rds0.data2d[c * rds0.n2 + j];
      }
      for (int j = 0; j < NLEVSNO + 1; ++j) {
        h_ts(c, j) = tsoi.data2d[c * tsoi.n2 + j];
        h_dz(c, j) = dz.data2d[c * dz.n2 + j];
      }
    }

    Kokkos::deep_copy(d.filt_flag, h_flag);
    Kokkos::deep_copy(d.snl, h_snl);
    Kokkos::deep_copy(d.do_capsnow, h_cap);
    Kokkos::deep_copy(d.frac_sno, h_fs);
    Kokkos::deep_copy(d.h2osno, h_hs);
    Kokkos::deep_copy(d.qflx_snow_grnd, h_qsg);
    Kokkos::deep_copy(d.qflx_snwcp_ice, h_qcp);
    Kokkos::deep_copy(d.dz, h_dz);
    Kokkos::deep_copy(d.t_soisno, h_ts);
    Kokkos::deep_copy(d.h2osoi_liq, h_liq);
    Kokkos::deep_copy(d.h2osoi_ice, h_ice);
    Kokkos::deep_copy(d.qflx_snofrz_lyr, h_frz);
    Kokkos::deep_copy(d.snw_rds, h_rds);

    SnowAgeGrain(d, tables_);

    auto o_rds  = Kokkos::create_mirror_view(d.snw_rds);
    auto o_snot = Kokkos::create_mirror_view(d.snot_top);
    auto o_dtdz = Kokkos::create_mirror_view(d.dTdz_top);
    auto o_rtop = Kokkos::create_mirror_view(d.snw_rds_top);
    auto o_ltop = Kokkos::create_mirror_view(d.sno_liq_top);
    Kokkos::deep_copy(o_rds, d.snw_rds);
    Kokkos::deep_copy(o_snot, d.snot_top);
    Kokkos::deep_copy(o_dtdz, d.dTdz_top);
    Kokkos::deep_copy(o_rtop, d.snw_rds_top);
    Kokkos::deep_copy(o_ltop, d.sno_liq_top);

    for (int c = 0; c < ncol; ++c) {
      const int fl = flag.idata[c];
      const int s  = snl.idata[c];
      // Columns outside both filters are untouched by ELM and by the port;
      // comparing them would only assert that two stale arrays agree.
      if (fl == 0) continue;
      // nosnowc columns only get the top slot written, and only when they
      // carry snow mass.
      if (fl == 2 && !(hsno.data1d[c] > 0.0)) continue;
      // Compare only the slots ELM actually touched.
      const int lo = (fl == 1) ? (NLEVSNO + s) : (NLEVSNO - 1);
      if (fl == 1) ++n_cols_snow;

      for (int j = lo; j < NLEVSNO; ++j) {
        const double a = o_rds(c, j);
        const double e = rds1.data2d[c * rds1.n2 + j];
        const double diff = std::fabs(a - e);
        ++n_layers;
        if (diff > worst_rds) {
          worst_rds = diff; worst_step = ts; worst_col = c; worst_lyr = j;
          worst_act = a; worst_exp = e;
        }
      }

      if (fl == 1) {
        worst_snot   = std::max(worst_snot,   std::fabs(o_snot(c) - snot.data1d[c]));
        worst_dtdz   = std::max(worst_dtdz,   std::fabs(o_dtdz(c) - dtdz.data1d[c]));
        worst_rdstop = std::max(worst_rdstop, std::fabs(o_rtop(c) - rtop.data1d[c]));
        worst_liqtop = std::max(worst_liqtop, std::fabs(o_ltop(c) - ltop.data1d[c]));
      }
    }
    }
  }

  std::cout << "\n=== SnowAge_grain vs ELM ===\n"
            << "  layers compared: " << n_layers
            << "  (snow columns: " << n_cols_snow << ")\n"
            << "  snw_rds     worst " << worst_rds << " um\n"
            << "  snot_top    worst " << worst_snot << " K\n"
            << "  dTdz_top    worst " << worst_dtdz << " K/m\n"
            << "  snw_rds_top worst " << worst_rdstop << " um\n"
            << "  sno_liq_top worst " << worst_liqtop << "\n"
            << "  worst snw_rds at ts=" << worst_step << " col=" << worst_col
            << " lyr=" << worst_lyr
            << " actual=" << worst_act << " expected=" << worst_exp << "\n";

  // A binary with no layered snow makes every comparison above vacuous, so
  // this must not report a silent pass. But whether the case HAS snow is a
  // property of the reference, not of the port -- brazil is tropical and
  // never populates the snowc filter -- so that is a skip, not a failure.
  // The distinction is drawn from ELM's own recorded filter membership,
  // which is independent of anything the kernel did.
  if (n_cols_snow == 0) {
    GTEST_SKIP() << "reference contains no snowc columns; nothing to validate";
  }

  EXPECT_LT(worst_rds, ATOL)
      << "snw_rds error " << worst_rds << " um at ts=" << worst_step
      << " col=" << worst_col << " lyr=" << worst_lyr;
  EXPECT_LT(worst_snot, ATOL);
  EXPECT_LT(worst_dtdz, ATOL);
  EXPECT_LT(worst_rdstop, ATOL);
  EXPECT_LT(worst_liqtop, ATOL);
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
