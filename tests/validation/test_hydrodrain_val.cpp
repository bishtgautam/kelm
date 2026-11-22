/// @file test_hydrodrain_val.cpp
/// Data-driven validation test for the HydrologyDrainage kernel.
///
/// Reads the 2x1_brazil elm_diagnostics.bin binary, loads column-level
/// inputs from hydrodrain_in:*, runs HydrologyDrainage(), and compares
/// all outputs against hydrodrain_out:* reference values.
///
/// This is the first kernel with three-level indexing:
///   column → topounit → gridcell
///
/// Boolean metadata (lun_urbpoi, col_is_soil, col_is_crop, col_active)
/// are stored in the binary as int32 0/1 (via diag_snapshot_logical_1d).
///
/// Diagnostic labels:
///   hydrodrain_in  — column + topounit + gridcell inputs, filter
///   hydrodrain_out — column outputs (1D + 2D h2osoi_vol)

#include <iostream>
#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/HydrologyDrainageData.h"
#include "biogeophys/HydrologyDrainageImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#ifndef KELM_DIAG_BINARY_PATH
#define KELM_DIAG_BINARY_PATH ""
#endif

using namespace kelm;
using namespace KELM;

// Relative tolerance for floating-point comparison.
static constexpr double RTOL = 1.0e-7;

// ── Kokkos view helpers ──────────────────────────────────────────────

template <typename ViewType>
static void set_1d_bulk(ViewType view, const std::vector<double> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()); ++i) h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

template <typename ViewType>
static void set_1d_int_bulk(ViewType view, const std::vector<int32_t> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()); ++i) h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

// Set 2D view from a DiagRecord's row-major data2d (n1 rows × n2 cols)
template <typename ViewType>
static void set_2d_bulk(ViewType view, const DiagRecord &rec) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < rec.n1; ++i)
    for (int j = 0; j < rec.n2; ++j)
      h(i, j) = rec.data2d[i * rec.n2 + j];
  Kokkos::deep_copy(view, h);
}

// ── Test fixture ─────────────────────────────────────────────────────

class HydroDrainValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;

  static void SetUpTestSuite() {
    std::string path = KELM_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();
    reader_ = std::make_unique<DiagnosticReader>(path);
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Diagnostic binary not available";
    }
  }

  /// Compare two values with relative tolerance.
  /// For near-zero values (|expected| < atol_floor), use absolute tolerance.
  void expect_near(double actual, double expected, const std::string &name,
                   double rtol = RTOL, double atol_floor = 1.0e-10) {
    if (std::fabs(expected) >= 1.0e+35) return; // skip SPVAL sentinel
    if (expected == 0.0 && actual == 0.0) return;
    if (std::fabs(expected) < atol_floor && std::fabs(actual) < atol_floor) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  /// Helper: get a 1D double record, or return empty vector.
  static std::vector<double> get_1d_vec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    if (it == m.end()) return {};
    return it->second->data1d;
  }

  /// Helper: get an int record (also used for logicals stored as int32).
  static std::vector<int32_t> get_int_vec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    if (it == m.end()) return {};
    return it->second->idata;
  }

  /// Helper: get a DiagRecord pointer.
  static const DiagRecord *get_rec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    return (it != m.end()) ? it->second : nullptr;
  }

  // ── Main validation ──

  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("hydrodrain", ts);
    auto outputs = reader_->get_outputs("hydrodrain", ts);

    // ── Discover dimensions from inputs ──
    // Column count: from ctype (int array, size = nc)
    auto ctype_vec = get_int_vec(inputs, "ctype");
    ASSERT_FALSE(ctype_vec.empty()) << "hydrodrain_in:ctype not found at ts=" << ts;
    const int nc = static_cast<int>(ctype_vec.size());

    // Topounit count: from forc_rain (1D double, size = nt)
    auto forc_rain_vec = get_1d_vec(inputs, "forc_rain");
    ASSERT_FALSE(forc_rain_vec.empty()) << "hydrodrain_in:forc_rain not found";
    const int nt = static_cast<int>(forc_rain_vec.size());

    // Gridcell count: from qflx_floodg (1D double, size = ng)
    auto floodg_vec = get_1d_vec(inputs, "qflx_floodg");
    ASSERT_FALSE(floodg_vec.empty()) << "hydrodrain_in:qflx_floodg not found";
    const int ng = static_cast<int>(floodg_vec.size());

    // Filter
    auto filter_vec = get_int_vec(inputs, "filter_nolakec");
    ASSERT_FALSE(filter_vec.empty()) << "hydrodrain_in:filter_nolakec missing";
    const int nfc = static_cast<int>(filter_vec.size());

    // dtime
    auto dtime_vec = get_1d_vec(inputs, "dtime");
    ASSERT_FALSE(dtime_vec.empty()) << "hydrodrain_in:dtime not found";
    const double dtime = dtime_vec[0];

    // ── Allocate data struct ──
    HydrologyDrainageData d(nc, nt, ng, nfc, dtime);

    // ── Load column-level int metadata ──
    set_1d_int_bulk(d.ctype, ctype_vec);
    set_1d_int_bulk(d.lun_itype, get_int_vec(inputs, "lun_itype"));

    // Boolean fields stored as int32 0/1 (via diag_snapshot_logical_1d)
    set_1d_int_bulk(d.lun_urbpoi, get_int_vec(inputs, "lun_urbpoi"));
    set_1d_int_bulk(d.col_is_soil, get_int_vec(inputs, "col_is_soil"));
    set_1d_int_bulk(d.col_is_crop, get_int_vec(inputs, "col_is_crop"));
    set_1d_int_bulk(d.col_active, get_int_vec(inputs, "col_active"));

    // Index maps: Fortran 1-based → 0-based
    {
      auto v = get_int_vec(inputs, "col_topounit");
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.col_topounit, v);
    }
    {
      auto v = get_int_vec(inputs, "col_gridcell");
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.col_gridcell, v);
    }

    // ── Load column-level 1D double state ──
    set_1d_bulk(d.h2ocan, get_1d_vec(inputs, "h2ocan"));
    set_1d_bulk(d.h2osno, get_1d_vec(inputs, "h2osno"));
    set_1d_bulk(d.h2osfc, get_1d_vec(inputs, "h2osfc"));
    set_1d_bulk(d.wa, get_1d_vec(inputs, "wa"));
    set_1d_bulk(d.begwb, get_1d_vec(inputs, "begwb"));
    set_1d_bulk(d.total_plant_stored_h2o, get_1d_vec(inputs, "total_plant_stored_h2o"));
    set_1d_bulk(d.h2osoi_liq_depth_intg, get_1d_vec(inputs, "h2osoi_liq_depth_intg"));
    set_1d_bulk(d.h2osoi_ice_depth_intg, get_1d_vec(inputs, "h2osoi_ice_depth_intg"));

    // ── Load column-level flux inputs ──
    set_1d_bulk(d.qflx_drain, get_1d_vec(inputs, "qflx_drain"));
    set_1d_bulk(d.qflx_drain_perched, get_1d_vec(inputs, "qflx_drain_perched"));
    set_1d_bulk(d.qflx_surf, get_1d_vec(inputs, "qflx_surf"));
    set_1d_bulk(d.qflx_h2osfc_surf, get_1d_vec(inputs, "qflx_h2osfc_surf"));
    set_1d_bulk(d.qflx_infl, get_1d_vec(inputs, "qflx_infl"));
    set_1d_bulk(d.qflx_rsub_sat, get_1d_vec(inputs, "qflx_rsub_sat"));
    set_1d_bulk(d.qflx_lnd2ocn, get_1d_vec(inputs, "qflx_lnd2ocn"));
    set_1d_bulk(d.qflx_qrgwl, get_1d_vec(inputs, "qflx_qrgwl"));
    set_1d_bulk(d.qflx_evap_tot, get_1d_vec(inputs, "qflx_evap_tot"));
    set_1d_bulk(d.qflx_snwcp_ice, get_1d_vec(inputs, "qflx_snwcp_ice"));
    set_1d_bulk(d.qflx_irrig, get_1d_vec(inputs, "qflx_irrig"));
    set_1d_bulk(d.f_surf_col, get_1d_vec(inputs, "f_surf_col"));

    // ── Load topounit forcing ──
    set_1d_bulk(d.forc_rain, forc_rain_vec);
    set_1d_bulk(d.forc_snow, get_1d_vec(inputs, "forc_snow"));

    // ── Load gridcell level ──
    set_1d_bulk(d.qflx_floodg, floodg_vec);

    // ── Load 2D soil arrays ──
    {
      auto *rec = get_rec(inputs, "dz");
      if (rec) set_2d_bulk(d.dz, *rec);
    }
    {
      auto *rec = get_rec(inputs, "h2osoi_liq");
      if (rec) set_2d_bulk(d.h2osoi_liq, *rec);
    }
    {
      auto *rec = get_rec(inputs, "h2osoi_ice");
      if (rec) set_2d_bulk(d.h2osoi_ice, *rec);
    }

    // ── Load filter (Fortran 1-based → 0-based) ──
    {
      auto v = filter_vec;
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.filter_nolakec, v);
    }

    // ═══════════════════════════════════════════════════════════════════
    // Run the kernel
    // ═══════════════════════════════════════════════════════════════════

    HydrologyDrainageNatural(d);

    // ═══════════════════════════════════════════════════════════════════
    // Compare outputs — only at filtered column indices
    // ═══════════════════════════════════════════════════════════════════

    // Build 0-based filter for comparison
    auto filter_0 = filter_vec;
    for (auto &x : filter_0) x -= 1;

    // Helper: compare a 1D column output at filtered indices
    auto check_1d_col = [&](const std::string &varname,
                            Kokkos::View<double *, Kokkos::DefaultExecutionSpace> view) {
      auto ref_vec = get_1d_vec(outputs, varname);
      if (ref_vec.empty()) return;

      auto h = Kokkos::create_mirror_view(view);
      Kokkos::deep_copy(h, view);

      for (int fc = 0; fc < nfc; ++fc) {
        int c = filter_0[fc];
        expect_near(h(c), ref_vec[c],
                    "ts=" + std::to_string(ts) + ":" + varname +
                    "[" + std::to_string(c) + "]");
      }
    };

    // ── 1D column outputs ──
    check_1d_col("endwb", d.endwb);
    check_1d_col("h2osoi_liq_depth_intg", d.h2osoi_liq_depth_intg);
    check_1d_col("h2osoi_ice_depth_intg", d.h2osoi_ice_depth_intg);
    check_1d_col("qflx_drain", d.qflx_drain);
    check_1d_col("qflx_drain_perched", d.qflx_drain_perched);
    check_1d_col("qflx_surf", d.qflx_surf);
    check_1d_col("qflx_h2osfc_surf", d.qflx_h2osfc_surf);
    check_1d_col("qflx_infl", d.qflx_infl);
    check_1d_col("qflx_rsub_sat", d.qflx_rsub_sat);
    check_1d_col("qflx_lnd2ocn", d.qflx_lnd2ocn);
    check_1d_col("qflx_qrgwl", d.qflx_qrgwl);
    check_1d_col("qflx_runoff", d.qflx_runoff);
    check_1d_col("qflx_runoff_u", d.qflx_runoff_u);
    // The natural surface is all rural: ELM's rural runoff is its runoff.
    check_1d_col("qflx_runoff_r", d.qflx_runoff);
    check_1d_col("qflx_snwcp_ice", d.qflx_snwcp_ice);
    check_1d_col("qflx_glcice_frz", d.qflx_glcice_frz);
    check_1d_col("qflx_irr_demand", d.qflx_irr_demand);

    // ── 2D output: h2osoi_vol ──
    {
      auto *rec = get_rec(outputs, "h2osoi_vol");
      if (rec) {
        auto h = Kokkos::create_mirror_view(d.h2osoi_vol);
        Kokkos::deep_copy(h, d.h2osoi_vol);
        for (int fc = 0; fc < nfc; ++fc) {
          int c = filter_0[fc];
          for (int j = 0; j < NLEVGRND; ++j) {
            double ref = rec->data2d[c * rec->n2 + j];
            expect_near(h(c, j), ref,
                        "ts=" + std::to_string(ts) + ":h2osoi_vol[" +
                        std::to_string(c) + "," + std::to_string(j) + "]");
          }
        }
      }
    }
  }
};

// ── Tests at multiple timesteps ──

TEST_F(HydroDrainValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(HydroDrainValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(HydroDrainValidation, Timestep100) { validate_timestep(100); }
TEST_F(HydroDrainValidation, Timestep200) { validate_timestep(200); }

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}

// Every recorded step, so a short or glacier binary (whose steps need not
// include the fixed ones above) is graded on all of them.
TEST_F(HydroDrainValidation, SweepAllTimesteps) {
  int n = 0;
  for (int ts : (*reader_).timesteps()) {
    if ((*reader_).get_inputs("hydrodrain", ts).empty()) continue;
    validate_timestep(ts);
    if (HasFailure()) { ADD_FAILURE() << "first failing step " << ts; return; }
    ++n;
  }
  std::cout << "  swept " << n << " steps" << std::endl;
  if (n == 0) GTEST_SKIP() << "no hydrodrain records";
}
