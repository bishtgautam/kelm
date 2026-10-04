/// @file test_rootwu_val.cpp
/// Data-driven validation test for the RootWaterUpdate kernel.
///
/// Reads the 2x1_brazil elm_diagnostics.bin binary, loads column and
/// patch-level inputs from rootwu_in:*, runs RootWaterUpdate(), and
/// compares rootr_col and qflx_rootsoi against rootwu_out:* reference.
///
/// Diagnostic labels (added to HydrologyNoDrainageMod.F90):
///   rootwu_in  — rootr_patch(2D), qflx_tran_veg_patch/col, npfts, pfti,
///                patch_column, patch_wtcol, patch_active, nlevbed, filter
///   rootwu_out — rootr_col(2D), qflx_rootsoi(2D)

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/RootWaterUpdateData.h"
#include "biogeophys/RootWaterUpdateImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#ifndef ELMXX_DIAG_BINARY_PATH
#define ELMXX_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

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

template <typename ViewType>
static void set_2d_bulk(ViewType view, const DiagRecord &rec) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < rec.n1; ++i)
    for (int j = 0; j < rec.n2; ++j)
      h(i, j) = rec.data2d[i * rec.n2 + j];
  Kokkos::deep_copy(view, h);
}

// ── Test fixture ─────────────────────────────────────────────────────

class RootWaterUpdateValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;

  static void SetUpTestSuite() {
    std::string path = ELMXX_DIAG_BINARY_PATH;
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

  void expect_near(double actual, double expected, const std::string &name,
                   double rtol = RTOL, double atol_floor = 1.0e-10) {
    if (std::fabs(expected) >= 1.0e+35) return;
    if (expected == 0.0 && actual == 0.0) return;
    if (std::fabs(expected) < atol_floor && std::fabs(actual) < atol_floor) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  static std::vector<double> get_1d_vec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    if (it == m.end()) return {};
    return it->second->data1d;
  }

  static std::vector<int32_t> get_int_vec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    if (it == m.end()) return {};
    return it->second->idata;
  }

  static const DiagRecord *get_rec(
      const std::map<std::string, const DiagRecord *> &m,
      const std::string &key) {
    auto it = m.find(key);
    return (it != m.end()) ? it->second : nullptr;
  }

  // ── Main validation ──

  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("rootwu", ts);
    auto outputs = reader_->get_outputs("rootwu", ts);

    // Check required labels
    auto nlevbed_vec = get_int_vec(inputs, "nlevbed");
    if (nlevbed_vec.empty()) {
      GTEST_SKIP() << "rootwu_in:nlevbed not found at ts=" << ts
                   << " — Fortran diagnostic rebuild required";
    }
    const int nc = static_cast<int>(nlevbed_vec.size());

    // Patch count from qflx_tran_veg_patch
    auto tran_patch_vec = get_1d_vec(inputs, "qflx_tran_veg_patch");
    ASSERT_FALSE(tran_patch_vec.empty()) << "rootwu_in:qflx_tran_veg_patch not found";
    const int np = static_cast<int>(tran_patch_vec.size());

    // Filter
    auto filt_vec = get_int_vec(inputs, "filter_hydrologyc");
    ASSERT_FALSE(filt_vec.empty()) << "rootwu_in:filter_hydrologyc not found";
    const int nfc = static_cast<int>(filt_vec.size());

    // ── Allocate data struct ──
    RootWaterUpdateData d(nc, np, nfc);

    // ── Load column metadata ──
    set_1d_int_bulk(d.nlevbed, nlevbed_vec);

    // npfts, pfti: Fortran 1-based pfti → 0-based
    set_1d_int_bulk(d.npfts, get_int_vec(inputs, "npfts"));
    {
      auto v = get_int_vec(inputs, "pfti");
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.pfti, v);
    }

    // ── Load patch inputs ──
    {
      auto *rec = get_rec(inputs, "rootr_patch");
      ASSERT_NE(rec, nullptr) << "rootwu_in:rootr_patch not found";
      set_2d_bulk(d.rootr_patch, *rec);
    }
    set_1d_bulk(d.qflx_tran_veg_patch, tran_patch_vec);
    set_1d_bulk(d.patch_wtcol, get_1d_vec(inputs, "patch_wtcol"));

    // patch_active: stored as int32 0/1
    {
      auto v = get_int_vec(inputs, "patch_active");
      if (v.empty()) {
        // fallback: assume all active
        std::vector<int32_t> all_active(np, 1);
        set_1d_int_bulk(d.patch_active, all_active);
      } else {
        set_1d_int_bulk(d.patch_active, v);
      }
    }

    // ── Load column inputs ──
    set_1d_bulk(d.qflx_tran_veg_col, get_1d_vec(inputs, "qflx_tran_veg_col"));

    // ── Filter (Fortran 1-based → 0-based) ──
    {
      auto v = filt_vec;
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.filter_hydrologyc, v);
    }

    // Build 0-based filter for comparison
    auto filter_0 = filt_vec;
    for (auto &x : filter_0) x -= 1;

    // ═══════════════════════════════════════════════════════════════════
    // Run the kernel
    // ═══════════════════════════════════════════════════════════════════

    RootWaterUpdate(d);

    // ═══════════════════════════════════════════════════════════════════
    // Compare 2D outputs at filtered column indices
    // ═══════════════════════════════════════════════════════════════════

    auto check_2d_col = [&](const std::string &varname,
                            Kokkos::View<double **, MemLayout, Kokkos::DefaultExecutionSpace> view) {
      auto *rec = get_rec(outputs, varname);
      if (!rec) return;

      auto h = Kokkos::create_mirror_view(view);
      Kokkos::deep_copy(h, view);

      for (int fc = 0; fc < nfc; ++fc) {
        int c = filter_0[fc];
        for (int j = 0; j < NLEVGRND; ++j) {
          double ref = rec->data2d[c * rec->n2 + j];
          expect_near(h(c, j), ref,
                      "ts=" + std::to_string(ts) + ":" + varname +
                      "[" + std::to_string(c) + "," + std::to_string(j) + "]");
        }
      }
    };

    check_2d_col("rootr_col", d.rootr_col);
    check_2d_col("qflx_rootsoi", d.qflx_rootsoi);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(RootWaterUpdateValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(RootWaterUpdateValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(RootWaterUpdateValidation, Timestep100) { validate_timestep(100); }
TEST_F(RootWaterUpdateValidation, Timestep200) { validate_timestep(200); }

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
