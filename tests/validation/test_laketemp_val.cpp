/// @file test_laketemp_val.cpp
/// Data-driven validation test for LakeTemperature kernel.
///
/// Reads the brazil_with_lakes elm_diagnostics.bin binary, extracts
/// the single active lake column/patch, runs LakeTemperatureColumn,
/// and compares all outputs against Fortran reference values.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/LakeTemperatureData.h"
#include "biogeophys/LakeTemperatureImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cstdio>
#include <cstdlib>

#include <cmath>
#include <string>

#ifndef ELMXX_LAKE_DIAG_BINARY_PATH
#define ELMXX_LAKE_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

// Relative tolerance: the algorithm does 30-element tridiagonal solve,
// phase change, convective mixing — all sequential, so FP differences
// can accumulate. 1e-7 is appropriate.
static constexpr double RTOL = 1.0e-7;

// ── Helpers ──────────────────────────────────────────────────────────

static void set_view_1d(Array1DReal view, int idx, double value) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(idx) = value;
  Kokkos::deep_copy(view, h);
}

static void set_view_1d_int(Array1DI4 view, int idx, int value) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(idx) = value;
  Kokkos::deep_copy(view, h);
}

static void set_view_2d_row(Array2DReal view, int idx,
                            const double *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) {
    h(idx, j) = src[j];
  }
  Kokkos::deep_copy(view, h);
}

static double get_view_1d(Array1DReal view, int idx) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(idx);
}

static void get_view_2d_row(Array2DReal view, int idx,
                            double *dst, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) {
    dst[j] = h(idx, j);
  }
}

// ── Test fixture ─────────────────────────────────────────────────────

class LakeTempValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline int lake_col_idx_ = -1;
  static inline int lake_patch_idx_ = -1;

  static void SetUpTestSuite() {
    std::string path = ELMXX_LAKE_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Get lake topology from laketemp_in at timestep 1
    // Topology from the FIRST recorded step, not step 1: a binary recorded
    // from a restart (a probe window) starts late, and asking for step 1
    // skipped the whole suite -- which gtest still counts as passed.
    const auto steps = reader_->timesteps();
    if (steps.empty()) { reader_.reset(); return; }
    auto inputs = reader_->get_inputs("laketemp", steps.front());

    auto flc_it = inputs.find("filter_lakec");
    if (flc_it == inputs.end() || flc_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_col_idx_ = flc_it->second->idata[0] - 1; // 1-based → 0-based

    auto flp_it = inputs.find("filter_lakep");
    if (flp_it == inputs.end() || flp_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_patch_idx_ = flp_it->second->idata[0] - 1;
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Lake diagnostic binary not available";
    }
  }

  // ── Helper: get 1D double at idx ──
  static double get_1d_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0.0;
    return it->second->data1d[idx];
  }

  static const double *get_2d_row(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int row_idx, int &n2) {
    auto it = records.find(varname);
    if (it == records.end()) { n2 = 0; return nullptr; }
    n2 = it->second->n2;
    return &it->second->data2d[row_idx * n2];
  }

  static int get_int_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0;
    return it->second->idata[idx];
  }

  void expect_near(double actual, double expected, const std::string &name,
                   double rtol = RTOL) {
    if (std::fabs(expected) >= 1.0e+35) return;
    if (expected == 0.0 && actual == 0.0) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  // ── Main validation ──
  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("laketemp", ts);
    auto outputs = reader_->get_outputs("laketemp", ts);
    ASSERT_FALSE(outputs.empty()) << "no laketemp records at step " << ts;

    const int lc = lake_col_idx_;
    const int lp = lake_patch_idx_;

    // Create data with 1 column, 1 patch
    LakeTemperatureData d(1, 1);
    d.dtime = 1800.0;

    // Mapping: dense index 0 maps to itself
    set_view_1d_int(d.patchColumn, 0, 0);

    // ── Column 1D inputs ──
    set_view_1d_int(d.snl, 0, get_int_at(inputs, "snl", lc));
    set_view_1d(d.lakedepth, 0, get_1d_at(inputs, "lakedepth", lc));
    set_view_1d(d.etal,      0, get_1d_at(inputs, "etal", lc));
    set_view_1d(d.ks,        0, get_1d_at(inputs, "ks", lc));
    set_view_1d(d.ws,        0, get_1d_at(inputs, "ws", lc));
    set_view_1d(d.lake_raw,  0, get_1d_at(inputs, "lake_raw", lc));
    set_view_1d(d.t_grnd,    0, get_1d_at(inputs, "t_grnd", lc));
    set_view_1d(d.h2osno_in, 0, get_1d_at(inputs, "h2osno", lc));
    set_view_1d(d.snow_depth_in, 0, get_1d_at(inputs, "snow_depth", lc));

    // ── Column 2D inputs ──
    int n2;
    const double *row;

    row = get_2d_row(inputs, "dz_lake", lc, n2);
    if (row) set_view_2d_row(d.dz_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "z_lake", lc, n2);
    if (row) set_view_2d_row(d.z_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "dz", lc, n2);
    if (row) set_view_2d_row(d.dz, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "z", lc, n2);
    if (row) set_view_2d_row(d.z, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "zi", lc, n2);
    if (row) set_view_2d_row(d.zi, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "t_lake", lc, n2);
    if (row) set_view_2d_row(d.t_lake_in, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "t_soisno", lc, n2);
    if (row) set_view_2d_row(d.t_soisno_in, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "lake_icefrac", lc, n2);
    if (row) set_view_2d_row(d.lake_icefrac_in, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "h2osoi_liq", lc, n2);
    if (row) set_view_2d_row(d.h2osoi_liq_in, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "h2osoi_ice", lc, n2);
    if (row) set_view_2d_row(d.h2osoi_ice_in, 0, row, NLEVTOT);

    // ── Soil properties ──
    row = get_2d_row(inputs, "watsat", lc, n2);
    if (row) set_view_2d_row(d.watsat, 0, row, NLEVGRND);

    row = get_2d_row(inputs, "tksatu", lc, n2);
    if (row) set_view_2d_row(d.tksatu, 0, row, NLEVGRND);

    row = get_2d_row(inputs, "tkmg", lc, n2);
    if (row) set_view_2d_row(d.tkmg, 0, row, NLEVGRND);

    row = get_2d_row(inputs, "tkdry", lc, n2);
    if (row) set_view_2d_row(d.tkdry, 0, row, NLEVGRND);

    row = get_2d_row(inputs, "csol", lc, n2);
    if (row) set_view_2d_row(d.csol, 0, row, NLEVGRND);

    // ── Patch 1D inputs ──
    set_view_1d(d.sabg, 0, get_1d_at(inputs, "sabg", lp));
    set_view_1d(d.fsds_nir_d, 0, get_1d_at(inputs, "fsds_nir_d", lp));
    set_view_1d(d.fsds_nir_i, 0, get_1d_at(inputs, "fsds_nir_i", lp));
    set_view_1d(d.fsr_nir_d,  0, get_1d_at(inputs, "fsr_nir_d", lp));
    set_view_1d(d.fsr_nir_i,  0, get_1d_at(inputs, "fsr_nir_i", lp));
    set_view_1d(d.eflx_gnet_in,      0, get_1d_at(inputs, "eflx_gnet", lp));
    set_view_1d(d.eflx_sh_tot_in,    0, get_1d_at(inputs, "eflx_sh_tot", lp));
    set_view_1d(d.eflx_sh_grnd_in,   0, get_1d_at(inputs, "eflx_sh_grnd", lp));
    set_view_1d(d.eflx_soil_grnd_in, 0, get_1d_at(inputs, "eflx_soil_grnd", lp));

    // ── Patch 2D input (sabg_lyr) ──
    row = get_2d_row(inputs, "sabg_lyr", lp, n2);
    if (row) set_view_2d_row(d.sabg_lyr, 0, row, NLEVSNO + 1);

    // ── Run the kernel ──
    Kokkos::parallel_for("LakeTemperature", 1,
        KOKKOS_LAMBDA(const int i) {
          LakeTemperatureColumn(i, i, d);
        });
    Kokkos::fence();

    // ── Compare column 1D outputs ──
    expect_near(get_view_1d(d.lake_icethick, 0),
                get_1d_at(outputs, "lake_icethick", lc), "lake_icethick");
    expect_near(get_view_1d(d.savedtke1, 0),
                get_1d_at(outputs, "savedtke1", lc), "savedtke1");
    expect_near(get_view_1d(d.betaprime, 0),
                get_1d_at(outputs, "betaprime", lc), "betaprime");
    expect_near(get_view_1d(d.errsoi, 0),
                get_1d_at(outputs, "errsoi", lc), "errsoi");
    expect_near(get_view_1d(d.hc_soi, 0),
                get_1d_at(outputs, "hc_soi", lc), "hc_soi");
    expect_near(get_view_1d(d.hc_soisno, 0),
                get_1d_at(outputs, "hc_soisno", lc), "hc_soisno");
    expect_near(get_view_1d(d.h2osno_out, 0),
                get_1d_at(outputs, "h2osno", lc), "h2osno");
    expect_near(get_view_1d(d.snow_depth_out, 0),
                get_1d_at(outputs, "snow_depth", lc), "snow_depth");
    expect_near(get_view_1d(d.qflx_snofrz_col, 0),
                get_1d_at(outputs, "qflx_snofrz_col", lc), "qflx_snofrz_col");
    expect_near(get_view_1d(d.qflx_snomelt, 0),
                get_1d_at(outputs, "qflx_snomelt", lc), "qflx_snomelt");
    expect_near(get_view_1d(d.qflx_snow_melt, 0),
                get_1d_at(outputs, "qflx_snow_melt", lc), "qflx_snow_melt");
    expect_near(get_view_1d(d.eflx_snomelt, 0),
                get_1d_at(outputs, "eflx_snomelt", lc), "eflx_snomelt");

    // ── Compare column 2D: t_lake ──
    double actual_arr[NLEVLAK], expected_arr[NLEVLAK];
    get_view_2d_row(d.t_lake_out, 0, actual_arr, NLEVLAK);
    row = get_2d_row(outputs, "t_lake", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVLAK; ++j) {
        expect_near(actual_arr[j], row[j],
                    "t_lake[" + std::to_string(j) + "]");
      }
    }

    // ── Compare column 2D: lake_icefrac ──
    get_view_2d_row(d.lake_icefrac_out, 0, actual_arr, NLEVLAK);
    row = get_2d_row(outputs, "lake_icefrac", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVLAK; ++j) {
        expect_near(actual_arr[j], row[j],
                    "lake_icefrac[" + std::to_string(j) + "]");
      }
    }

    // ── Compare column 2D: t_soisno ──
    double actual_ss[NLEVTOT], expected_ss[NLEVTOT];
    get_view_2d_row(d.t_soisno_out, 0, actual_ss, NLEVTOT);
    row = get_2d_row(outputs, "t_soisno", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_ss[j], row[j],
                      "t_soisno[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Compare column 2D: h2osoi_liq ──
    get_view_2d_row(d.h2osoi_liq_out, 0, actual_ss, NLEVTOT);
    row = get_2d_row(outputs, "h2osoi_liq", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_ss[j], row[j],
                      "h2osoi_liq[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Compare column 2D: h2osoi_ice ──
    get_view_2d_row(d.h2osoi_ice_out, 0, actual_ss, NLEVTOT);
    row = get_2d_row(outputs, "h2osoi_ice", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_ss[j], row[j],
                      "h2osoi_ice[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Compare patch-level outputs ──
    expect_near(get_view_1d(d.eflx_sh_tot_out, 0),
                get_1d_at(outputs, "eflx_sh_tot", lp), "eflx_sh_tot");
    expect_near(get_view_1d(d.eflx_sh_grnd_out, 0),
                get_1d_at(outputs, "eflx_sh_grnd", lp), "eflx_sh_grnd");
    expect_near(get_view_1d(d.eflx_soil_grnd_out, 0),
                get_1d_at(outputs, "eflx_soil_grnd", lp), "eflx_soil_grnd");
    expect_near(get_view_1d(d.eflx_gnet_out, 0),
                get_1d_at(outputs, "eflx_gnet", lp), "eflx_gnet");
  }
};

// ── Tests at multiple timesteps ──
TEST_F(LakeTempValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(LakeTempValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(LakeTempValidation, Timestep100) { validate_timestep(100); }
TEST_F(LakeTempValidation, Timestep200) { validate_timestep(200); }

// Every recorded step, stopping at the first that fails. Opt-in
// (ELMXX_LAKE_SWEEP=1): the four fixed steps above are the CTest default,
// and a long probe binary has thousands. The coupled lake twins showed an
// August-September excursion (Stage 6.5); this is how to grade a window.
TEST_F(LakeTempValidation, SweepAll) {
  if (!std::getenv("ELMXX_LAKE_SWEEP")) {
    GTEST_SKIP() << "set ELMXX_LAKE_SWEEP=1 to replay every recorded step";
  }
  int n = 0;
  for (int ts : reader_->timesteps()) {
    if (reader_->get_outputs("laketemp", ts).empty()) continue;
    // ELMXX_LAKE_SWEEP=all: grade every step rather than stop at the first
    // failure; "STEP n" tags the messages that follow for post-processing.
    if (std::string(std::getenv("ELMXX_LAKE_SWEEP")) == "all") {
      std::printf("STEP %d\n", ts);
      validate_timestep(ts);
      ++n;
      continue;
    }
    validate_timestep(ts);
    ++n;
    if (HasFailure()) {
      ADD_FAILURE() << "first failing step: " << ts;
      return;
    }
  }
  std::printf("  laketemp: replayed %d steps\n", n);
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
