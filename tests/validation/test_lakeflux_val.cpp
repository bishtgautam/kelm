/// @file test_lakeflux_val.cpp
/// Data-driven validation test for LakeFluxes kernel.
///
/// Reads the brazil_with_lakes elm_diagnostics.bin binary, extracts
/// the single active lake column/patch, runs the LakeFluxesPatch kernel,
/// and compares all outputs against Fortran reference values.
///
/// Unlike the natural-PFT tests, this test directly creates LakeData
/// views and invokes the kernel via Kokkos::parallel_for, bypassing
/// the ELMxx C API.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/LakeData.h"
#include "biogeophys/LakeFluxesImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cstdio>
#include <cstdlib>

#include <cmath>
#include <string>
#include <vector>

#ifndef ELMXX_LAKE_DIAG_BINARY_PATH
#define ELMXX_LAKE_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

// ── Relative tolerance for comparison ──
// Lake fluxes uses a 4-iteration MO loop with dynamic Charnock roughness,
// which amplifies floating-point arithmetic differences between Fortran
// and C++ (especially z0qg via Schmidt number exponent). 1e-7 is tight.
static constexpr double RTOL = 1.0e-7;

// ── Helper: copy host data into a 1D device view ──
static void set_view_1d(Array1DReal view, int idx,
                        double value) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(idx) = value;
  Kokkos::deep_copy(view, h);
}

static void set_view_1d_int(Array1DI4 view, int idx,
                            int value) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(idx) = value;
  Kokkos::deep_copy(view, h);
}

/// Copy a row of 2D data from host vector into device view at row `idx`.
/// `src` is row-major: src[row * ncols + col].
static void set_view_2d_row(Array2DReal view, int idx,
                            const double *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) {
    h(idx, j) = src[j];
  }
  Kokkos::deep_copy(view, h);
}

/// Read a scalar from a 1D device view.
static double get_view_1d(Array1DReal view, int idx) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(idx);
}

// ── Test fixture ──────────────────────────────────────────────────────

class LakeFluxValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline int lake_col_idx_ = -1;  // 0-based
  static inline int lake_patch_idx_ = -1; // 0-based
  static inline int topounit_idx_ = -1;  // 0-based
  static inline int gridcell_idx_ = -1;  // 0-based

  static void SetUpTestSuite() {
    std::string path = ELMXX_LAKE_DIAG_BINARY_PATH;
    if (path.empty()) {
      return;
    }
    std::ifstream check(path);
    if (!check) {
      return;
    }
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Get lake topology from lakeflux_in at timestep 1
    // Topology from the FIRST recorded step, not step 1: a binary recorded
    // from a restart (a probe window) starts late, and asking for step 1
    // skipped the whole suite -- which gtest still counts as passed.
    const auto steps = reader_->timesteps();
    if (steps.empty()) { reader_.reset(); return; }
    auto inputs = reader_->get_inputs("lakeflux", steps.front());

    // filter_lakec: 1-based Fortran column indices
    auto flc_it = inputs.find("filter_lakec");
    if (flc_it == inputs.end() || flc_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_col_idx_ = flc_it->second->idata[0] - 1; // Fortran 1-based → 0-based

    auto flp_it = inputs.find("filter_lakep");
    if (flp_it == inputs.end() || flp_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_patch_idx_ = flp_it->second->idata[0] - 1;

    // patch_topounit — 1-based for lake patch
    auto pt_it = inputs.find("patch_topounit");
    if (pt_it != inputs.end()) {
      topounit_idx_ = pt_it->second->idata[lake_patch_idx_] - 1;
    }

    // col_gridcell — 1-based for lake column
    auto cg_it = inputs.find("col_gridcell");
    if (cg_it != inputs.end()) {
      gridcell_idx_ = cg_it->second->idata[lake_col_idx_] - 1;
    }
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

  // ── Helper: get 2D row at idx (row-major after reader transpose) ──
  static const double *get_2d_row(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int row_idx, int &n2) {
    auto it = records.find(varname);
    if (it == records.end()) { n2 = 0; return nullptr; }
    n2 = it->second->n2;
    return &it->second->data2d[row_idx * n2];
  }

  // ── Helper: get int at idx ──
  static int get_int_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0;
    return it->second->idata[idx];
  }

  // ── Compare helper ──
  void expect_near(double actual, double expected, const std::string &name,
                   double rtol = RTOL) {
    if (std::fabs(expected) >= 1.0e+35) return; // skip fill/spval
    if (expected == 0.0 && actual == 0.0) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  // ── Main validation at a timestep ──
  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("lakeflux", ts);
    auto outputs = reader_->get_outputs("lakeflux", ts);
    ASSERT_FALSE(outputs.empty()) << "no lakeflux records at step " << ts;

    const int lc = lake_col_idx_;   // 0-based into full binary arrays
    const int lp = lake_patch_idx_;
    const int lt = topounit_idx_;
    const int lg = gridcell_idx_;

    // Create LakeData with 1 lake column, 1 lake patch, 1 topounit, 1 gridcell
    LakeData lake(1, 1, 1, 1);

    // ── Set mapping (all map to index 0 in the dense arrays) ──
    set_view_1d_int(lake.patchColumn, 0, 0);
    set_view_1d_int(lake.patchTopounit, 0, 0);
    set_view_1d_int(lake.colGridcell, 0, 0);

    // ── Column-level 1D inputs ──
    set_view_1d_int(lake.snl, 0, get_int_at(inputs, "snl", lc));
    set_view_1d(lake.t_grnd_in, 0, get_1d_at(inputs, "t_grnd", lc));
    set_view_1d(lake.lakedepth, 0, get_1d_at(inputs, "lakedepth", lc));
    set_view_1d(lake.lakefetch, 0, get_1d_at(inputs, "lakefetch", lc));
    set_view_1d(lake.savedtke1, 0, get_1d_at(inputs, "savedtke1", lc));
    set_view_1d(lake.ust_lake_in, 0, get_1d_at(inputs, "ust_lake", lc));
    set_view_1d(lake.z0mg_col_in, 0, get_1d_at(inputs, "z0mg_col", lc));

    // ── Column-level 2D inputs ──
    int n2;
    const double *row;

    row = get_2d_row(inputs, "dz", lc, n2);
    if (row) set_view_2d_row(lake.dz, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "dz_lake", lc, n2);
    if (row) set_view_2d_row(lake.dz_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "t_lake", lc, n2);
    if (row) set_view_2d_row(lake.t_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "t_soisno", lc, n2);
    if (row) set_view_2d_row(lake.t_soisno, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "h2osoi_liq", lc, n2);
    if (row) set_view_2d_row(lake.h2osoi_liq, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "h2osoi_ice", lc, n2);
    if (row) set_view_2d_row(lake.h2osoi_ice, 0, row, NLEVTOT);

    // ── Patch-level 1D inputs ──
    set_view_1d(lake.sabg, 0, get_1d_at(inputs, "sabg", lp));
    set_view_1d(lake.forc_hgt_u_patch, 0, get_1d_at(inputs, "forc_hgt_u_patch", lp));
    set_view_1d(lake.forc_hgt_t_patch, 0, get_1d_at(inputs, "forc_hgt_t_patch", lp));
    set_view_1d(lake.forc_hgt_q_patch, 0, get_1d_at(inputs, "forc_hgt_q_patch", lp));
    set_view_1d(lake.fsds_nir_d, 0, get_1d_at(inputs, "fsds_nir_d", lp));
    set_view_1d(lake.fsds_nir_i, 0, get_1d_at(inputs, "fsds_nir_i", lp));
    set_view_1d(lake.fsr_nir_d, 0, get_1d_at(inputs, "fsr_nir_d", lp));
    set_view_1d(lake.fsr_nir_i, 0, get_1d_at(inputs, "fsr_nir_i", lp));

    // ── Patch-level 2D inputs (sabg_lyr) ──
    row = get_2d_row(inputs, "sabg_lyr", lp, n2);
    if (row) set_view_2d_row(lake.sabg_lyr, 0, row, NLEVSNO + 1);

    // ── Forcing (topounit-level) ──
    set_view_1d(lake.forc_t, 0, get_1d_at(inputs, "forc_t", lt));
    set_view_1d(lake.forc_th, 0, get_1d_at(inputs, "forc_th", lt));
    set_view_1d(lake.forc_q, 0, get_1d_at(inputs, "forc_q", lt));
    set_view_1d(lake.forc_pbot, 0, get_1d_at(inputs, "forc_pbot", lt));
    set_view_1d(lake.forc_rho, 0, get_1d_at(inputs, "forc_rho", lt));
    set_view_1d(lake.forc_u, 0, get_1d_at(inputs, "forc_u", lt));
    set_view_1d(lake.forc_v, 0, get_1d_at(inputs, "forc_v", lt));
    set_view_1d(lake.forc_lwrad, 0, get_1d_at(inputs, "forc_lwrad", lt));
    set_view_1d(lake.forc_rain, 0, get_1d_at(inputs, "forc_rain", lt));
    set_view_1d(lake.forc_snow, 0, get_1d_at(inputs, "forc_snow", lt));

    // ── Gridcell-level ──
    set_view_1d(lake.lat, 0, get_1d_at(inputs, "lat", lg));

    // ── Run the kernel ──
    Kokkos::parallel_for("LakeFluxes", 1,
        KOKKOS_LAMBDA(const int i) {
          LakeFluxesPatch(i, lake);
        });
    Kokkos::fence();

    // ── Compare column-level outputs ──
    expect_near(get_view_1d(lake.t_grnd_out, 0),
                get_1d_at(outputs, "t_grnd", lc), "t_grnd");
    expect_near(get_view_1d(lake.z0mg_col_out, 0),
                get_1d_at(outputs, "z0mg_col", lc), "z0mg_col");
    expect_near(get_view_1d(lake.z0hg_col, 0),
                get_1d_at(outputs, "z0hg_col", lc), "z0hg_col");
    expect_near(get_view_1d(lake.z0qg_col, 0),
                get_1d_at(outputs, "z0qg_col", lc), "z0qg_col");
    expect_near(get_view_1d(lake.ust_lake_out, 0),
                get_1d_at(outputs, "ust_lake", lc), "ust_lake");
    expect_near(get_view_1d(lake.betaprime, 0),
                get_1d_at(outputs, "betaprime", lc), "betaprime");
    expect_near(get_view_1d(lake.ks, 0),
                get_1d_at(outputs, "ks", lc), "ks");
    expect_near(get_view_1d(lake.ws, 0),
                get_1d_at(outputs, "ws", lc), "ws");
    expect_near(get_view_1d(lake.lake_raw, 0),
                get_1d_at(outputs, "lake_raw", lc), "lake_raw");

    // ── Compare patch-level outputs ──
    expect_near(get_view_1d(lake.eflx_sh_grnd, 0),
                get_1d_at(outputs, "eflx_sh_grnd", lp), "eflx_sh_grnd");
    expect_near(get_view_1d(lake.eflx_sh_tot, 0),
                get_1d_at(outputs, "eflx_sh_tot", lp), "eflx_sh_tot");
    expect_near(get_view_1d(lake.eflx_lh_grnd, 0),
                get_1d_at(outputs, "eflx_lh_grnd", lp), "eflx_lh_grnd");
    expect_near(get_view_1d(lake.eflx_lh_tot, 0),
                get_1d_at(outputs, "eflx_lh_tot", lp), "eflx_lh_tot");
    expect_near(get_view_1d(lake.eflx_lwrad_out, 0),
                get_1d_at(outputs, "eflx_lwrad_out", lp), "eflx_lwrad_out");
    expect_near(get_view_1d(lake.eflx_lwrad_net, 0),
                get_1d_at(outputs, "eflx_lwrad_net", lp), "eflx_lwrad_net");
    expect_near(get_view_1d(lake.eflx_gnet, 0),
                get_1d_at(outputs, "eflx_gnet", lp), "eflx_gnet");
    expect_near(get_view_1d(lake.eflx_soil_grnd, 0),
                get_1d_at(outputs, "eflx_soil_grnd", lp), "eflx_soil_grnd");
    expect_near(get_view_1d(lake.taux, 0),
                get_1d_at(outputs, "taux", lp), "taux");
    expect_near(get_view_1d(lake.tauy, 0),
                get_1d_at(outputs, "tauy", lp), "tauy");
    expect_near(get_view_1d(lake.qflx_evap_soi, 0),
                get_1d_at(outputs, "qflx_evap_soi", lp), "qflx_evap_soi");
    expect_near(get_view_1d(lake.qflx_evap_tot, 0),
                get_1d_at(outputs, "qflx_evap_tot", lp), "qflx_evap_tot");
    expect_near(get_view_1d(lake.qflx_prec_grnd, 0),
                get_1d_at(outputs, "qflx_prec_grnd", lp), "qflx_prec_grnd");
    expect_near(get_view_1d(lake.ram1, 0),
                get_1d_at(outputs, "ram1", lp), "ram1");
    expect_near(get_view_1d(lake.ram1_lake, 0),
                get_1d_at(outputs, "ram1_lake", lp), "ram1_lake");
    expect_near(get_view_1d(lake.t_ref2m, 0),
                get_1d_at(outputs, "t_ref2m", lp), "t_ref2m");
    expect_near(get_view_1d(lake.q_ref2m, 0),
                get_1d_at(outputs, "q_ref2m", lp), "q_ref2m");
    expect_near(get_view_1d(lake.rh_ref2m, 0),
                get_1d_at(outputs, "rh_ref2m", lp), "rh_ref2m");
    expect_near(get_view_1d(lake.t_veg, 0),
                get_1d_at(outputs, "t_veg", lp), "t_veg");
    expect_near(get_view_1d(lake.sabg_chk, 0),
                get_1d_at(outputs, "sabg_chk", lp), "sabg_chk");
  }
};

// ── Tests at multiple timesteps ──
// Skip ts=1 (cold-start may diverge); use representative timesteps.

TEST_F(LakeFluxValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(LakeFluxValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(LakeFluxValidation, Timestep100) { validate_timestep(100); }
TEST_F(LakeFluxValidation, Timestep200) { validate_timestep(200); }

// Every recorded step, stopping at the first that fails. Opt-in
// (ELMXX_LAKE_SWEEP=1): the four fixed steps above are the CTest default,
// and a long probe binary has thousands. The coupled lake twins showed an
// August-September excursion (Stage 6.5); this is how to grade a window.
TEST_F(LakeFluxValidation, SweepAll) {
  if (!std::getenv("ELMXX_LAKE_SWEEP")) {
    GTEST_SKIP() << "set ELMXX_LAKE_SWEEP=1 to replay every recorded step";
  }
  int n = 0;
  // ELMXX_LAKE_SWEEP=<step>: replay that one step only.
  const int only = std::atoi(std::getenv("ELMXX_LAKE_SWEEP"));
  for (int ts : reader_->timesteps()) {
    if (only > 0 && ts != only) continue;
    if (reader_->get_outputs("lakeflux", ts).empty()) continue;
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
  std::printf("  lakeflux: replayed %d steps\n", n);
}

// ─── main ───────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
