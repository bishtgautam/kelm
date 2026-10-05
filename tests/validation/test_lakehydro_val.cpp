/// @file test_lakehydro_val.cpp
/// Data-driven validation test for LakeHydrology kernel.
///
/// Reads the brazil_with_lakes elm_diagnostics.bin binary, extracts
/// the single active lake column/patch, runs LakeHydrology, and
/// compares all outputs against Fortran reference values.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/LakeHydrologyData.h"
#include "biogeophys/LakeHydrologyImpl.h"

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

// Relative tolerance — snow layer dynamics involve complex branching
// (combine/divide/compaction), so FP differences can accumulate.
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

static void set_view_2d_int_row(Array2DI4 view, int idx,
                                const int *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) {
    h(idx, j) = src[j];
  }
  Kokkos::deep_copy(view, h);
}

/// Set integer 2D view row from double source (for imelt stored as 2D real).
static void set_view_2d_int_row_from_double(Array2DI4 view, int idx,
                                            const double *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) {
    h(idx, j) = static_cast<int>(src[j]);
  }
  Kokkos::deep_copy(view, h);
}

static double get_view_1d(Array1DReal view, int idx) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(idx);
}

static int get_view_1d_int(Array1DI4 view, int idx) {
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

class LakeHydroValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline int lake_col_idx_ = -1;
  static inline int lake_patch_idx_ = -1;
  static inline int lake_topo_idx_ = -1;
  static inline int lake_grid_idx_ = -1;

  static void SetUpTestSuite() {
    std::string path = ELMXX_LAKE_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Get lake topology from lakehydro_in at timestep 1
    // Topology from the FIRST recorded step, not step 1: a binary recorded
    // from a restart (a probe window) starts late, and asking for step 1
    // skipped the whole suite -- which gtest still counts as passed.
    const auto steps = reader_->timesteps();
    if (steps.empty()) { reader_.reset(); return; }
    auto inputs = reader_->get_inputs("lakehydro", steps.front());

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

    // Get topounit and gridcell mappings (default to 0 if not found)
    auto pt_it = inputs.find("patch_topounit");
    if (pt_it != inputs.end() && !pt_it->second->idata.empty()) {
      lake_topo_idx_ = pt_it->second->idata[lake_patch_idx_] - 1;
    } else {
      lake_topo_idx_ = 0;
    }
    auto ct_it = inputs.find("col_topounit");
    if (ct_it != inputs.end() && !ct_it->second->idata.empty()) {
      lake_topo_idx_ = ct_it->second->idata[lake_col_idx_] - 1;
    }
    auto cg_it = inputs.find("col_gridcell");
    if (cg_it != inputs.end() && !cg_it->second->idata.empty()) {
      lake_grid_idx_ = cg_it->second->idata[lake_col_idx_] - 1;
    } else {
      lake_grid_idx_ = 0;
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
    if (std::fabs(expected) >= 1.0e+35) return; // skip SPVAL
    if (expected == 0.0 && actual == 0.0) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  void expect_spval(double actual, const std::string &name) {
    EXPECT_GT(std::fabs(actual), 1.0e+35)
        << name << ": expected SPVAL but got " << actual;
  }

  // ── Main validation ──
  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("lakehydro", ts);
    auto outputs = reader_->get_outputs("lakehydro", ts);

    // Skip if lakehydro diagnostics not present
    if (inputs.find("h2osno") == inputs.end()) {
      GTEST_SKIP() << "lakehydro diagnostics not found at timestep " << ts;
    }

    const int lc = lake_col_idx_;
    const int lp = lake_patch_idx_;

    // Create data with 1 column, 1 patch, 1 topounit, 1 gridcell
    LakeHydrologyData d(1, 1, 1, 1);
    d.dtime = 1800.0;

    // Mapping: dense index 0 maps to itself
    set_view_1d_int(d.patchColumn, 0, 0);
    set_view_1d_int(d.patchTopounit, 0, 0);
    set_view_1d_int(d.colTopounit, 0, 0);
    set_view_1d_int(d.colGridcell, 0, 0);

    int n2;
    const double *row;

    // ── Topounit forcing ──
    set_view_1d(d.forc_rain, 0, get_1d_at(inputs, "forc_rain", lake_topo_idx_));
    set_view_1d(d.forc_snow, 0, get_1d_at(inputs, "forc_snow", lake_topo_idx_));
    set_view_1d(d.forc_t,    0, get_1d_at(inputs, "forc_t",    lake_topo_idx_));

    // ── Gridcell ──
    set_view_1d(d.qflx_floodg, 0, get_1d_at(inputs, "qflx_floodg", lake_grid_idx_));

    // ── Column 1D inputs ──
    set_view_1d_int(d.snl, 0, get_int_at(inputs, "snl", lc));
    set_view_1d_int(d.do_capsnow, 0, get_int_at(inputs, "do_capsnow", lc));
    set_view_1d(d.h2osno,                0, get_1d_at(inputs, "h2osno", lc));
    set_view_1d(d.snow_depth,            0, get_1d_at(inputs, "snow_depth", lc));
    set_view_1d(d.t_grnd,                0, get_1d_at(inputs, "t_grnd", lc));
    set_view_1d(d.begwb,                 0, get_1d_at(inputs, "begwb", lc));
    set_view_1d(d.h2osoi_liq_depth_intg, 0, get_1d_at(inputs, "h2osoi_liq_depth_intg", lc));
    set_view_1d(d.h2osoi_ice_depth_intg, 0, get_1d_at(inputs, "h2osoi_ice_depth_intg", lc));
    set_view_1d(d.qflx_snomelt,          0, get_1d_at(inputs, "qflx_snomelt", lc));
    set_view_1d(d.qflx_snow_melt,        0, get_1d_at(inputs, "qflx_snow_melt", lc));
    set_view_1d(d.eflx_snomelt,          0, get_1d_at(inputs, "eflx_snomelt", lc));

    // ── Column 2D inputs ──
    row = get_2d_row(inputs, "dz", lc, n2);
    if (row) set_view_2d_row(d.dz, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "z", lc, n2);
    if (row) set_view_2d_row(d.z, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "zi", lc, n2);
    if (row) set_view_2d_row(d.zi, 0, row, NLEVTOT + 1);

    row = get_2d_row(inputs, "h2osoi_liq", lc, n2);
    if (row) set_view_2d_row(d.h2osoi_liq, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "h2osoi_ice", lc, n2);
    if (row) set_view_2d_row(d.h2osoi_ice, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "t_soisno", lc, n2);
    if (row) set_view_2d_row(d.t_soisno, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "frac_iceold", lc, n2);
    if (row) set_view_2d_row(d.frac_iceold, 0, row, NLEVTOT);

    row = get_2d_row(inputs, "snw_rds", lc, n2);
    if (row) set_view_2d_row(d.snw_rds, 0, row, NLEVSNO);

    row = get_2d_row(inputs, "watsat", lc, n2);
    if (row) set_view_2d_row(d.watsat, 0, row, NLEVGRND);

    row = get_2d_row(inputs, "dz_lake", lc, n2);
    if (row) set_view_2d_row(d.dz_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "t_lake", lc, n2);
    if (row) set_view_2d_row(d.t_lake, 0, row, NLEVLAK);

    row = get_2d_row(inputs, "lake_icefrac", lc, n2);
    if (row) set_view_2d_row(d.lake_icefrac, 0, row, NLEVLAK);

    // imelt (stored as 2D real in diagnostic binary, cast to int)
    row = get_2d_row(inputs, "imelt", lc, n2);
    if (row) set_view_2d_int_row_from_double(d.imelt, 0, row, NLEVTOT);

    // ── Patch 1D inputs ──
    set_view_1d(d.qflx_evap_soi,  0, get_1d_at(inputs, "qflx_evap_soi", lp));
    set_view_1d(d.qflx_evap_tot,  0, get_1d_at(inputs, "qflx_evap_tot", lp));
    set_view_1d(d.eflx_sh_tot,    0, get_1d_at(inputs, "eflx_sh_tot", lp));
    set_view_1d(d.eflx_sh_grnd,   0, get_1d_at(inputs, "eflx_sh_grnd", lp));
    set_view_1d(d.eflx_soil_grnd, 0, get_1d_at(inputs, "eflx_soil_grnd", lp));
    set_view_1d(d.eflx_gnet,      0, get_1d_at(inputs, "eflx_gnet", lp));

    // ── Run the kernel ──
    LakeHydrology(d);

    // ── Compare column 1D outputs ──
    expect_near(get_view_1d(d.h2osno, 0),
                get_1d_at(outputs, "h2osno", lc), "h2osno");
    expect_near(get_view_1d(d.snow_depth, 0),
                get_1d_at(outputs, "snow_depth", lc), "snow_depth");
    expect_near(get_view_1d(d.begwb, 0),
                get_1d_at(outputs, "begwb", lc), "begwb");
    expect_near(get_view_1d(d.endwb, 0),
                get_1d_at(outputs, "endwb", lc), "endwb");
    expect_near(get_view_1d(d.frac_sno_eff, 0),
                get_1d_at(outputs, "frac_sno_eff", lc), "frac_sno_eff");
    expect_near(get_view_1d(d.qflx_snomelt, 0),
                get_1d_at(outputs, "qflx_snomelt", lc), "qflx_snomelt");
    expect_near(get_view_1d(d.qflx_snow_melt, 0),
                get_1d_at(outputs, "qflx_snow_melt", lc), "qflx_snow_melt");
    expect_near(get_view_1d(d.eflx_snomelt, 0),
                get_1d_at(outputs, "eflx_snomelt", lc), "eflx_snomelt");
    expect_near(get_view_1d(d.qflx_qrgwl, 0),
                get_1d_at(outputs, "qflx_qrgwl", lc), "qflx_qrgwl");
    expect_near(get_view_1d(d.qflx_runoff, 0),
                get_1d_at(outputs, "qflx_runoff", lc), "qflx_runoff");
    expect_near(get_view_1d(d.qflx_surf, 0),
                get_1d_at(outputs, "qflx_surf", lc), "qflx_surf");
    expect_near(get_view_1d(d.qflx_drain, 0),
                get_1d_at(outputs, "qflx_drain", lc), "qflx_drain");
    expect_near(get_view_1d(d.qflx_top_soil, 0),
                get_1d_at(outputs, "qflx_top_soil", lc), "qflx_top_soil");
    expect_near(get_view_1d(d.qflx_sl_top_soil, 0),
                get_1d_at(outputs, "qflx_sl_top_soil", lc), "qflx_sl_top_soil");
    expect_near(get_view_1d(d.qflx_floodc, 0),
                get_1d_at(outputs, "qflx_floodc", lc), "qflx_floodc");
    expect_near(get_view_1d(d.qflx_infl, 0),
                get_1d_at(outputs, "qflx_infl", lc), "qflx_infl");
    expect_near(get_view_1d(d.snowice, 0),
                get_1d_at(outputs, "snowice", lc), "snowice");
    expect_near(get_view_1d(d.snowliq, 0),
                get_1d_at(outputs, "snowliq", lc), "snowliq");
    expect_near(get_view_1d(d.h2osno_top, 0),
                get_1d_at(outputs, "h2osno_top", lc), "h2osno_top");

    // ── Integer output: snl (exact match) ──
    EXPECT_EQ(get_view_1d_int(d.snl, 0), get_int_at(outputs, "snl", lc))
        << "snl mismatch";

    // ── SPVAL diagnostics ──
    double snot_exp = get_1d_at(outputs, "snot_top", lc);
    if (std::fabs(snot_exp) >= 1.0e+35) {
      expect_spval(get_view_1d(d.snot_top, 0), "snot_top");
    } else {
      expect_near(get_view_1d(d.snot_top, 0), snot_exp, "snot_top");
    }
    double dtdz_exp = get_1d_at(outputs, "dTdz_top", lc);
    if (std::fabs(dtdz_exp) >= 1.0e+35) {
      expect_spval(get_view_1d(d.dTdz_top, 0), "dTdz_top");
    } else {
      expect_near(get_view_1d(d.dTdz_top, 0), dtdz_exp, "dTdz_top");
    }
    double rds_exp = get_1d_at(outputs, "snw_rds_top", lc);
    if (std::fabs(rds_exp) >= 1.0e+35) {
      expect_spval(get_view_1d(d.snw_rds_top, 0), "snw_rds_top");
    } else {
      expect_near(get_view_1d(d.snw_rds_top, 0), rds_exp, "snw_rds_top");
    }
    double sliq_exp = get_1d_at(outputs, "sno_liq_top", lc);
    if (std::fabs(sliq_exp) >= 1.0e+35) {
      expect_spval(get_view_1d(d.sno_liq_top, 0), "sno_liq_top");
    } else {
      expect_near(get_view_1d(d.sno_liq_top, 0), sliq_exp, "sno_liq_top");
    }

    // ── Column 2D: h2osoi_liq ──
    double actual_arr[NLEVTOT];
    get_view_2d_row(d.h2osoi_liq, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "h2osoi_liq", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "h2osoi_liq[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: h2osoi_ice ──
    get_view_2d_row(d.h2osoi_ice, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "h2osoi_ice", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "h2osoi_ice[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: dz ──
    get_view_2d_row(d.dz, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "dz", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "dz[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: z ──
    get_view_2d_row(d.z, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "z", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "z[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: zi ──
    double actual_zi[NLEVTOT + 1];
    get_view_2d_row(d.zi, 0, actual_zi, NLEVTOT + 1);
    row = get_2d_row(outputs, "zi", lc, n2);
    if (row) {
      int nzi = (n2 < NLEVTOT + 1) ? n2 : NLEVTOT + 1;
      for (int j = 0; j < nzi; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_zi[j], row[j],
                      "zi[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: t_soisno ──
    get_view_2d_row(d.t_soisno, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "t_soisno", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "t_soisno[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: snw_rds ──
    double actual_sno[NLEVSNO];
    get_view_2d_row(d.snw_rds, 0, actual_sno, NLEVSNO);
    row = get_2d_row(outputs, "snw_rds", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVSNO; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_sno[j], row[j],
                      "snw_rds[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: frac_iceold ──
    get_view_2d_row(d.frac_iceold, 0, actual_arr, NLEVTOT);
    row = get_2d_row(outputs, "frac_iceold", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVTOT; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_arr[j], row[j],
                      "frac_iceold[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: h2osoi_vol ──
    double actual_vol[NLEVGRND];
    get_view_2d_row(d.h2osoi_vol, 0, actual_vol, NLEVGRND);
    row = get_2d_row(outputs, "h2osoi_vol", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVGRND; ++j) {
        if (std::fabs(row[j]) < 1.0e+35) {
          expect_near(actual_vol[j], row[j],
                      "h2osoi_vol[" + std::to_string(j) + "]");
        }
      }
    }

    // ── Column 2D: t_lake ──
    double actual_lake[NLEVLAK];
    get_view_2d_row(d.t_lake, 0, actual_lake, NLEVLAK);
    row = get_2d_row(outputs, "t_lake", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVLAK; ++j) {
        expect_near(actual_lake[j], row[j],
                    "t_lake[" + std::to_string(j) + "]");
      }
    }

    // ── Column 2D: lake_icefrac ──
    get_view_2d_row(d.lake_icefrac, 0, actual_lake, NLEVLAK);
    row = get_2d_row(outputs, "lake_icefrac", lc, n2);
    if (row) {
      for (int j = 0; j < NLEVLAK; ++j) {
        expect_near(actual_lake[j], row[j],
                    "lake_icefrac[" + std::to_string(j) + "]");
      }
    }

    // ── Patch 1D outputs ──
    expect_near(get_view_1d(d.qflx_prec_grnd, 0),
                get_1d_at(outputs, "qflx_prec_grnd", lp), "qflx_prec_grnd");
    expect_near(get_view_1d(d.qflx_snow_grnd_patch, 0),
                get_1d_at(outputs, "qflx_snow_grnd_patch", lp), "qflx_snow_grnd_patch");
    expect_near(get_view_1d(d.qflx_rain_grnd, 0),
                get_1d_at(outputs, "qflx_rain_grnd", lp), "qflx_rain_grnd");
    expect_near(get_view_1d(d.qflx_evap_grnd, 0),
                get_1d_at(outputs, "qflx_evap_grnd", lp), "qflx_evap_grnd");
    expect_near(get_view_1d(d.qflx_sub_snow, 0),
                get_1d_at(outputs, "qflx_sub_snow", lp), "qflx_sub_snow");
    expect_near(get_view_1d(d.qflx_dew_snow, 0),
                get_1d_at(outputs, "qflx_dew_snow", lp), "qflx_dew_snow");
    expect_near(get_view_1d(d.qflx_dew_grnd, 0),
                get_1d_at(outputs, "qflx_dew_grnd", lp), "qflx_dew_grnd");
    expect_near(get_view_1d(d.qflx_snwcp_ice, 0),
                get_1d_at(outputs, "qflx_snwcp_ice", lp), "qflx_snwcp_ice");
    expect_near(get_view_1d(d.qflx_snwcp_liq, 0),
                get_1d_at(outputs, "qflx_snwcp_liq", lp), "qflx_snwcp_liq");
    expect_near(get_view_1d(d.eflx_sh_tot, 0),
                get_1d_at(outputs, "eflx_sh_tot", lp), "eflx_sh_tot");
    expect_near(get_view_1d(d.eflx_sh_grnd, 0),
                get_1d_at(outputs, "eflx_sh_grnd", lp), "eflx_sh_grnd");
    expect_near(get_view_1d(d.eflx_soil_grnd, 0),
                get_1d_at(outputs, "eflx_soil_grnd", lp), "eflx_soil_grnd");
    expect_near(get_view_1d(d.eflx_gnet, 0),
                get_1d_at(outputs, "eflx_gnet", lp), "eflx_gnet");
    expect_near(get_view_1d(d.eflx_grnd_lake, 0),
                get_1d_at(outputs, "eflx_grnd_lake", lp), "eflx_grnd_lake");
  }
};

// ── Tests at multiple timesteps ──
TEST_F(LakeHydroValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(LakeHydroValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(LakeHydroValidation, Timestep100) { validate_timestep(100); }
TEST_F(LakeHydroValidation, Timestep200) { validate_timestep(200); }

// Every recorded step, stopping at the first that fails. Opt-in
// (ELMXX_LAKE_SWEEP=1): the four fixed steps above are the CTest default,
// and a long probe binary has thousands. The coupled lake twins showed an
// August-September excursion (Stage 6.5); this is how to grade a window.
TEST_F(LakeHydroValidation, SweepAll) {
  if (!std::getenv("ELMXX_LAKE_SWEEP")) {
    GTEST_SKIP() << "set ELMXX_LAKE_SWEEP=1 to replay every recorded step";
  }
  int n = 0;
  for (int ts : reader_->timesteps()) {
    if (reader_->get_outputs("lakehydro", ts).empty()) continue;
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
  std::printf("  lakehydro: replayed %d steps\n", n);
}

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
