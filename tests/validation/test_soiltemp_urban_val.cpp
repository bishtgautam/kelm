/// @file test_soiltemp_urban_val.cpp
/// Data-driven validation test for SoilTemperatureUrban kernel.
///
/// Reads the 2x1_brazil elm_diagnostics.bin binary, identifies urban
/// columns by landunit type, runs SoilTemperatureUrban on each column,
/// and compares outputs against Fortran reference values.
///
/// Diagnostic labels used:
///   soiltemp_in    — inputs (geometry, state, fractions, BCs)
///   soiltemp_therm — snapshot (h2osoi_liq/ice, soil props, thk, lun_itype)
///   soiltemp_mid   — snapshot (tk, cv, hs_*, dhsdT, fn, rvector, t_soisno_solved)
///   soiltemp_out   — outputs (t_soisno, t_h2osfc, t_grnd, xmf, fact)
///   urbanflux_out  — urban outputs (t_building)
///   colmeta        — column topology (itype, col_landunit, filter_urbanl)
///
/// Urban columns are identified by lun_itype ∈ {7,8,9}.
/// Within each urban landunit, 5 columns are ordered:
///   roof(71), sunwall(72), shadewall(73), road_imperv(74), road_perv(75).
///
/// The binary stores 20-element arrays (NLEVSNO + NLEVGRND); the
/// SoilTemperatureData struct uses 21-element arrays (NLEVSNO + 1 + NLEVGRND).
/// The soiltemp_mid:rvector and soiltemp_mid:t_soisno_solved each appear
/// twice per timestep: occurrence 0 = non-urban, occurrence 1 = urban.

#include "DiagnosticReader.h"
#include "private/Constants.h"
#include "private/SoilTemperatureData.h"
#include "private/SoilTemperatureImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#ifndef ELMXX_DIAG_BINARY_PATH
#define ELMXX_DIAG_BINARY_PATH ""
#endif

using namespace elmxx;
using namespace ELMXX;

static constexpr double RTOL = 1.0e-7;

// ── Kokkos helpers (same as non-urban test) ─────────────────────────

template <typename ViewType>
static void set_1d(ViewType view, int idx, typename ViewType::value_type value) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(idx) = value;
  Kokkos::deep_copy(view, h);
}

template <typename ViewType>
static typename ViewType::value_type get_1d(ViewType view, int idx) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(idx);
}

template <typename ViewType>
static void set_2d_row(ViewType view, int row, const double *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) h(row, j) = src[j];
  Kokkos::deep_copy(view, h);
}

template <typename ViewType>
static void get_2d_row(ViewType view, int row, double *dst, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j) dst[j] = h(row, j);
}

// ── 20→21 layer conversion ──────────────────────────────────────────

template <typename ViewType>
static void set_2d_row_20to21(ViewType view, int row,
                              const double *src20, double ssw_val) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < NLEVSNO; ++j) h(row, j) = src20[j];
  h(row, NLEVSNO) = ssw_val;
  for (int j = 0; j < NLEVGRND; ++j)
    h(row, NLEVSNO + 1 + j) = src20[NLEVSNO + j];
  Kokkos::deep_copy(view, h);
}

template <typename ViewType>
static void set_zi_21to22(ViewType view, int row, const double *src21) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j <= NLEVSNO; ++j) h(row, j) = src21[j];
  h(row, NLEVSNO + 1) = src21[NLEVSNO];
  for (int j = NLEVSNO + 1; j < NLEVSNO + 1 + NLEVGRND; ++j)
    h(row, j + 1) = src21[j];
  Kokkos::deep_copy(view, h);
}

// ── Urban column info ───────────────────────────────────────────────

struct UrbanColInfo {
  int diag_idx;    // index into soiltemp_* arrays (filter_nolakec ordering)
  int col_itype;   // ICOL_ROOF..ICOL_ROAD_PERV (71..75)
  int lun_itype;   // ISTURB_TBD/HD/MD (7/8/9)
  int lun_idx;     // index of this column's urban landunit in filter_urbanl
};

// ── Test fixture ─────────────────────────────────────────────────────

class SoilTempUrbanValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline std::vector<UrbanColInfo> urban_cols_;
  // Map: urban landunit index → t_building output index in urbanflux_out
  static inline std::map<int, int> urbanl_to_fluxidx_;

  static void SetUpTestSuite() {
    std::string path = ELMXX_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // ── Identify urban columns ──
    // lun_itype from soiltemp_therm tells us which columns are urban.
    // Within each group of 5 consecutive urban columns sharing the same
    // lun_itype, assign col_itype = 71 + position (0-indexed).
    const auto &lun_rec = reader_->get(1, "soiltemp_therm:lun_itype");

    // Also build mapping from column to its urbanl index.
    // We need col_landunit from colmeta to map columns → landunits,
    // and filter_urbanl to know which landunits are urban.
    std::vector<int32_t> col_landunit;
    std::vector<int32_t> filter_urbanl;
    try {
      col_landunit = reader_->get_col_landunit();
      filter_urbanl = reader_->get_filter_urbanl();
    } catch (...) {
      // If topology data is unavailable, we'll still identify columns
      // by grouping.
    }

    // Build set of urban landunit indices for quick lookup
    std::map<int, int> urbanl_idx_map; // landunit_index → position in filter_urbanl
    for (int i = 0; i < static_cast<int>(filter_urbanl.size()); ++i) {
      urbanl_idx_map[filter_urbanl[i]] = i;
    }

    int group_pos = 0;
    int prev_lun = -1;
    for (int c = 0; c < static_cast<int>(lun_rec.idata.size()); ++c) {
      const int lt = lun_rec.idata[c];
      if (lt == ISTURB_TBD || lt == ISTURB_HD || lt == ISTURB_MD) {
        // Track position within urban landunit group
        if (lt == prev_lun && group_pos < 4) {
          group_pos++;
        } else {
          group_pos = 0;
        }
        prev_lun = lt;

        UrbanColInfo info;
        info.diag_idx = c;
        info.col_itype = ICOL_ROOF + group_pos; // 71 + 0..4
        info.lun_itype = lt;
        info.lun_idx = -1;

        // Find urban landunit index
        if (!col_landunit.empty() && c < static_cast<int>(col_landunit.size())) {
          int li = col_landunit[c];
          auto it = urbanl_idx_map.find(li);
          if (it != urbanl_idx_map.end()) {
            info.lun_idx = it->second;
          }
        }

        urban_cols_.push_back(info);
      } else {
        group_pos = 0;
        prev_lun = -1;
      }
    }

    if (urban_cols_.empty()) {
      reader_.reset();
    }
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Diagnostic binary not available or no urban columns";
    }
  }

  // ── Record access helpers ──

  static double get_1d_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0.0;
    return it->second->data1d[idx];
  }

  static const double *get_2d_row_ptr(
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

  static double snap_1d(int ts, const std::string &label, int idx) {
    const auto &rec = reader_->get(ts, label);
    return rec.data1d[idx];
  }

  static const double *snap_2d_row(int ts, const std::string &label,
                                   int row_idx, int &n2) {
    const auto &rec = reader_->get(ts, label);
    n2 = rec.n2;
    return &rec.data2d[row_idx * n2];
  }

  static int snap_int(int ts, const std::string &label, int idx) {
    const auto &rec = reader_->get(ts, label);
    return rec.idata[idx];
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

  // ── Get t_building for an urban column ──
  //
  // For nonroad columns (roof/wall), back-calculate t_building from the
  // diagnostic intermediate fn at the bottom urban layer:
  //   fn = tk * (T_building - CNFAC * T_bottom) / dzp
  //   => T_building = fn * dzp / tk + CNFAC * T_bottom
  //
  // For road columns, t_building is not used by the kernel (standard
  // heat diffusion), so return a default.

  double get_t_building(int ts, const UrbanColInfo &info) {
    const bool is_nonroad = (info.col_itype >= ICOL_ROOF &&
                             info.col_itype <= ICOL_SHADEWALL);
    if (!is_nonroad) return 293.15; // not used for roads

    const int ci = info.diag_idx;
    // Binary index for the bottom urban soil layer:
    //   soil layer NLEVURB-1 (0-indexed) = binary index NLEVSNO-1 + NLEVURB = 9
    const int jbot_bin = NLEVSNO - 1 + NLEVURB; // = 9

    // fn and tk at the bottom urban layer
    int n2 = 0;
    const double *fn_row = snap_2d_row(ts, "soiltemp_mid:fn", ci, n2);
    const double *tk_row = snap_2d_row(ts, "soiltemp_mid:tk", ci, n2);

    // Input temperature at the bottom urban layer
    auto inputs = reader_->get_inputs("soiltemp", ts);
    const double *t_row = get_2d_row_ptr(inputs, "t_soisno", ci, n2);
    const double *zi_row = get_2d_row_ptr(inputs, "zi", ci, n2);
    const double *z_row = get_2d_row_ptr(inputs, "z", ci, n2);

    if (!fn_row || !tk_row || !t_row || !zi_row || !z_row) return 293.15;

    const double fn_bot = fn_row[jbot_bin];
    const double tk_bot = tk_row[jbot_bin];
    const double t_bot  = t_row[jbot_bin];
    // zi in binary: 21 elements = zi(-5)..zi(15)
    // zi at bottom of soil layer NLEVURB = zi(NLEVURB) in Fortran
    //   = zi[NLEVURB + NLEVSNO] in binary = zi[10]
    const double zi_bot = zi_row[NLEVURB + NLEVSNO]; // zi[10]
    const double z_bot  = z_row[jbot_bin];            // z[9]
    const double dzp = zi_bot - z_bot;

    if (std::fabs(tk_bot) < 1.0e-30 || dzp < 1.0e-10) return 293.15;

    // T_building = fn * dzp / tk + CNFAC * T
    return fn_bot * dzp / tk_bot + CNFAC * t_bot;
  }

  // ── Main validation ──

  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto inputs  = reader_->get_inputs("soiltemp", ts);
    auto outputs = reader_->get_outputs("soiltemp", ts);

    for (const auto &info : urban_cols_) {
      const int ci = info.diag_idx;

      // Create data for 1 column
      SoilTemperatureData d(1, 1800.0);

      int n2 = 0;
      const double *row = nullptr;

      // ── 1D inputs from soiltemp_in ──
      const int snl_val = get_int_at(inputs, "snl", ci);
      set_1d(d.snl, 0, snl_val);

      const double t_h2osfc_val = get_1d_at(inputs, "t_h2osfc", ci);
      set_1d(d.t_h2osfc, 0, t_h2osfc_val);

      const double h2osfc_val = get_1d_at(inputs, "h2osfc", ci);
      set_1d(d.h2osfc, 0, h2osfc_val);

      const double dz_h2osfc_val = h2osfc_val / 1000.0; // mm → m
      set_1d(d.dz_h2osfc, 0, dz_h2osfc_val);

      set_1d(d.frac_sno_eff, 0, get_1d_at(inputs, "frac_sno_eff", ci));
      set_1d(d.frac_h2osfc, 0, get_1d_at(inputs, "frac_h2osfc", ci));
      set_1d(d.eflx_bot, 0, get_1d_at(inputs, "eflx_bot", ci));
      set_1d(d.h2osno, 0, 0.0); // tropical: no significant snow

      // ── 2D inputs from soiltemp_in (20→21) ──
      row = get_2d_row_ptr(inputs, "dz", ci, n2);
      if (row) set_2d_row_20to21(d.dz, 0, row, dz_h2osfc_val);

      row = get_2d_row_ptr(inputs, "z", ci, n2);
      if (row) set_2d_row_20to21(d.z, 0, row, 0.5 * dz_h2osfc_val);

      row = get_2d_row_ptr(inputs, "zi", ci, n2);
      if (row) set_zi_21to22(d.zi, 0, row);

      row = get_2d_row_ptr(inputs, "t_soisno", ci, n2);
      if (row) set_2d_row_20to21(d.t_soisno, 0, row, t_h2osfc_val);

      // ── 2D state from soiltemp_therm (20→21) ──
      row = snap_2d_row(ts, "soiltemp_therm:h2osoi_liq", ci, n2);
      {
        const double ssw_liq = h2osfc_val;
        set_2d_row_20to21(d.h2osoi_liq, 0, row, ssw_liq);
      }

      row = snap_2d_row(ts, "soiltemp_therm:h2osoi_ice", ci, n2);
      set_2d_row_20to21(d.h2osoi_ice, 0, row, 0.0);

      // ── Soil properties from soiltemp_therm (15-element) ──
      row = snap_2d_row(ts, "soiltemp_therm:watsat", ci, n2);
      if (row) set_2d_row(d.watsat, 0, row, NLEVGRND);

      row = snap_2d_row(ts, "soiltemp_therm:tkmg", ci, n2);
      if (row) set_2d_row(d.tkmg, 0, row, NLEVGRND);

      row = snap_2d_row(ts, "soiltemp_therm:tkdry", ci, n2);
      if (row) set_2d_row(d.tkdry, 0, row, NLEVGRND);

      row = snap_2d_row(ts, "soiltemp_therm:tksatu", ci, n2);
      if (row) set_2d_row(d.tksatu, 0, row, NLEVGRND);

      row = snap_2d_row(ts, "soiltemp_therm:csol", ci, n2);
      if (row) set_2d_row(d.csol, 0, row, NLEVGRND);

      const int nlevbed_val = snap_int(ts, "soiltemp_therm:nlevbed", ci);
      set_1d(d.nlevbed, 0, nlevbed_val);

      // sucsat and bsw: safe defaults (only for supercooled water, T < TFRZ)
      {
        double sucsat_default[NLEVGRND], bsw_default[NLEVGRND];
        for (int j = 0; j < NLEVGRND; ++j) {
          sucsat_default[j] = 100.0;
          bsw_default[j] = 5.0;
        }
        set_2d_row(d.sucsat, 0, sucsat_default, NLEVGRND);
        set_2d_row(d.bsw, 0, bsw_default, NLEVGRND);
      }

      // ── Column type / flags ──
      set_1d(d.col_itype, 0, info.col_itype);
      set_1d(d.lun_itype, 0, info.lun_itype);
      set_1d(d.col_is_soil, 0, 0);  // urban columns are not soil
      set_1d(d.col_is_crop, 0, 0);  // urban columns are not crop

      // ── Urban thermal overrides: thk from soiltemp_therm:thk ──
      // soiltemp_therm:thk has 15 soil values; extract first NLEVURB
      {
        row = snap_2d_row(ts, "soiltemp_therm:thk", ci, n2);
        double thk_urb[NLEVURB];
        for (int j = 0; j < NLEVURB; ++j) {
          thk_urb[j] = (row && j < n2) ? row[j] : 1.0;
        }
        set_2d_row(d.thk_urban, 0, thk_urb, NLEVURB);
      }

      // ── Urban cv override: from soiltemp_mid:cv ──
      // soiltemp_mid:cv has 20 elements (snow[0..4] + soil[5..19])
      // Extract soil layers 0..NLEVURB-1 → binary indices 5..9
      {
        row = snap_2d_row(ts, "soiltemp_mid:cv", ci, n2);
        double cv_urb[NLEVURB];
        for (int j = 0; j < NLEVURB; ++j) {
          int bin_idx = NLEVSNO + j; // binary index for soil layer j
          cv_urb[j] = (row && bin_idx < n2) ? row[bin_idx] : 1.0e6;
        }
        set_2d_row(d.cv_urban, 0, cv_urb, NLEVURB);
      }

      // ── t_building ──
      const double t_building_val = get_t_building(ts, info);
      set_1d(d.t_building, 0, t_building_val);

      // ── Surface BCs from soiltemp_mid (already with urban overrides) ──
      set_1d(d.hs_soil, 0, snap_1d(ts, "soiltemp_mid:hs_soil", ci));
      set_1d(d.hs_top_snow, 0, snap_1d(ts, "soiltemp_mid:hs_top_snow", ci));
      set_1d(d.hs_h2osfc, 0, snap_1d(ts, "soiltemp_mid:hs_h2osfc", ci));
      set_1d(d.dhsdT, 0, snap_1d(ts, "soiltemp_mid:dhsdT", ci));

      // sabg_lyr: zero (tropical, no snow)
      {
        double sabg_zero[NLEVTOT_P1];
        for (int j = 0; j < NLEVTOT_P1; ++j) sabg_zero[j] = 0.0;
        set_2d_row(d.sabg_lyr, 0, sabg_zero, NLEVTOT_P1);
      }

      // ── Run the kernel ──
      Kokkos::parallel_for("SoilTempUrban", 1,
          KOKKOS_LAMBDA(const int i) {
            SoilTemperatureUrban(i, d);
          });
      Kokkos::fence();

      // ── Column label for messages ──
      const std::string col_tag = "col=" + std::to_string(ci) +
                                  "_type=" + std::to_string(info.col_itype);

      // ── Compare 1D outputs ──
      expect_near(get_1d(d.t_h2osfc_out, 0),
                  get_1d_at(outputs, "t_h2osfc", ci),
                  col_tag + ":t_h2osfc");
      expect_near(get_1d(d.xmf, 0),
                  get_1d_at(outputs, "xmf", ci),
                  col_tag + ":xmf");

      // ── Compare 2D output: t_soisno (21→20 mapping) ──
      {
        double actual21[NLEVTOT_P1];
        get_2d_row(d.t_soisno_out, 0, actual21, NLEVTOT_P1);

        row = get_2d_row_ptr(outputs, "t_soisno", ci, n2);
        if (row) {
          // Snow layers
          for (int j = 0; j < NLEVSNO; ++j) {
            if (std::fabs(row[j]) < 1.0e+35) {
              expect_near(actual21[j], row[j],
                          col_tag + ":t_soisno_sno[" + std::to_string(j) + "]");
            }
          }
          // Soil layers: only check up to active layers
          const int nlev_check = (info.col_itype <= ICOL_SHADEWALL)
                               ? NLEVURB : NLEVGRND;
          for (int j = 0; j < nlev_check; ++j) {
            if (std::fabs(row[NLEVSNO + j]) < 1.0e+35) {
              expect_near(actual21[NLEVSNO + 1 + j], row[NLEVSNO + j],
                          col_tag + ":t_soisno_soil[" + std::to_string(j) + "]");
            }
          }
        }
      }

      // ── Compare 2D output: fact ──
      {
        double actual21[NLEVTOT_P1];
        get_2d_row(d.fact_out, 0, actual21, NLEVTOT_P1);

        row = get_2d_row_ptr(outputs, "fact", ci, n2);
        if (row) {
          for (int j = 0; j < NLEVSNO; ++j) {
            if (std::fabs(row[j]) < 1.0e+35) {
              expect_near(actual21[j], row[j],
                          col_tag + ":fact_sno[" + std::to_string(j) + "]");
            }
          }
          const int nlev_check = (info.col_itype <= ICOL_SHADEWALL)
                               ? NLEVURB : NLEVGRND;
          for (int j = 0; j < nlev_check; ++j) {
            if (std::fabs(row[NLEVSNO + j]) < 1.0e+35) {
              expect_near(actual21[NLEVSNO + 1 + j], row[NLEVSNO + j],
                          col_tag + ":fact_soil[" + std::to_string(j) + "]");
            }
          }
        }
      }
    }
  }
};

// ── Tests at multiple timesteps ──

TEST_F(SoilTempUrbanValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(SoilTempUrbanValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(SoilTempUrbanValidation, Timestep100) { validate_timestep(100); }
TEST_F(SoilTempUrbanValidation, Timestep200) { validate_timestep(200); }

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
