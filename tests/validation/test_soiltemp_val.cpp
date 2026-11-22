/// @file test_soiltemp_val.cpp
/// Data-driven validation test for SoilTemperatureNonUrban kernel.
///
/// Reads the 2x1_brazil elm_diagnostics.bin binary, identifies non-urban
/// columns by landunit type, runs SoilTemperatureNonUrban on each column,
/// and compares all outputs against Fortran reference values.
///
/// Diagnostic labels used:
///   soiltemp_in    — inputs (geometry, state, fractions, BCs)
///   soiltemp_therm — snapshot (h2osoi_liq/ice, soil props, lun_itype, nlevbed)
///   soiltemp_mid   — snapshot (surface BCs: hs_*, dhsdT)
///   soiltemp_out   — outputs (t_soisno, t_h2osfc, t_grnd, xmf, fact)
///
/// The binary stores 20-element arrays (NLEVSNO + NLEVGRND) while the
/// SoilTemperatureData struct uses 21-element arrays (NLEVSNO + 1(SSW) + NLEVGRND).
/// Helper functions handle the 20 ↔ 21 mapping.

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/SoilTemperatureData.h"
#include "biogeophys/SoilTemperatureImpl.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#ifndef KELM_DIAG_BINARY_PATH
#define KELM_DIAG_BINARY_PATH ""
#endif

using namespace kelm;
using namespace KELM;

// Relative tolerance for floating-point comparison.
// The algorithm does a pentadiagonal solve + phase change + ground T
// computation, so FP differences can accumulate.
static constexpr double RTOL = 1.0e-7;

// ── Kokkos view helpers (shared) ─────────────────────────────────────

#include "KokkosViewHelpers.h"

using kv::set_1d;
using kv::get_1d;
using kv::set_2d_row;
using kv::get_2d_row;
using kv::set_2d_row_20to21;
using kv::set_zi_21to22;

// ── Test fixture ─────────────────────────────────────────────────────

class SoilTempValidation : public ::testing::Test {
protected:
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline std::vector<int> nourban_col_indices_;

  static void SetUpTestSuite() {
    std::string path = KELM_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Identify non-urban columns from soiltemp_therm:lun_itype at timestep 1
    const auto &lun_rec = reader_->get(1, "soiltemp_therm:lun_itype");
    for (int c = 0; c < static_cast<int>(lun_rec.idata.size()); ++c) {
      const int lt = lun_rec.idata[c];
      // Non-urban, non-lake: ISTSOIL(1), ISTCROP(2), ISTWET(6), and the
      // glacier ISTICE(3), whose thermal properties take ELM's istice branch.
      if (lt == ISTSOIL || lt == ISTCROP || lt == ISTWET || lt == ISTICE) {
        nourban_col_indices_.push_back(c);
      }
    }
    if (nourban_col_indices_.empty()) {
      reader_.reset();
    }
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Diagnostic binary not available or no non-urban columns";
    }
  }

  // ── Record access helpers ──

  /// Get 1D double from an input/output map.
  static double get_1d_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0.0;
    return it->second->data1d[idx];
  }

  /// Get 2D row from an input/output map.
  static const double *get_2d_row_ptr(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int row_idx, int &n2) {
    auto it = records.find(varname);
    if (it == records.end()) { n2 = 0; return nullptr; }
    n2 = it->second->n2;
    return &it->second->data2d[row_idx * n2];
  }

  /// Get int from an input/output map.
  static int get_int_at(
      const std::map<std::string, const DiagRecord *> &records,
      const std::string &varname, int idx) {
    auto it = records.find(varname);
    if (it == records.end()) return 0;
    return it->second->idata[idx];
  }

  /// Get 1D double from a snapshot record.
  static double snap_1d(int ts, const std::string &label, int idx) {
    const auto &rec = reader_->get(ts, label);
    return rec.data1d[idx];
  }

  /// Get 2D row pointer from a snapshot record.
  static const double *snap_2d_row(int ts, const std::string &label,
                                   int row_idx, int &n2) {
    const auto &rec = reader_->get(ts, label);
    n2 = rec.n2;
    return &rec.data2d[row_idx * n2];
  }

  /// Get int from a snapshot record.
  static int snap_int(int ts, const std::string &label, int idx) {
    const auto &rec = reader_->get(ts, label);
    return rec.idata[idx];
  }

  /// Compare two values with relative tolerance.
  void expect_near(double actual, double expected, const std::string &name,
                   double rtol = RTOL) {
    if (std::fabs(expected) >= 1.0e+35) return; // skip sentinel values
    if (expected == 0.0 && actual == 0.0) return;
    double denom = std::max(std::fabs(expected), 1.0e-30);
    double relerr = std::fabs(actual - expected) / denom;
    EXPECT_LT(relerr, rtol)
        << name << ": actual=" << actual << " expected=" << expected
        << " relerr=" << relerr;
  }

  // ── Main validation ──

  /// Build one column's inputs from the recorded snapshots and run the kernel.
  ///
  /// Split out of validate_timestep so the sweep below can drive the SAME
  /// setup without duplicating it -- two copies of a 120-line input mapping
  /// would drift, and the one that drifted would be the one still passing.
  SoilTemperatureData run_column(int ts, int ci) {
    auto inputs  = reader_->get_inputs("soiltemp", ts);
    {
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

      // h2osno from canhydro_out, which is the value SoilTemperature sees:
      // CanopyHydrology runs earlier in the step and nothing between them
      // changes snow mass.
      //
      // This used to be hardcoded to 0 "for tropical case". That was true of
      // the brazil twins and false the moment a case with snow was used --
      // snl = -4 with h2osno = 0 is snow layers carrying no mass, which is
      // not a small error, it is a singular heat capacity. It produced
      // temperatures of -2e39 K.
      set_1d(d.h2osno, 0, snap_1d(ts, "canhydro_out:h2osno", ci));

      // ── 2D inputs from soiltemp_in (20-element → 21-element) ──
      row = get_2d_row_ptr(inputs, "dz", ci, n2);
      if (row) set_2d_row_20to21(d.dz, 0, row, dz_h2osfc_val);

      row = get_2d_row_ptr(inputs, "z", ci, n2);
      if (row) set_2d_row_20to21(d.z, 0, row, 0.5 * dz_h2osfc_val);

      row = get_2d_row_ptr(inputs, "zi", ci, n2);
      if (row) set_zi_21to22(d.zi, 0, row);

      row = get_2d_row_ptr(inputs, "t_soisno", ci, n2);
      if (row) set_2d_row_20to21(d.t_soisno, 0, row, t_h2osfc_val);

      // ── 2D state from soiltemp_therm (snapshot, 20-element → 21-element) ──
      row = snap_2d_row(ts, "soiltemp_therm:h2osoi_liq", ci, n2);
      {
        // SSW liquid = h2osfc converted to kg/m² (h2osfc is already in mm = kg/m²)
        const double ssw_liq = h2osfc_val;
        set_2d_row_20to21(d.h2osoi_liq, 0, row, ssw_liq);
      }

      row = snap_2d_row(ts, "soiltemp_therm:h2osoi_ice", ci, n2);
      set_2d_row_20to21(d.h2osoi_ice, 0, row, 0.0); // SSW ice = 0

      // ── Soil properties from soiltemp_therm (15-element, no conversion) ──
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

      // sucsat and bsw, from cantemp_in.
      //
      // These feed PhaseChangeBeta's supercooled-water term, which only
      // activates below freezing. They used to be hardcoded to 100 and 5 with
      // the note "for tropical Brazil, soil temperatures are well above
      // freezing" -- true there, and false in any case that actually freezes,
      // which is exactly the case that exercises the code they feed.
      row = snap_2d_row(ts, "cantemp_in:sucsat", ci, n2);
      if (row) set_2d_row(d.sucsat, 0, row, NLEVGRND);

      row = snap_2d_row(ts, "cantemp_in:bsw", ci, n2);
      if (row) set_2d_row(d.bsw, 0, row, NLEVGRND);

      // Column type and flags: derive from lun_itype
      const int lun_itype_val = snap_int(ts, "soiltemp_therm:lun_itype", ci);
      // ELM's col_pp%itype is 1 on a soil column and the landunit type (3) on
      // a glacier column.
      set_1d(d.col_itype, 0, (lun_itype_val == ISTSOIL) ? 1
                             : (lun_itype_val == ISTICE) ? ISTICE : 0);
      set_1d(d.lun_itype, 0, lun_itype_val);
      set_1d(d.col_is_soil, 0, (lun_itype_val == ISTSOIL) ? 1 : 0);
      set_1d(d.col_is_crop, 0, (lun_itype_val == ISTCROP) ? 1 : 0);

      // ── Surface BCs from soiltemp_mid (snapshot) ──
      set_1d(d.hs_soil, 0, snap_1d(ts, "soiltemp_mid:hs_soil", ci));
      set_1d(d.hs_top_snow, 0, snap_1d(ts, "soiltemp_mid:hs_top_snow", ci));
      set_1d(d.hs_h2osfc, 0, snap_1d(ts, "soiltemp_mid:hs_h2osfc", ci));
      set_1d(d.dhsdT, 0, snap_1d(ts, "soiltemp_mid:dhsdT", ci));

      // sabg_lyr, the per-layer absorbed solar the snowpack needs.
      //
      // SoilTemperature reads the COLUMN-mean sabg_lyr_col, which ELM does not
      // record; only the patch-level surfrad_out:sabg_lyr is in the binary. So
      // it is rebuilt here by the same weighted reduction the ground heat flux
      // port does (and which is validated to 5.7e-14):
      //     sabg_lyr_col(j) = sum_p sabg_lyr(p,j) * wtcol(p)
      //
      // This used to be hardcoded to 0, correct only while there was no snow.
      // With a snowpack it is the entire radiative heating of the pack.
      {
        double sabg_col[NLEVTOT_P1];
        for (int j = 0; j < NLEVTOT_P1; ++j) sabg_col[j] = 0.0;

        const auto &sl = reader_->get(ts, "surfrad_out:sabg_lyr");
        const auto &wt = reader_->get(ts, "soilflx_in:wtcol").data1d;
        const auto &pfti = reader_->get(ts, "soilflx_in:col_pfti").idata;
        const auto &npft = reader_->get(ts, "soilflx_in:col_npfts").idata;

        const int nsnw = sl.n2;                 // 6 = -nlevsno+1 .. 1
        for (int k = 0; k < npft[ci]; ++k) {
          const int pp = pfti[ci] - 1 + k;      // pfti is 1-based
          for (int j = 0; j < nsnw; ++j) {
            // record index j is ELM layer j-nlevsno+1; snow layers map to
            // slots 0..4 and soil layer 1 to slot 6, past the SSW node.
            const int slot = (j < NLEVSNO) ? j : (NLEVSNO + 1);
            sabg_col[slot] += sl.data2d[pp * nsnw + j] * wt[pp];
          }
        }
        set_2d_row(d.sabg_lyr, 0, sabg_col, NLEVTOT_P1);
      }


      // ── Run the kernel ──
      Kokkos::parallel_for("SoilTempNonUrban", 1,
          KOKKOS_LAMBDA(const int i) {
            SoilTemperatureNonUrban(i, d);
          });
      Kokkos::fence();

      return d;
    }
  }

  // ── Main validation ──

  void validate_timestep(int ts) {
    ASSERT_NE(reader_, nullptr);

    auto outputs = reader_->get_outputs("soiltemp", ts);
    int n2 = 0;
    const double *row = nullptr;

    for (int ci : nourban_col_indices_) {
      SoilTemperatureData d = run_column(ts, ci);

      // ── COLUMN ID for error messages ──
      const std::string col_tag = "col=" + std::to_string(ci);

      // ── Compare 1D outputs ──
      // NOTE: soiltemp_out:t_grnd in the diagnostic binary is the INPUT
      // t_grnd (not updated by SoilTemperature), so we skip that comparison.
      // Our kernel correctly computes t_grnd from solved temperatures.
      expect_near(get_1d(d.t_h2osfc_out, 0),
                  get_1d_at(outputs, "t_h2osfc", ci),
                  col_tag + ":t_h2osfc");
      expect_near(get_1d(d.xmf, 0),
                  get_1d_at(outputs, "xmf", ci),
                  col_tag + ":xmf");

      // ── Compare 2D output: t_soisno (21 → 20 mapping) ──
      {
        double actual21[NLEVTOT_P1];
        get_2d_row(d.t_soisno_out, 0, actual21, NLEVTOT_P1);

        row = get_2d_row_ptr(outputs, "t_soisno", ci, n2);
        if (row) {
          // Snow layers: actual21[0..4] vs binary[0..4]
          for (int j = 0; j < NLEVSNO; ++j) {
            if (std::fabs(row[j]) < 1.0e+35) {
              expect_near(actual21[j], row[j],
                          col_tag + ":t_soisno_sno[" + std::to_string(j) + "]");
            }
          }
          // Soil layers: actual21[6..20] vs binary[5..19]
          for (int j = 0; j < NLEVGRND; ++j) {
            if (std::fabs(row[NLEVSNO + j]) < 1.0e+35) {
              expect_near(actual21[NLEVSNO + 1 + j], row[NLEVSNO + j],
                          col_tag + ":t_soisno_soil[" + std::to_string(j) + "]");
            }
          }
        }
      }

      // ── Compare 2D outputs: h2osoi_liq / h2osoi_ice (21 → 20 mapping) ──
      //
      // C1. These are the WATER results of phase change, and until now nothing
      // checked them. The test verified t_soisno and xmf -- the temperature and
      // the ENERGY of the phase change -- and inferred that the mass transfer
      // between ice and liquid must therefore be right. It does not follow: xmf
      // is a column sum, so a melt attributed to the wrong LAYER conserves
      // energy exactly and still leaves the wrong layer wet. Everything
      // downstream (SnowHydrology, infiltration, the next step's heat capacity)
      // reads the per-layer water, not xmf.
      for (int which = 0; which < 2; ++which) {
        const char *nm = (which == 0) ? "h2osoi_liq" : "h2osoi_ice";
        double actual21[NLEVTOT_P1];
        get_2d_row(which == 0 ? d.h2osoi_liq_out : d.h2osoi_ice_out,
                   0, actual21, NLEVTOT_P1);

        row = get_2d_row_ptr(outputs, nm, ci, n2);
        if (!row) continue;

        // Snow layers: slots 0..4 map straight across.
        for (int j = 0; j < NLEVSNO; ++j) {
          if (std::fabs(row[j]) < 1.0e+35) {
            expect_near(actual21[j], row[j],
                        col_tag + ":" + nm + "_sno[" + std::to_string(j) + "]");
          }
        }
        // Soil layers: slot NLEVSNO+1+j, stepping over the SSW node at 5.
        for (int j = 0; j < NLEVGRND; ++j) {
          if (std::fabs(row[NLEVSNO + j]) < 1.0e+35) {
            expect_near(actual21[NLEVSNO + 1 + j], row[NLEVSNO + j],
                        col_tag + ":" + nm + "_soil[" + std::to_string(j) + "]");
          }
        }
      }

      // ── Compare 2D output: qflx_snofrz_lyr (snow layers only) ──
      //
      // The re-freezing input SnowAge_grain needs. It is derived here rather
      // than carried, so it gets checked here rather than trusted.
      {
        double frz[NLEVSNO];
        get_2d_row(d.qflx_snofrz_lyr, 0, frz, NLEVSNO);
        row = get_2d_row_ptr(outputs, "qflx_snofrz_lyr", ci, n2);
        if (row) {
          for (int j = 0; j < NLEVSNO; ++j) {
            if (std::fabs(row[j]) < 1.0e+35) {
              expect_near(frz[j], row[j],
                          col_tag + ":qflx_snofrz_lyr[" + std::to_string(j) + "]");
            }
          }
        }
      }

      // ── Compare 2D output: fact (21 → 20 mapping) ──
      {
        double actual21[NLEVTOT_P1];
        get_2d_row(d.fact_out, 0, actual21, NLEVTOT_P1);

        row = get_2d_row_ptr(outputs, "fact", ci, n2);
        if (row) {
          // Snow layers
          for (int j = 0; j < NLEVSNO; ++j) {
            if (std::fabs(row[j]) < 1.0e+35) {
              expect_near(actual21[j], row[j],
                          col_tag + ":fact_sno[" + std::to_string(j) + "]");
            }
          }
          // Soil layers
          for (int j = 0; j < NLEVGRND; ++j) {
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

// ── Sweep over every recorded timestep ──
//
// WHY THIS EXISTS ALONGSIDE THE PINNED TIMESTEPS BELOW.
//
// 1. FOUR TIMESTEPS IS NOT A PROFILE. The pinned tests sample 10, 50, 100 and
//    200. This sweeps every step the binary holds, which is where a drift that
//    only shows after the wave has penetrated would appear.
//
// 2. RELATIVE ERROR AGAINST AN ABSOLUTE TEMPERATURE CANNOT FAIL WHERE IT
//    MATTERS. A soil temperature is ~274 K, so RTOL = 1e-7 permits 2.7e-5 K of
//    error -- while the deep layers this column actually resolves sit ~1e-6 K
//    above their initial condition. Those layers could be entirely wrong and
//    every relative check would still pass. So this reports, and asserts on,
//    the ABSOLUTE error in kelvin, and separately reports the error as a
//    fraction of how much the layer moved during the step, which is the signal.
TEST_F(SoilTempValidation, SweepAllTimesteps) {
  ASSERT_NE(reader_, nullptr);

  double worst_t = 0.0, worst_h2osfc = 0.0, worst_frac = 0.0;
  double frac_moved = 0.0, frac_diff = 0.0;
  int frac_step = -1, frac_col = -1, frac_layer = -1;
  int worst_step = -1, worst_col = -1, worst_layer = -1;
  // Per layer, so the shape of the disagreement is visible rather than just
  // its maximum: a solve that is wrong is wrong where the physics is active,
  // and round-off accumulates where it is not.
  double by_layer[NLEVSNO + NLEVGRND] = {0.0};
  double moved_by_layer[NLEVSNO + NLEVGRND] = {0.0};
  // Worst error grouped by snow-layer count. If the solve is fine without
  // snow and diverges with it, that separates a snow-path bug from anything
  // else in one number per group.
  double by_snl[6] = {0.0};
  int    n_snl[6]  = {0};
  // Split by whether anything froze this step. The brazil twins never freeze,
  // so PhaseChange has never been exercised; if the error lives entirely in
  // the freezing steps, that is the branch at fault.
  double worst_frozen = 0.0, worst_unfrozen = 0.0;
  int    n_frozen = 0, n_unfrozen = 0;
  // snl == 0 does NOT mean "no snow": a pack too thin to justify a layer is
  // carried as h2osno on a layerless column, and ELM handles it with a
  // separate thin-snow branch (SoilTemperatureImpl:107, :613, :656). Lumping
  // those steps in with bare ground hides which branch is at fault.
  // fn is the pre-solve heat flux. It is 20-wide, the same layout as
  // t_soisno, so it maps to the 21-wide solved layout unambiguously -- unlike
  // rvector and t_soisno_solved, whose node ordering differs between the two
  // models and must be established from ELM's assembly before comparing.
  double worst_fn = 0.0;
  int    fn_ts = -1, fn_layer = -1;
  double fn_ref = 0.0, fn_got = 0.0;
  // Same, restricted to columns with no snow of any kind. That is the minimal
  // reproduction: if fn is exact there, the pre-solve fluxes are right and the
  // fault is downstream in the matrix, the solve, or phase change.
  double fn_bare = 0.0; int fn_bare_layer = -1, fn_bare_ts = -1;
  double fn_bare_ref = 0.0, fn_bare_got = 0.0;
  double worst_thin = 0.0, worst_bare = 0.0;
  int    n_thin = 0, n_bare = 0;
  int    first_bad_ts = -1, first_bad_snl = 0;
  double worst_ref = 0.0, worst_got = 0.0;
  int compared = 0;

  for (int ts : reader_->timesteps()) {
    auto outputs = reader_->get_outputs("soiltemp", ts);
    auto inputs  = reader_->get_inputs("soiltemp", ts);
    int n2 = 0;
    const double *ref = get_2d_row_ptr(outputs, "t_soisno", nourban_col_indices_[0], n2);
    if (!ref) continue;                       // step without a full record set

    for (int ci : nourban_col_indices_) {
      const int snl_here_signed = reader_->get(ts, "soiltemp_in:snl").idata[ci];
      const int snl_here = -snl_here_signed;
      const double h2osno_here = reader_->get(ts, "canhydro_out:h2osno").data1d[ci];
      bool froze = false;
      {
        const auto &tin = reader_->get(ts, "soiltemp_in:t_soisno");
        for (int j = 0; j < tin.n2; ++j) {
          const double tv = tin.data2d[ci * tin.n2 + j];
          if (std::fabs(tv) < 1.0e35 && tv < 273.15) { froze = true; break; }
        }
      }
      SoilTemperatureData d = run_column(ts, ci);

      {
        double fn21[NLEVTOT_P1];
        get_2d_row(d.fn_out, 0, fn21, NLEVTOT_P1);
        const auto &fr = reader_->get(ts, "soiltemp_mid:fn");
        // Only ACTIVE layers. ELM recomputes tk and fn for j >= snl+1 and
        // leaves everything above untouched, so an inactive snow slot holds a
        // stale value from whenever that layer last existed -- 0.86 W/m2 at a
        // step with no snow layers at all. kELM zeroes them each call, so
        // comparing them measures ELM's bookkeeping, not the port.
        for (int j = NLEVSNO + snl_here_signed; j < fr.n2 && j < NLEVSNO + NLEVGRND; ++j) {
          const double r = fr.data2d[ci * fr.n2 + j];
          if (std::fabs(r) >= 1.0e35) continue;
          const int slot = (j < NLEVSNO) ? j : j + 1;
          const double dfn = std::fabs(fn21[slot] - r);
          if (dfn > worst_fn) {
            worst_fn = dfn; fn_ts = ts; fn_layer = j; fn_ref = r; fn_got = fn21[slot];
          }
          if (snl_here == 0 && h2osno_here == 0.0 && dfn > fn_bare) {
            fn_bare = dfn; fn_bare_ts = ts; fn_bare_layer = j;
            fn_bare_ref = r; fn_bare_got = fn21[slot];
          }
        }
      }

      double actual21[NLEVTOT_P1];
      get_2d_row(d.t_soisno_out, 0, actual21, NLEVTOT_P1);
      ref = get_2d_row_ptr(outputs, "t_soisno", ci, n2);
      const double *before = get_2d_row_ptr(inputs, "t_soisno", ci, n2);
      if (!ref || !before) continue;

      // Active layers only; see the note on stale inactive slots above.
      for (int j = NLEVSNO + snl_here_signed; j < NLEVSNO + NLEVGRND; ++j) {
        if (std::fabs(ref[j]) >= 1.0e+35) continue;
        // Binary slot j maps to solved slot j for snow, j+1 for soil: the
        // solved vector carries the standing-surface-water node between them.
        const int slot = (j < NLEVSNO) ? j : j + 1;
        const double diff = std::fabs(actual21[slot] - ref[j]);
        const double moved = std::fabs(ref[j] - before[j]);
        if (snl_here == 0) {
          if (h2osno_here > 0.0) { worst_thin = std::max(worst_thin, diff); ++n_thin; }
          else                   { worst_bare = std::max(worst_bare, diff); ++n_bare; }
        }
        if (froze) { worst_frozen = std::max(worst_frozen, diff); ++n_frozen; }
        else        { worst_unfrozen = std::max(worst_unfrozen, diff); ++n_unfrozen; }
        if (snl_here >= 0 && snl_here < 6) {
          by_snl[snl_here] = std::max(by_snl[snl_here], diff);
          ++n_snl[snl_here];
        }
        if (diff > 1.0e-6 && first_bad_ts < 0) {
          first_bad_ts = ts; first_bad_snl = snl_here;
        }
        if (diff > worst_t) {
          worst_t = diff;
          worst_step = ts; worst_col = ci; worst_layer = j;
          worst_ref = ref[j]; worst_got = actual21[slot];
        }
        by_layer[j] = std::max(by_layer[j], diff);
        moved_by_layer[j] = std::max(moved_by_layer[j], moved);
        // 1e-9 K, not 1e-12: a picokelvin of movement in a layer the thermal
        // wave has not reached is round-off, and dividing by it manufactures
        // a ratio of 1 that means nothing.
        if (moved > 1.0e-9 && diff / moved > worst_frac) {
          worst_frac = diff / moved;
          frac_step = ts; frac_col = ci; frac_layer = j;
          frac_moved = moved; frac_diff = diff;
        }
        ++compared;
      }
      worst_h2osfc = std::max(worst_h2osfc,
          std::fabs(get_1d(d.t_h2osfc_out, 0) - get_1d_at(outputs, "t_h2osfc", ci)));
    }
  }

  std::cout << "  swept " << reader_->num_timesteps() << " timesteps, "
            << compared << " layer comparisons\n"
            << "  worst |dT|        " << worst_t << " K   at step " << worst_step
            << " col " << worst_col << " layer " << worst_layer
            << " (ELM " << worst_ref << ", kELM " << worst_got << ")\n"
            << "  worst |dT_h2osfc| " << worst_h2osfc << " K\n"
            << "  worst |dT| as a fraction of that layer's change over the step: "
            << worst_frac << "  at step " << frac_step << " col " << frac_col
            << " layer " << frac_layer << " (layer moved " << frac_moved
            << " K, disagreement " << frac_diff << " K)\n"
            << "  worst |dT| FROZEN steps   " << worst_frozen
            << "  (" << n_frozen << " comparisons)\n"
            << "  worst |dT| UNFROZEN steps " << worst_unfrozen
            << "  (" << n_unfrozen << " comparisons)\n"
            << "  worst |d fn| (pre-solve heat flux) " << worst_fn
            << "  at step " << fn_ts << " layer " << fn_layer
            << " (ELM " << fn_ref << ", kELM " << fn_got << ")\n"
            << "  worst |d fn| BARE (no snow at all) " << fn_bare
            << "  at step " << fn_bare_ts << " layer " << fn_bare_layer
            << " (ELM " << fn_bare_ref << ", kELM " << fn_bare_got << ")\n"
            << "  snl == 0, THIN snow (h2osno > 0): " << worst_thin
            << "  (" << n_thin << " comparisons)\n"
            << "  snl == 0, BARE  (h2osno == 0):     " << worst_bare
            << "  (" << n_bare << " comparisons)\n"
            << "  worst |dT| by SNOW LAYER COUNT:\n";
  for (int k = 0; k < 6; ++k) {
    if (n_snl[k] == 0) continue;
    std::cout << "    snl = -" << k << "   worst dT " << by_snl[k]
              << "   (" << n_snl[k] << " comparisons)\n";
  }
  std::cout << "  first |dT| > 1e-6 at step " << first_bad_ts
            << " with " << first_bad_snl << " snow layers\n"
            << "  worst |dT| by layer (K), and how far that layer moved:\n";
  for (int j = 0; j < NLEVSNO + NLEVGRND; ++j) {
    if (moved_by_layer[j] == 0.0 && by_layer[j] == 0.0) continue;
    std::cout << "    " << (j < NLEVSNO ? "snow " : "soil ")
              << (j < NLEVSNO ? j : j - NLEVSNO) << "  dT " << by_layer[j]
              << "   moved " << moved_by_layer[j] << "\n";
  }

  // Absolute, in kelvin: this is what a temperature comparison means.
  //
  // 1e-11 K is set just above the measured 2.3e-13 and far below anything
  // physical, so it is a REGRESSION bound, not a physics one. It was 6.1e-6
  // before the nlevbed truncation in the solve was fixed -- the loose
  // relative check could not see that, and a loose absolute one would not
  // have either.
  EXPECT_LT(worst_t, 1.0e-11) << "soil/snow temperature";
  EXPECT_LT(worst_h2osfc, 1.0e-11) << "standing surface water temperature";
}

// ── Tests at multiple timesteps ──

TEST_F(SoilTempValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(SoilTempValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(SoilTempValidation, Timestep100) { validate_timestep(100); }
TEST_F(SoilTempValidation, Timestep200) { validate_timestep(200); }

// The thin, low-density snow layer that appears around here is what the
// coupled 1x1_glc run mishandles (G5): 1.36 m carrying 0.08 kg/m2 of ice,
// snl = -1. These drive the kernel with ELM's own inputs for those steps, so
// a failure here means the kernel is wrong and a pass means its inputs are.
TEST_F(SoilTempValidation, Timestep208) { validate_timestep(208); }
TEST_F(SoilTempValidation, Timestep209) { validate_timestep(209); }
TEST_F(SoilTempValidation, Timestep210) { validate_timestep(210); }

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
