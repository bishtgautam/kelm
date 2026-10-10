/// @file test_surfruninf_val.cpp
/// Data-driven validation test for the combined SurfaceRunoff + Infiltration kernel.
///
/// Reads the 2x1_brazil elm_diagnostics.bin binary, loads column-level
/// inputs from surfrun_in:*, runs SurfaceRunoffInfiltrationMixed(), and compares all
/// outputs against surfrun_out:* reference values.
///
/// Also validates against infil_mid:* snapshot labels (fsat, qinmax,
/// qflx_infl, h2osfc, etc.) as a secondary check when available.
///
/// Diagnostic labels (added to HydrologyNoDrainageMod.F90):
///   surfrun_in  — column metadata, soil properties, hydraulic params, filters
///   surfrun_out — surface runoff outputs, infiltration outputs
///   infil_mid   — intermediate Infiltration snapshots (existing)

#include "utils/DiagnosticReader.h"
#include "main/Constants.h"
#include "biogeophys/SoilHydrologyData.h"
#include "biogeophys/SoilHydrologyImpl.h"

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

template <typename ViewType>
static void set_2d_bulk(ViewType view, const DiagRecord &rec) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < rec.n1; ++i)
    for (int j = 0; j < rec.n2; ++j)
      h(i, j) = rec.data2d[i * rec.n2 + j];
  Kokkos::deep_copy(view, h);
}

// ── Test fixture ─────────────────────────────────────────────────────

class SurfRunInfilValidation : public ::testing::Test {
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
    // Scalars (ndims == 0) surface as a one-element vector -- see get_1d() in
    // TestUtils.h, which this mirrors.
    if (it->second->ndims == 0) return {it->second->scalar};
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

    auto inputs  = reader_->get_inputs("surfrun", ts);
    auto outputs = reader_->get_outputs("surfrun", ts);

    // Check that we have the required labels (added by Fortran diagnostic patch)
    auto hksat_vec = get_1d_vec(inputs, "hksat");
    if (hksat_vec.empty()) {
      // Labels not yet in the binary — Fortran hasn't been rebuilt
      auto *hksat_rec = get_rec(inputs, "hksat");
      if (!hksat_rec) {
        GTEST_SKIP() << "surfrun_in:hksat not found at ts=" << ts
                     << " — Fortran diagnostic rebuild required";
      }
    }

    // ── Discover dimensions ──
    auto snl_vec = get_int_vec(inputs, "snl");
    ASSERT_FALSE(snl_vec.empty()) << "surfrun_in:snl not found";
    const int nc = static_cast<int>(snl_vec.size());

    // Gridcell count from fover
    auto fover_vec = get_1d_vec(inputs, "fover");
    ASSERT_FALSE(fover_vec.empty()) << "surfrun_in:fover not found";
    const int ng = static_cast<int>(fover_vec.size());

    // Filters
    auto filt_hydro = get_int_vec(inputs, "filter_hydrologyc");
    ASSERT_FALSE(filt_hydro.empty()) << "surfrun_in:filter_hydrologyc not found";
    const int nfc_h = static_cast<int>(filt_hydro.size());

    auto filt_urban = get_int_vec(inputs, "filter_urbanc");
    const int nfc_u = static_cast<int>(filt_urban.size());

    // Config scalars
    auto dtime_vec = get_1d_vec(inputs, "dtime");
    ASSERT_FALSE(dtime_vec.empty()) << "surfrun_in:dtime not found";
    const double dtime = dtime_vec[0];

    auto origflag_vec = get_1d_vec(inputs, "origflag");
    const int origflag = origflag_vec.empty() ? 1 : static_cast<int>(origflag_vec[0]);

    auto e_ice_vec = get_1d_vec(inputs, "e_ice");
    const double e_ice = e_ice_vec.empty() ? 6.0 : e_ice_vec[0];

    // ── Allocate data struct ──
    SurfaceRunoffInfiltrationData d(nc, ng, nfc_h, nfc_u, dtime);
    d.origflag = origflag;
    d.e_ice = e_ice;
    d.h2osfcflag = 1;
    d.use_modified_infil = false;  // ELM default; only matters when frac_h2osfc > 0
    d.pc = 0.4;      // ELM pc_grid default (SoilHydrologyType.F90:569)
    d.mu = 0.13889;  // ELM elm_varcon mu
    d.pondmx_urban = 1.0;  // ELM: elm_varcon pondmx_urban

    // ── Load column metadata ──
    set_1d_int_bulk(d.snl, snl_vec);
    set_1d_int_bulk(d.nlevbed, get_int_vec(inputs, "nlevbed"));

    // ctype from colmeta (always available)
    {
      auto v = reader_->get(1, "colmeta:itype").idata;
      set_1d_int_bulk(d.ctype, v);
    }

    // col_gridcell: Fortran 1-based → 0-based
    {
      auto v = reader_->get(1, "colmeta:gridcell").idata;
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.col_gridcell, v);
    }

    // col_is_soil / col_is_crop: derive from landunit type
    {
      auto lt_vec = reader_->get(1, "colmeta:lunit_itype").idata;
      std::vector<int32_t> is_soil(nc, 0), is_crop(nc, 0);
      for (int i = 0; i < nc; ++i) {
        if (lt_vec[i] == ISTSOIL) is_soil[i] = 1;
        if (lt_vec[i] == ISTCROP) is_crop[i] = 1;
      }
      set_1d_int_bulk(d.col_is_soil, is_soil);
      set_1d_int_bulk(d.col_is_crop, is_crop);
    }

    // ── Load 2D soil arrays ──
    {
      auto *rec = get_rec(inputs, "dz");
      if (rec) set_2d_bulk(d.dz, *rec);
    }
    {
      auto *rec = get_rec(inputs, "watsat");
      if (rec) set_2d_bulk(d.watsat, *rec);
    }
    {
      auto *rec = get_rec(inputs, "hksat");
      if (rec) set_2d_bulk(d.hksat, *rec);
    }
    {
      auto *rec = get_rec(inputs, "h2osoi_liq");
      if (rec) set_2d_bulk(d.h2osoi_liq, *rec);
    }
    {
      auto *rec = get_rec(inputs, "h2osoi_ice");
      if (rec) set_2d_bulk(d.h2osoi_ice, *rec);
    }

    // ── Load 1D state ──
    set_1d_bulk(d.wtfact, get_1d_vec(inputs, "wtfact"));
    set_1d_bulk(d.zwt, get_1d_vec(inputs, "zwt"));
    set_1d_bulk(d.zwt_perched, get_1d_vec(inputs, "zwt_perched"));
    set_1d_bulk(d.frost_table, get_1d_vec(inputs, "frost_table"));
    set_1d_bulk(d.h2osfc_thresh, get_1d_vec(inputs, "h2osfc_thresh"));
    set_1d_bulk(d.topo_slope, get_1d_vec(inputs, "topo_slope"));
    set_1d_bulk(d.h2osfc, get_1d_vec(inputs, "h2osfc"));
    set_1d_bulk(d.frac_h2osfc, get_1d_vec(inputs, "frac_h2osfc"));
    set_1d_bulk(d.frac_h2osfc_act, get_1d_vec(inputs, "frac_h2osfc_act"));
    set_1d_bulk(d.frac_sno_eff, get_1d_vec(inputs, "frac_sno_eff"));

    // ── Load flux inputs ──
    set_1d_bulk(d.qflx_top_soil, get_1d_vec(inputs, "qflx_top_soil"));
    set_1d_bulk(d.qflx_evap_grnd, get_1d_vec(inputs, "qflx_evap_grnd"));
    set_1d_bulk(d.qflx_floodc, get_1d_vec(inputs, "qflx_floodc"));
    set_1d_bulk(d.qflx_snow_h2osfc, get_1d_vec(inputs, "qflx_snow_h2osfc"));
    set_1d_bulk(d.qflx_ev_soil, get_1d_vec(inputs, "qflx_ev_soil"));
    set_1d_bulk(d.qflx_ev_h2osfc, get_1d_vec(inputs, "qflx_ev_h2osfc"));

    // ── Gridcell level ──
    set_1d_bulk(d.fover, fover_vec);

    // ── Filters (Fortran 1-based → 0-based) ──
    {
      auto v = filt_hydro;
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.filter_hydrologyc, v);
    }
    if (nfc_u > 0) {
      auto v = filt_urban;
      for (auto &x : v) x -= 1;
      set_1d_int_bulk(d.filter_urbanc, v);
    }

    // ═══════════════════════════════════════════════════════════════════
    // Run the kernel
    // ═══════════════════════════════════════════════════════════════════

    SurfaceRunoffInfiltrationMixed(d);

    // ═══════════════════════════════════════════════════════════════════
    // Compare outputs at filtered column indices
    // ═══════════════════════════════════════════════════════════════════

    auto filter_0h = filt_hydro;
    for (auto &x : filter_0h) x -= 1;

    auto check_1d_col = [&](const std::string &varname,
                            Kokkos::View<double *, Kokkos::DefaultExecutionSpace> view,
                            const std::vector<int32_t> &filter_0) {
      auto ref_vec = get_1d_vec(outputs, varname);
      if (ref_vec.empty()) return;

      auto h = Kokkos::create_mirror_view(view);
      Kokkos::deep_copy(h, view);

      for (int fc = 0; fc < static_cast<int>(filter_0.size()); ++fc) {
        int c = filter_0[fc];
        expect_near(h(c), ref_vec[c],
                    "ts=" + std::to_string(ts) + ":" + varname +
                    "[" + std::to_string(c) + "]");
      }
    };

    // ── 1D column outputs (hydrology filter) ──
    check_1d_col("qflx_surf", d.qflx_surf, filter_0h);
    check_1d_col("fsat", d.fsat, filter_0h);
    check_1d_col("fcov", d.fcov, filter_0h);
    check_1d_col("qflx_top_soil", d.qflx_top_soil, filter_0h);
    check_1d_col("qflx_infl", d.qflx_infl, filter_0h);
    check_1d_col("qflx_h2osfc_surf", d.qflx_h2osfc_surf, filter_0h);
    check_1d_col("qflx_gross_infl_soil", d.qflx_gross_infl_soil, filter_0h);
    check_1d_col("qflx_gross_evap_soil", d.qflx_gross_evap_soil, filter_0h);
    check_1d_col("h2osfc", d.h2osfc, filter_0h);

    // ── 2D outputs: fracice, icefrac, eff_porosity ──
    auto check_2d_col = [&](const std::string &varname,
                            Kokkos::View<double **, MemLayout, Kokkos::DefaultExecutionSpace> view,
                            const std::vector<int32_t> &filter_0) {
      auto *rec = get_rec(outputs, varname);
      if (!rec) return;

      auto h = Kokkos::create_mirror_view(view);
      Kokkos::deep_copy(h, view);

      // Compare only the layers the kernel actually computes. Both ELM
      // (SoilHydrologyMod, "do j = 1,nlevbed") and ELMxx recompute these
      // per-layer quantities over 1..nlevbed only. Below the bedrock the two
      // legitimately differ: ELM's column arrays still carry values written by
      // earlier routines in the timestep, whereas a standalone kernel run
      // starts from a zeroed view and has no such history. Those layers are not
      // this kernel's output, so comparing them tests nothing.
      auto nlevbed_vec = get_int_vec(inputs, "nlevbed");
      for (int fc = 0; fc < static_cast<int>(filter_0.size()); ++fc) {
        int c = filter_0[fc];
        const int nlev = (c < static_cast<int>(nlevbed_vec.size()))
                             ? std::min(nlevbed_vec[c], NLEVGRND)
                             : NLEVGRND;
        for (int j = 0; j < nlev; ++j) {
          double ref = rec->data2d[c * rec->n2 + j];
          expect_near(h(c, j), ref,
                      "ts=" + std::to_string(ts) + ":" + varname +
                      "[" + std::to_string(c) + "," + std::to_string(j) + "]");
        }
      }
    };

    check_2d_col("fracice", d.fracice, filter_0h);
    check_2d_col("icefrac", d.icefrac, filter_0h);
    check_2d_col("eff_porosity", d.eff_porosity, filter_0h);

    // ── Secondary validation against infil_mid:* snapshots ──
    // These labels exist in the current binary (before Fortran rebuild)
    auto validate_infil_mid = [&](const std::string &label,
                                  Kokkos::View<double *, Kokkos::DefaultExecutionSpace> view) {
      if (reader_->count(ts, label) == 0) return;
      auto &rec = reader_->get(ts, label);
      if (rec.data1d.empty()) return;

      auto h = Kokkos::create_mirror_view(view);
      Kokkos::deep_copy(h, view);

      for (int fc = 0; fc < nfc_h; ++fc) {
        int c = filter_0h[fc];
        expect_near(h(c), rec.data1d[c],
                    "ts=" + std::to_string(ts) + ":" + label +
                    "[" + std::to_string(c) + "]");
      }
    };

    validate_infil_mid("infil_mid:fsat", d.fsat);
    validate_infil_mid("infil_mid:qflx_infl", d.qflx_infl);
    validate_infil_mid("infil_mid:h2osfc", d.h2osfc);
  }
};

// ── Tests at multiple timesteps ──

TEST_F(SurfRunInfilValidation, Timestep10)  { validate_timestep(10);  }
TEST_F(SurfRunInfilValidation, Timestep50)  { validate_timestep(50);  }
TEST_F(SurfRunInfilValidation, Timestep100) { validate_timestep(100); }
TEST_F(SurfRunInfilValidation, Timestep200) { validate_timestep(200); }

// ─── main ────────────────────────────────────────────────────────────

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
