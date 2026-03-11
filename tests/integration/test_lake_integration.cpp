/// @file test_lake_integration.cpp
/// End-to-end lake integration test: chains the three lake physics kernels
/// in ELM driver order with state flowing between steps.
///
/// Steps validated:
///   8b. LakeFluxes       (lakeflux)   — C-API
///   8c. LakeTemperature  (laketemp)   — C-API
///  11c. LakeHydrology    (lakehydro)  — C-API
///
/// Reads the brazil_with_lakes elm_diagnostics.bin binary (distinct from
/// the non-lake binary used by the main integration test). This binary has
/// a single active lake column/patch.
///
/// State flow:
///   LakeFluxes outputs (ks, ws, lake_raw, t_grnd, eflx_gnet, eflx_sh_tot,
///   eflx_sh_grnd, eflx_soil_grnd, z0mg_col, ust_lake, betaprime, savedtke1,
///   qflx_evap_soi, qflx_evap_tot) flow into LakeTemperature inputs.
///
///   LakeTemperature outputs (h2osno, snow_depth, t_soisno, h2osoi_liq,
///   h2osoi_ice, t_lake, lake_icefrac, qflx_snomelt, qflx_snow_melt,
///   eflx_snomelt, eflx_sh_tot, eflx_sh_grnd, eflx_soil_grnd, eflx_gnet)
///   flow into LakeHydrology inputs.
///
/// Revision: Separate lake integration test for Tasks C steps 8b/8c/11c.

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include "private/Constants.h"

#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace elmxx;
using namespace ELMXX;

#ifndef ELMXX_LAKE_DIAG_BINARY_PATH
#define ELMXX_LAKE_DIAG_BINARY_PATH ""
#endif

// ═══════════════════════════════════════════════════════════════════════
// Lake integration test fixture
// ═══════════════════════════════════════════════════════════════════════

class LakeIntegrationTest : public ::testing::Test {
protected:
  // Tolerance: lake kernels use iterative MO loops / tridiagonal solves.
  static constexpr double RTOL = 1.0e-7;
  static constexpr double DTIME = 1800.0;

  // Topology — discovered once from the binary
  static inline std::unique_ptr<DiagnosticReader> reader_;
  static inline int lake_col_idx_   = -1; // 0-based into full binary arrays
  static inline int lake_patch_idx_ = -1;
  static inline int topounit_idx_   = -1;
  static inline int gridcell_idx_   = -1;

  // Dense sizes for C-API: always 1 lake col/patch/topo/gc
  static constexpr int NC = 1; // numCols
  static constexpr int NP = 1; // numPatches
  static constexpr int NT = 1; // numTopounits
  static constexpr int NG = 1; // numGridcells

  // ── SetUpTestSuite: load binary + parse lake topology once ──

  static void SetUpTestSuite() {
    std::string path = ELMXX_LAKE_DIAG_BINARY_PATH;
    if (path.empty()) return;
    std::ifstream check(path);
    if (!check) return;
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Discover lake topology from lakeflux_in at ts=1
    auto inputs = reader_->get_inputs("lakeflux", 1);

    // filter_lakec: 1-based Fortran column indices
    auto flc_it = inputs.find("filter_lakec");
    if (flc_it == inputs.end() || flc_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_col_idx_ = flc_it->second->idata[0] - 1;

    auto flp_it = inputs.find("filter_lakep");
    if (flp_it == inputs.end() || flp_it->second->idata.empty()) {
      reader_.reset();
      return;
    }
    lake_patch_idx_ = flp_it->second->idata[0] - 1;

    // patch_topounit (1-based for lake patch)
    auto pt_it = inputs.find("patch_topounit");
    if (pt_it != inputs.end())
      topounit_idx_ = pt_it->second->idata[lake_patch_idx_] - 1;

    // col_gridcell (1-based for lake column)
    auto cg_it = inputs.find("col_gridcell");
    if (cg_it != inputs.end())
      gridcell_idx_ = cg_it->second->idata[lake_col_idx_] - 1;
  }

  static void TearDownTestSuite() { reader_.reset(); }

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Lake diagnostic binary not available";
    }
  }

  // ── Accessors ──

  static const DiagnosticReader &reader() { return *reader_; }

  // ── Scalar extraction helpers ──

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

  // ── 2D helper: convert row-major row to column-major for C-API ──
  // For a single-row 2D setter: col-major with n_rows=1 is just a copy.
  static void row_to_colmaj(const double *row_rm, int ncols,
                            std::vector<double> &cm) {
    cm.assign(row_rm, row_rm + ncols);
  }

  // ── Comparison helper ──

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

  void expect_near_arr(const double *actual, const double *expected, int n,
                       const std::string &prefix, double rtol = RTOL) {
    for (int j = 0; j < n; ++j) {
      if (std::fabs(expected[j]) >= 1.0e+35) continue;
      if (expected[j] == 0.0 && actual[j] == 0.0) continue;
      double denom = std::max(std::fabs(expected[j]), 1.0e-30);
      double relerr = std::fabs(actual[j] - expected[j]) / denom;
      EXPECT_LT(relerr, rtol)
          << prefix << "[" << j << "]: actual=" << actual[j]
          << " expected=" << expected[j] << " relerr=" << relerr;
    }
  }

  // ── C-API 1D setter helpers (dense: single element at index 0) ──

  void set_col_1d(ELMxxType elm, const char *var,
                  const std::map<std::string, const DiagRecord *> &rec,
                  int full_idx,
                  void (*setter)(ELMxxType, const double *, int,
                                 ELMxxErrorCode *)) {
    double val = get_1d_at(rec, var, full_idx);
    ELMxxErrorCode ierr;
    setter(elm, &val, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_col_1d failed for " << var;
  }

  void set_col_1d_int(ELMxxType elm, const char *var,
                      const std::map<std::string, const DiagRecord *> &rec,
                      int full_idx,
                      void (*setter)(ELMxxType, const int *, int,
                                     ELMxxErrorCode *)) {
    int val = get_int_at(rec, var, full_idx);
    ELMxxErrorCode ierr;
    setter(elm, &val, NC, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_col_1d_int failed for " << var;
  }

  void set_patch_1d(ELMxxType elm, const char *var,
                    const std::map<std::string, const DiagRecord *> &rec,
                    int full_idx,
                    void (*setter)(ELMxxType, const double *, int,
                                   ELMxxErrorCode *)) {
    double val = get_1d_at(rec, var, full_idx);
    ELMxxErrorCode ierr;
    setter(elm, &val, NP, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_patch_1d failed for " << var;
  }

  void set_topo_1d(ELMxxType elm, const char *var,
                   const std::map<std::string, const DiagRecord *> &rec,
                   int full_idx,
                   void (*setter)(ELMxxType, const double *, int,
                                  ELMxxErrorCode *)) {
    double val = get_1d_at(rec, var, full_idx);
    ELMxxErrorCode ierr;
    setter(elm, &val, NT, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_topo_1d failed for " << var;
  }

  void set_gc_1d(ELMxxType elm, const char *var,
                 const std::map<std::string, const DiagRecord *> &rec,
                 int full_idx,
                 void (*setter)(ELMxxType, const double *, int,
                                ELMxxErrorCode *)) {
    double val = get_1d_at(rec, var, full_idx);
    ELMxxErrorCode ierr;
    setter(elm, &val, NG, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_gc_1d failed for " << var;
  }

  // ── C-API 2D setter helper (column-level) ──

  void set_col_2d(ELMxxType elm, const char *var,
                  const std::map<std::string, const DiagRecord *> &rec,
                  int full_idx, int nlev,
                  void (*setter)(ELMxxType, const double *, const int[2],
                                 ELMxxErrorCode *)) {
    int n2;
    const double *row = get_2d_row(rec, var, full_idx, n2);
    if (!row) return;
    std::vector<double> cm;
    row_to_colmaj(row, nlev, cm);
    int sz[2] = {NC, nlev};
    ELMxxErrorCode ierr;
    setter(elm, cm.data(), sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_col_2d failed for " << var;
  }

  // ── C-API 2D setter helper (patch-level) ──

  void set_patch_2d(ELMxxType elm, const char *var,
                    const std::map<std::string, const DiagRecord *> &rec,
                    int full_idx, int nlev,
                    void (*setter)(ELMxxType, const double *, const int[2],
                                   ELMxxErrorCode *)) {
    int n2;
    const double *row = get_2d_row(rec, var, full_idx, n2);
    if (!row) return;
    std::vector<double> cm;
    row_to_colmaj(row, nlev, cm);
    int sz[2] = {NP, nlev};
    ELMxxErrorCode ierr;
    setter(elm, cm.data(), sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS) << "set_patch_2d failed for " << var;
  }

  // ── C-API 1D getter helper ──

  double get_col_out(ELMxxType elm,
                     void (*getter)(ELMxxType, double *, int,
                                    ELMxxErrorCode *)) {
    double val;
    ELMxxErrorCode ierr;
    getter(elm, &val, NC, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);
    return val;
  }

  double get_patch_out(ELMxxType elm,
                       void (*getter)(ELMxxType, double *, int,
                                      ELMxxErrorCode *)) {
    double val;
    ELMxxErrorCode ierr;
    getter(elm, &val, NP, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);
    return val;
  }

  // ── C-API 2D getter helper ──

  void get_col_2d_out(ELMxxType elm, int nlev, double *buf,
                      void (*getter)(ELMxxType, double *, const int[2],
                                     ELMxxErrorCode *)) {
    int sz[2] = {NC, nlev};
    ELMxxErrorCode ierr;
    getter(elm, buf, sz, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);
  }

  // ── Direct value setter helpers (for flowing state) ──

  void set_val(ELMxxType elm, double val,
               void (*setter)(ELMxxType, const double *, int,
                              ELMxxErrorCode *),
               int len = 1) {
    ELMxxErrorCode ierr;
    setter(elm, &val, len, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void set_val_int(ELMxxType elm, int val,
                   void (*setter)(ELMxxType, const int *, int,
                                  ELMxxErrorCode *),
                   int len = 1) {
    ELMxxErrorCode ierr;
    setter(elm, &val, len, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void set_2d_arr(ELMxxType elm, const double *data, int nrows, int ncols,
                  void (*setter)(ELMxxType, const double *, const int[2],
                                 ELMxxErrorCode *)) {
    int sz[2] = {nrows, ncols};
    ELMxxErrorCode ierr;
    setter(elm, data, sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  void set_2d_arr_int(ELMxxType elm, const int *data, int nrows, int ncols,
                      void (*setter)(ELMxxType, const int *, const int[2],
                                     ELMxxErrorCode *)) {
    int sz[2] = {nrows, ncols};
    ELMxxErrorCode ierr;
    setter(elm, data, sz, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
  }

  // ═══════════════════════════════════════════════════════════════════
  // Step 8b: LakeFluxes
  // ═══════════════════════════════════════════════════════════════════

  /// Captured LakeFluxes outputs for chaining into LakeTemperature.
  struct LakeFluxFlow {
    double t_grnd = 0.0;
    double z0mg_col = 0.0;
    double ust_lake = 0.0;
    double betaprime = 0.0;
    double savedtke1 = 0.0;
    double ks = 0.0;
    double ws = 0.0;
    double lake_raw = 0.0;
    // Patch-level outputs
    double eflx_sh_grnd = 0.0;
    double eflx_sh_tot = 0.0;
    double eflx_gnet = 0.0;
    double eflx_soil_grnd = 0.0;
    double qflx_evap_soi = 0.0;
    double qflx_evap_tot = 0.0;
    double qflx_prec_grnd = 0.0;
    double sabg_chk = 0.0;
  };

  LakeFluxFlow run_lakeflux(ELMxxType elm, int ts) {
    auto inputs = reader().get_inputs("lakeflux", ts);
    const int lc = lake_col_idx_;
    const int lp = lake_patch_idx_;
    const int lt = topounit_idx_;
    const int lg = gridcell_idx_;
    ELMxxErrorCode ierr;

    // ── Init LakeFluxes data ──
    ELMxxInitLF(elm, NC, NP, NT, NG, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);

    // ── Mapping (dense: all map to 0) ──
    int zero = 0;
    set_val_int(elm, zero, ELMxxSetLF_PatchColumn, NP);
    set_val_int(elm, zero, ELMxxSetLF_PatchTopounit, NP);
    set_val_int(elm, zero, ELMxxSetLF_ColGridcell, NC);

    // ── Column 1D inputs ──
    set_col_1d_int(elm, "snl", inputs, lc, ELMxxSetLF_Snl);
    set_col_1d(elm, "t_grnd", inputs, lc, ELMxxSetLF_TGrndIn);
    set_col_1d(elm, "lakedepth", inputs, lc, ELMxxSetLF_Lakedepth);
    set_col_1d(elm, "lakefetch", inputs, lc, ELMxxSetLF_Lakefetch);
    set_col_1d(elm, "savedtke1", inputs, lc, ELMxxSetLF_Savedtke1);
    set_col_1d(elm, "ust_lake", inputs, lc, ELMxxSetLF_UstLakeIn);
    set_col_1d(elm, "z0mg_col", inputs, lc, ELMxxSetLF_Z0mgColIn);

    // ── Column 2D inputs ──
    set_col_2d(elm, "dz", inputs, lc, NLEVTOT, ELMxxSetLF_Dz);
    set_col_2d(elm, "dz_lake", inputs, lc, NLEVLAK, ELMxxSetLF_DzLake);
    set_col_2d(elm, "t_lake", inputs, lc, NLEVLAK, ELMxxSetLF_TLake);
    set_col_2d(elm, "t_soisno", inputs, lc, NLEVTOT, ELMxxSetLF_TSoisno);
    set_col_2d(elm, "h2osoi_liq", inputs, lc, NLEVTOT, ELMxxSetLF_H2osoiLiq);
    set_col_2d(elm, "h2osoi_ice", inputs, lc, NLEVTOT, ELMxxSetLF_H2osoiIce);

    // ── Patch 1D inputs ──
    set_patch_1d(elm, "sabg", inputs, lp, ELMxxSetLF_Sabg);
    set_patch_1d(elm, "forc_hgt_u_patch", inputs, lp, ELMxxSetLF_ForcHgtUPatch);
    set_patch_1d(elm, "forc_hgt_t_patch", inputs, lp, ELMxxSetLF_ForcHgtTPatch);
    set_patch_1d(elm, "forc_hgt_q_patch", inputs, lp, ELMxxSetLF_ForcHgtQPatch);
    set_patch_1d(elm, "fsds_nir_d", inputs, lp, ELMxxSetLF_FsdsNirD);
    set_patch_1d(elm, "fsds_nir_i", inputs, lp, ELMxxSetLF_FsdsNirI);
    set_patch_1d(elm, "fsr_nir_d", inputs, lp, ELMxxSetLF_FsrNirD);
    set_patch_1d(elm, "fsr_nir_i", inputs, lp, ELMxxSetLF_FsrNirI);

    // ── Patch 2D inputs (sabg_lyr) ──
    set_patch_2d(elm, "sabg_lyr", inputs, lp, NLEVSNO + 1, ELMxxSetLF_SabgLyr);

    // ── Topounit forcing ──
    set_topo_1d(elm, "forc_t", inputs, lt, ELMxxSetLF_ForcT);
    set_topo_1d(elm, "forc_th", inputs, lt, ELMxxSetLF_ForcTh);
    set_topo_1d(elm, "forc_q", inputs, lt, ELMxxSetLF_ForcQ);
    set_topo_1d(elm, "forc_pbot", inputs, lt, ELMxxSetLF_ForcPbot);
    set_topo_1d(elm, "forc_rho", inputs, lt, ELMxxSetLF_ForcRho);
    set_topo_1d(elm, "forc_u", inputs, lt, ELMxxSetLF_ForcU);
    set_topo_1d(elm, "forc_v", inputs, lt, ELMxxSetLF_ForcV);
    set_topo_1d(elm, "forc_lwrad", inputs, lt, ELMxxSetLF_ForcLwrad);
    set_topo_1d(elm, "forc_rain", inputs, lt, ELMxxSetLF_ForcRain);
    set_topo_1d(elm, "forc_snow", inputs, lt, ELMxxSetLF_ForcSnow);

    // ── Gridcell ──
    set_gc_1d(elm, "lat", inputs, lg, ELMxxSetLF_Lat);

    // ── Compute ──
    ELMxxComputeLakeFluxes(elm, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS) << "LakeFluxes failed at ts=" << ts;

    // ── Validate column outputs ──
    auto outputs = reader().get_outputs("lakeflux", ts);

    expect_near(get_col_out(elm, ELMxxGetLF_TGrndOut),
                get_1d_at(outputs, "t_grnd", lc), "lf:t_grnd");
    expect_near(get_col_out(elm, ELMxxGetLF_Z0mgColOut),
                get_1d_at(outputs, "z0mg_col", lc), "lf:z0mg_col");
    expect_near(get_col_out(elm, ELMxxGetLF_Z0hgCol),
                get_1d_at(outputs, "z0hg_col", lc), "lf:z0hg_col");
    expect_near(get_col_out(elm, ELMxxGetLF_Z0qgCol),
                get_1d_at(outputs, "z0qg_col", lc), "lf:z0qg_col");
    expect_near(get_col_out(elm, ELMxxGetLF_UstLakeOut),
                get_1d_at(outputs, "ust_lake", lc), "lf:ust_lake");
    expect_near(get_col_out(elm, ELMxxGetLF_Betaprime),
                get_1d_at(outputs, "betaprime", lc), "lf:betaprime");
    expect_near(get_col_out(elm, ELMxxGetLF_Ks),
                get_1d_at(outputs, "ks", lc), "lf:ks");
    expect_near(get_col_out(elm, ELMxxGetLF_Ws),
                get_1d_at(outputs, "ws", lc), "lf:ws");
    expect_near(get_col_out(elm, ELMxxGetLF_LakeRaw),
                get_1d_at(outputs, "lake_raw", lc), "lf:lake_raw");

    // ── Validate patch outputs ──
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxShGrnd),
                get_1d_at(outputs, "eflx_sh_grnd", lp), "lf:eflx_sh_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxShTot),
                get_1d_at(outputs, "eflx_sh_tot", lp), "lf:eflx_sh_tot");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxLhGrnd),
                get_1d_at(outputs, "eflx_lh_grnd", lp), "lf:eflx_lh_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxLhTot),
                get_1d_at(outputs, "eflx_lh_tot", lp), "lf:eflx_lh_tot");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxLwradOut),
                get_1d_at(outputs, "eflx_lwrad_out", lp), "lf:eflx_lwrad_out");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxLwradNet),
                get_1d_at(outputs, "eflx_lwrad_net", lp), "lf:eflx_lwrad_net");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxGnet),
                get_1d_at(outputs, "eflx_gnet", lp), "lf:eflx_gnet");
    expect_near(get_patch_out(elm, ELMxxGetLF_EflxSoilGrnd),
                get_1d_at(outputs, "eflx_soil_grnd", lp), "lf:eflx_soil_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLF_Taux),
                get_1d_at(outputs, "taux", lp), "lf:taux");
    expect_near(get_patch_out(elm, ELMxxGetLF_Tauy),
                get_1d_at(outputs, "tauy", lp), "lf:tauy");
    expect_near(get_patch_out(elm, ELMxxGetLF_QflxEvapSoi),
                get_1d_at(outputs, "qflx_evap_soi", lp), "lf:qflx_evap_soi");
    expect_near(get_patch_out(elm, ELMxxGetLF_QflxEvapTot),
                get_1d_at(outputs, "qflx_evap_tot", lp), "lf:qflx_evap_tot");
    expect_near(get_patch_out(elm, ELMxxGetLF_QflxPrecGrnd),
                get_1d_at(outputs, "qflx_prec_grnd", lp), "lf:qflx_prec_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLF_Ram1),
                get_1d_at(outputs, "ram1", lp), "lf:ram1");
    expect_near(get_patch_out(elm, ELMxxGetLF_Ram1Lake),
                get_1d_at(outputs, "ram1_lake", lp), "lf:ram1_lake");
    expect_near(get_patch_out(elm, ELMxxGetLF_TRef2m),
                get_1d_at(outputs, "t_ref2m", lp), "lf:t_ref2m");
    expect_near(get_patch_out(elm, ELMxxGetLF_QRef2m),
                get_1d_at(outputs, "q_ref2m", lp), "lf:q_ref2m");
    expect_near(get_patch_out(elm, ELMxxGetLF_RhRef2m),
                get_1d_at(outputs, "rh_ref2m", lp), "lf:rh_ref2m");
    expect_near(get_patch_out(elm, ELMxxGetLF_TVeg),
                get_1d_at(outputs, "t_veg", lp), "lf:t_veg");
    expect_near(get_patch_out(elm, ELMxxGetLF_SabgChk),
                get_1d_at(outputs, "sabg_chk", lp), "lf:sabg_chk");

    // ── Capture flowing outputs ──
    LakeFluxFlow flow;
    flow.t_grnd        = get_col_out(elm, ELMxxGetLF_TGrndOut);
    flow.z0mg_col      = get_col_out(elm, ELMxxGetLF_Z0mgColOut);
    flow.ust_lake      = get_col_out(elm, ELMxxGetLF_UstLakeOut);
    flow.betaprime     = get_col_out(elm, ELMxxGetLF_Betaprime);
    flow.savedtke1     = get_col_out(elm, ELMxxGetLF_Ks); // ks flows, savedtke1 is input-carried
    flow.ks            = get_col_out(elm, ELMxxGetLF_Ks);
    flow.ws            = get_col_out(elm, ELMxxGetLF_Ws);
    flow.lake_raw      = get_col_out(elm, ELMxxGetLF_LakeRaw);
    flow.eflx_sh_grnd  = get_patch_out(elm, ELMxxGetLF_EflxShGrnd);
    flow.eflx_sh_tot   = get_patch_out(elm, ELMxxGetLF_EflxShTot);
    flow.eflx_gnet     = get_patch_out(elm, ELMxxGetLF_EflxGnet);
    flow.eflx_soil_grnd= get_patch_out(elm, ELMxxGetLF_EflxSoilGrnd);
    flow.qflx_evap_soi = get_patch_out(elm, ELMxxGetLF_QflxEvapSoi);
    flow.qflx_evap_tot = get_patch_out(elm, ELMxxGetLF_QflxEvapTot);
    flow.qflx_prec_grnd= get_patch_out(elm, ELMxxGetLF_QflxPrecGrnd);
    flow.sabg_chk      = get_patch_out(elm, ELMxxGetLF_SabgChk);

    return flow;
  }

  // ═══════════════════════════════════════════════════════════════════
  // Step 8c: LakeTemperature
  // ═══════════════════════════════════════════════════════════════════

  /// Captured LakeTemperature outputs for chaining into LakeHydrology.
  struct LakeTempFlow {
    double h2osno = 0.0;
    double snow_depth = 0.0;
    double qflx_snomelt = 0.0;
    double qflx_snow_melt = 0.0;
    double eflx_snomelt = 0.0;
    // Patch-level
    double eflx_sh_tot = 0.0;
    double eflx_sh_grnd = 0.0;
    double eflx_soil_grnd = 0.0;
    double eflx_gnet = 0.0;
    // 2D outputs
    double t_lake[NLEVLAK];
    double lake_icefrac[NLEVLAK];
    double t_soisno[NLEVTOT];
    double h2osoi_liq[NLEVTOT];
    double h2osoi_ice[NLEVTOT];
    double frac_iceold[NLEVTOT];
  };

  LakeTempFlow run_laketemp(ELMxxType elm, int ts, const LakeFluxFlow &lff) {
    auto inputs = reader().get_inputs("laketemp", ts);
    const int lc = lake_col_idx_;
    const int lp = lake_patch_idx_;
    ELMxxErrorCode ierr;

    // ── Init LakeTemperature data ──
    ELMxxInitLT(elm, NC, NP, DTIME, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);

    // ── Mapping ──
    int zero = 0;
    set_val_int(elm, zero, ELMxxSetLT_PatchColumn, NP);

    // ── Column 1D inputs ──
    set_col_1d_int(elm, "snl", inputs, lc, ELMxxSetLT_Snl);
    set_col_1d(elm, "lakedepth", inputs, lc, ELMxxSetLT_Lakedepth);
    set_col_1d(elm, "etal", inputs, lc, ELMxxSetLT_Etal);

    // Flowing from LakeFluxes
    set_val(elm, lff.ks, ELMxxSetLT_Ks);
    set_val(elm, lff.ws, ELMxxSetLT_Ws);
    set_val(elm, lff.lake_raw, ELMxxSetLT_LakeRaw);
    set_val(elm, lff.t_grnd, ELMxxSetLT_TGrnd);

    // From binary (non-flowing)
    set_col_1d(elm, "h2osno", inputs, lc, ELMxxSetLT_H2osnoIn);
    set_col_1d(elm, "snow_depth", inputs, lc, ELMxxSetLT_SnowDepthIn);

    // ── Column 2D inputs ──
    set_col_2d(elm, "dz_lake", inputs, lc, NLEVLAK, ELMxxSetLT_DzLake);
    set_col_2d(elm, "z_lake", inputs, lc, NLEVLAK, ELMxxSetLT_ZLake);
    set_col_2d(elm, "dz", inputs, lc, NLEVTOT, ELMxxSetLT_Dz);
    set_col_2d(elm, "z", inputs, lc, NLEVTOT, ELMxxSetLT_Z);
    set_col_2d(elm, "zi", inputs, lc, NLEVTOT, ELMxxSetLT_Zi);
    set_col_2d(elm, "t_lake", inputs, lc, NLEVLAK, ELMxxSetLT_TLakeIn);
    set_col_2d(elm, "t_soisno", inputs, lc, NLEVTOT, ELMxxSetLT_TSoisnoIn);
    set_col_2d(elm, "lake_icefrac", inputs, lc, NLEVLAK, ELMxxSetLT_LakeIcefracIn);
    set_col_2d(elm, "h2osoi_liq", inputs, lc, NLEVTOT, ELMxxSetLT_H2osoiLiqIn);
    set_col_2d(elm, "h2osoi_ice", inputs, lc, NLEVTOT, ELMxxSetLT_H2osoiIceIn);

    // ── Soil properties ──
    set_col_2d(elm, "watsat", inputs, lc, NLEVGRND, ELMxxSetLT_Watsat);
    set_col_2d(elm, "tksatu", inputs, lc, NLEVGRND, ELMxxSetLT_Tksatu);
    set_col_2d(elm, "tkmg", inputs, lc, NLEVGRND, ELMxxSetLT_Tkmg);
    set_col_2d(elm, "tkdry", inputs, lc, NLEVGRND, ELMxxSetLT_Tkdry);
    set_col_2d(elm, "csol", inputs, lc, NLEVGRND, ELMxxSetLT_Csol);

    // ── Patch 1D inputs ──
    set_patch_1d(elm, "sabg", inputs, lp, ELMxxSetLT_Sabg);
    set_patch_1d(elm, "fsds_nir_d", inputs, lp, ELMxxSetLT_FsdsNirD);
    set_patch_1d(elm, "fsds_nir_i", inputs, lp, ELMxxSetLT_FsdsNirI);
    set_patch_1d(elm, "fsr_nir_d", inputs, lp, ELMxxSetLT_FsrNirD);
    set_patch_1d(elm, "fsr_nir_i", inputs, lp, ELMxxSetLT_FsrNirI);

    // Flowing from LakeFluxes
    set_val(elm, lff.eflx_gnet, ELMxxSetLT_EflxGnetIn);
    set_val(elm, lff.eflx_sh_tot, ELMxxSetLT_EflxShTotIn);
    set_val(elm, lff.eflx_sh_grnd, ELMxxSetLT_EflxShGrndIn);
    set_val(elm, lff.eflx_soil_grnd, ELMxxSetLT_EflxSoilGrndIn);

    // ── Patch 2D inputs ──
    set_patch_2d(elm, "sabg_lyr", inputs, lp, NLEVSNO + 1, ELMxxSetLT_SabgLyr);

    // ── Compute ──
    ELMxxComputeLakeTemperature(elm, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS) << "LakeTemperature failed at ts=" << ts;

    // ── Validate column 1D outputs ──
    auto outputs = reader().get_outputs("laketemp", ts);

    expect_near(get_col_out(elm, ELMxxGetLT_LakeIcethick),
                get_1d_at(outputs, "lake_icethick", lc), "lt:lake_icethick");
    expect_near(get_col_out(elm, ELMxxGetLT_Savedtke1),
                get_1d_at(outputs, "savedtke1", lc), "lt:savedtke1");
    expect_near(get_col_out(elm, ELMxxGetLT_Betaprime),
                get_1d_at(outputs, "betaprime", lc), "lt:betaprime");
    expect_near(get_col_out(elm, ELMxxGetLT_HcSoi),
                get_1d_at(outputs, "hc_soi", lc), "lt:hc_soi");
    expect_near(get_col_out(elm, ELMxxGetLT_HcSoisno),
                get_1d_at(outputs, "hc_soisno", lc), "lt:hc_soisno");
    expect_near(get_col_out(elm, ELMxxGetLT_Errsoi),
                get_1d_at(outputs, "errsoi", lc), "lt:errsoi");
    expect_near(get_col_out(elm, ELMxxGetLT_H2osnoOut),
                get_1d_at(outputs, "h2osno", lc), "lt:h2osno");
    expect_near(get_col_out(elm, ELMxxGetLT_SnowDepthOut),
                get_1d_at(outputs, "snow_depth", lc), "lt:snow_depth");
    expect_near(get_col_out(elm, ELMxxGetLT_QflxSnofrzCol),
                get_1d_at(outputs, "qflx_snofrz_col", lc), "lt:qflx_snofrz_col");
    expect_near(get_col_out(elm, ELMxxGetLT_QflxSnomelt),
                get_1d_at(outputs, "qflx_snomelt", lc), "lt:qflx_snomelt");
    expect_near(get_col_out(elm, ELMxxGetLT_QflxSnowMelt),
                get_1d_at(outputs, "qflx_snow_melt", lc), "lt:qflx_snow_melt");
    expect_near(get_col_out(elm, ELMxxGetLT_EflxSnomelt),
                get_1d_at(outputs, "eflx_snomelt", lc), "lt:eflx_snomelt");

    // ── Validate column 2D outputs ──
    int n2;
    const double *ref_row;

    // t_lake
    double actual_lake[NLEVLAK];
    get_col_2d_out(elm, NLEVLAK, actual_lake, ELMxxGetLT_TLakeOut);
    ref_row = get_2d_row(outputs, "t_lake", lc, n2);
    if (ref_row) expect_near_arr(actual_lake, ref_row, NLEVLAK, "lt:t_lake");

    // lake_icefrac
    double actual_icefrac[NLEVLAK];
    get_col_2d_out(elm, NLEVLAK, actual_icefrac, ELMxxGetLT_LakeIcefracOut);
    ref_row = get_2d_row(outputs, "lake_icefrac", lc, n2);
    if (ref_row) expect_near_arr(actual_icefrac, ref_row, NLEVLAK, "lt:lake_icefrac");

    // t_soisno
    double actual_ts[NLEVTOT];
    get_col_2d_out(elm, NLEVTOT, actual_ts, ELMxxGetLT_TSoisnoOut);
    ref_row = get_2d_row(outputs, "t_soisno", lc, n2);
    if (ref_row) expect_near_arr(actual_ts, ref_row, NLEVTOT, "lt:t_soisno");

    // h2osoi_liq
    double actual_liq[NLEVTOT];
    get_col_2d_out(elm, NLEVTOT, actual_liq, ELMxxGetLT_H2osoiLiqOut);
    ref_row = get_2d_row(outputs, "h2osoi_liq", lc, n2);
    if (ref_row) expect_near_arr(actual_liq, ref_row, NLEVTOT, "lt:h2osoi_liq");

    // h2osoi_ice
    double actual_ice[NLEVTOT];
    get_col_2d_out(elm, NLEVTOT, actual_ice, ELMxxGetLT_H2osoiIceOut);
    ref_row = get_2d_row(outputs, "h2osoi_ice", lc, n2);
    if (ref_row) expect_near_arr(actual_ice, ref_row, NLEVTOT, "lt:h2osoi_ice");

    // frac_iceold
    double actual_fio[NLEVTOT];
    get_col_2d_out(elm, NLEVTOT, actual_fio, ELMxxGetLT_FracIceold);

    // ── Validate patch outputs ──
    expect_near(get_patch_out(elm, ELMxxGetLT_EflxShTotOut),
                get_1d_at(outputs, "eflx_sh_tot", lp), "lt:eflx_sh_tot");
    expect_near(get_patch_out(elm, ELMxxGetLT_EflxShGrndOut),
                get_1d_at(outputs, "eflx_sh_grnd", lp), "lt:eflx_sh_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLT_EflxSoilGrndOut),
                get_1d_at(outputs, "eflx_soil_grnd", lp), "lt:eflx_soil_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLT_EflxGnetOut),
                get_1d_at(outputs, "eflx_gnet", lp), "lt:eflx_gnet");

    // ── Capture flowing outputs ──
    LakeTempFlow flow;
    flow.h2osno         = get_col_out(elm, ELMxxGetLT_H2osnoOut);
    flow.snow_depth     = get_col_out(elm, ELMxxGetLT_SnowDepthOut);
    flow.qflx_snomelt   = get_col_out(elm, ELMxxGetLT_QflxSnomelt);
    flow.qflx_snow_melt = get_col_out(elm, ELMxxGetLT_QflxSnowMelt);
    flow.eflx_snomelt   = get_col_out(elm, ELMxxGetLT_EflxSnomelt);
    flow.eflx_sh_tot    = get_patch_out(elm, ELMxxGetLT_EflxShTotOut);
    flow.eflx_sh_grnd   = get_patch_out(elm, ELMxxGetLT_EflxShGrndOut);
    flow.eflx_soil_grnd = get_patch_out(elm, ELMxxGetLT_EflxSoilGrndOut);
    flow.eflx_gnet      = get_patch_out(elm, ELMxxGetLT_EflxGnetOut);
    // 2D outputs
    get_col_2d_out(elm, NLEVLAK, flow.t_lake, ELMxxGetLT_TLakeOut);
    get_col_2d_out(elm, NLEVLAK, flow.lake_icefrac, ELMxxGetLT_LakeIcefracOut);
    get_col_2d_out(elm, NLEVTOT, flow.t_soisno, ELMxxGetLT_TSoisnoOut);
    get_col_2d_out(elm, NLEVTOT, flow.h2osoi_liq, ELMxxGetLT_H2osoiLiqOut);
    get_col_2d_out(elm, NLEVTOT, flow.h2osoi_ice, ELMxxGetLT_H2osoiIceOut);
    get_col_2d_out(elm, NLEVTOT, flow.frac_iceold, ELMxxGetLT_FracIceold);

    return flow;
  }

  // ═══════════════════════════════════════════════════════════════════
  // Step 11c: LakeHydrology
  // ═══════════════════════════════════════════════════════════════════

  void run_lakehydro(ELMxxType elm, int ts,
                     const LakeFluxFlow &lff,
                     const LakeTempFlow &ltf) {
    auto inputs = reader().get_inputs("lakehydro", ts);
    const int lc = lake_col_idx_;
    const int lp = lake_patch_idx_;
    ELMxxErrorCode ierr;

    // ── Init LakeHydrology data ──
    ELMxxInitLH(elm, NC, NP, NT, NG, DTIME, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS);

    // ── Mapping ──
    int zero = 0;
    set_val_int(elm, zero, ELMxxSetLH_PatchColumn, NP);
    set_val_int(elm, zero, ELMxxSetLH_PatchTopounit, NP);
    set_val_int(elm, zero, ELMxxSetLH_ColTopounit, NC);
    set_val_int(elm, zero, ELMxxSetLH_ColGridcell, NC);

    // ── Topounit forcing ──
    set_topo_1d(elm, "forc_rain", inputs, topounit_idx_, ELMxxSetLH_ForcRain);
    set_topo_1d(elm, "forc_snow", inputs, topounit_idx_, ELMxxSetLH_ForcSnow);
    set_topo_1d(elm, "forc_t", inputs, topounit_idx_, ELMxxSetLH_ForcT);

    // ── Gridcell ──
    set_gc_1d(elm, "qflx_floodg", inputs, gridcell_idx_, ELMxxSetLH_QflxFloodg);

    // ── Column 1D int inputs ──
    set_col_1d_int(elm, "snl", inputs, lc, ELMxxSetLH_Snl);
    set_col_1d_int(elm, "do_capsnow", inputs, lc, ELMxxSetLH_DoCapsnow);

    // ── Column 1D double inputs ──
    // Flowing from LakeTemperature
    set_val(elm, ltf.h2osno, ELMxxSetLH_H2osno);
    set_val(elm, ltf.snow_depth, ELMxxSetLH_SnowDepth);
    set_val(elm, ltf.qflx_snomelt, ELMxxSetLH_QflxSnomelt);
    set_val(elm, ltf.qflx_snow_melt, ELMxxSetLH_QflxSnowMelt);
    set_val(elm, ltf.eflx_snomelt, ELMxxSetLH_EflxSnomelt);

    // From binary (non-flowing)
    set_col_1d(elm, "t_grnd", inputs, lc, ELMxxSetLH_TGrnd);
    set_col_1d(elm, "begwb", inputs, lc, ELMxxSetLH_Begwb);
    set_col_1d(elm, "h2osoi_liq_depth_intg", inputs, lc, ELMxxSetLH_H2osoiLiqDepthIntg);
    set_col_1d(elm, "h2osoi_ice_depth_intg", inputs, lc, ELMxxSetLH_H2osoiIceDepthIntg);

    // ── Column 2D inputs ──
    set_col_2d(elm, "dz", inputs, lc, NLEVTOT, ELMxxSetLH_Dz);
    set_col_2d(elm, "z", inputs, lc, NLEVTOT, ELMxxSetLH_Z);
    set_col_2d(elm, "zi", inputs, lc, NLEVTOT + 1, ELMxxSetLH_Zi);

    // Flowing 2D from LakeTemperature
    set_2d_arr(elm, ltf.h2osoi_liq, NC, NLEVTOT, ELMxxSetLH_H2osoiLiq);
    set_2d_arr(elm, ltf.h2osoi_ice, NC, NLEVTOT, ELMxxSetLH_H2osoiIce);
    set_2d_arr(elm, ltf.t_soisno, NC, NLEVTOT, ELMxxSetLH_TSoisno);
    set_2d_arr(elm, ltf.frac_iceold, NC, NLEVTOT, ELMxxSetLH_FracIceold);
    set_2d_arr(elm, ltf.t_lake, NC, NLEVLAK, ELMxxSetLH_TLake);
    set_2d_arr(elm, ltf.lake_icefrac, NC, NLEVLAK, ELMxxSetLH_LakeIcefrac);

    // From binary (non-flowing 2D)
    set_col_2d(elm, "snw_rds", inputs, lc, NLEVSNO, ELMxxSetLH_SnwRds);
    set_col_2d(elm, "watsat", inputs, lc, NLEVGRND, ELMxxSetLH_Watsat);
    set_col_2d(elm, "dz_lake", inputs, lc, NLEVLAK, ELMxxSetLH_DzLake);

    // imelt (2D int via double binary → int conversion)
    {
      int n2;
      const double *row = get_2d_row(inputs, "imelt", lc, n2);
      if (row) {
        int imelt_int[NLEVTOT];
        for (int j = 0; j < NLEVTOT; ++j)
          imelt_int[j] = static_cast<int>(row[j]);
        set_2d_arr_int(elm, imelt_int, NC, NLEVTOT, ELMxxSetLH_Imelt);
      }
    }

    // ── Patch 1D inputs — flowing from LakeFluxes/LakeTemperature ──
    set_val(elm, lff.qflx_evap_soi, ELMxxSetLH_QflxEvapSoi);
    set_val(elm, lff.qflx_evap_tot, ELMxxSetLH_QflxEvapTot);
    set_val(elm, ltf.eflx_sh_tot, ELMxxSetLH_EflxShTot);
    set_val(elm, ltf.eflx_sh_grnd, ELMxxSetLH_EflxShGrnd);
    set_val(elm, ltf.eflx_soil_grnd, ELMxxSetLH_EflxSoilGrnd);
    set_val(elm, ltf.eflx_gnet, ELMxxSetLH_EflxGnet);

    // ── Compute ──
    ELMxxComputeLakeHydrology(elm, &ierr);
    EXPECT_EQ(ierr, ELMXX_SUCCESS) << "LakeHydrology failed at ts=" << ts;

    // ── Validate column 1D outputs ──
    auto outputs = reader().get_outputs("lakehydro", ts);

    expect_near(get_col_out(elm, ELMxxGetLH_Endwb),
                get_1d_at(outputs, "endwb", lc), "lh:endwb");
    expect_near(get_col_out(elm, ELMxxGetLH_FracSnoEff),
                get_1d_at(outputs, "frac_sno_eff", lc), "lh:frac_sno_eff");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxQrgwl),
                get_1d_at(outputs, "qflx_qrgwl", lc), "lh:qflx_qrgwl");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxRunoff),
                get_1d_at(outputs, "qflx_runoff", lc), "lh:qflx_runoff");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxSurf),
                get_1d_at(outputs, "qflx_surf", lc), "lh:qflx_surf");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxDrain),
                get_1d_at(outputs, "qflx_drain", lc), "lh:qflx_drain");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxTopSoil),
                get_1d_at(outputs, "qflx_top_soil", lc), "lh:qflx_top_soil");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxSlTopSoil),
                get_1d_at(outputs, "qflx_sl_top_soil", lc), "lh:qflx_sl_top_soil");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxFloodc),
                get_1d_at(outputs, "qflx_floodc", lc), "lh:qflx_floodc");
    expect_near(get_col_out(elm, ELMxxGetLH_QflxInfl),
                get_1d_at(outputs, "qflx_infl", lc), "lh:qflx_infl");
    expect_near(get_col_out(elm, ELMxxGetLH_Snowice),
                get_1d_at(outputs, "snowice", lc), "lh:snowice");
    expect_near(get_col_out(elm, ELMxxGetLH_Snowliq),
                get_1d_at(outputs, "snowliq", lc), "lh:snowliq");
    expect_near(get_col_out(elm, ELMxxGetLH_H2osnoTop),
                get_1d_at(outputs, "h2osno_top", lc), "lh:h2osno_top");

    // SPVAL diagnostics
    auto check_spval = [&](const char *varname, auto getter) {
      double exp = get_1d_at(outputs, varname, lc);
      double act = get_col_out(elm, getter);
      if (std::fabs(exp) >= 1.0e+35) {
        EXPECT_GT(std::fabs(act), 1.0e+35)
            << "lh:" << varname << ": expected SPVAL but got " << act;
      } else {
        expect_near(act, exp, std::string("lh:") + varname);
      }
    };
    check_spval("snot_top", ELMxxGetLH_SnotTop);
    check_spval("dTdz_top", ELMxxGetLH_DTdzTop);
    check_spval("snw_rds_top", ELMxxGetLH_SnwRdsTop);
    check_spval("sno_liq_top", ELMxxGetLH_SnoLiqTop);

    // ── Validate column 2D output: h2osoi_vol ──
    {
      double actual_vol[NLEVGRND];
      int sz[2] = {NC, NLEVGRND};
      ELMxxGetLH_H2osoiVol(elm, actual_vol, sz, &ierr);
      EXPECT_EQ(ierr, ELMXX_SUCCESS);
      int n2;
      const double *ref_row = get_2d_row(outputs, "h2osoi_vol", lc, n2);
      if (ref_row) {
        expect_near_arr(actual_vol, ref_row, NLEVGRND, "lh:h2osoi_vol");
      }
    }

    // ── Validate patch outputs ──
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxPrecGrnd),
                get_1d_at(outputs, "qflx_prec_grnd", lp), "lh:qflx_prec_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxSnowGrndPatch),
                get_1d_at(outputs, "qflx_snow_grnd_patch", lp), "lh:qflx_snow_grnd_patch");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxRainGrnd),
                get_1d_at(outputs, "qflx_rain_grnd", lp), "lh:qflx_rain_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxEvapGrnd),
                get_1d_at(outputs, "qflx_evap_grnd", lp), "lh:qflx_evap_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxSubSnow),
                get_1d_at(outputs, "qflx_sub_snow", lp), "lh:qflx_sub_snow");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxDewSnow),
                get_1d_at(outputs, "qflx_dew_snow", lp), "lh:qflx_dew_snow");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxDewGrnd),
                get_1d_at(outputs, "qflx_dew_grnd", lp), "lh:qflx_dew_grnd");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxSnwcpIce),
                get_1d_at(outputs, "qflx_snwcp_ice", lp), "lh:qflx_snwcp_ice");
    expect_near(get_patch_out(elm, ELMxxGetLH_QflxSnwcpLiq),
                get_1d_at(outputs, "qflx_snwcp_liq", lp), "lh:qflx_snwcp_liq");
    expect_near(get_patch_out(elm, ELMxxGetLH_EflxGrndLake),
                get_1d_at(outputs, "eflx_grnd_lake", lp), "lh:eflx_grnd_lake");
  }

  // ═══════════════════════════════════════════════════════════════════
  // Main timestep integration
  // ═══════════════════════════════════════════════════════════════════

  void validate_timestep(int ts) {
    ELMxxType elm = nullptr;
    ELMxxErrorCode ierr;

    // Create an ELMxx instance — natural cols/patches must be >= 1 even
    // though we only run lake kernels.  Pass 1/1/0 as placeholders.
    ELMxxCreate(1, 1, 0, &elm, &ierr);
    ASSERT_EQ(ierr, ELMXX_SUCCESS);
    ASSERT_NE(elm, nullptr);

    // ── Step 8b: LakeFluxes ──
    auto lff = run_lakeflux(elm, ts);

    // ── Step 8c: LakeTemperature ──
    auto ltf = run_laketemp(elm, ts, lff);

    // ── Step 11c: LakeHydrology ──
    run_lakehydro(elm, ts, lff, ltf);

    ELMxxDestroy(&elm, &ierr);
  }
};

// ═══════════════════════════════════════════════════════════════════════
// Tests at multiple timesteps
// Skip ts=1 (cold-start may diverge for lake MO solver).
// ═══════════════════════════════════════════════════════════════════════

TEST_F(LakeIntegrationTest, Timestep10)  { validate_timestep(10);  }
TEST_F(LakeIntegrationTest, Timestep50)  { validate_timestep(50);  }
TEST_F(LakeIntegrationTest, Timestep100) { validate_timestep(100); }
TEST_F(LakeIntegrationTest, Timestep200) { validate_timestep(200); }

// ═══════════════════════════════════════════════════════════════════════
// main
// ═══════════════════════════════════════════════════════════════════════

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();
  return result;
}
