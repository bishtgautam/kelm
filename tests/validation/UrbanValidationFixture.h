/// @file UrbanValidationFixture.h
/// Shared GoogleTest fixture for data-driven validation of ELMxx urban kernels
/// against Fortran reference data from elm_diagnostics.bin.
///
/// Handles:
///   - One-time binary loading (via SetUpTestSuite)
///   - Urban topology parsing (filter_urbanl, filter_urbanc, column types)
///   - Index remapping from Fortran 1-based full arrays to C++ 0-based dense
///     urban-only arrays
///   - Per-surface extraction helpers (roof, sunwall, shadewall, improad, perroad)
///   - Comparison helpers with relative tolerance

#ifndef ELMXX_URBAN_VALIDATION_FIXTURE_H
#define ELMXX_URBAN_VALIDATION_FIXTURE_H

#include "DiagnosticReader.h"
#include "ELMxx.h"
#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#ifndef ELMXX_DIAG_BINARY_PATH
#define ELMXX_DIAG_BINARY_PATH ""
#endif

namespace elmxx {

/// Urban column type codes (matching ELM Fortran icol_* constants).
enum UrbanColType {
  ICOL_ROOF       = 71,
  ICOL_SUNWALL    = 72,
  ICOL_SHADEWALL  = 73,
  ICOL_IMPROAD    = 74,
  ICOL_PERROAD    = 75,
};

/// Shared test fixture for urban validation tests.
///
/// Parses urban topology from the diagnostic binary: landunit indices, column
/// indices grouped by surface type, and patch indices for output comparison.
///
/// Data layout:
///   - Landunit-level arrays in binary have size numTotalLandunits (8).
///     Urban LUs are at indices given by filter_urbanl.
///   - Column-level arrays in binary have size numTotalColumns (32).
///     Each urban LU has exactly 5 columns: roof, sunwall, shadewall,
///     impervious road, pervious road (ctypes 71-75).
///   - Patch-level arrays in binary have size numTotalPatches (64).
///     Urban patches are 1:1 with urban columns (same ordering).
class UrbanValidationFixture : public ::testing::Test {
protected:
  // ── Static data (shared across all tests in a suite) ──

  static inline std::unique_ptr<DiagnosticReader> reader_;

  // Number of urban landunits (dense)
  static inline int numUrbanLU_ = 0;

  // 0-based indices into full Fortran landunit arrays (size 8)
  static inline std::vector<int> urban_lu_idx_;

  // Per-surface column indices: for dense LU l, the roof column
  // in the full 32-element array is at roof_col_idx_[l], etc.
  static inline std::vector<int> roof_col_idx_;
  static inline std::vector<int> sunwall_col_idx_;
  static inline std::vector<int> shadewall_col_idx_;
  static inline std::vector<int> improad_col_idx_;
  static inline std::vector<int> perroad_col_idx_;

  // Per-surface patch indices: for dense LU l, the roof patch
  // in the full 64-element array is at roof_patch_idx_[l], etc.
  static inline std::vector<int> roof_patch_idx_;
  static inline std::vector<int> sunwall_patch_idx_;
  static inline std::vector<int> shadewall_patch_idx_;
  static inline std::vector<int> improad_patch_idx_;
  static inline std::vector<int> perroad_patch_idx_;

  // ── SetUpTestSuite: load binary + parse urban topology ──

  static void SetUpTestSuite() {
    std::string path = ELMXX_DIAG_BINARY_PATH;
    if (path.empty()) {
      GTEST_SKIP() << "ELMXX_DIAG_BINARY_PATH not set";
      return;
    }
    std::ifstream check(path);
    if (!check) {
      GTEST_SKIP() << "Diagnostic binary not found: " << path;
      return;
    }
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Get urban topology from urbanrad inputs at timestep 1
    auto inputs = reader_->get_inputs("urbanrad", 1);

    // filter_urbanl: 1-based landunit indices for urban LUs
    auto ful_it = inputs.find("filter_urbanl");
    if (ful_it == inputs.end()) {
      FAIL() << "filter_urbanl not found in urbanrad inputs";
      return;
    }
    const auto &ful_rec = *(ful_it->second);
    numUrbanLU_ = static_cast<int>(ful_rec.idata.size());
    urban_lu_idx_.resize(numUrbanLU_);
    for (int i = 0; i < numUrbanLU_; ++i) {
      urban_lu_idx_[i] = ful_rec.idata[i] - 1; // 1-based → 0-based
    }

    // filter_urbanc: 1-based column indices (15 total: 5 per LU)
    auto fuc_it = inputs.find("filter_urbanc");
    if (fuc_it == inputs.end()) {
      FAIL() << "filter_urbanc not found in urbanrad inputs";
      return;
    }
    const auto &fuc_rec = *(fuc_it->second);
    int numUrbanCols = static_cast<int>(fuc_rec.idata.size());

    // ctype: column type for all 32 columns
    auto ct_it = inputs.find("ctype");
    if (ct_it == inputs.end()) {
      FAIL() << "ctype not found in urbanrad inputs";
      return;
    }
    const auto &ct_rec = *(ct_it->second);

    // col_landunit: 1-based landunit index for each column
    auto cl_it = inputs.find("col_landunit");
    if (cl_it == inputs.end()) {
      FAIL() << "col_landunit not found in urbanrad inputs";
      return;
    }
    const auto &cl_rec = *(cl_it->second);

    // Map 1-based landunit → dense urban LU index
    std::map<int, int> lu1based_to_dense;
    for (int i = 0; i < numUrbanLU_; ++i) {
      lu1based_to_dense[ful_rec.idata[i]] = i;
    }

    // Assign columns to per-surface arrays
    roof_col_idx_.resize(numUrbanLU_, -1);
    sunwall_col_idx_.resize(numUrbanLU_, -1);
    shadewall_col_idx_.resize(numUrbanLU_, -1);
    improad_col_idx_.resize(numUrbanLU_, -1);
    perroad_col_idx_.resize(numUrbanLU_, -1);

    for (int i = 0; i < numUrbanCols; ++i) {
      int col_0based = fuc_rec.idata[i] - 1;
      int ctype = ct_rec.idata[col_0based];
      int lu_1based = cl_rec.idata[col_0based];
      int dense_lu = lu1based_to_dense[lu_1based];

      switch (ctype) {
      case ICOL_ROOF:      roof_col_idx_[dense_lu]      = col_0based; break;
      case ICOL_SUNWALL:   sunwall_col_idx_[dense_lu]   = col_0based; break;
      case ICOL_SHADEWALL: shadewall_col_idx_[dense_lu] = col_0based; break;
      case ICOL_IMPROAD:   improad_col_idx_[dense_lu]   = col_0based; break;
      case ICOL_PERROAD:   perroad_col_idx_[dense_lu]   = col_0based; break;
      default: break;
      }
    }

    // filter_urbanp: 1-based patch indices (15 total: 5 per LU)
    auto fup_it = inputs.find("filter_urbanp");
    if (fup_it == inputs.end()) {
      FAIL() << "filter_urbanp not found in urbanrad inputs";
      return;
    }
    const auto &fup_rec = *(fup_it->second);

    // patch_column: 1-based, for all 64 patches
    auto pc_it = inputs.find("patch_column");
    if (pc_it == inputs.end()) {
      FAIL() << "patch_column not found in urbanrad inputs";
      return;
    }
    const auto &pc_rec = *(pc_it->second);

    // Assign patches to per-surface arrays via their parent column's type
    roof_patch_idx_.resize(numUrbanLU_, -1);
    sunwall_patch_idx_.resize(numUrbanLU_, -1);
    shadewall_patch_idx_.resize(numUrbanLU_, -1);
    improad_patch_idx_.resize(numUrbanLU_, -1);
    perroad_patch_idx_.resize(numUrbanLU_, -1);

    int numUrbanPatches = static_cast<int>(fup_rec.idata.size());
    for (int i = 0; i < numUrbanPatches; ++i) {
      int patch_0based = fup_rec.idata[i] - 1;
      int col_0based = pc_rec.idata[patch_0based] - 1;
      int ctype = ct_rec.idata[col_0based];
      int lu_1based = cl_rec.idata[col_0based];
      int dense_lu = lu1based_to_dense[lu_1based];

      switch (ctype) {
      case ICOL_ROOF:      roof_patch_idx_[dense_lu]      = patch_0based; break;
      case ICOL_SUNWALL:   sunwall_patch_idx_[dense_lu]   = patch_0based; break;
      case ICOL_SHADEWALL: shadewall_patch_idx_[dense_lu] = patch_0based; break;
      case ICOL_IMPROAD:   improad_patch_idx_[dense_lu]   = patch_0based; break;
      case ICOL_PERROAD:   perroad_patch_idx_[dense_lu]   = patch_0based; break;
      default: break;
      }
    }
  }

  static void TearDownTestSuite() { reader_.reset(); }

  // ── Skip guard ──

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Diagnostic binary not available";
    }
  }

  // ── Extraction helpers ──

  /// Extract urban landunit values from a full 1D landunit-level array (size 8).
  /// Returns dense array of size numUrbanLU_.
  static std::vector<double>
  extract_urban_lu(const std::vector<double> &full) {
    std::vector<double> result(numUrbanLU_);
    for (int i = 0; i < numUrbanLU_; ++i) {
      result[i] = full[urban_lu_idx_[i]];
    }
    return result;
  }

  /// Extract urban landunit rows from a 2D landunit-level array (8 × n2, row-major).
  /// Returns dense (numUrbanLU_ × n2) row-major array.
  static std::vector<double>
  extract_urban_lu_2d(const std::vector<double> &full, int n1_full, int n2) {
    std::vector<double> result(numUrbanLU_ * n2);
    for (int i = 0; i < numUrbanLU_; ++i) {
      int src = urban_lu_idx_[i];
      for (int j = 0; j < n2; ++j) {
        result[i * n2 + j] = full[src * n2 + j];
      }
    }
    return result;
  }

  /// Extract per-surface values from a full 1D column-level array (size 32).
  /// Returns dense array of size numUrbanLU_ for the given surface type.
  static std::vector<double>
  extract_surface_col(const std::vector<double> &full_col,
                      const std::vector<int> &surface_col_idx) {
    std::vector<double> result(numUrbanLU_);
    for (int i = 0; i < numUrbanLU_; ++i) {
      result[i] = full_col[surface_col_idx[i]];
    }
    return result;
  }

  /// Extract per-surface values from a full 1D patch-level array (size 64).
  /// Returns dense array of size numUrbanLU_ for the given surface type.
  static std::vector<double>
  extract_surface_patch(const std::vector<double> &full_patch,
                        const std::vector<int> &surface_patch_idx) {
    std::vector<double> result(numUrbanLU_);
    for (int i = 0; i < numUrbanLU_; ++i) {
      result[i] = full_patch[surface_patch_idx[i]];
    }
    return result;
  }

  /// Extract forcing data at one representative patch per LU (all urban patches
  /// of the same LU share the same forcing). Uses roof patches as representative.
  /// Returns dense array of size numUrbanLU_.
  static std::vector<double>
  extract_forcing_per_lu(const std::vector<double> &full_patch) {
    return extract_surface_patch(full_patch, roof_patch_idx_);
  }

  /// Extract 2D forcing data at one representative patch per LU.
  /// Input: full (64 × n2, row-major). Output: (numUrbanLU_ × n2, row-major).
  static std::vector<double>
  extract_forcing_per_lu_2d(const std::vector<double> &full_patch,
                            int n1_full, int n2) {
    std::vector<double> result(numUrbanLU_ * n2);
    for (int i = 0; i < numUrbanLU_; ++i) {
      int src = roof_patch_idx_[i];
      for (int j = 0; j < n2; ++j) {
        result[i * n2 + j] = full_patch[src * n2 + j];
      }
    }
    return result;
  }

  // ── 2D layout conversion helpers (same logic as ValidationFixture) ──

  /// Convert row-major (n1 × n2) to column-major (LayoutLeft).
  static std::vector<double>
  to_layout_left(const std::vector<double> &row_major, int n1, int n2) {
    std::vector<double> col_major(n1 * n2);
    for (int i = 0; i < n1; ++i) {
      for (int j = 0; j < n2; ++j) {
        col_major[i + j * n1] = row_major[i * n2 + j];
      }
    }
    return col_major;
  }

  // ── Comparison helpers ──

  /// Compare 1D arrays with relative tolerance, skipping fill values (>= 1e+35).
  static void expect_near_1d(const double *actual,
                             const std::vector<double> &expected, int n,
                             double rtol, const std::string &varname) {
    for (int i = 0; i < n; ++i) {
      if (std::fabs(expected[i]) >= 1.0e+35)
        continue;
      double denom = std::max(std::fabs(expected[i]), 1.0e-30);
      double relerr = std::fabs(actual[i] - expected[i]) / denom;
      EXPECT_LT(relerr, rtol)
          << varname << "[" << i << "]: actual=" << actual[i]
          << " expected=" << expected[i] << " relerr=" << relerr;
    }
  }

  // ── Convenience accessors ──

  static std::vector<double>
  get_1d(const std::map<std::string, const DiagRecord *> &records,
         const std::string &varname) {
    auto it = records.find(varname);
    if (it == records.end())
      return {};
    return it->second->data1d;
  }

  static std::vector<double>
  get_2d(const std::map<std::string, const DiagRecord *> &records,
         const std::string &varname, int &n1, int &n2) {
    auto it = records.find(varname);
    if (it == records.end()) {
      n1 = n2 = 0;
      return {};
    }
    n1 = it->second->n1;
    n2 = it->second->n2;
    return it->second->data2d;
  }

  static std::vector<int32_t>
  get_int(const std::map<std::string, const DiagRecord *> &records,
          const std::string &varname) {
    auto it = records.find(varname);
    if (it == records.end())
      return {};
    return it->second->idata;
  }

  static const DiagnosticReader &reader() { return *reader_; }
};

} // namespace elmxx

#endif // ELMXX_URBAN_VALIDATION_FIXTURE_H
