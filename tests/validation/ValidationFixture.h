/// @file ValidationFixture.h
/// Shared GoogleTest fixture for data-driven validation of ELMxx kernels
/// against Fortran reference data from elm_diagnostics.bin.
///
/// Handles:
///   - One-time binary loading (via SetUpTestSuite)
///   - Topology parsing (filter arrays, patch→column mappings)
///   - Index remapping from Fortran 1-based full arrays to C++ 0-based dense
///     natural-only arrays
///   - Comparison helpers with relative tolerance

#ifndef ELMXX_VALIDATION_FIXTURE_H
#define ELMXX_VALIDATION_FIXTURE_H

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

/// Shared test fixture providing binary reader, topology, and index mapping.
class ValidationFixture : public ::testing::Test {
protected:
  // ── Static data (shared across all tests in a suite) ──
  // C++17 inline statics — no out-of-class definitions needed.

  static inline std::unique_ptr<DiagnosticReader> reader_;

  // 0-based indices into full Fortran arrays for natural entities
  static inline std::vector<int> natural_patch_idx_; // into 64-element patch arrays
  static inline std::vector<int> natural_col_idx_;   // into 32-element column arrays

  // Dense 0-based patch→column mapping for natural patches only
  static inline std::vector<int> patch_column_natural_;

  // 0-based gridcell index for each natural patch/column
  static inline std::vector<int> natural_patch_gridcell_;
  static inline std::vector<int> natural_col_gridcell_;
  static inline int numGridcells_ = 0;

  static inline int numNatPatch_ = 0;
  static inline int numNatCol_ = 0;

  // Urban topology (parsed from urbanrad_in at timestep 1)
  static inline int numUrbanLandunits_ = 0;
  static inline std::vector<int> urban_lun_idx_;        // 0-based into full landunit arrays
  static inline std::vector<int> urban_col_by_surf_;    // [l*5+s] = full col 0-based
  static inline std::vector<int> urban_patch_by_surf_;  // [l*5+s] = full patch 0-based

  // ── SetUpTestSuite: load binary + parse topology once ──

  static void SetUpTestSuite() {
    std::string path = ELMXX_DIAG_BINARY_PATH;
    if (path.empty()) {
      GTEST_SKIP() << "ELMXX_DIAG_BINARY_PATH not set";
      return;
    }
    // Check if file exists
    std::ifstream check(path);
    if (!check) {
      GTEST_SKIP() << "Diagnostic binary not found: " << path;
      return;
    }
    check.close();

    reader_ = std::make_unique<DiagnosticReader>(path);

    // Get filter arrays from surfrad inputs at timestep 1
    auto inputs = reader_->get_inputs("surfrad", 1);

    // filter_nourbanp: 1-based Fortran patch indices for natural patches
    auto fnp_it = inputs.find("filter_nourbanp");
    if (fnp_it == inputs.end()) {
      FAIL() << "filter_nourbanp not found in surfrad inputs";
      return;
    }
    const auto &fnp_rec = *(fnp_it->second);
    numNatPatch_ = static_cast<int>(fnp_rec.idata.size());
    natural_patch_idx_.resize(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      natural_patch_idx_[i] = fnp_rec.idata[i] - 1; // 1-based → 0-based
    }

    // patch_column: 1-based, for all 64 patches
    auto pc_it = inputs.find("patch_column");
    if (pc_it == inputs.end()) {
      FAIL() << "patch_column not found in surfrad inputs";
      return;
    }
    const auto &pc_rec = *(pc_it->second);

    // Find natural columns: unique columns referenced by natural patches
    std::set<int> nat_cols_set; // 0-based global column indices
    for (int i = 0; i < numNatPatch_; ++i) {
      int global_col_0based = pc_rec.idata[natural_patch_idx_[i]] - 1;
      nat_cols_set.insert(global_col_0based);
    }
    natural_col_idx_.assign(nat_cols_set.begin(), nat_cols_set.end());
    std::sort(natural_col_idx_.begin(), natural_col_idx_.end());
    numNatCol_ = static_cast<int>(natural_col_idx_.size());

    // Build global→dense column mapping
    std::map<int, int> global_to_dense;
    for (int i = 0; i < numNatCol_; ++i) {
      global_to_dense[natural_col_idx_[i]] = i;
    }

    // Build dense patch→column mapping for natural patches
    patch_column_natural_.resize(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      int global_col = pc_rec.idata[natural_patch_idx_[i]] - 1;
      patch_column_natural_[i] = global_to_dense[global_col];
    }

    // Parse gridcell mapping from cantemp inputs (patch_gridcell is 1-based)
    auto ct_inputs = reader_->get_inputs("cantemp", 1);
    auto pg_it = ct_inputs.find("patch_gridcell");
    if (pg_it != ct_inputs.end()) {
      const auto &pg_rec = *(pg_it->second);
      // Build natural patch → gridcell (0-based)
      std::set<int> gc_set;
      natural_patch_gridcell_.resize(numNatPatch_);
      for (int i = 0; i < numNatPatch_; ++i) {
        int gc_0based = pg_rec.idata[natural_patch_idx_[i]] - 1;
        natural_patch_gridcell_[i] = gc_0based;
        gc_set.insert(gc_0based);
      }
      numGridcells_ = static_cast<int>(gc_set.size());

      // Derive column → gridcell from patch → gridcell
      natural_col_gridcell_.resize(numNatCol_, -1);
      for (int i = 0; i < numNatPatch_; ++i) {
        int col = patch_column_natural_[i];
        if (natural_col_gridcell_[col] < 0) {
          natural_col_gridcell_[col] = natural_patch_gridcell_[i];
        }
      }
    }

    // ── Parse urban topology (optional — skip if no urbanrad data) ──
    {
      auto urban_inputs = reader_->get_inputs("urbanrad", 1);
      if (!urban_inputs.empty()) {
        // filter_urbanl: 1-based landunit indices
        auto ful = get_int(urban_inputs, "filter_urbanl");
        numUrbanLandunits_ = static_cast<int>(ful.size());
        urban_lun_idx_.resize(numUrbanLandunits_);
        for (int i = 0; i < numUrbanLandunits_; ++i)
          urban_lun_idx_[i] = ful[i] - 1; // 1-based → 0-based

        // Topology arrays for column/patch mapping
        auto ctype    = get_int(urban_inputs, "ctype");
        auto lun_coli = get_int(urban_inputs, "lun_coli");
        auto lun_colf = get_int(urban_inputs, "lun_colf");
        auto patch_col = get_int(urban_inputs, "patch_column");
        int nColsFull    = static_cast<int>(ctype.size());
        int nPatchesFull = static_cast<int>(patch_col.size());

        // Build col→patch reverse map (1:1 for urban columns)
        std::vector<int> col_to_patch(nColsFull, -1);
        for (int p = 0; p < nPatchesFull; ++p) {
          int c0 = patch_col[p] - 1;
          if (c0 >= 0 && c0 < nColsFull)
            col_to_patch[c0] = p; // 0-based
        }

        // Surface type constants
        constexpr int NUM_URBAN_SURF = 5;
        constexpr int CTYPE_ROOF = 71, CTYPE_SUNWALL = 72;
        constexpr int CTYPE_SHADEWALL = 73;
        constexpr int CTYPE_IMPROAD = 74, CTYPE_PERROAD = 75;

        urban_col_by_surf_.assign(numUrbanLandunits_ * NUM_URBAN_SURF, -1);
        urban_patch_by_surf_.assign(numUrbanLandunits_ * NUM_URBAN_SURF, -1);

        for (int l = 0; l < numUrbanLandunits_; ++l) {
          int fullLun = urban_lun_idx_[l];
          int firstCol = lun_coli[fullLun] - 1; // 0-based
          int lastCol  = lun_colf[fullLun] - 1;
          for (int c = firstCol; c <= lastCol; ++c) {
            int ct = ctype[c];
            int s = -1;
            switch (ct) {
              case CTYPE_ROOF:      s = 0; break;
              case CTYPE_SUNWALL:   s = 1; break;
              case CTYPE_SHADEWALL: s = 2; break;
              case CTYPE_IMPROAD:   s = 3; break;
              case CTYPE_PERROAD:   s = 4; break;
              default: break;
            }
            if (s >= 0) {
              urban_col_by_surf_[l * NUM_URBAN_SURF + s] = c;
              urban_patch_by_surf_[l * NUM_URBAN_SURF + s] = col_to_patch[c];
            }
          }
        }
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

  // ── Index extraction helpers ──

  /// Extract natural patch elements from a 1D patch-level array (size 64).
  static std::vector<double>
  extract_natural_patches(const std::vector<double> &full) {
    std::vector<double> result(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      result[i] = full[natural_patch_idx_[i]];
    }
    return result;
  }

  /// Extract natural patch rows from a 2D patch-level array (64 × n2, row-major).
  static std::vector<double>
  extract_natural_patches_2d(const std::vector<double> &full, int n1_full,
                             int n2) {
    std::vector<double> result(numNatPatch_ * n2);
    for (int i = 0; i < numNatPatch_; ++i) {
      int src = natural_patch_idx_[i];
      for (int j = 0; j < n2; ++j) {
        result[i * n2 + j] = full[src * n2 + j];
      }
    }
    return result;
  }

  /// Extract natural column elements from a 1D column-level array (size 32).
  static std::vector<double>
  extract_natural_columns(const std::vector<double> &full) {
    std::vector<double> result(numNatCol_);
    for (int i = 0; i < numNatCol_; ++i) {
      result[i] = full[natural_col_idx_[i]];
    }
    return result;
  }

  /// Extract natural column rows from a 2D column-level array (32 × n2, row-major).
  static std::vector<double>
  extract_natural_columns_2d(const std::vector<double> &full, int n1_full,
                             int n2) {
    std::vector<double> result(numNatCol_ * n2);
    for (int i = 0; i < numNatCol_; ++i) {
      int src = natural_col_idx_[i];
      for (int j = 0; j < n2; ++j) {
        result[i * n2 + j] = full[src * n2 + j];
      }
    }
    return result;
  }

  /// Extract natural patch int elements from a 1D int array (size 64).
  static std::vector<int32_t>
  extract_natural_patches_int(const std::vector<int32_t> &full) {
    std::vector<int32_t> result(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      result[i] = full[natural_patch_idx_[i]];
    }
    return result;
  }

  /// Extract natural column int elements from a 1D int array (size 32).
  static std::vector<int32_t>
  extract_natural_columns_int(const std::vector<int32_t> &full) {
    std::vector<int32_t> result(numNatCol_);
    for (int i = 0; i < numNatCol_; ++i) {
      result[i] = full[natural_col_idx_[i]];
    }
    return result;
  }

  // ── Urban extraction helpers ──

  /// Extract urban landunit elements from a 1D landunit-level array.
  static std::vector<double>
  extract_urban_lun(const std::vector<double> &full) {
    std::vector<double> result(numUrbanLandunits_);
    for (int i = 0; i < numUrbanLandunits_; ++i)
      result[i] = full[urban_lun_idx_[i]];
    return result;
  }

  /// Extract urban landunit rows from a 2D landunit-level array (n1 × n2, row-major).
  static std::vector<double>
  extract_urban_lun_2d(const std::vector<double> &full, int /*n1_full*/,
                       int n2) {
    std::vector<double> result(numUrbanLandunits_ * n2);
    for (int i = 0; i < numUrbanLandunits_; ++i) {
      int src = urban_lun_idx_[i];
      for (int j = 0; j < n2; ++j)
        result[i * n2 + j] = full[src * n2 + j];
    }
    return result;
  }

  // ── Broadcast helpers ──

  /// Broadcast gridcell-level data (size numGridcells) to natural columns.
  static std::vector<double>
  broadcast_gc_to_col(const std::vector<double> &gc_data) {
    std::vector<double> result(numNatCol_);
    for (int i = 0; i < numNatCol_; ++i) {
      result[i] = gc_data[natural_col_gridcell_[i]];
    }
    return result;
  }

  /// Broadcast gridcell-level data (size numGridcells) to natural patches.
  static std::vector<double>
  broadcast_gc_to_patch(const std::vector<double> &gc_data) {
    std::vector<double> result(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      result[i] = gc_data[natural_patch_gridcell_[i]];
    }
    return result;
  }

  /// Broadcast column-level natural data (size numNatCol) to natural patches.
  static std::vector<double>
  broadcast_col_to_patch(const std::vector<double> &col_data) {
    std::vector<double> result(numNatPatch_);
    for (int i = 0; i < numNatPatch_; ++i) {
      result[i] = col_data[patch_column_natural_[i]];
    }
    return result;
  }

  // ── 2D truncation helper ──

  /// Truncate a row-major 2D array from (n1, n2_full) to (n1, n2_target).
  /// Keeps only the first n2_target columns of each row.
  /// Useful when the Fortran binary stores more vertical levels than the
  /// C++ view expects (e.g., binary NLEVGRND=15 vs C++ NLEVSOI=10).
  static std::vector<double>
  truncate_2d(const std::vector<double> &data, int n1, int n2_full,
              int n2_target) {
    std::vector<double> result(n1 * n2_target);
    for (int i = 0; i < n1; ++i) {
      for (int j = 0; j < n2_target; ++j) {
        result[i * n2_target + j] = data[i * n2_full + j];
      }
    }
    return result;
  }

  // ── 2D layout conversion helpers ──

  /// Convert a row-major 2D array (n1 × n2) to column-major (LayoutLeft).
  /// The DiagnosticReader stores data row-major: data[i*n2+j] = element(i,j).
  /// Kokkos LayoutLeft views expect column-major: data[i+j*n1] = element(i,j).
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

  /// Convert a column-major 2D array (n1 × n2) to row-major.
  /// Used for reading output data back from Kokkos views for comparison.
  static std::vector<double>
  to_row_major(const std::vector<double> &col_major, int n1, int n2) {
    std::vector<double> row_major(n1 * n2);
    for (int i = 0; i < n1; ++i) {
      for (int j = 0; j < n2; ++j) {
        row_major[i * n2 + j] = col_major[i + j * n1];
      }
    }
    return row_major;
  }

  // ── Comparison helpers ──

  /// Compare 1D arrays with relative tolerance.
  /// Entries where the expected value is a Fortran fill/spval (>= 1e+35) are
  /// skipped — the Fortran reference leaves uninitialised slots at 1e+36 while
  /// the C++ kernel typically zeros them out.
  static void expect_near_1d(const double *actual,
                             const std::vector<double> &expected, int n,
                             double rtol, const std::string &varname) {
    for (int i = 0; i < n; ++i) {
      if (std::fabs(expected[i]) >= 1.0e+35)
        continue; // skip fill/spval
      double denom = std::max(std::fabs(expected[i]), 1.0e-30);
      double relerr = std::fabs(actual[i] - expected[i]) / denom;
      EXPECT_LT(relerr, rtol)
          << varname << "[" << i << "]: actual=" << actual[i]
          << " expected=" << expected[i] << " relerr=" << relerr;
    }
  }

  /// Compare 2D arrays (row-major) with relative tolerance.
  /// Entries where the expected value is a Fortran fill/spval (>= 1e+35) are
  /// skipped.
  static void expect_near_2d(const double *actual,
                             const std::vector<double> &expected, int n1,
                             int n2, double rtol,
                             const std::string &varname) {
    for (int i = 0; i < n1; ++i) {
      for (int j = 0; j < n2; ++j) {
        int idx = i * n2 + j;
        if (std::fabs(expected[idx]) >= 1.0e+35)
          continue; // skip fill/spval
        double denom = std::max(std::fabs(expected[idx]), 1.0e-30);
        double relerr = std::fabs(actual[idx] - expected[idx]) / denom;
        EXPECT_LT(relerr, rtol)
            << varname << "[" << i << "," << j
            << "]: actual=" << actual[idx] << " expected=" << expected[idx]
            << " relerr=" << relerr;
      }
    }
  }

  /// Compare 1D int arrays exactly.
  static void expect_eq_int(const int *actual,
                            const std::vector<int32_t> &expected, int n,
                            const std::string &varname) {
    for (int i = 0; i < n; ++i) {
      EXPECT_EQ(actual[i], expected[i])
          << varname << "[" << i << "]: actual=" << actual[i]
          << " expected=" << expected[i];
    }
  }

  // ── Convenience: get a 1D double record or return empty ──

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

  static double
  get_scalar(const std::map<std::string, const DiagRecord *> &records,
             const std::string &varname) {
    auto it = records.find(varname);
    if (it == records.end())
      return 0.0;
    return it->second->scalar;
  }

  // ── Reader accessor ──
  static const DiagnosticReader &reader() { return *reader_; }
};

} // namespace elmxx

#endif // ELMXX_VALIDATION_FIXTURE_H
