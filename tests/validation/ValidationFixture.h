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

  static inline int numNatPatch_ = 0;
  static inline int numNatCol_ = 0;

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

  // ── Comparison helpers ──

  /// Compare 1D arrays with relative tolerance.
  static void expect_near_1d(const double *actual,
                             const std::vector<double> &expected, int n,
                             double rtol, const std::string &varname) {
    for (int i = 0; i < n; ++i) {
      double denom = std::max(std::fabs(expected[i]), 1.0e-30);
      double relerr = std::fabs(actual[i] - expected[i]) / denom;
      EXPECT_LT(relerr, rtol)
          << varname << "[" << i << "]: actual=" << actual[i]
          << " expected=" << expected[i] << " relerr=" << relerr;
    }
  }

  /// Compare 2D arrays (row-major) with relative tolerance.
  static void expect_near_2d(const double *actual,
                             const std::vector<double> &expected, int n1,
                             int n2, double rtol,
                             const std::string &varname) {
    for (int i = 0; i < n1; ++i) {
      for (int j = 0; j < n2; ++j) {
        int idx = i * n2 + j;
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
