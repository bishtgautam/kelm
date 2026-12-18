/// @file ValidationFixture.h
/// Shared GoogleTest fixture for data-driven validation of kELM kernels
/// against Fortran reference data from elm_diagnostics.bin.
///
/// Handles:
///   - One-time binary loading (via SetUpTestSuite)
///   - Topology parsing (filter arrays, patch→column mappings)
///   - Index remapping from Fortran 1-based full arrays to C++ 0-based dense
///     natural-only arrays
///   - Comparison helpers with relative tolerance

#ifndef KELM_VALIDATION_FIXTURE_H
#define KELM_VALIDATION_FIXTURE_H

#include "utils/DiagnosticReader.h"
#include "TestUtils.h"
#include "main/Topology.h"
#include "VarSpec.h"
#include "kELM.h"
#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <initializer_list>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#ifndef KELM_DIAG_BINARY_PATH
#define KELM_DIAG_BINARY_PATH ""
#endif

namespace kelm {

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
    std::string path = KELM_DIAG_BINARY_PATH;
    if (path.empty()) {
      GTEST_SKIP() << "KELM_DIAG_BINARY_PATH not set";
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

    // ── Discover natural + urban topology via shared helpers ──
    auto nat = NaturalTopology::discover(*reader_, 1);
    numNatPatch_ = nat.numPatches;
    numNatCol_   = nat.numColumns;
    natural_patch_idx_    = std::move(nat.patchIdx);
    natural_col_idx_      = std::move(nat.colIdx);
    patch_column_natural_ = std::move(nat.patchColumn);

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

    // Urban topology (optional)
    auto urb = UrbanTopology::discover(*reader_, 1);
    numUrbanLandunits_   = urb.numLandunits;
    urban_lun_idx_       = std::move(urb.lunIdx);
    urban_col_by_surf_   = std::move(urb.colBySurf);
    urban_patch_by_surf_ = std::move(urb.patchBySurf);
  }

  static void TearDownTestSuite() { reader_.reset(); }

  // ── Skip guard ──

  void SetUp() override {
    if (!reader_) {
      GTEST_SKIP() << "Diagnostic binary not available";
    }
  }

  /// Landunit type of each "natural" column (the fixture's natural set is
  /// every non-lake, non-urban column, which includes a glacier column on a
  /// glacier twin), from colmeta. Kernels branch on it (ISTICE).
  static std::vector<int> natural_col_lun_itype(int ts) {
    const auto &lt = reader_->get(ts, "colmeta:lunit_itype").idata;
    std::vector<int> lun(numNatCol_);
    for (int c = 0; c < numNatCol_; ++c) lun[c] = lt[natural_col_idx_[c]];
    return lun;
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

  // to_layout_left() is now a free function in TestUtils.h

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

  // expect_near_1d() is now a free function in TestUtils.h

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

  // get_1d(), get_2d(), get_int() are now free functions in TestUtils.h

  static double
  get_scalar(const std::map<std::string, const DiagRecord *> &records,
             const std::string &varname) {
    auto it = records.find(varname);
    if (it == records.end())
      return 0.0;
    return it->second->scalar;
  }

  // ── Table-driven input helpers ──

  /// Set 1D double column-level inputs from a spec table.
  static void set_col_1d(kELMType elm, const RecordMap &inputs,
                         std::initializer_list<Var1D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto nat = extract_natural_columns(get_1d(inputs, v.name));
      v.setter(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_col_1d: " << v.name;
    }
  }

  /// Set 2D double column-level inputs (row-major → column-major).
  static void set_col_2d(kELMType elm, const RecordMap &inputs,
                         std::initializer_list<Var2D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      int n1, n2;
      auto full = get_2d(inputs, v.name, n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatCol_, n2);
      int sz[2] = {numNatCol_, n2};
      v.setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_col_2d: " << v.name;
    }
  }

  /// Set 2D double column-level inputs with truncation to n2_target columns.
  static void set_col_2d_trunc(kELMType elm, const RecordMap &inputs,
                               int n2_target,
                               std::initializer_list<Var2D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      int n1, n2;
      auto full = get_2d(inputs, v.name, n1, n2);
      auto nat = extract_natural_columns_2d(full, n1, n2);
      auto trunc = truncate_2d(nat, numNatCol_, n2, n2_target);
      auto cm = to_layout_left(trunc, numNatCol_, n2_target);
      int sz[2] = {numNatCol_, n2_target};
      v.setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_col_2d_trunc: " << v.name;
    }
  }

  /// Set 1D int column-level inputs.
  static void set_col_int(kELMType elm, const RecordMap &inputs,
                          std::initializer_list<VarInt> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto nat = extract_natural_columns_int(get_int(inputs, v.name));
      v.setter(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_col_int: " << v.name;
    }
  }

  /// Set 1D double patch-level inputs.
  static void set_patch_1d(kELMType elm, const RecordMap &inputs,
                           std::initializer_list<Var1D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto nat = extract_natural_patches(get_1d(inputs, v.name));
      v.setter(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_patch_1d: " << v.name;
    }
  }

  /// Set 2D double patch-level inputs (row-major → column-major).
  static void set_patch_2d(kELMType elm, const RecordMap &inputs,
                           std::initializer_list<Var2D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      int n1, n2;
      auto full = get_2d(inputs, v.name, n1, n2);
      auto nat = extract_natural_patches_2d(full, n1, n2);
      auto cm = to_layout_left(nat, numNatPatch_, n2);
      int sz[2] = {numNatPatch_, n2};
      v.setter(elm, cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_patch_2d: " << v.name;
    }
  }

  /// Set 1D int patch-level inputs.
  static void set_patch_int(kELMType elm, const RecordMap &inputs,
                            std::initializer_list<VarInt> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto nat = extract_natural_patches_int(get_int(inputs, v.name));
      v.setter(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_patch_int: " << v.name;
    }
  }

  /// Broadcast gridcell-level data to columns, then set via 1D setter.
  /// Gridcell data from the diagnostic binary is already at the right size.
  static void set_gc_to_col(kELMType elm, const RecordMap &inputs,
                            std::initializer_list<Var1D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto gc = get_1d(inputs, v.name);
      auto nat = broadcast_gc_to_col(gc);
      v.setter(elm, nat.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_gc_to_col: " << v.name;
    }
  }

  /// Broadcast gridcell-level data to patches, then set via 1D setter.
  static void set_gc_to_patch(kELMType elm, const RecordMap &inputs,
                              std::initializer_list<Var1D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto gc = get_1d(inputs, v.name);
      auto nat = broadcast_gc_to_patch(gc);
      v.setter(elm, nat.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_gc_to_patch: " << v.name;
    }
  }

  /// Broadcast column-level data to patches, then set via 1D setter.
  static void set_col_to_patch(kELMType elm, const RecordMap &inputs,
                               std::initializer_list<Var1D> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto nat_col = extract_natural_columns(get_1d(inputs, v.name));
      auto nat_patch = broadcast_col_to_patch(nat_col);
      v.setter(elm, nat_patch.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "set_col_to_patch: " << v.name;
    }
  }

  // ── Table-driven output comparison helpers ──

  /// Compare 1D double patch-level outputs against expected.
  static void compare_patch_1d(kELMType elm, const RecordMap &outputs,
                               std::initializer_list<Out1D> vars,
                               double rtol) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto full = get_1d(outputs, v.name);
      if (full.empty())
        continue;
      auto expected = extract_natural_patches(full);
      std::vector<double> actual(numNatPatch_);
      v.getter(elm, actual.data(), numNatPatch_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "compare_patch_1d: " << v.name;
      expect_near_1d(actual.data(), expected, numNatPatch_, rtol, v.name);
    }
  }

  /// Compare 1D double column-level outputs against expected.
  static void compare_col_1d(kELMType elm, const RecordMap &outputs,
                             std::initializer_list<Out1D> vars, double rtol) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto full = get_1d(outputs, v.name);
      if (full.empty())
        continue;
      auto expected = extract_natural_columns(full);
      std::vector<double> actual(numNatCol_);
      v.getter(elm, actual.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "compare_col_1d: " << v.name;
      expect_near_1d(actual.data(), expected, numNatCol_, rtol, v.name);
    }
  }

  /// Compare 2D double patch-level outputs (column-major → row-major).
  static void compare_patch_2d(kELMType elm, const RecordMap &outputs,
                               std::initializer_list<Out2D> vars,
                               double rtol) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      int n1, n2;
      auto full = get_2d(outputs, v.name, n1, n2);
      if (full.empty())
        continue;
      auto expected = extract_natural_patches_2d(full, n1, n2);
      std::vector<double> actual_cm(numNatPatch_ * n2);
      int sz[2] = {numNatPatch_, n2};
      v.getter(elm, actual_cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "compare_patch_2d: " << v.name;
      auto actual = to_row_major(actual_cm, numNatPatch_, n2);
      expect_near_2d(actual.data(), expected, numNatPatch_, n2, rtol, v.name);
    }
  }

  /// Compare 2D double column-level outputs (column-major → row-major).
  static void compare_col_2d(kELMType elm, const RecordMap &outputs,
                             std::initializer_list<Out2D> vars, double rtol) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      int n1, n2;
      auto full = get_2d(outputs, v.name, n1, n2);
      if (full.empty())
        continue;
      auto expected = extract_natural_columns_2d(full, n1, n2);
      std::vector<double> actual_cm(numNatCol_ * n2);
      int sz[2] = {numNatCol_, n2};
      v.getter(elm, actual_cm.data(), sz, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "compare_col_2d: " << v.name;
      auto actual = to_row_major(actual_cm, numNatCol_, n2);
      expect_near_2d(actual.data(), expected, numNatCol_, n2, rtol, v.name);
    }
  }

  /// Compare 1D int column-level outputs.
  static void compare_col_int(kELMType elm, const RecordMap &outputs,
                              std::initializer_list<OutInt> vars) {
    kELMErrorCode ierr;
    for (auto &v : vars) {
      auto full = get_int(outputs, v.name);
      if (full.empty())
        continue;
      auto expected = extract_natural_columns_int(full);
      std::vector<int> actual(numNatCol_);
      v.getter(elm, actual.data(), numNatCol_, &ierr);
      ASSERT_EQ(ierr, KELM_SUCCESS) << "compare_col_int: " << v.name;
      expect_eq_int(actual.data(), expected, numNatCol_, v.name);
    }
  }

  /// Configure the ported Photosynthesis instead of feeding a resistance
  /// trajectory, and switch it on.
  ///
  /// This is the difference between grading the CONSUMER and grading the whole
  /// chain. Feeding canflx_iter:rssun/rssha hands CanopyFluxes ELM's answer;
  /// this makes it compute its own, from ELM's inputs, inside the Newton loop
  /// -- which is where the coupling lives and where a per-iteration error
  /// would compound rather than cancel.
  /// True if this binary carries the Photosynthesis input records.
  ///
  /// They were added to ELM's instrumentation after some binaries were
  /// written -- 1x1_glc's predates them. Without this the photosynthesis-mode
  /// tests throw out of DiagnosticReader::get and report as physics failures.
  static bool have_photosyn_records(int ts) {
    try { (void)reader().get(ts, "photosun_in:vcmaxcint"); return true; }
    catch (const std::exception &) { return false; }
  }

  static void enable_photosynthesis(kELMType elm, int ts) {
    kELMErrorCode ierr;
    RecordMap sun, sha;
    const char *in1[] = {"dayl_factor", "t10", "oair", "cair"};
    for (const char *v : in1) sun[v] = &reader().get(ts, std::string("photosun_in:") + v);
    sun["vcmaxcintsun"] = &reader().get(ts, "photosun_in:vcmaxcint");
    sun["parsun_z"]     = &reader().get(ts, "photosun_in:par_z");
    sun["tlai_z"]       = &reader().get(ts, "photosun_in:tlai_z");
    sha["vcmaxcintsha"] = &reader().get(ts, "photosha_in:vcmaxcint");
    sha["parsha_z"]     = &reader().get(ts, "photosha_in:par_z");

    set_patch_1d(elm, sun, {{"dayl_factor", kELMSetDaylFactor},
                            {"t10", kELMSetT10},
                            {"oair", kELMSetOair},
                            {"cair", kELMSetCair},
                            {"vcmaxcintsun", kELMSetVcmaxcintSun},
                            {"parsun_z", kELMSetParsunZ},
                            {"tlai_z", kELMSetTlaiZ}});
    set_patch_1d(elm, sha, {{"vcmaxcintsha", kELMSetVcmaxcintSha},
                            {"parsha_z", kELMSetParshaZ}});

    // The nine PFT-varying parameters, packed (patch, 9) in LayoutLeft.
    const char *pnames[9] = {"c3psn","leafcn","flnr","fnitr","slatop",
                             "qe","theta_cj","bbbopt","mbbopt"};
    std::vector<double> packed(static_cast<size_t>(numNatPatch_) * 9);
    for (int k = 0; k < 9; ++k) {
      const auto &full = reader().get(ts, std::string("photosun_par:") + pnames[k]).data1d;
      auto nat = extract_natural_patches(full);
      for (int i = 0; i < numNatPatch_; ++i)
        packed[static_cast<size_t>(k) * numNatPatch_ + i] = nat[i];
    }
    int psz[2] = {numNatPatch_, 9};
    kELMSetPhotoPftParams(elm, packed.data(), psz, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // The fourteen uniform ones. Taking element 0 is licensed by
    // test_photosyn_val, which asserts their spread across patches is zero.
    const char *unames[14] = {"fnr","act25","kcha","koha","cpha","vcmaxha",
                              "jmaxha","tpuha","lmrha","vcmaxhd","jmaxhd",
                              "tpuhd","lmrhd","lmrse"};
    double uni[14];
    for (int k = 0; k < 14; ++k)
      uni[k] = reader().get(ts, std::string("photosun_par:") + unames[k]).data1d[0];
    kELMSetPhotoUniform(elm, uni, 14, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    // A BGC recording (B5) ran ELM's CN branch: its bgc_init record carries
    // Q10_mr. An SP recording has none, and keeps the SP branch.
    double q10_mr = 0.0;
    for (int t : reader().timesteps()) {
      try { q10_mr = reader().get(t, "bgc_init:share%Q10_mr").scalar; break; }
      catch (const std::exception &) {}
    }
    kELMSetPhotoUseCN(elm, q10_mr > 0.0 ? 1 : 0, q10_mr > 0.0 ? q10_mr : 1.5, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);

    kELMSetUsePhotosynthesis(elm, 1, &ierr);
    ASSERT_EQ(ierr, KELM_SUCCESS);
  }

  // ── Reader accessor ──
  static const DiagnosticReader &reader() { return *reader_; }
};

} // namespace kelm

#endif // KELM_VALIDATION_FIXTURE_H
