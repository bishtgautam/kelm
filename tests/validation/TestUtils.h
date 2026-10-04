/// @file TestUtils.h
/// Shared utility functions for data-driven validation tests.
///
/// These are free functions used by both ValidationFixture and
/// UrbanValidationFixture to avoid duplicating layout-conversion,
/// comparison, and record-access helpers.

#ifndef ELMXX_TEST_UTILS_H
#define ELMXX_TEST_UTILS_H

#include "utils/DiagnosticReader.h"
#include <cmath>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <vector>

namespace elmxx {

/// Relative-error comparison (with absolute fallback for values near zero).
inline bool relClose(double computed, double expected, double rtol,
                     double atol = 1.0e-30) {
  double diff = std::fabs(computed - expected);
  double denom = std::max(std::fabs(expected), atol);
  return diff <= rtol * denom;
}

/// Convert row-major (n1 × n2) to column-major (LayoutLeft).
inline std::vector<double>
to_layout_left(const std::vector<double> &row_major, int n1, int n2) {
  std::vector<double> col_major(n1 * n2);
  for (int i = 0; i < n1; ++i) {
    for (int j = 0; j < n2; ++j) {
      col_major[i + j * n1] = row_major[i * n2 + j];
    }
  }
  return col_major;
}

/// Compare 1D arrays with relative tolerance, skipping fill values (>= 1e+35).
inline void expect_near_1d(const double *actual,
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

/// Extract a 1D double field from a record map.
inline std::vector<double>
get_1d(const std::map<std::string, const DiagRecord *> &records,
       const std::string &varname) {
  auto it = records.find(varname);
  if (it == records.end())
    return {};
  // Config scalars (dtime, origflag, e_ice, ...) are written by ELM with
  // diag_snapshot_scalar, i.e. ndims == 0, which populates `scalar` and leaves
  // `data1d` empty. Surface them as a one-element vector so callers can treat
  // scalar and 1-D records alike; otherwise they read as "not found" and
  // callers with a default silently use the wrong value.
  if (it->second->ndims == 0)
    return {it->second->scalar};
  return it->second->data1d;
}

/// Extract a 2D double field (row-major) from a record map.
inline std::vector<double>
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

/// Extract a 1D int field from a record map.
inline std::vector<int32_t>
get_int(const std::map<std::string, const DiagRecord *> &records,
        const std::string &varname) {
  auto it = records.find(varname);
  if (it == records.end())
    return {};
  return it->second->idata;
}

} // namespace elmxx

#endif // ELMXX_TEST_UTILS_H
