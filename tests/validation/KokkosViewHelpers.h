/// @file KokkosViewHelpers.h
/// Template helpers for host↔device Kokkos view transfers and layer
/// conversion between 20-element binary arrays and 21-element internal
/// arrays (SoilTemperature SSW insertion/extraction).
///
/// Used by test_integration.cpp, test_soiltemp_val.cpp, and
/// test_soiltemp_urban_val.cpp.

#ifndef ELMXX_KOKKOS_VIEW_HELPERS_H
#define ELMXX_KOKKOS_VIEW_HELPERS_H

#include "utils/DiagnosticReader.h" // DiagRecord
#include "main/Constants.h" // NLEVSNO, NLEVGRND
#include <Kokkos_Core.hpp>
#include <cstdint>
#include <vector>

namespace kv {

using namespace ELMXX; // NLEVSNO, NLEVGRND

// ── Scalar access ──────────────────────────────────────────────────

template <typename V>
void set(V view, int i, typename V::value_type val) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  h(i) = val;
  Kokkos::deep_copy(view, h);
}

template <typename V>
typename V::value_type get(V view, int i) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  return h(i);
}

// ── Row access ─────────────────────────────────────────────────────

template <typename V>
void set_row(V view, int row, const double *src, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j)
    h(row, j) = src[j];
  Kokkos::deep_copy(view, h);
}

template <typename V>
void get_row(V view, int row, double *dst, int ncols) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < ncols; ++j)
    dst[j] = h(row, j);
}

// ── Bulk copy ──────────────────────────────────────────────────────

template <typename V>
void bulk(V view, const std::vector<double> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()); ++i)
    h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

template <typename V>
void bulk_int(V view, const std::vector<int32_t> &src) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < static_cast<int>(src.size()); ++i)
    h(i) = src[i];
  Kokkos::deep_copy(view, h);
}

/// Bulk-copy a 2D DiagRecord (row-major) into a Kokkos 2D view.
template <typename V>
void bulk_2d(V view, const elmxx::DiagRecord &rec) {
  auto h = Kokkos::create_mirror_view(view);
  for (int i = 0; i < rec.n1; ++i)
    for (int j = 0; j < rec.n2; ++j)
      h(i, j) = rec.data2d[i * rec.n2 + j];
  Kokkos::deep_copy(view, h);
}

// ── 20↔21 layer conversion (SoilTemperature SSW slot) ─────────────
// Binary stores NLEVTOT (=20) layers: [snow₀₋₄ | soil₀₋₁₄].
// The SoilTemperature kernel uses NLEVTOT+1 (=21): [snow₀₋₄ | SSW₅ | soil₆₋₂₀].
// For zi (interfaces): binary has 21 → internal has 22.

/// Write 20-element binary data into a 21-element view row (insert SSW at NLEVSNO).
template <typename V>
void set_row_20to21(V view, int row, const double *src20, double ssw_val) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j < NLEVSNO; ++j)
    h(row, j) = src20[j];
  h(row, NLEVSNO) = ssw_val;
  for (int j = 0; j < NLEVGRND; ++j)
    h(row, NLEVSNO + 1 + j) = src20[NLEVSNO + j];
  Kokkos::deep_copy(view, h);
}

/// Write 21-element binary zi into a 22-element view row (duplicate ground surface for SSW).
template <typename V>
void set_zi_21to22(V view, int row, const double *src21) {
  auto h = Kokkos::create_mirror_view(view);
  Kokkos::deep_copy(h, view);
  for (int j = 0; j <= NLEVSNO; ++j)
    h(row, j) = src21[j];
  h(row, NLEVSNO + 1) = src21[NLEVSNO]; // SSW bottom = ground surface
  for (int j = NLEVSNO + 1; j < NLEVSNO + 1 + NLEVGRND; ++j)
    h(row, j + 1) = src21[j];
  Kokkos::deep_copy(view, h);
}

/// Strip SSW from a 21-element array back to 20 elements.
inline void convert_21to20(const double *in21, double *out20) {
  for (int j = 0; j < NLEVSNO; ++j)
    out20[j] = in21[j];
  for (int j = 0; j < NLEVGRND; ++j)
    out20[NLEVSNO + j] = in21[NLEVSNO + 1 + j];
}

// ── Convenience aliases (longer names used by standalone validation tests) ──

template <typename V, typename T>
void set_1d(V view, int i, T val) { set(view, i, val); }

template <typename V>
auto get_1d(V view, int i) { return get(view, i); }

template <typename V>
void set_2d_row(V view, int row, const double *src, int ncols) {
  set_row(view, row, src, ncols);
}

template <typename V>
void get_2d_row(V view, int row, double *dst, int ncols) {
  get_row(view, row, dst, ncols);
}

template <typename V>
void set_2d_row_20to21(V view, int row, const double *src20, double ssw) {
  set_row_20to21(view, row, src20, ssw);
}

} // namespace kv

#endif // ELMXX_KOKKOS_VIEW_HELPERS_H
