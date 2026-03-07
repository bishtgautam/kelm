#ifndef ELMXX_SET_VIEW_HELPERS_H
#define ELMXX_SET_VIEW_HELPERS_H

/// @file SetViewHelpers.h
/// Template helpers for copying raw host pointers into Kokkos::Views.
///
/// Follows URBANxx's UrbanSetterHelpers.h pattern:
///   1. Validate size against view extents
///   2. Wrap raw pointer in an unmanaged Kokkos::View on HostSpace
///   3. Kokkos::deep_copy into the (possibly device-resident) target view
///
/// The templates are parameterized on ViewType so they work with any scalar
/// type (double, int, Real) and any memory space.

#include "ELMxx.h"
#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── SetView (host → device) ─────────────────────────────────────────────

/// Copy a 1-D raw host array into a Kokkos::View.
///
/// @tparam ViewType  A Kokkos::View<Scalar*, ...>
/// @param  view      Destination view (may be on device)
/// @param  values    Source data on host (length elements)
/// @param  length    Number of elements (must match view.extent(0))
/// @param  status    Error code output
template <typename ViewType>
static void SetView1D(ViewType &view,
                      const typename ViewType::value_type *values, int length,
                      ELMxxErrorCode *status) {
  if (values == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (length != static_cast<int>(view.extent(0))) {
      *status = ELMXX_ERR_SIZE_MISMATCH;
      return;
    }
    using Scalar        = typename ViewType::value_type;
    using target_layout = typename ViewType::array_layout;
    auto host_view =
        Kokkos::View<const Scalar *, target_layout, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(values, length);
    Kokkos::deep_copy(view, host_view);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/// Copy a 2-D raw host array into a Kokkos::View.
///
/// @tparam ViewType  A Kokkos::View<Scalar**, ...>
/// @param  view      Destination view (may be on device)
/// @param  values    Source data on host (size[0]*size[1] elements, layout-matched)
/// @param  size      Array of 2 ints: {dim0, dim1}
/// @param  status    Error code output
template <typename ViewType>
static void SetView2D(ViewType &view,
                      const typename ViewType::value_type *values,
                      const int size[2], ELMxxErrorCode *status) {
  if (values == nullptr || size == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (size[0] != static_cast<int>(view.extent(0)) ||
        size[1] != static_cast<int>(view.extent(1))) {
      *status = ELMXX_ERR_SIZE_MISMATCH;
      return;
    }
    using Scalar        = typename ViewType::value_type;
    using target_layout = typename ViewType::array_layout;
    auto host_view =
        Kokkos::View<const Scalar **, target_layout, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(values, size[0],
                                                               size[1]);
    Kokkos::deep_copy(view, host_view);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // namespace ELMXX

#endif // ELMXX_SET_VIEW_HELPERS_H
