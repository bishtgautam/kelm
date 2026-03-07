#ifndef ELMXX_GET_VIEW_HELPERS_H
#define ELMXX_GET_VIEW_HELPERS_H

/// @file GetViewHelpers.h
/// Template helpers for copying Kokkos::Views back to raw host pointers.
///
/// Mirror of SetViewHelpers.h — copies device → host using
/// Kokkos::deep_copy into an unmanaged host view wrapping the caller's
/// raw pointer.  Follows URBANxx's UrbanGetterHelpers.h pattern.

#include "ELMxx.h"
#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── GetView (device → host) ─────────────────────────────────────────────

/// Copy a 1-D Kokkos::View into a raw host array.
///
/// @tparam ViewType  A Kokkos::View<Scalar*, ...>
/// @param  view      Source view (may be on device)
/// @param  values    Destination buffer on host (length elements)
/// @param  length    Number of elements (must match view.extent(0))
/// @param  status    Error code output
template <typename ViewType>
static void GetView1D(const ViewType &view,
                      typename ViewType::non_const_value_type *values,
                      int length, ELMxxErrorCode *status) {
  if (values == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (length != static_cast<int>(view.extent(0))) {
      *status = ELMXX_ERR_SIZE_MISMATCH;
      return;
    }
    using Scalar        = typename ViewType::non_const_value_type;
    using target_layout = typename ViewType::array_layout;
    auto host_view =
        Kokkos::View<Scalar *, target_layout, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(values, length);
    Kokkos::deep_copy(host_view, view);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/// Copy a 2-D Kokkos::View into a raw host array.
///
/// @tparam ViewType  A Kokkos::View<Scalar**, ...>
/// @param  view      Source view (may be on device)
/// @param  values    Destination buffer on host (size[0]*size[1] elements)
/// @param  size      Array of 2 ints: {dim0, dim1}
/// @param  status    Error code output
template <typename ViewType>
static void GetView2D(const ViewType &view,
                      typename ViewType::non_const_value_type *values,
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
    using Scalar        = typename ViewType::non_const_value_type;
    using target_layout = typename ViewType::array_layout;
    auto host_view =
        Kokkos::View<Scalar **, target_layout, Kokkos::HostSpace,
                     Kokkos::MemoryTraits<Kokkos::Unmanaged>>(values, size[0],
                                                               size[1]);
    Kokkos::deep_copy(host_view, view);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // namespace ELMXX

#endif // ELMXX_GET_VIEW_HELPERS_H
