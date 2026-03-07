#ifndef ELMXX_DATA_TYPES_H
#define ELMXX_DATA_TYPES_H

#include <Kokkos_Core.hpp>

namespace ELMXX {

// Standard integer and floating point types
using I4 = std::int32_t; ///< alias for 32-bit integer
using I8 = std::int64_t; ///< alias for 64-bit integer
using R4 = float;        ///< alias for 32-bit (single prec) real
using R8 = double;       ///< alias for 64-bit (double prec) real

/// Generic real: 64-bit (default) or 32-bit (if -DSINGLE_PRECISION used)
#ifdef SINGLE_PRECISION
using Real = float;
#else
using Real = double;
#endif

// User-defined literal for generic reals
KOKKOS_INLINE_FUNCTION constexpr Real operator""_Real(long double x) {
  return static_cast<Real>(x);
}

// ---- Memory space aliases ----
#ifdef ENABLE_CUDA
using MemSpace = Kokkos::CudaSpace;
#elif ENABLE_HIP
using MemSpace = Kokkos::Experimental::HIPSpace;
#elif ENABLE_SYCL
using MemSpace = Kokkos::Experimental::SYCLDeviceUSMSpace;
#elif ENABLE_OPENMP
using MemSpace = Kokkos::HostSpace;
#elif ENABLE_SERIAL
using MemSpace = Kokkos::HostSpace;
#else
#error "None of ENABLE_CUDA, ENABLE_HIP, ENABLE_OPENMP, ENABLE_SERIAL is defined."
#endif

// ---- Memory layout aliases ----
#ifdef LAYOUT_RIGHT
using MemLayout    = Kokkos::LayoutRight;
using MemInvLayout = Kokkos::LayoutLeft;
#elif LAYOUT_LEFT
using MemLayout    = Kokkos::LayoutLeft;
using MemInvLayout = Kokkos::LayoutRight;
#else
#error "Memory layout is not defined (need LAYOUT_LEFT or LAYOUT_RIGHT)."
#endif

using HostMemSpace     = Kokkos::HostSpace;
using HostMemLayout    = MemLayout;
using HostMemInvLayout = MemInvLayout;

// ---- Kokkos::View type generators ----
#define ELMXX_MAKE_VIEW_DIMS(N, V, T, ML, MS)                                 \
  using N##1D##T = Kokkos::V<T *, ML, MS>;                                    \
  using N##2D##T = Kokkos::V<T **, ML, MS>;                                   \
  using N##3D##T = Kokkos::V<T ***, ML, MS>;                                  \
  using N##4D##T = Kokkos::V<T ****, ML, MS>;                                 \
  using N##5D##T = Kokkos::V<T *****, ML, MS>;

#define ELMXX_MAKE_VIEW_TYPES(N, V, ML, MS)                                    \
  ELMXX_MAKE_VIEW_DIMS(N, V, I4, ML, MS)                                      \
  ELMXX_MAKE_VIEW_DIMS(N, V, I8, ML, MS)                                      \
  ELMXX_MAKE_VIEW_DIMS(N, V, R4, ML, MS)                                      \
  ELMXX_MAKE_VIEW_DIMS(N, V, R8, ML, MS)                                      \
  ELMXX_MAKE_VIEW_DIMS(N, V, Real, ML, MS)

// Device arrays: Array1DR8, Array2DI4, etc.
ELMXX_MAKE_VIEW_TYPES(Array, View, MemLayout, Kokkos::DefaultExecutionSpace)

// Host arrays: HostArray1DR8, HostArray2DI4, etc.
ELMXX_MAKE_VIEW_TYPES(HostArray, View, HostMemLayout, HostMemSpace)

#undef ELMXX_MAKE_VIEW_TYPES
#undef ELMXX_MAKE_VIEW_DIMS

template <class T>
inline constexpr bool isKokkosArray = Kokkos::is_view<T>::value;

} // namespace ELMXX

#endif // ELMXX_DATA_TYPES_H
