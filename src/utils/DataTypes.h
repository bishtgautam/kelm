#ifndef KELM_DATA_TYPES_H
#define KELM_DATA_TYPES_H

#include <Kokkos_Core.hpp>

#include <cstdint>
#include <string>
#include <type_traits>
#include <utility>

namespace KELM {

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

// ---- Execution and memory spaces ----
// Every kELM kernel runs on KELM::ExecSpace and every device array lives in
// its memory space. By default that is Kokkos's default execution space (the
// GPU in a CUDA/HIP build). Built with KELM_USE_HOST, kELM runs on the host
// execution space instead, while the other components of a coupled model
// keep the default space of the same Kokkos runtime: kELM on the CPU, the
// atmosphere on the GPU, in one executable.
#ifdef KELM_USE_HOST
using ExecSpace = Kokkos::DefaultHostExecutionSpace;
#else
using ExecSpace = Kokkos::DefaultExecutionSpace;
#endif
using MemSpace = ExecSpace::memory_space;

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
#define KELM_MAKE_VIEW_DIMS(N, V, T, ML, MS)                                 \
  using N##1D##T = Kokkos::V<T *, ML, MS>;                                    \
  using N##2D##T = Kokkos::V<T **, ML, MS>;                                   \
  using N##3D##T = Kokkos::V<T ***, ML, MS>;                                  \
  using N##4D##T = Kokkos::V<T ****, ML, MS>;                                 \
  using N##5D##T = Kokkos::V<T *****, ML, MS>;

#define KELM_MAKE_VIEW_TYPES(N, V, ML, MS)                                    \
  KELM_MAKE_VIEW_DIMS(N, V, I4, ML, MS)                                      \
  KELM_MAKE_VIEW_DIMS(N, V, I8, ML, MS)                                      \
  KELM_MAKE_VIEW_DIMS(N, V, R4, ML, MS)                                      \
  KELM_MAKE_VIEW_DIMS(N, V, R8, ML, MS)                                      \
  KELM_MAKE_VIEW_DIMS(N, V, Real, ML, MS)

// Device arrays: Array1DR8, Array2DI4, etc.
KELM_MAKE_VIEW_TYPES(Array, View, MemLayout, ExecSpace)

// Host arrays: HostArray1DR8, HostArray2DI4, etc.
KELM_MAKE_VIEW_TYPES(HostArray, View, HostMemLayout, HostMemSpace)

#undef KELM_MAKE_VIEW_TYPES
#undef KELM_MAKE_VIEW_DIMS

// ---- Parallel dispatch on KELM::ExecSpace ----
// kELM calls KELM::parallel_for/_reduce/_scan, never the Kokkos ones
// directly: a bare count becomes a RangePolicy on KELM::ExecSpace, and an
// explicit policy must already name KELM::ExecSpace (checked at compile
// time), so no kernel can fall back to Kokkos's default space by accident.
namespace detail {

template <class T>
inline constexpr bool isLabel =
    std::is_convertible_v<const std::decay_t<T> &, std::string>;

template <class N, std::enable_if_t<std::is_integral_v<std::decay_t<N>>, int> = 0>
inline Kokkos::RangePolicy<ExecSpace> MakePolicy(N n) {
  return Kokkos::RangePolicy<ExecSpace>(0, static_cast<std::int64_t>(n));
}

template <class P, std::enable_if_t<Kokkos::is_execution_policy<std::decay_t<P>>::value,
                                    int> = 0>
inline decltype(auto) MakePolicy(P &&p) {
  static_assert(std::is_same_v<typename std::decay_t<P>::execution_space, ExecSpace>,
                "a kELM kernel policy must run on KELM::ExecSpace");
  return std::forward<P>(p);
}

} // namespace detail

template <class L, class P, class... Args,
          std::enable_if_t<detail::isLabel<L>, int> = 0>
inline void parallel_for(const L &label, P &&p, Args &&...args) {
  Kokkos::parallel_for(std::string(label), detail::MakePolicy(std::forward<P>(p)),
                       std::forward<Args>(args)...);
}
template <class P, class... Args, std::enable_if_t<!detail::isLabel<P>, int> = 0>
inline void parallel_for(P &&p, Args &&...args) {
  Kokkos::parallel_for(detail::MakePolicy(std::forward<P>(p)), std::forward<Args>(args)...);
}

template <class L, class P, class... Args,
          std::enable_if_t<detail::isLabel<L>, int> = 0>
inline void parallel_reduce(const L &label, P &&p, Args &&...args) {
  Kokkos::parallel_reduce(std::string(label), detail::MakePolicy(std::forward<P>(p)),
                          std::forward<Args>(args)...);
}
template <class P, class... Args, std::enable_if_t<!detail::isLabel<P>, int> = 0>
inline void parallel_reduce(P &&p, Args &&...args) {
  Kokkos::parallel_reduce(detail::MakePolicy(std::forward<P>(p)),
                          std::forward<Args>(args)...);
}

template <class L, class P, class... Args,
          std::enable_if_t<detail::isLabel<L>, int> = 0>
inline void parallel_scan(const L &label, P &&p, Args &&...args) {
  Kokkos::parallel_scan(std::string(label), detail::MakePolicy(std::forward<P>(p)),
                        std::forward<Args>(args)...);
}
template <class P, class... Args, std::enable_if_t<!detail::isLabel<P>, int> = 0>
inline void parallel_scan(P &&p, Args &&...args) {
  Kokkos::parallel_scan(detail::MakePolicy(std::forward<P>(p)), std::forward<Args>(args)...);
}

template <class T>
inline constexpr bool isKokkosArray = Kokkos::is_view<T>::value;

} // namespace KELM

#endif // KELM_DATA_TYPES_H
