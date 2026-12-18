#ifndef KELM_KOKKOS_VIEW_MACROS_H
#define KELM_KOKKOS_VIEW_MACROS_H

namespace KELM {

#define DECLARE_HOST_VIEW(suffix, name) HostArray##suffix name##H;
#define DECLARE_DEVICE_VIEW(suffix, name) Array##suffix name;

// Macro to declare dual arrays (host and device)
#define DECLARE_DUAL_VIEWS(suffix, name)                                       \
  HostArray##suffix name##H;                                                   \
  Array##suffix name;

// Macro to allocate a single view (no initialization)
#define ALLOCATE_VIEW_NO_INIT(viewname, type, ...)                             \
  viewname = type(#viewname, __VA_ARGS__);

// Macro to allocate a single floating-point view with zero initialization
#define ALLOCATE_VIEW(viewname, type, ...)                                     \
  ALLOCATE_VIEW_NO_INIT(viewname, type, __VA_ARGS__)                           \
  Kokkos::deep_copy(viewname, 0.0);

// Macro to allocate a single integer view with zero initialization
#define ALLOCATE_VIEW_INT(viewname, type, ...)                                 \
  ALLOCATE_VIEW_NO_INIT(viewname, type, __VA_ARGS__)                           \
  Kokkos::deep_copy(viewname, 0);

#define ALLOCATE_DEVICE_VIEW(viewname, type, ...)                              \
  ALLOCATE_VIEW(viewname, type, __VA_ARGS__)
#define ALLOCATE_HOST_VIEW(viewname, type, ...)                                \
  ALLOCATE_VIEW(viewname##H, type, __VA_ARGS__)

// Allocate a real view filled with SPVAL (1e36), as ELM allocates its BGC
// types (data_types/Bgc*Data.h); the including file must see SPVAL.
#define ALLOCATE_DEVICE_VIEW_SPVAL(viewname, type, ...)                        \
  ALLOCATE_VIEW_NO_INIT(viewname, type, __VA_ARGS__)                           \
  Kokkos::deep_copy(viewname, SPVAL);

#define ALLOCATE_DEVICE_VIEW_INT(viewname, type, ...)                          \
  ALLOCATE_VIEW_INT(viewname, type, __VA_ARGS__)
#define ALLOCATE_HOST_VIEW_INT(viewname, type, ...)                            \
  ALLOCATE_VIEW_INT(viewname##H, type, __VA_ARGS__)

// Macro to allocate a single view without initialization (no deep_copy).
// Useful for performance when the caller will overwrite all values.
#define ALLOCATE_VIEW_UNINIT(viewname, type, ...)                              \
  viewname = type(Kokkos::view_alloc(Kokkos::WithoutInitializing,              \
                                     #viewname), __VA_ARGS__);

#define ALLOCATE_DEVICE_VIEW_UNINIT(viewname, type, ...)                       \
  ALLOCATE_VIEW_UNINIT(viewname, type, __VA_ARGS__)

// Macro to allocate dual views (host and device)
#define ALLOCATE_DUAL_VIEWS(viewname, suffix, ...)                             \
  ALLOCATE_VIEW(viewname##H, HostArray##suffix, __VA_ARGS__)                   \
  ALLOCATE_VIEW(viewname, Array##suffix, __VA_ARGS__)

} // namespace KELM

#endif // KELM_KOKKOS_VIEW_MACROS_H
