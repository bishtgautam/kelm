/// @file DeviceStructCopy.h
/// A device-resident copy of host structs of Kokkos views, for kernels that
/// would otherwise capture a large struct by value.
///
/// Why: a kernel's lambda is its argument block. CUDA passes at most 4 KB of
/// arguments, so Kokkos copies a larger functor to device memory before the
/// launch and waits on that copy, and copying the struct on the host also
/// increments every view's reference count. An urban record (UrbanData,
/// about a thousand views) made that the cost of every urban launch: tens of
/// microseconds each, many per step, more than the physics on a few thousand
/// landunits. With this copy a kernel captures one pointer and reads the
/// struct where it already lives:
///
///   const UrbanData *U = urbanCopy.Sync(&e.urban);
///   KELM::parallel_for(n, KOKKOS_LAMBDA(int k) { const auto &u = *U; ... });
///
/// How: Sync compares the struct's bytes with the last copy and, only when
/// they differ (a view reallocated or reassigned, a count changed), copies
/// them to the device again. The copy is bytes, not a C++ copy: it holds no
/// references, so the host struct must outlive every kernel that reads it,
/// and kernels must only read the views (through them they may write the
/// data) -- the same contract as a functor Kokkos copies to device memory.
#ifndef KELM_DEVICE_STRUCT_COPY_H
#define KELM_DEVICE_STRUCT_COPY_H

#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <string>
#include <vector>

namespace KELM {

template <class T>
class DeviceStructCopy {
 public:
  explicit DeviceStructCopy(std::string label = "DeviceStructCopy")
      : label_(std::move(label)) {}

  /// Device pointer to a copy of host[0..n), refreshed when its bytes change.
  const T *Sync(const T *host, int n = 1) {
    const size_t bytes = sizeof(T) * static_cast<size_t>(n);
    const auto *src = static_cast<const unsigned char *>(static_cast<const void *>(host));
    if (bytes != last_.size() || std::memcmp(last_.data(), src, bytes) != 0) {
      last_.assign(src, src + bytes);
      if (dev_.extent(0) != bytes)
        dev_ = Kokkos::View<unsigned char *, KELM::ExecSpace>(
            Kokkos::view_alloc(Kokkos::WithoutInitializing, label_), bytes);
      Kokkos::View<unsigned char *, Kokkos::HostSpace, Kokkos::MemoryUnmanaged>
          h(last_.data(), bytes);
      Kokkos::deep_copy(dev_, h);
      ++generation_;
    }
    return static_cast<const T *>(static_cast<const void *>(dev_.data()));
  }

  /// Counts the copies Sync made: it changes exactly when the device copy
  /// did, so what is derived from the struct can be remade only then.
  unsigned long Generation() const { return generation_; }

 private:
  std::string label_;
  std::vector<unsigned char> last_;
  Kokkos::View<unsigned char *, KELM::ExecSpace> dev_;
  unsigned long generation_ = 0;
};

} // namespace KELM

#endif // KELM_DEVICE_STRUCT_COPY_H
