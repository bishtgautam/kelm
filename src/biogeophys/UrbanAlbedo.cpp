/// @file UrbanAlbedo.cpp
/// Kokkos launch for UrbanAlbedo.
///
/// Invoked from the C API via kELMComputeUrbanAlbedo().

#include "main/ELMImpl.h"
#include "biogeophys/UrbanAlbedoImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Launch UrbanAlbedo over all urban landunits.
// ELM: UrbanAlbedoMod :: UrbanAlbedo (driver)
/// U is the device copy of elm.urban (_p_kELM::urbanDevice): the kernels
/// read the record through it instead of capturing it, about a thousand
/// views (utils/DeviceStructCopy.h).
void ComputeUrbanAlbedo(_p_kELM &elm, const UrbanData *U) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  // ELM: num_solar, the count of sunlit landunits in the call
  int numSolar = 0;
  Kokkos::parallel_reduce(
      "UrbanAlbedoNumSolar", nLandunits,
      KOKKOS_LAMBDA(const int l, int &n) {
        const UrbanData &urban = *U;
        if (urban.active(l) != 0 && urban.coszen(l) > 0.0) n += 1;
      },
      numSolar);
  const bool anySolar = numSolar > 0;

  Kokkos::parallel_for(
      "UrbanAlbedo", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        const UrbanData &urban = *U;
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanAlbedoLandunit(l, urban, anySolar);
      });
  Kokkos::fence();
}

void ComputeUrbanAlbedo(_p_kELM &elm) {
  ComputeUrbanAlbedo(elm, elm.urbanDevice.Sync(&elm.urban));
}

} // namespace KELM
