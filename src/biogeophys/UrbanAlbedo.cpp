/// @file UrbanAlbedo.cpp
/// Kokkos launch for UrbanAlbedo.
///
/// Invoked from the C API via ELMxxComputeUrbanAlbedo().

#include "main/ELMImpl.h"
#include "biogeophys/UrbanAlbedoImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch UrbanAlbedo over all urban landunits.
// ELM: UrbanAlbedoMod :: UrbanAlbedo (driver)
void ComputeUrbanAlbedo(_p_ELMxx &elm) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  const auto urban = elm.urban;

  // ELM: num_solar, the count of sunlit landunits in the call
  int numSolar = 0;
  Kokkos::parallel_reduce(
      "UrbanAlbedoNumSolar", nLandunits,
      KOKKOS_LAMBDA(const int l, int &n) {
        if (urban.active(l) != 0 && urban.coszen(l) > 0.0) n += 1;
      },
      numSolar);
  const bool anySolar = numSolar > 0;

  Kokkos::parallel_for(
      "UrbanAlbedo", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanAlbedoLandunit(l, urban, anySolar);
      });
  Kokkos::fence();
}

} // namespace ELMXX
