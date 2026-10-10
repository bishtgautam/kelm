/// @file UrbanRadiation.cpp
/// Kokkos parallel_for launch for UrbanRadiation (LW + SW).
///
/// Invoked from the C API via ELMxxComputeUrbanRadiation().

#include "main/ELMImpl.h"
#include "biogeophys/UrbanRadiationImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch the UrbanRadiation kernels over all urban landunits.
// ELM: UrbanRadiationMod :: UrbanRadiation (driver)
void ComputeUrbanRadiation(_p_ELMxx &elm) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  const auto urban = elm.urban;

  Kokkos::parallel_for(
      "UrbanRadiation", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanLongwaveLandunit(l, urban);
        UrbanShortwaveLandunit(l, urban);
      });
  Kokkos::fence();
}

} // namespace ELMXX
