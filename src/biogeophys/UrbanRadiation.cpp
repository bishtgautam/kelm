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
/// U is the device copy of elm.urban (_p_ELMxx::urbanDevice): the kernels
/// read the record through it instead of capturing it, about a thousand
/// views (utils/DeviceStructCopy.h).
void ComputeUrbanRadiation(_p_ELMxx &elm, const UrbanData *U) {
  const int nLandunits = elm.urban.numLandunits;
  if (nLandunits == 0) return;

  Kokkos::parallel_for(
      "UrbanRadiation", nLandunits,
      KOKKOS_LAMBDA(const int l) {
        const UrbanData &urban = *U;
        if (urban.active(l) == 0) return;   // ELM: filter_urbanl is active-only
        UrbanLongwaveLandunit(l, urban);
        UrbanShortwaveLandunit(l, urban);
      });
  Kokkos::fence();
}

void ComputeUrbanRadiation(_p_ELMxx &elm) {
  ComputeUrbanRadiation(elm, elm.urbanDevice.Sync(&elm.urban));
}

} // namespace ELMXX
