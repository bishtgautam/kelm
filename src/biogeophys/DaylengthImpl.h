/// @file DaylengthImpl.h
/// Day length and the previous step's: ELM DaylengthMod :: InitDaylength,
/// UpdateDaylength (B7a). BGC's phenology reads both (season-deciduous
/// onset/offset compares dayl with prev_dayl and crit_dayl).
///
/// ELM's first step after initialisation (startup or continue) does NOT
/// update: InitDaylength set dayl from the start time's declination and
/// prev_dayl from the step before's, and UpdateDaylength skips once. Every
/// later step rolls dayl into prev_dayl and recomputes dayl from that
/// step's declination -- ELM's `declin`, from get_curr_calday(), not
/// `declinp1` (the next radiation step's), which is what kELM's step
/// receives today. The host must pass `declin` (B7b).
#ifndef KELM_DAYLENGTH_IMPL_H
#define KELM_DAYLENGTH_IMPL_H

#include "biogeophys/PhotosynForcingImpl.h"  // Daylength (ELM DaylengthMod :: daylength)
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: DaylengthMod :: InitDaylength
KOKKOS_INLINE_FUNCTION void InitDaylengthCell(const int g, const Array1DReal &lat, double declin,
                                              double declinm1, const Array1DReal &dayl,
                                              const Array1DReal &prev_dayl) {
  prev_dayl(g) = Daylength(lat(g), declinm1);
  dayl(g) = Daylength(lat(g), declin);
}

/// first_step: the first step after InitDaylength, which ELM skips.
// ELM: DaylengthMod :: UpdateDaylength
KOKKOS_INLINE_FUNCTION void UpdateDaylengthCell(const int g, const Array1DReal &lat, double declin,
                                                bool first_step, const Array1DReal &dayl,
                                                const Array1DReal &prev_dayl) {
  if (first_step) return;
  prev_dayl(g) = dayl(g);
  dayl(g) = Daylength(lat(g), declin);
}

} // namespace KELM

#endif // KELM_DAYLENGTH_IMPL_H
