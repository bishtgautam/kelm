/// @file ForcingDerivedImpl.h
/// Quantities that are pure functions of the atmospheric forcing and of
/// static column geometry, computed on the device so they need not cross.
///
/// Both of these used to be host-side. Air density was derived in
/// elmxx_kokkos_push_forcing and shipped as a fifteenth forcing field; the
/// cosine of the solar zenith angle was computed by elmxx_push_coszen and
/// shipped as a second per-step crossing. Neither depends on anything the
/// host owns beyond scalars, so both belong here and the forcing crossing is
/// now the only per-step traffic.
#ifndef ELMXX_FORCING_DERIVED_IMPL_H
#define ELMXX_FORCING_DERIVED_IMPL_H

#include "private/Constants.h"
#include "private/ForcingDerivedData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Cosine of the solar zenith angle. Ported from shr_orb_mod's shr_orb_cosz,
/// the default branch: the call site passes neither dt_avg nor uniform_angle,
/// and constant_zenith_angle_deg is -1 unless a driver explicitly overrides
/// it (aquaplanet configurations do; ELMxx does not support those, and if it
/// ever does this needs the same override).
// ELM: shr_orb_mod :: shr_orb_cosz
KOKKOS_INLINE_FUNCTION
double OrbCosz(double jday, double lat, double lon, double declin) {
  return Kokkos::sin(lat) * Kokkos::sin(declin)
       - Kokkos::cos(lat) * Kokkos::cos(declin)
       * Kokkos::cos((jday - Kokkos::floor(jday)) * 2.0 * RPI + lon);
}

// ELMxx-only: device-side forcing derivations (ELM sets forc_rho in lnd_import_export and coszen with shr_orb_cosz)
KOKKOS_INLINE_FUNCTION
void ForcingDerived(const int c, const ForcingDerivedData &d) {
  // Air density from vapour pressure, as ELM's atmosphere import derives it.
  // Guarded because elmxx_init_albedo runs this kernel for coszen before any
  // forcing has been pushed, where forc_t is still zero.
  if (d.compute_rho) {
    const double q  = d.forc_q(c);
    const double vp = q * d.forc_pbot(c) / (0.622 + 0.378 * q);
    d.forc_rho(c) = (d.forc_pbot(c) - 0.378 * vp) / (RAIR * d.forc_t(c));
  }

  d.coszen(c) = OrbCosz(d.jday, d.lat_rad(c), d.lon_rad(c), d.declin);
}

} // namespace ELMXX

#endif // ELMXX_FORCING_DERIVED_IMPL_H
