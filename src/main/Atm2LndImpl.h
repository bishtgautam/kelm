/// @file Atm2LndImpl.h
/// fineTOP: grid-scale topographic effects on the radiation forcing.
///
/// ELM: atm2lndMod :: topographic_effects_on_radiation (Hao et al. 2022), run
/// at the start of each step, after the forcing arrives and before any
/// surface reads it. Direct shortwave is rescaled by the incidence angle on
/// the slope and shaded by the horizon toward the sun; diffuse shortwave and
/// longwave by the sky view factor; and the terrain around the cell reflects
/// and emits back onto it (terrain configuration factor x last step's
/// gridcell albedo and outgoing longwave). The plane-parallel values are kept
/// beside the adjusted ones (*_pp).
#ifndef KELM_ATM2LND_IMPL_H
#define KELM_ATM2LND_IMPL_H

#include "main/Constants.h"
#include "main/ForcingDerivedImpl.h"
#include "data_types/CellData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Solar azimuth angle, from north, positive to the east [radians].
// ELM: shr_orb_mod :: shr_orb_azimuth
KOKKOS_INLINE_FUNCTION
double OrbAzimuth(double jday, double lat, double lon, double declin, double z) {
  constexpr double pi = RPI;   // shr_orb_mod's pi (SHR_CONST_PI)
  double hour_angle = 2.0 * pi * ((jday - Kokkos::floor(jday)) - 0.5) + lon;
  if (hour_angle > pi) hour_angle = hour_angle - 2.0 * pi;
  double az = (Kokkos::sin(declin) * Kokkos::cos(lat)
             - Kokkos::cos(declin) * Kokkos::sin(lat) * Kokkos::cos(hour_angle))
            / Kokkos::sin(z);
  az = Kokkos::fmax(-1.0, Kokkos::fmin(az, 1.0));
  az = Kokkos::acos(az);
  if (hour_angle > 0.0) az = 2.0 * pi - az;
  return az;
}

/// Cosine of the solar incidence angle on the cell's slope for the next
/// radiation step, floored at 0.1 where the slope faces away from the sun
/// ("although direct solar radiation is zero, we need to calculate diffuse
/// albedo in this case").
// ELM: SurfaceAlbedoMod :: SurfaceAlbedo (use_finetop_rad cosinc_gcell block)
KOKKOS_INLINE_FUNCTION
double SurfaceAlbedoCosinc(double jday, double lat, double lon, double declin,
                           double slope_deg, double aspect_deg) {
  constexpr double deg2rad = RPI / 180.0;   // ELM: SHR_CONST_PI/180._r8
  const double coszen = OrbCosz(jday, lat, lon, declin);
  const double sza = Kokkos::acos(coszen);
  const double saa = OrbAzimuth(jday, lat, lon, declin, sza);
  const double slope_rad = slope_deg * deg2rad;
  const double aspect_rad = aspect_deg * deg2rad;
  double cosinc = Kokkos::cos(slope_rad) * coszen
                + Kokkos::sin(slope_rad) * Kokkos::sin(sza) * Kokkos::cos(aspect_rad - saa);
  cosinc = Kokkos::fmax(-1.0, Kokkos::fmin(cosinc, 1.0));
  if (cosinc <= 0.0) cosinc = 0.1;
  return cosinc;
}

/// Adjust cell g's radiation forcing in place, keeping the plane-parallel
/// values in the *_pp views. jday/declin are the next radiation step's
/// (ELM passes nextsw_cday and declinp1).
// ELM: atm2lndMod :: topographic_effects_on_radiation
KOKKOS_INLINE_FUNCTION
void TopographicEffectsOnRadiation(int g, const CellData &cell, double jday,
                                   double declin) {
  constexpr double deg2rad = RPI / 180.0;   // ELM: SHR_CONST_PI/180._r8

  for (int ib = 0; ib < NUMRAD; ++ib) {
    cell.forc_solad_pp(g, ib) = cell.forc_solad(g, ib);
    cell.forc_solai_pp(g, ib) = cell.forc_solai(g, ib);
  }
  cell.forc_lwrad_pp(g) = cell.forc_lwrad(g);

  const double cossza = OrbCosz(jday, cell.lat_rad(g), cell.lon_rad(g), declin);
  const double slope_rad = cell.slope_deg(g) * deg2rad;
  const double aspect_rad = cell.aspect_deg(g) * deg2rad;
  const double cos_slope = Kokkos::cos(slope_rad);

  // Shortwave, only with the sun more than 5 degrees up (cos 85 = 0.0872).
  if (cossza > 0.0872) {
    const double sza = Kokkos::acos(cossza);
    const double saa = OrbAzimuth(jday, cell.lat_rad(g), cell.lon_rad(g), declin, sza);
    double cosinc = cos_slope * cossza
                  + Kokkos::sin(slope_rad) * Kokkos::sin(sza) * Kokkos::cos(aspect_rad - saa);
    cosinc = Kokkos::fmax(-1.0, Kokkos::fmin(cosinc, 1.0));

    double f_short_dir;
    if (cosinc < 0.0) {
      f_short_dir = 0.0;
    } else {
      f_short_dir = cosinc / cossza / cos_slope;
    }

    // The horizon angle toward the sun, in ndir equal sectors from north.
    int dd = static_cast<int>(Kokkos::round(saa / (2.0 * RPI) * NDIR_HORIZON_ANGLE)) + 1;
    if (dd > NDIR_HORIZON_ANGLE) dd = 1;
    const double horizon_rad = cell.horizon_angle_deg(g, dd - 1) * deg2rad;
    if (cossza < Kokkos::sin(horizon_rad)) f_short_dir = 0.0;   // sun behind the horizon

    double f_short_dif = cell.sky_view_factor(g) / cos_slope;
    if (f_short_dif < 0.0) f_short_dif = 0.0;

    // Reflection from the surrounding terrain uses the plane-parallel
    // forcing and last step's gridcell albedo, band by band.
    double f_short_refl[NUMRAD];
    for (int ib = 0; ib < NUMRAD; ++ib) {
      f_short_refl[ib] = cell.terrain_config_factor(g) / cos_slope
                       * (cell.l2a_albd(g, ib) * cell.forc_solad(g, ib)
                          + cell.l2a_albi(g, ib) * cell.forc_solai(g, ib));
      if (f_short_refl[ib] < 0.0) f_short_refl[ib] = 0.0;
    }
    for (int ib = 0; ib < NUMRAD; ++ib) {
      cell.forc_solad(g, ib) = cell.forc_solad(g, ib) * f_short_dir;
      cell.forc_solai(g, ib) = cell.forc_solai(g, ib) * f_short_dif + f_short_refl[ib];
    }
  }

  // Longwave, every step.
  double f_long_dif = cell.sky_view_factor(g) / cos_slope;
  if (f_long_dif < 0.0) f_long_dif = 0.0;
  double f_long_refl = cell.terrain_config_factor(g) * cell.l2a_lwup(g);
  if (f_long_refl < 0.0) f_long_refl = 0.0;
  cell.forc_lwrad(g) = cell.forc_lwrad(g) * f_long_dif + f_long_refl;
}

} // namespace KELM

#endif // KELM_ATM2LND_IMPL_H
