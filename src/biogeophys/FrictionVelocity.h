#ifndef KELM_FRICTION_VELOCITY_H
#define KELM_FRICTION_VELOCITY_H

/// @file FrictionVelocity.h
/// Monin-Obukhov similarity theory (MOST) functions for surface-layer
/// turbulent transport.
///
/// Shared by BareGroundFluxes, CanopyFluxes, UrbanFluxes, and LakeFluxes.
/// Translated from FrictionVelocityMod.F90 via ELMpy bare_ground_fluxes.py.
///
/// References:
///   Zeng et al. (1998), J. Climate, 11, 2628-2644.
///   Paulson (1970), J. Appl. Meteorol., 9, 857-861.
///   Businger et al. (1971), J. Atmos. Sci., 28, 181-189.

#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ── MOST stability regime transition points ─────────────────────────────

constexpr double ZETAM = 1.574;  ///< transition zeta for wind profile
constexpr double ZETAT = 0.465;  ///< transition zeta for scalar profile

// ── Stability functions (Businger-Dyer / Paulson 1970) ──────────────────

/// Stability function for momentum (unstable regime).
///
/// Matches StabilityFunc1 in FrictionVelocityMod.F90.
///
/// @param zeta  Stability parameter z/L (must be <= 0)
/// @return ψ_m(ζ)
// ELM: FrictionVelocityMod :: StabilityFunc1
KOKKOS_INLINE_FUNCTION
double StabilityFunc1(double zeta) {
  double chik2 = Kokkos::sqrt(1.0 - 16.0 * zeta);
  double chik  = Kokkos::sqrt(chik2);
  return 2.0 * Kokkos::log((1.0 + chik) * 0.5)
       + Kokkos::log((1.0 + chik2) * 0.5)
       - 2.0 * Kokkos::atan(chik)
       + RPI * 0.5;
}

/// Stability function for scalars (unstable regime).
///
/// Matches StabilityFunc2 in FrictionVelocityMod.F90.
///
/// @param zeta  Stability parameter z/L (must be <= 0)
/// @return ψ_h(ζ)
// ELM: FrictionVelocityMod :: StabilityFunc2
KOKKOS_INLINE_FUNCTION
double StabilityFunc2(double zeta) {
  double chik2 = Kokkos::sqrt(1.0 - 16.0 * zeta);
  return 2.0 * Kokkos::log((1.0 + chik2) * 0.5);
}

// ── Obukhov length initialisation ───────────────────────────────────────

/// Initialise Obukhov length from bulk Richardson number.
///
/// Matches MoninObukIni in FrictionVelocityMod.F90.
///
/// @param ur     Wind speed at reference height [m/s]
/// @param thv    Virtual potential temperature [K]
/// @param dthv   θ_v(air) − θ_v(surface) [K]
/// @param zldis  Reference height minus displacement height [m]
/// @param z0m    Roughness length for momentum [m]
/// @param[out] um   Effective wind speed [m/s]
/// @param[out] obu  Obukhov length [m]
// ELM: FrictionVelocityMod :: MoninObukIni
KOKKOS_INLINE_FUNCTION
void MoninObukIni(double ur, double thv, double dthv,
                  double zldis, double z0m,
                  double &um, double &obu) {
  constexpr double wc = 0.5;

  if (dthv >= 0.0) {
    um = Kokkos::fmax(ur, 0.1);
  } else {
    um = Kokkos::sqrt(ur * ur + wc * wc);
  }

  double rib = GRAV * zldis * dthv / (thv * um * um);
  double zeta;

  if (rib >= 0.0) {
    // Stable / neutral
    zeta = rib * Kokkos::log(zldis / z0m)
         / (1.0 - 5.0 * Kokkos::fmin(rib, 0.19));
    zeta = Kokkos::fmax(0.01, Kokkos::fmin(zeta, 2.0));
  } else {
    // Unstable
    zeta = rib * Kokkos::log(zldis / z0m);
    zeta = Kokkos::fmax(-100.0, Kokkos::fmin(zeta, -0.01));
  }

  obu = zldis / zeta;
}

// ── Wind profile — friction velocity ────────────────────────────────────

/// Compute friction velocity from wind profile (4 stability regimes).
///
/// @param um     Effective wind speed [m/s]
/// @param zldis  Reference height minus displacement height [m]
/// @param z0m    Roughness length for momentum [m]
/// @param obu    Obukhov length [m]
/// @return       Friction velocity u* [m/s]
// ELM: FrictionVelocityMod :: FrictionVelocity (ustar block)
KOKKOS_INLINE_FUNCTION
double ComputeUstar(double um, double zldis, double z0m, double obu) {
  double zeta = zldis / obu;
  double ustar;

  if (zeta < -ZETAM) {
    // Very unstable
    ustar = VKC * um
          / (Kokkos::log(-ZETAM * obu / z0m)
             - StabilityFunc1(-ZETAM)
             + StabilityFunc1(z0m / obu)
             + 1.14 * (Kokkos::pow(-zeta, 0.333)
                     - Kokkos::pow(ZETAM, 0.333)));
  } else if (zeta < 0.0) {
    // Unstable
    ustar = VKC * um
          / (Kokkos::log(zldis / z0m)
             - StabilityFunc1(zeta)
             + StabilityFunc1(z0m / obu));
  } else if (zeta <= 1.0) {
    // Stable
    ustar = VKC * um
          / (Kokkos::log(zldis / z0m)
             + 5.0 * zeta - 5.0 * z0m / obu);
  } else {
    // Very stable
    ustar = VKC * um
          / (Kokkos::log(obu / z0m) + 5.0 - 5.0 * z0m / obu
             + (5.0 * Kokkos::log(zeta) + zeta - 1.0));
  }

  return ustar;
}

// ── Scalar transfer coefficient ─────────────────────────────────────────

/// Compute scalar transfer coefficient (temperature or humidity profile).
///
/// Returns VKC / (ln(z/z0) − ψ_h + corrections) for the appropriate
/// stability regime.
///
/// @param zldis  Reference height minus displacement height [m]
/// @param z0h    Roughness length for scalar [m]
/// @param obu    Obukhov length [m]
/// @return       Scalar transfer coefficient (dimensionless)
// ELM: FrictionVelocityMod :: FrictionVelocity (temperature / humidity profile block)
KOKKOS_INLINE_FUNCTION
double ComputeScalarTransferCoeff(double zldis, double z0h, double obu) {
  double zeta = zldis / obu;
  double temp;

  if (zeta < -ZETAT) {
    // Very unstable
    temp = VKC
         / (Kokkos::log(-ZETAT * obu / z0h)
            - StabilityFunc2(-ZETAT)
            + StabilityFunc2(z0h / obu)
            + 0.8 * (Kokkos::pow(ZETAT, -0.333)
                   - Kokkos::pow(-zeta, -0.333)));
  } else if (zeta < 0.0) {
    // Unstable
    temp = VKC
         / (Kokkos::log(zldis / z0h)
            - StabilityFunc2(zeta)
            + StabilityFunc2(z0h / obu));
  } else if (zeta <= 1.0) {
    // Stable
    temp = VKC
         / (Kokkos::log(zldis / z0h)
            + 5.0 * zeta - 5.0 * z0h / obu);
  } else {
    // Very stable
    temp = VKC
         / (Kokkos::log(obu / z0h) + 5.0 - 5.0 * z0h / obu
            + (5.0 * Kokkos::log(zeta) + zeta - 1.0));
  }

  return temp;
}

// ── 10-m wind ────────────────────────────────────────────────────────────

/// 10-m wind including gustiness (10 m + z0m + d), four stability regimes.
/// The wind at 10 m is um itself when the forcing height is at or below it.
/// @param um     Effective wind speed [m/s]
/// @param zldis  Wind reference height above displacement [m]
/// @param z0m    Roughness length for momentum [m]
/// @param obu    Obukhov length [m], the one this call's ustar used
/// @param ustar  Friction velocity [m/s]
// ELM: FrictionVelocityMod :: FrictionVelocity (10-m wind block, u10_with_gusts_elm)
KOKKOS_INLINE_FUNCTION
double ComputeU10WithGusts(double um, double zldis, double z0m, double obu, double ustar) {
  if (zldis - z0m <= 10.0) return um;
  const double zeta = zldis / obu;
  const double z10 = 10.0 + z0m;
  if (zeta < -ZETAM) {
    return um - (ustar / VKC * (Kokkos::log(-ZETAM * obu / z10)
                                - StabilityFunc1(-ZETAM)
                                + StabilityFunc1(z10 / obu)
                                + 1.14 * (Kokkos::pow(-zeta, 0.333) - Kokkos::pow(ZETAM, 0.333))));
  } else if (zeta < 0.0) {
    return um - (ustar / VKC * (Kokkos::log(zldis / z10)
                                - StabilityFunc1(zeta)
                                + StabilityFunc1(z10 / obu)));
  } else if (zeta <= 1.0) {
    return um - (ustar / VKC * (Kokkos::log(zldis / z10)
                                + 5.0 * zeta - 5.0 * z10 / obu));
  }
  return um - (ustar / VKC * (Kokkos::log(obu / z10)
                              + 5.0 - 5.0 * z10 / obu
                              + (5.0 * Kokkos::log(zeta) + zeta - 1.0)));
}

/// 10-m wind for the dust model (ELM's u10_patch, not u10_elm): the
/// log-profile wind at 10 m from the stability-corrected profile, with the
/// momentum stability term fm averaged over the stability iterations. Call
/// once per FrictionVelocity call, with that call's obu and ustar; ELM's
/// 1-based iteration counter makes the first call set fm, every later one
/// average with it.
///
/// @param forc_hgt_u  Wind forcing height at the patch [m]
/// @param displa      Displacement height [m]
/// @param obu         Obukhov length this call's ustar used [m]
/// @param ur          Wind speed at reference height [m/s]
/// @param ustar       Friction velocity [m/s]
/// @param first_iter  true on the first call of the iteration (ELM iter == 1)
/// @param[in,out] fm  Averaged momentum stability term [-]
/// @return            10-m wind [m/s]
// ELM: FrictionVelocityMod :: FrictionVelocity (10-m wind for the dust model, u10/fm block)
KOKKOS_INLINE_FUNCTION
double ComputeU10Dust(double forc_hgt_u, double displa, double obu, double ur,
                      double ustar, bool first_iter, double &fm) {
  const double zldis = forc_hgt_u - displa;
  const double zeta = zldis / obu;
  double fmnew;
  if (Kokkos::fmin(zeta, 1.0) < 0.0) {
    const double tmp1 = Kokkos::pow(1.0 - 16.0 * Kokkos::fmin(zeta, 1.0), 0.25);
    const double tmp2 = Kokkos::log((1.0 + tmp1 * tmp1) / 2.0);
    const double tmp3 = Kokkos::log((1.0 + tmp1) / 2.0);
    fmnew = 2.0 * tmp3 + tmp2 - 2.0 * Kokkos::atan(tmp1) + 1.5707963;
  } else {
    fmnew = -5.0 * Kokkos::fmin(zeta, 1.0);
  }
  fm = first_iter ? fmnew : 0.5 * (fm + fmnew);
  double zeta10 = Kokkos::fmin(10.0 / obu, 1.0);
  if (zeta == 0.0) zeta10 = 0.0;
  double fm10;
  if (zeta10 < 0.0) {
    const double tmp1 = Kokkos::pow(1.0 - 16.0 * zeta10, 0.25);
    const double tmp2 = Kokkos::log((1.0 + tmp1 * tmp1) / 2.0);
    const double tmp3 = Kokkos::log((1.0 + tmp1) / 2.0);
    fm10 = 2.0 * tmp3 + tmp2 - 2.0 * Kokkos::atan(tmp1) + 1.5707963;
  } else {
    fm10 = -5.0 * zeta10;
  }
  const double tmp4 = Kokkos::log(Kokkos::fmax(1.0, forc_hgt_u / 10.0));
  return ur - ustar / VKC * (tmp4 - fm + fm10);
}

/// 10-m wind with gustiness removed: ugust_total is the atmosphere's
/// gustiness plus the convective velocity of the last unstable iteration.
// ELM: FrictionVelocityMod :: FrictionVelocity (u10_elm)
KOKKOS_INLINE_FUNCTION
double RemoveGustiness(double u10_with_gusts, double um, double ugust_total) {
  return u10_with_gusts * Kokkos::sqrt(Kokkos::fmax(0.0, um * um - ugust_total * ugust_total)) / um;
}

// ── Full friction-velocity driver ───────────────────────────────────────

/// Compute friction velocity and profile coefficients.
///
/// Orchestrates u*, scalar transfer for T/q at measurement heights and
/// at 2 m for diagnostic outputs.
///
/// @param forc_hgt_u  Wind measurement height [m]
/// @param forc_hgt_t  Temperature measurement height [m]
/// @param forc_hgt_q  Humidity measurement height [m]
/// @param displa      Displacement height [m]
/// @param z0m         Roughness length, momentum [m]
/// @param z0h         Roughness length, sensible heat [m]
/// @param z0q         Roughness length, latent heat [m]
/// @param obu         Obukhov length [m]
/// @param ur          Wind speed at reference height [m/s]
/// @param um          Effective wind speed [m/s]
/// @param[out] ustar    Friction velocity [m/s]
/// @param[out] temp1    Scalar transfer coeff for T
/// @param[out] temp2    Scalar transfer coeff for q
/// @param[out] temp12m  Scalar transfer coeff for T at 2 m
/// @param[out] temp22m  Scalar transfer coeff for q at 2 m
// ELM: FrictionVelocityMod :: FrictionVelocity
KOKKOS_INLINE_FUNCTION
void FrictionVelocity(double forc_hgt_u, double forc_hgt_t, double forc_hgt_q,
                      double displa, double z0m, double z0h, double z0q,
                      double obu, double ur, double um,
                      double &ustar, double &temp1, double &temp2,
                      double &temp12m, double &temp22m) {
  // Wind profile — friction velocity
  double zldis_u = forc_hgt_u - displa;
  ustar = ComputeUstar(um, zldis_u, z0m, obu);

  // Temperature profile coefficient
  double zldis_t = forc_hgt_t - displa;
  temp1 = ComputeScalarTransferCoeff(zldis_t, z0h, obu);

  // Humidity profile coefficient (shortcut when heights & z0 match)
  if (forc_hgt_q == forc_hgt_t && z0q == z0h) {
    temp2 = temp1;
  } else {
    double zldis_q = forc_hgt_q - displa;
    temp2 = ComputeScalarTransferCoeff(zldis_q, z0q, obu);
  }

  // 2-m temperature profile coefficient
  double zldis_2m_h = 2.0 + z0h;
  temp12m = ComputeScalarTransferCoeff(zldis_2m_h, z0h, obu);

  // 2-m humidity profile coefficient
  if (z0q == z0h) {
    temp22m = temp12m;
  } else {
    double zldis_2m_q = 2.0 + z0q;
    temp22m = ComputeScalarTransferCoeff(zldis_2m_q, z0q, obu);
  }
}

} // namespace KELM

#endif // KELM_FRICTION_VELOCITY_H
