/// @file SoilWaterMovementFunctions.h
/// Clapp-Hornberger hydraulic functions for the Richards solve.
///
/// PROVENANCE: adapted from urbanxx's UrbanHydrologyFunctions.h
/// (components/elm/src/external_models/urbanxx), which implements the same
/// physics for the urban pervious-road soil column. Recorded so that a fix to
/// either is checked against the other -- the two are independent copies of
/// one algorithm, and nothing else links them.
///
/// The physics is ELM's soilwater_zengdecker2009 (SoilWaterMovementMod.F90):
/// Clapp-Hornberger retention, Zhao ice impedance, equilibrium matric
/// potential relative to the water table. None of it is urban-specific.

#ifndef ELMXX_SOIL_WATER_MOVEMENT_FUNCTIONS_H
#define ELMXX_SOIL_WATER_MOVEMENT_FUNCTIONS_H

#include "utils/DataTypes.h"
#include "main/Constants.h"
#include <Kokkos_Core.hpp>

namespace ELMXX {

// Ice impedance constant (Zhao et al. 1997)
constexpr double E_ICE = 6.0;

// Minimum soil matric potential [mm]
constexpr double SMP_MIN = -1.e8;

// ============================================================================
// Hydraulic Conductivity Functions
// ============================================================================

// Compute hydraulic conductivity using Clapp-Hornberger formulation
// hk = imped * hksat * s^(2b+3)
// where s = relative saturation (vol_liq / watsat)
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (hk expression)
KOKKOS_INLINE_FUNCTION double ComputeHydraulicConductivity(
    const double s,       // relative saturation [-]
    const double hksat,   // saturated hydraulic conductivity [mm/s]
    const double bsw,     // Clapp-Hornberger b parameter [-]
    const double imped) { // ice impedance factor [-]

  const double s_clamped = Kokkos::fmin(1.0, Kokkos::fmax(s, 0.00));
  const double s2 = hksat * Kokkos::pow(s_clamped, 2.0 * bsw + 2.0);
  return imped * s_clamped * s2;
}

// Compute derivative of hydraulic conductivity with respect to volumetric water
// content dhk/dw = imped * (2b+3) * hksat * s^(2b+2) / watsat
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (dhkdw expression)
KOKKOS_INLINE_FUNCTION double ComputeHydraulicConductivityDerivative(
    const double s,        // relative saturation [-]
    const double hksat,    // saturated hydraulic conductivity [mm/s]
    const double bsw,      // Clapp-Hornberger b parameter [-]
    const double imped,    // ice impedance factor [-]
    const double watsat) { // saturated water content [-]

  const double s_clamped = Kokkos::fmin(1.0, Kokkos::fmax(s, 0.00));
  const double s2 = hksat * Kokkos::pow(s_clamped, 2.0 * bsw + 2.0);
  return imped * (2.0 * bsw + 3.0) * s2 * (1.0 / watsat);
}

// Compute ice impedance factor
// imped = 10^(-e_ice * icefrac)
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (icefrac impedance expression)
KOKKOS_INLINE_FUNCTION double ComputeIceImpedance(const double icefrac) {
  return Kokkos::pow(10.0, -E_ICE * icefrac);
}

// ============================================================================
// Matric Potential Functions
// ============================================================================

// Compute soil matric potential using Clapp-Hornberger formulation
// smp = -sucsat * s^(-b)
// where s = relative saturation (vol_liq / watsat)
KOKKOS_INLINE_FUNCTION double
ComputeMatricPotential(const double s,        // relative saturation [-]
                       const double sucsat,   // saturated suction [mm]
                       const double bsw,      // Clapp-Hornberger b parameter [-]
                       const double smpmin) { // minimum matric potential [mm]

  const double s_clamped = Kokkos::fmin(1.0, Kokkos::fmax(s, 0.00));
  const double smp = -sucsat * Kokkos::pow(s_clamped, -bsw);
  return Kokkos::fmax(smpmin, smp);
}

// Compute derivative of matric potential with respect to volumetric water
// content dsmp/dw = -b * smp / (s * watsat)
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (dsmpdw expression)
KOKKOS_INLINE_FUNCTION double ComputeMatricPotentialDerivative(
    const double smp,     // soil matric potential [mm]
    const double vol_liq, // volumetric liquid water content [-]
    const double bsw) {   // Clapp-Hornberger b parameter [-]

  return -bsw * smp / vol_liq;
}

// ============================================================================
// Equilibrium Water Content Functions
// ============================================================================

// Compute equilibrium volumetric water content based on water table depth
// Three cases:
//   1. Layer fully saturated (depth > zwt): vol_eq = watsat
//   2. Layer partially saturated (zwt within layer): weighted average
//   3. Layer fully unsaturated (depth < zwt): equilibrium profile
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (vwc_zwt / zq equilibrium block)
KOKKOS_INLINE_FUNCTION double ComputeEquilibriumWaterContent(
    const double zwt,    // water table depth [mm]
    const double z_top,  // top of layer depth [mm]
    const double z_bot,  // bottom of layer depth [mm]
    const double watsat, // saturated water content [-]
    const double sucsat, // saturated suction [mm]
    const double bsw) {  // Clapp-Hornberger b parameter [-]

  double vol_eq;

  if (zwt <= z_top) {
    // Layer is fully saturated
    vol_eq = watsat;

  } else if (zwt > z_top && zwt < z_bot) {
    // Layer is partially saturated
    const double temp_i = 1.0;
    const double temp_0 =
        Kokkos::pow((sucsat + zwt - z_top) / sucsat, 1.0 - 1.0 / bsw);
    const double vol_eq1 = -sucsat * watsat / (1.0 - 1.0 / bsw) / (zwt - z_top) *
                         (temp_i - temp_0);

    // Weighted average of saturated and unsaturated parts
    vol_eq =
        (vol_eq1 * (zwt - z_top) + watsat * (z_bot - zwt)) / (z_bot - z_top);
    vol_eq = Kokkos::fmin(watsat, Kokkos::fmax(vol_eq, 0.0));

  } else {
    // Layer is fully unsaturated
    const double temp_i =
        Kokkos::pow((sucsat + zwt - z_bot) / sucsat, 1.0 - 1.0 / bsw);
    const double temp_0 =
        Kokkos::pow((sucsat + zwt - z_top) / sucsat, 1.0 - 1.0 / bsw);
    vol_eq = -sucsat * watsat / (1.0 - 1.0 / bsw) / (z_bot - z_top) *
             (temp_i - temp_0);
    vol_eq = Kokkos::fmin(watsat, Kokkos::fmax(vol_eq, 0.0));
  }

  return vol_eq;
}

// Compute equilibrium matric potential for a given equilibrium water content
// zq = -sucsat * (vol_eq/watsat)^(-b)
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (zq equilibrium block)
KOKKOS_INLINE_FUNCTION double ComputeEquilibriumMatricPotential(
    const double vol_eq,   // equilibrium volumetric water content [-]
    const double watsat,   // saturated water content [-]
    const double sucsat,   // saturated suction [mm]
    const double bsw,      // Clapp-Hornberger b parameter [-]
    const double smpmin) { // minimum matric potential [mm]

  const double s = Kokkos::fmax(vol_eq / watsat, 0.01);
  const double zq = -sucsat * Kokkos::pow(s, -bsw);
  return Kokkos::fmax(smpmin, zq);
}

} // namespace ELMXX

#endif // ELMXX_SOIL_WATER_MOVEMENT_FUNCTIONS_H
