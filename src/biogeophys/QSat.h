#ifndef ELMXX_QSAT_H
#define ELMXX_QSAT_H

/// @file QSat.h
/// Saturation vapor pressure and specific humidity (Flatau et al. 1992).
///
/// Device-compatible KOKKOS_INLINE_FUNCTION — no heap allocations.
/// Polynomial coefficients match ELM Fortran QSatMod.F90 and ELMpy qsat().

#include "main/Constants.h"
#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Horner polynomial evaluation (order 8) ──────────────────────────────

/// Evaluate polynomial: c[0] + c[1]*x + ... + c[8]*x^8.
KOKKOS_INLINE_FUNCTION
double horner9(const double c[9], double x) {
  double r = c[8];
  for (int i = 7; i >= 0; --i)
    r = r * x + c[i];
  return r;
}

// ── QSat function ───────────────────────────────────────────────────────

/// Compute saturation vapor pressure and specific humidity.
///
/// @param T     Temperature [K]
/// @param p     Pressure [Pa]
/// @param es    (out) Saturation vapor pressure [Pa]
/// @param esdT  (out) d(es)/dT [Pa/K]
/// @param qs    (out) Saturation specific humidity [kg/kg]
/// @param qsdT  (out) d(qs)/dT [1/K]
// ELM: QSatMod :: QSat
KOKKOS_INLINE_FUNCTION
void QSat(double T, double p,
          double &es, double &esdT, double &qs, double &qsdT) {
  // Flatau et al. 1992 polynomial coefficients. Function-local so CUDA
  // device code can read them (namespace-scope arrays live in host memory).

  // Water vapor (T >= 0°C): saturation pressure [hPa]
  constexpr double QSAT_A[9] = {
     6.11213476e+00,  4.44007856e-01,  1.43064234e-02,
     2.64461437e-04,  3.05903558e-06,  1.96237241e-08,
     8.92344772e-11, -3.73208410e-13,  2.09339997e-16
  };
  // Water vapor (T >= 0°C): d(es)/dT [hPa/K]
  constexpr double QSAT_B[9] = {
     4.44017302e-01,  2.86064092e-02,  7.94683137e-04,
     1.21211669e-05,  1.03354611e-07,  4.04125005e-10,
    -7.88037859e-13, -1.14596802e-14,  3.81294516e-17
  };
  // Ice (T < 0°C): saturation pressure [hPa]
  constexpr double QSAT_C[9] = {
     6.11123516e+00,  5.03109514e-01,  1.88369801e-02,
     4.20547422e-04,  6.14396778e-06,  6.02780717e-08,
     3.87940929e-10,  1.49436277e-12,  2.62655803e-15
  };
  // Ice (T < 0°C): d(es)/dT [hPa/K]
  constexpr double QSAT_D[9] = {
     5.03277922e-01,  3.77289173e-02,  1.26801703e-03,
     2.49468427e-05,  3.13703411e-07,  2.57180651e-09,
     1.33268878e-11,  3.94116744e-14,  4.98070196e-17
  };

  double td = T - TFRZ;
  // Clamp to valid polynomial range
  if (td < -75.0) td = -75.0;
  if (td > 100.0) td = 100.0;

  if (td >= 0.0) {
    es   = horner9(QSAT_A, td);
    esdT = horner9(QSAT_B, td);
  } else {
    es   = horner9(QSAT_C, td);
    esdT = horner9(QSAT_D, td);
  }

  es   *= 100.0;   // hPa → Pa
  esdT *= 100.0;   // hPa/K → Pa/K

  double vp  = 1.0 / (p - 0.378 * es);
  double vp1 = 0.622 * vp;
  double vp2 = vp1 * vp;

  qs   = es * vp1;        // kg/kg
  qsdT = esdT * vp2 * p;  // 1/K
}

} // namespace ELMXX

#endif // ELMXX_QSAT_H
