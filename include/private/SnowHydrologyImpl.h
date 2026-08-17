#ifndef ELMXX_SNOW_HYDROLOGY_IMPL_H
#define ELMXX_SNOW_HYDROLOGY_IMPL_H

/// @file SnowHydrologyImpl.h
/// Natural-column SnowWater kernel, translated from SnowHydrologyMod.F90.

#include "private/Constants.h"
#include "private/NaturalColumnData.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_MathematicalFunctions.hpp>

namespace ELMXX {
namespace SnowHydroCon {
constexpr double WIMP = 0.05;
constexpr double SSI = 0.033;
}

KOKKOS_INLINE_FUNCTION
void SnowWaterColumn(const int c, const NaturalColumnData &col,
                     const double dtime) {
  using namespace SnowHydroCon;
  const int snl = col.snl(c);

  if (snl >= 0) {
    col.qflx_snow_melt(c) = col.qflx_snomelt(c);
    col.qflx_top_soil(c) = col.qflx_rain_grnd(c) + col.qflx_snomelt(c);
    if (col.h2osno(c) <= 0.0) {
      col.int_snow(c) = 0.0;
      col.frac_sno(c) = 0.0;
    }
    return;
  }

  const double fse = Kokkos::fmax(col.frac_sno_eff(c), 1.0e-30);
  const int jtop = snl + NLEVSNO;

  // Renew the top layer with sublimation/dew and intercepted rainfall.
  double wgdif;
  if (col.do_capsnow(c)) {
    wgdif = col.h2osoi_ice(c, jtop) - fse * col.qflx_sub_snow(c) * dtime;
    col.h2osoi_ice(c, jtop) = Kokkos::fmax(wgdif, 0.0);
    col.h2osoi_liq(c, jtop) += Kokkos::fmin(wgdif, 0.0)
                              - fse * col.qflx_evap_grnd_col(c) * dtime;
  } else {
    wgdif = col.h2osoi_ice(c, jtop) + fse
          * (col.qflx_dew_snow(c) - col.qflx_sub_snow(c)) * dtime;
    col.h2osoi_ice(c, jtop) = Kokkos::fmax(wgdif, 0.0);
    col.h2osoi_liq(c, jtop) += Kokkos::fmin(wgdif, 0.0)
                              + fse * (col.qflx_rain_grnd(c)
                                       + col.qflx_dew_grnd(c)
                                       - col.qflx_evap_grnd_col(c)) * dtime;
  }

  // A negative liquid mass borrows from the layer below, successively.
  for (int j = jtop; j < NLEVSNO; ++j) {
    if (col.h2osoi_liq(c, j) >= 0.0) break;
    const double deficit = col.h2osoi_liq(c, j);
    col.h2osoi_liq(c, j) = 0.0;
    col.h2osoi_liq(c, j + 1) += deficit;
  }

  double vol_ice[NLEVSNO] = {};
  double vol_liq[NLEVSNO] = {};
  double eff_porosity[NLEVSNO] = {};
  for (int j = jtop; j < NLEVSNO; ++j) {
    const double dz = Kokkos::fmax(col.dz(c, j), 1.0e-30);
    vol_ice[j] = Kokkos::fmin(1.0, col.h2osoi_ice(c, j) / (dz * fse * DENICE));
    eff_porosity[j] = 1.0 - vol_ice[j];
    vol_liq[j] = Kokkos::fmin(eff_porosity[j],
        col.h2osoi_liq(c, j) / (dz * fse * DENH2O));
  }

  double qin = 0.0;
  double qout = 0.0;
  for (int j = jtop; j < NLEVSNO; ++j) {
    col.h2osoi_liq(c, j) += qin;
    const double dz = Kokkos::fmax(col.dz(c, j), 1.0e-30);
    vol_liq[j] = Kokkos::fmin(eff_porosity[j],
        col.h2osoi_liq(c, j) / (dz * fse * DENH2O));
    qout = Kokkos::fmax(0.0,
        (vol_liq[j] - SSI * eff_porosity[j]) * dz * fse);
    if (j < NLEVSNO - 1) {
      if (eff_porosity[j] < WIMP || eff_porosity[j + 1] < WIMP) {
        qout = 0.0;
      } else {
        qout = Kokkos::fmin(qout, (1.0 - vol_ice[j + 1] - vol_liq[j + 1])
                             * col.dz(c, j + 1) * fse);
      }
    }
    qout *= 1000.0;
    col.h2osoi_liq(c, j) -= qout;
    qin = qout;
  }

  for (int j = jtop; j < NLEVSNO; ++j) {
    const double dzmin = col.h2osoi_liq(c, j) / DENH2O
                       + col.h2osoi_ice(c, j) / DENICE;
    col.dz(c, j) = Kokkos::fmax(col.dz(c, j), dzmin);
  }

  col.qflx_snow_melt(c) += qout / dtime;
  col.qflx_top_soil(c) = qout / dtime
                        + (1.0 - col.frac_sno_eff(c)) * col.qflx_rain_grnd(c);
  col.int_snow(c) += col.frac_sno_eff(c)
                   * (col.qflx_dew_snow(c) + col.qflx_dew_grnd(c)
                      + col.qflx_rain_grnd(c)) * dtime;
}

KOKKOS_INLINE_FUNCTION
void SnowCompactionColumn(const int c, const NaturalColumnData &col,
                          const double dtime) {
  constexpr double c2 = 23.0e-3;
  constexpr double c3 = 2.777e-6;
  constexpr double c4 = 0.04;
  constexpr double c5 = 2.0;
  constexpr double dm = 100.0;
  constexpr double eta0 = 9.0e5;
  if (col.snl(c) >= 0) return;

  const double fsno = Kokkos::fmax(col.frac_sno_eff(c), 1.0e-30);
  double burden = 0.0;
  for (int j = col.snl(c) + NLEVSNO; j < NLEVSNO; ++j) {
    const double wx = col.h2osoi_ice(c, j) + col.h2osoi_liq(c, j);
    const double dz = Kokkos::fmax(col.dz(c, j), 1.0e-30);
    const double void_frac = 1.0 - (col.h2osoi_ice(c, j) / DENICE
                                  + col.h2osoi_liq(c, j) / DENH2O) / (fsno * dz);
    if (void_frac > 0.001 && col.h2osoi_ice(c, j) > 0.1) {
      const double bi = col.h2osoi_ice(c, j) / (fsno * dz);
      const double td = TFRZ - col.t_soisno(c, j);
      double ddz1 = -c3 * Kokkos::exp(-c4 * td);
      if (bi > dm) ddz1 *= Kokkos::exp(-46.0e-3 * (bi - dm));
      if (col.h2osoi_liq(c, j) > 0.01 * dz * fsno) ddz1 *= c5;
      const double ddz2 = -(burden + wx / 2.0)
                        * Kokkos::exp(-0.08 * td - c2 * bi) / eta0;
      // Compaction occurring during melt.  ELM runs subgridflag==1 and these
      // are soil columns, so it takes the swe_old/int_snow branch — not the
      // frac_iceold branch, which applies only to non-soil columns.
      double ddz3 = 0.0;
      if (col.imelt(c, j) == 1) {
        ddz3 = Kokkos::fmax(0.0, Kokkos::fmin(1.0, (col.swe_old(c, j) - wx) / wx));
        if ((col.swe_old(c, j) - wx) > 0.0) {
          double wsum = 0.0;
          for (int k = col.snl(c) + NLEVSNO; k < NLEVSNO; ++k)
            wsum += col.h2osoi_liq(c, k) + col.h2osoi_ice(c, k);
          const double smr = Kokkos::fmin(1.0, wsum / col.int_snow(c));
          const double fsno_melt =
              1.0 - Kokkos::pow(Kokkos::acos(2.0 * smr - 1.0) / RPI, col.n_melt(c));
          ddz3 -= Kokkos::fmax(0.0, (fsno_melt - fsno) / fsno);
        }
        ddz3 = -ddz3 / dtime;
      }
      const double dzmin = (col.h2osoi_ice(c, j) / DENICE
                          + col.h2osoi_liq(c, j) / DENH2O) / fsno;
      col.dz(c, j) = Kokkos::fmax(dz * (1.0 + (ddz1 + ddz2 + ddz3) * dtime), dzmin);
    }
    burden += wx;
  }
}
} // namespace ELMXX

#endif
