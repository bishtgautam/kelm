#ifndef ELMXX_LAKE_TEMPERATURE_IMPL_H
#define ELMXX_LAKE_TEMPERATURE_IMPL_H

/// @file LakeTemperatureImpl.h
/// Kokkos kernel for lake temperature solve (Crank–Nicolson diffusion,
/// phase change, and convective mixing).
///
/// Translated from LakeTemperatureMod.F90 via ELMpy lake_temperature.py.
/// The kernel operates on a single lake column and its associated patch.
///
/// Combined-column layout (NLEVSNO=5, NLEVLAK=10, NLEVGRND=15):
///   [0..4] snow  |  [5..14] lake  |  [15..29] soil  → NTOTAL=30
///
/// Reference: Subin et al. (2012), Earth Syst. Dynam., 3, 149–184.

#include "main/Constants.h"
#include "biogeophys/LakeTemperatureData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Lake temperature constants ──────────────────────────────────────

namespace LakeTempCon {
  constexpr double TDMAX        = 277.0;      // max-density temperature [K]
  constexpr double BETAVIS      = 0.0;        // VIS fraction absorbed at surface
  constexpr double ZA_LAKE      = 0.6;        // surface absorption depth [m]
  constexpr double N2MIN        = 7.5e-5;     // minimum buoyancy frequency²
  constexpr double DEPTHCRIT    = 25.0;       // deep-mixing depth threshold [m]
  constexpr double MIXFACT      = 10.0;       // deep-mixing enhancement factor
  constexpr double THK_BEDROCK  = 3.0;        // bedrock thermal conductivity [W/m/K]
  constexpr double P0           = 1.0;        // eddy diffusivity normalisation

  // Combined column dimensions
  constexpr int I_LAK0  = NLEVSNO;                     // first lake index
  constexpr int I_SOI0  = NLEVSNO + NLEVLAK;           // first soil index
  constexpr int NTOTAL  = NLEVSNO + NLEVLAK + NLEVGRND; // 30
  constexpr int NLAY    = NLEVSNO + NLEVGRND;           // 20 (snow+soil)
} // namespace LakeTempCon

// ═══════════════════════════════════════════════════════════════════════
// SoilThermProp_Lake  —  thermal properties for snow/soil layers
// ═══════════════════════════════════════════════════════════════════════

/// Compute snow/soil thermal conductivity (tk), heat capacity (cv),
/// and top-soil-layer conductivity (tktopsoillay) for one lake column.
// ELM: LakeTemperatureMod :: SoilThermProp_Lake
KOKKOS_INLINE_FUNCTION
void SoilThermPropLake(
    int c, // column index in views
    const LakeTemperatureData &d,
    const double *t_soisno,  // local copy (NLEVTOT)
    const double *h2osoi_liq,
    const double *h2osoi_ice,
    int snl_val,
    double *tk,   // output: interface conductivity (NLAY)
    double *cv,   // output: heat capacity (NLAY)
    double &tktopsoillay) // output
{
  using namespace LakeTempCon;
  constexpr int NLAY_SS = NLEVSNO + NLEVGRND; // 20

  double thk[NLAY_SS]; // layer conductivity
  for (int i = 0; i < NLAY_SS; ++i) { thk[i] = 0.0; tk[i] = 0.0; cv[i] = 0.0; }
  tktopsoillay = 0.0;

  // ── Soil layers (j_f = 1..NLEVSOI): lake sediment → fully saturated ──
  for (int j_f = 1; j_f <= NLEVSOI; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    int j_soil = j_f - 1;
    double total_water = h2osoi_ice[j] + h2osoi_liq[j];
    double safe_total = Kokkos::fmax(total_water, 1.0e-30);
    double fl = h2osoi_liq[j] / safe_total;
    double thk_unfr = d.tksatu(c, j_soil);
    double ws_val = d.watsat(c, j_soil);
    double thk_frz = d.tkmg(c, j_soil)
                    * Kokkos::pow(0.249, fl * ws_val)
                    * Kokkos::pow(2.29, ws_val);
    thk[j] = (t_soisno[j] >= TFRZ) ? thk_unfr : thk_frz;

    // Excess-ice correction
    double safe_dz_ws = Kokkos::fmax(d.dz(c, j) * ws_val, 1.0e-30);
    double satw_real = (h2osoi_liq[j] / DENH2O + h2osoi_ice[j] / DENICE) / safe_dz_ws;
    if (satw_real > 1.0) {
      double xicevol = (satw_real - 1.0) * ws_val;
      thk[j] = (thk[j] + xicevol * TKICE) / ((1.0 + xicevol) * (1.0 + xicevol));
    }
  }

  // ── Bedrock layers (j_f = NLEVSOI+1..NLEVGRND) ──
  for (int j_f = NLEVSOI + 1; j_f <= NLEVGRND; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    thk[j] = THK_BEDROCK;
  }

  // ── Snow layers: Jordan (1991) conductivity ──
  for (int j_f = -NLEVSNO + 1; j_f <= 0; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (snl_val < 0) && (j_f >= snl_val + 1);
    if (is_active) {
      double safe_dz = Kokkos::fmax(d.dz(c, j), 1.0e-30);
      double bw = (h2osoi_ice[j] + h2osoi_liq[j]) / safe_dz;
      thk[j] = TKAIR + (7.75e-5 * bw + 1.105e-6 * bw * bw) * (TKICE - TKAIR);
    }
  }

  // ── Interface thermal conductivity (tk) ──
  for (int j_f = -NLEVSNO + 1; j_f <= NLEVGRND; ++j_f) {
    int j  = j_f + NLEVSNO - 1;
    int jn = (j + 1 < NLAY_SS) ? j + 1 : NLAY_SS - 1;
    bool is_active = (j_f >= snl_val + 1);

    if (!is_active) continue;

    if (j_f != 0 && j_f <= NLEVGRND - 1) {
      // Standard interior
      double dz_span = d.z(c, jn) - d.z(c, j);
      double denom = thk[j] * (d.z(c, jn) - d.zi(c, j))
                   + thk[jn] * (d.zi(c, j) - d.z(c, j));
      if (denom == 0.0) denom = 1.0e-30;
      tk[j] = thk[j] * thk[jn] * dz_span / denom;
    } else if (j_f == 0) {
      // Boundary between bottom snow and top soil/lake
      tk[j] = thk[j];
    } else {
      // j_f == NLEVGRND → insulated bottom
      tk[j] = 0.0;
    }

    if (j_f == 1) {
      tktopsoillay = thk[j];
    }
  }

  // ── Volumetric heat capacity (cv) ──
  // Soil
  for (int j_f = 1; j_f <= NLEVGRND; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    int j_soil = j_f - 1;
    cv[j] = d.csol(c, j_soil) * (1.0 - d.watsat(c, j_soil)) * d.dz(c, j)
           + h2osoi_ice[j] * CPICE + h2osoi_liq[j] * CPLIQ;
  }
  // Snow
  for (int j_f = -NLEVSNO + 1; j_f <= 0; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (snl_val < 0) && (j_f >= snl_val + 1);
    if (is_active) {
      cv[j] = CPLIQ * h2osoi_liq[j] + CPICE * h2osoi_ice[j];
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// Thomas algorithm (tridiagonal solver)
// ═══════════════════════════════════════════════════════════════════════

/// Solve a tridiagonal system using the Thomas algorithm (one column).
/// @param jtop  0-based top active level in combined column
/// @param a, b, c1, r  tridiagonal coefficients (size NTOTAL)
/// @param u  solution vector (size NTOTAL)
// ELM: TridiagonalMod :: Tridiagonal_sr
KOKKOS_INLINE_FUNCTION
void SolveTridiagonal(
    int jtop,
    const double *a, const double *b, const double *c1, const double *r,
    double *u)
{
  using namespace LakeTempCon;

  double gam[NTOTAL];
  for (int i = 0; i < NTOTAL; ++i) { u[i] = 0.0; gam[i] = 0.0; }

  // Forward sweep
  double bet = b[jtop];
  if (bet == 0.0) bet = 1.0e-20;
  u[jtop] = r[jtop] / bet;

  for (int j = jtop + 1; j < NTOTAL; ++j) {
    gam[j] = c1[j - 1] / bet;
    bet = b[j] - a[j] * gam[j];
    if (bet == 0.0) bet = 1.0e-20;
    u[j] = (r[j] - a[j] * u[j - 1]) / bet;
  }

  // Backward sweep
  for (int j = NTOTAL - 2; j >= jtop; --j) {
    u[j] = u[j] - gam[j + 1] * u[j + 1];
  }
}

// ═══════════════════════════════════════════════════════════════════════
// Phase change for lake, snow, and soil layers
// ═══════════════════════════════════════════════════════════════════════

/// Apply phase-change corrections to temperatures and water states.
/// Modifies t_lake, t_soisno, lake_icefrac, h2osoi_liq, h2osoi_ice,
/// h2osno, snow_depth, cv, cv_lake in-place.
// ELM: LakeTemperatureMod :: PhaseChange_Lake
KOKKOS_INLINE_FUNCTION
void PhaseChangeLake(
    int snl_val,
    double dtime,
    const double *dz,       // NLEVTOT
    const double *dz_lake,  // NLEVLAK
    double *t_lake,         // NLEVLAK (in/out)
    double *t_soisno,       // NLEVTOT (in/out)
    double *lake_icefrac,   // NLEVLAK (in/out)
    double *h2osoi_liq,     // NLEVTOT (in/out)
    double *h2osoi_ice,     // NLEVTOT (in/out)
    double &h2osno,         // in/out
    double &snow_depth,     // in/out
    double *cv,             // NLEVTOT (in/out)
    double *cv_lake,        // NLEVLAK (in/out)
    double &qflx_snomelt,
    double &qflx_snow_melt,
    double &eflx_snomelt_out,
    double &qflx_snofrz_col,
    int *imelt,             // NLEVSNO (out): 1 melting, 2 freezing, 0 neither
    double *qflx_snofrz_lyr) // NLEVSNO (out): per-layer refreeze [kg/m2/s]
{
  constexpr double SMALLNUMBER = 1.0e-12;

  qflx_snomelt = 0.0;
  qflx_snow_melt = 0.0;
  eflx_snomelt_out = 0.0;
  qflx_snofrz_col = 0.0;
  double lhabs = 0.0;
  // ELM resets every possible snow slot, in case snl changes over the step.
  for (int j = 0; j < NLEVSNO; ++j) { imelt[j] = 0; qflx_snofrz_lyr[j] = 0.0; }

  // ── Thin snow (no layers) + warm top lake layer ──
  if (snl_val == 0 && h2osno > 0.0 && t_lake[0] > TFRZ) {
    double safe_cv_lak0 = Kokkos::fmax(Kokkos::fabs(cv_lake[0]), 1.0e-30);
    double heatavail = (t_lake[0] - TFRZ) * cv_lake[0];
    double melt = Kokkos::fmin(h2osno, heatavail / HFUS);
    double heatrem = Kokkos::fmax(heatavail - melt * HFUS, 0.0);
    t_lake[0] = TFRZ + heatrem / safe_cv_lak0;
    if (h2osno > 0.0) {
      snow_depth = snow_depth * (1.0 - melt / Kokkos::fmax(h2osno, 1.0e-30));
    }
    h2osno = Kokkos::fmax(h2osno - melt, 0.0);
    lhabs += melt * HFUS;
    qflx_snomelt += melt / dtime;
    qflx_snow_melt += melt / dtime;
    // Prevent tiny residuals, as ELM does.
    if (h2osno < SMALLNUMBER) h2osno = 0.0;
    if (snow_depth < SMALLNUMBER) snow_depth = 0.0;
  }

  // ── Lake phase change ──
  for (int j = 0; j < NLEVLAK; ++j) {
    double heatavail = (t_lake[j] - TFRZ) * cv_lake[j];
    double max_ice = lake_icefrac[j] * DENH2O * dz_lake[j];
    double max_liq = (1.0 - lake_icefrac[j]) * DENH2O * dz_lake[j];

    bool do_melt = (t_lake[j] > TFRZ) && (lake_icefrac[j] > 0.0);
    bool do_frz  = (t_lake[j] < TFRZ) && (lake_icefrac[j] < 1.0);
    if (!do_melt && !do_frz) continue;

    double melt_j, heatrem_j;
    if (do_melt) {
      melt_j = Kokkos::fmin(max_ice, heatavail / HFUS);
      heatrem_j = Kokkos::fmax(heatavail - melt_j * HFUS, 0.0);
    } else {
      melt_j = Kokkos::fmax(-max_liq, heatavail / HFUS);
      heatrem_j = Kokkos::fmin(heatavail - melt_j * HFUS, 0.0);
    }

    double safe_dz = Kokkos::fmax(DENH2O * dz_lake[j], 1.0e-30);
    lake_icefrac[j] = Kokkos::fmin(Kokkos::fmax(
        lake_icefrac[j] - melt_j / safe_dz, 0.0), 1.0);
    lhabs += melt_j * HFUS;
    double cv_new = cv_lake[j] + melt_j * (CPLIQ - CPICE);
    double safe_cv = (cv_new == 0.0) ? 1.0e-30 : cv_new;
    t_lake[j] = TFRZ + heatrem_j / safe_cv;
    cv_lake[j] = cv_new;
    // Prevent tiny residuals, as ELM does. Without the snap a fully frozen
    // layer left at 1 - 1e-14 re-enters the freezing branch every step.
    if (lake_icefrac[j] > 1.0 - SMALLNUMBER) lake_icefrac[j] = 1.0;
    if (lake_icefrac[j] < SMALLNUMBER)       lake_icefrac[j] = 0.0;
  }

  // ── Snow & soil phase change ──
  for (int j_f = -NLEVSNO + 1; j_f <= NLEVGRND; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (j_f >= snl_val + 1);
    if (!is_active) continue;

    double heatavail = (t_soisno[j] - TFRZ) * cv[j];
    bool do_melt = (t_soisno[j] > TFRZ) && (h2osoi_ice[j] > 0.0);
    bool do_frz  = (t_soisno[j] < TFRZ) && (h2osoi_liq[j] > 0.0);
    if (!do_melt && !do_frz) continue;

    double melt_j, heatrem_j;
    if (do_melt) {
      melt_j = Kokkos::fmin(h2osoi_ice[j], heatavail / HFUS);
      heatrem_j = Kokkos::fmax(heatavail - melt_j * HFUS, 0.0);
    } else {
      melt_j = Kokkos::fmax(-h2osoi_liq[j], heatavail / HFUS);
      heatrem_j = Kokkos::fmin(heatavail - melt_j * HFUS, 0.0);
    }

    // Snow layer tracking
    if (j_f <= 0) {
      if (do_melt) { qflx_snomelt += melt_j / dtime; imelt[j] = 1; }
      if (do_frz)  {
        qflx_snofrz_col += (-melt_j) / dtime;
        qflx_snofrz_lyr[j] = -melt_j / dtime;  // ELM: qflx_snofrz_lyr, SnowAge_grain reads it
        imelt[j] = 2;
      }
    }

    h2osoi_ice[j] -= melt_j;
    h2osoi_liq[j] += melt_j;
    lhabs += melt_j * HFUS;
    double cv_new = cv[j] + melt_j * (CPLIQ - CPICE);
    double safe_cv = (cv_new == 0.0) ? 1.0e-30 : cv_new;
    t_soisno[j] = TFRZ + heatrem_j / safe_cv;
    cv[j] = cv_new;

    // Clamp tiny residuals
    if (h2osoi_ice[j] < SMALLNUMBER) h2osoi_ice[j] = 0.0;
    if (h2osoi_liq[j] < SMALLNUMBER) h2osoi_liq[j] = 0.0;
  }

  eflx_snomelt_out = qflx_snomelt * HFUS;
}

// ═══════════════════════════════════════════════════════════════════════
// Convective mixing
// ═══════════════════════════════════════════════════════════════════════

/// Apply top-down and bottom-up convective mixing to lake layers.
// ELM: LakeTemperatureMod :: LakeTemperature (convective mixing block)
KOKKOS_INLINE_FUNCTION
void ConvectiveMixing(
    double *t_lake,          // NLEVLAK (in/out)
    double *lake_icefrac,    // NLEVLAK (in/out)
    const double *dz_lake,   // NLEVLAK
    double *rhow)            // NLEVLAK (in/out)
{
  using namespace LakeTempCon;
  constexpr double cwat = CPLIQ * DENH2O;
  constexpr double cice_eff = CPICE * DENH2O;

  // Recompute density after phase change
  for (int j = 0; j < NLEVLAK; ++j) {
    double dt = Kokkos::fabs(t_lake[j] - TDMAX);
    rhow[j] = (1.0 - lake_icefrac[j])
            * 1000.0 * (1.0 - 1.9549e-05 * Kokkos::pow(dt, 1.68))
            + lake_icefrac[j] * DENICE;
  }

  // --- Top-down mixing (j = 0 .. NLEVLAK-3) ---
  for (int j = 0; j < NLEVLAK - 2; ++j) {
    // Check if mixing needed at interface j → j+1
    bool do_mix = (rhow[j] > rhow[j + 1])
               || ((lake_icefrac[j] < 1.0) && (lake_icefrac[j + 1] > 0.0));
    if (!do_mix) continue;

    double qav = 0.0, iceav = 0.0, nav = 0.0;
    for (int i = 0; i <= j + 1; ++i) {
      double lif = lake_icefrac[i];
      double dz_i = dz_lake[i];
      qav   += dz_i * (t_lake[i] - TFRZ) * ((1.0 - lif) * cwat + lif * cice_eff);
      iceav += lif * dz_i;
      nav   += dz_i;
    }
    if (nav <= 0.0) continue;

    qav   /= nav;
    iceav /= nav;
    double tav_froz = (qav < 0.0) ? qav / Kokkos::fmax(iceav, 1.0e-30) / cice_eff : 0.0;
    double tav_unfr = (qav > 0.0) ? qav / Kokkos::fmax(1.0 - iceav, 1.0e-30) / cwat : 0.0;

    double zsum = 0.0;
    for (int i = 0; i <= j + 1; ++i) {
      double zIn  = zsum;
      double zOut = zsum + dz_lake[i];
      double safe_nav = Kokkos::fmax(nav, 1.0e-30);
      bool is_frz  = (zOut / safe_nav) <= iceav;
      bool is_part = !is_frz && ((zIn / safe_nav) < iceav);
      double fp = Kokkos::fmin(Kokkos::fmax(
          (iceav * nav - zIn) / Kokkos::fmax(dz_lake[i], 1.0e-30), 0.0), 1.0);
      double dp = Kokkos::fmax(fp * cice_eff + (1.0 - fp) * cwat, 1.0e-30);
      double t_part = (fp * tav_froz * cice_eff + (1.0 - fp) * tav_unfr * cwat) / dp + TFRZ;

      if (is_frz) {
        lake_icefrac[i] = 1.0;
        t_lake[i] = tav_froz + TFRZ;
      } else if (is_part) {
        lake_icefrac[i] = fp;
        t_lake[i] = t_part;
      } else {
        lake_icefrac[i] = 0.0;
        t_lake[i] = tav_unfr + TFRZ;
      }
      zsum += dz_lake[i];

      // Update density
      double dt = Kokkos::fabs(t_lake[i] - TDMAX);
      rhow[i] = (1.0 - lake_icefrac[i])
              * 1000.0 * (1.0 - 1.9549e-05 * Kokkos::pow(dt, 1.68))
              + lake_icefrac[i] * DENICE;
    }
  }

  // Check for bottom-originating convection
  int j_bot2 = NLEVLAK - 2;
  bool bottomconvect = (rhow[j_bot2] > rhow[j_bot2 + 1])
      || ((lake_icefrac[j_bot2] < 1.0) && (lake_icefrac[j_bot2 + 1] > 0.0));

  if (!bottomconvect) return;

  // --- Bottom-up mixing ---
  for (int j = NLEVLAK - 2; j >= 0; --j) {
    bool do_mix = (rhow[j] > rhow[j + 1])
               || ((lake_icefrac[j] < 1.0) && (lake_icefrac[j + 1] > 0.0));
    if (!do_mix) continue;

    double qav = 0.0, iceav = 0.0, nav = 0.0;
    for (int i = j; i < NLEVLAK; ++i) {
      double lif = lake_icefrac[i];
      double dz_i = dz_lake[i];
      qav   += dz_i * (t_lake[i] - TFRZ) * ((1.0 - lif) * cwat + lif * cice_eff);
      iceav += lif * dz_i;
      nav   += dz_i;
    }
    if (nav <= 0.0) continue;

    qav   /= nav;
    iceav /= nav;
    double tav_froz = (qav < 0.0) ? qav / Kokkos::fmax(iceav, 1.0e-30) / cice_eff : 0.0;
    double tav_unfr = (qav > 0.0) ? qav / Kokkos::fmax(1.0 - iceav, 1.0e-30) / cwat : 0.0;

    double zsum = 0.0;
    for (int i = j; i < NLEVLAK; ++i) {
      double zIn  = zsum;
      double zOut = zsum + dz_lake[i];
      double safe_nav = Kokkos::fmax(nav, 1.0e-30);
      bool is_frz  = (zOut / safe_nav) <= iceav;
      bool is_part = !is_frz && ((zIn / safe_nav) < iceav);
      double fp = Kokkos::fmin(Kokkos::fmax(
          (iceav * nav - zIn) / Kokkos::fmax(dz_lake[i], 1.0e-30), 0.0), 1.0);
      double dp = Kokkos::fmax(fp * cice_eff + (1.0 - fp) * cwat, 1.0e-30);
      double t_part = (fp * tav_froz * cice_eff + (1.0 - fp) * tav_unfr * cwat) / dp + TFRZ;

      if (is_frz) {
        lake_icefrac[i] = 1.0;
        t_lake[i] = tav_froz + TFRZ;
      } else if (is_part) {
        lake_icefrac[i] = fp;
        t_lake[i] = t_part;
      } else {
        lake_icefrac[i] = 0.0;
        t_lake[i] = tav_unfr + TFRZ;
      }
      zsum += dz_lake[i];

      double dt = Kokkos::fabs(t_lake[i] - TDMAX);
      rhow[i] = (1.0 - lake_icefrac[i])
              * 1000.0 * (1.0 - 1.9549e-05 * Kokkos::pow(dt, 1.68))
              + lake_icefrac[i] * DENICE;
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// Main kernel: LakeTemperatureColumn
// ═══════════════════════════════════════════════════════════════════════

/// Full lake temperature solve for one lake column + patch.
///
/// @param c  Dense column index (0-based)
/// @param p  Dense patch index (0-based)
/// @param d  LakeTemperatureData with all views populated
// ELM: LakeTemperatureMod :: LakeTemperature
KOKKOS_INLINE_FUNCTION
void LakeTemperatureColumn(int c, int p, const LakeTemperatureData &d) {
  using namespace LakeTempCon;

  const double dtime = d.dtime;
  const int snl_val = d.snl(c);

  // Derived constants
  constexpr double cwat = CPLIQ * DENH2O;
  constexpr double cice_eff = CPICE * DENH2O;
  constexpr double cfus = HFUS * DENH2O;
  constexpr double tkice_eff = TKICE * DENICE / DENH2O;
  constexpr double km = TKWAT / (CPLIQ * DENH2O);

  // ── Deep-copy mutable state into local stack arrays ──
  double t_lake[NLEVLAK], t_soisno[NLEVTOT];
  double lake_icefrac[NLEVLAK];
  double h2osoi_liq[NLEVTOT], h2osoi_ice[NLEVTOT];
  double dz_lake_l[NLEVLAK], z_lake_l[NLEVLAK];
  double dz_l[NLEVTOT], z_l[NLEVTOT], zi_l[NLEVTOT];

  for (int j = 0; j < NLEVLAK; ++j) {
    t_lake[j]       = d.t_lake_in(c, j);
    lake_icefrac[j] = d.lake_icefrac_in(c, j);
    dz_lake_l[j]    = d.dz_lake(c, j);
    z_lake_l[j]     = d.z_lake(c, j);
  }
  for (int j = 0; j < NLEVTOT; ++j) {
    t_soisno[j]    = d.t_soisno_in(c, j);
    h2osoi_liq[j]  = d.h2osoi_liq_in(c, j);
    h2osoi_ice[j]  = d.h2osoi_ice_in(c, j);
    dz_l[j]        = d.dz(c, j);
    z_l[j]         = d.z(c, j);
    zi_l[j]        = d.zi(c, j);
  }

  double h2osno_val = d.h2osno_in(c);
  double snow_depth_val = d.snow_depth_in(c);
  double t_grnd_val = d.t_grnd(c);
  double lakedepth_val = d.lakedepth(c);
  double etal_val = d.etal(c);
  double ks_val = d.ks(c);
  double ws_val = d.ws(c);

  // Patch-level values
  double sabg_val = d.sabg(p);
  double eflx_gnet = d.eflx_gnet_in(p);
  double eflx_sh_tot = d.eflx_sh_tot_in(p);
  double eflx_sh_grnd = d.eflx_sh_grnd_in(p);
  double eflx_soil_grnd = d.eflx_soil_grnd_in(p);
  double fsds_nir_d_val = d.fsds_nir_d(p);
  double fsds_nir_i_val = d.fsds_nir_i(p);
  double fsr_nir_d_val  = d.fsr_nir_d(p);
  double fsr_nir_i_val  = d.fsr_nir_i(p);

  // =====================================================================
  // 1) Initialization
  // =====================================================================

  double frac_iceold[NLEVTOT];
  for (int i = 0; i < NLEVTOT; ++i) frac_iceold[i] = 0.0;

  // frac_iceold for snow layers
  for (int j_f = -NLEVSNO + 1; j_f <= 0; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (snl_val < 0) && (j_f >= snl_val + 1);
    if (is_active) {
      double total = h2osoi_liq[j] + h2osoi_ice[j];
      frac_iceold[j] = (total > 0.0) ? h2osoi_ice[j] / Kokkos::fmax(total, 1.0e-30) : 0.0;
    }
  }

  // fin & betaprime from patch
  double fin = eflx_gnet;
  double sabg_nir = fsds_nir_d_val + fsds_nir_i_val - fsr_nir_d_val - fsr_nir_i_val;
  sabg_nir = Kokkos::fmin(sabg_nir, sabg_val);
  double safe_sabg = Kokkos::fmax(sabg_val, 1.0e-5);
  double beta_p = sabg_nir / safe_sabg;
  beta_p = beta_p + (1.0 - beta_p) * BETAVIS;
  double betaprime_val = beta_p;

  // sabg_lyr at top layer (Fortran layer 1 = index NLEVSNO in C++)
  double sabg_lyr_top = d.sabg_lyr(p, NLEVSNO);

  // =====================================================================
  // 2) Lake density
  // =====================================================================

  double rhow[NLEVLAK];
  for (int j = 0; j < NLEVLAK; ++j) {
    double dt = Kokkos::fabs(t_lake[j] - TDMAX);
    rhow[j] = (1.0 - lake_icefrac[j])
            * 1000.0 * (1.0 - 1.9549e-05 * Kokkos::pow(dt, 1.68))
            + lake_icefrac[j] * DENICE;
  }

  // =====================================================================
  // 3) Diffusivity and thermal conductivity
  // =====================================================================

  double kme[NLEVLAK];
  double tk_lake[NLEVLAK];
  for (int j = 0; j < NLEVLAK; ++j) { kme[j] = 0.0; tk_lake[j] = 0.0; }

  // Unfrozen condition (lakepuddling=false default)
  bool unfrozen_base = (t_grnd_val > TFRZ) && (t_lake[0] > TFRZ) && (snl_val == 0);

  for (int j = 0; j < NLEVLAK - 1; ++j) {
    // Density gradient & Richardson number
    double safe_dz_lake = Kokkos::fmax(
        Kokkos::fabs(z_lake_l[j + 1] - z_lake_l[j]), 1.0e-30);
    double drhodz = (rhow[j + 1] - rhow[j]) / safe_dz_lake;
    double safe_rhow = Kokkos::fmax(rhow[j], 1.0e-30);
    double n2 = GRAV / safe_rhow * drhodz;

    double z_j = z_lake_l[j];
    double num = 40.0 * n2 * (VKC * z_j) * (VKC * z_j);
    double den = Kokkos::fmax(ws_val * ws_val * Kokkos::exp(-2.0 * ks_val * z_j), 1.0e-10);
    double ri = (-1.0 + Kokkos::sqrt(Kokkos::fmax(1.0 + num / den, 0.0))) / 20.0;

    bool unfrozen_j = unfrozen_base;

    // Eddy diffusivity (unfrozen)
    double safe_z_j = Kokkos::fmax(z_j, 1.0e-30);
    double ke = VKC * ws_val * safe_z_j / P0 * Kokkos::exp(-ks_val * z_j)
              / (1.0 + 37.0 * ri * ri);
    double kme_unfr = km + ke;

    // Fang-Stefan enhancement (lake_no_ed = false)
    double safe_n2 = Kokkos::fmax(n2, N2MIN);
    double fangkm = 1.039e-8 * Kokkos::pow(safe_n2, -0.43);
    kme_unfr += fangkm;

    bool do_scale = lakedepth_val >= DEPTHCRIT;
    if (do_scale) kme_unfr *= MIXFACT;

    double tk_unfr = kme_unfr * cwat;

    // Frozen branch
    double kme_frz = km + fangkm;
    if (do_scale) kme_frz *= MIXFACT;
    double denom_frz = (1.0 - lake_icefrac[j]) * tkice_eff
                     + kme_frz * cwat * lake_icefrac[j];
    if (denom_frz == 0.0) denom_frz = 1.0e-30;
    double tk_frz = kme_frz * cwat * tkice_eff / denom_frz;

    kme[j]     = unfrozen_j ? kme_unfr : kme_frz;
    tk_lake[j] = unfrozen_j ? tk_unfr  : tk_frz;
  }

  // Bottom lake layer: copy kme from above
  int j_bot = NLEVLAK - 1;
  kme[j_bot] = kme[j_bot - 1];

  bool unfrozen_bot = unfrozen_base;
  double kme_bot = kme[j_bot];
  double denom_bot = (1.0 - lake_icefrac[j_bot]) * tkice_eff
                   + kme_bot * cwat * lake_icefrac[j_bot];
  if (denom_bot == 0.0) denom_bot = 1.0e-30;
  double tk_frz_bot = kme_bot * cwat * tkice_eff / denom_bot;
  tk_lake[j_bot] = unfrozen_bot ? tk_lake[j_bot - 1] : tk_frz_bot;

  double savedtke1_val = kme[0] * cwat;

  int jtop_f = snl_val + 1;              // Fortran-style top
  int jtop_comb = snl_val + NLEVSNO;     // 0-based combined-column top

  // =====================================================================
  // 4) Heat source term (solar penetration)
  // =====================================================================

  double phi[NLEVLAK];
  double phi_soil = 0.0;

  double safe_depth = Kokkos::fmax(lakedepth_val, 1.0);
  double eta_c = (etal_val > 0.0) ? etal_val
                                  : 1.1925 * Kokkos::pow(safe_depth, -0.424);

  bool unfrozen_solar = (t_grnd_val > TFRZ) && (t_lake[0] > TFRZ) && (snl_val == 0);
  bool frozen_nosnow  = !unfrozen_solar && (snl_val == 0);
  bool has_snow_lay   = (snl_val < 0);

  for (int j = 0; j < NLEVLAK; ++j) {
    double zin  = z_lake_l[j] - 0.5 * dz_lake_l[j];
    double zout = z_lake_l[j] + 0.5 * dz_lake_l[j];
    double rsfin  = Kokkos::exp(-eta_c * Kokkos::fmax(zin  - ZA_LAKE, 0.0));
    double rsfout = Kokkos::exp(-eta_c * Kokkos::fmax(zout - ZA_LAKE, 0.0));
    double phidum_unfr = (rsfin - rsfout) * sabg_val * (1.0 - betaprime_val);

    if (j == 0) {
      if (unfrozen_solar) phi[j] = phidum_unfr;
      else if (frozen_nosnow) phi[j] = sabg_val * (1.0 - betaprime_val);
      else if (has_snow_lay) phi[j] = sabg_lyr_top;
      else phi[j] = 0.0;
    } else {
      phi[j] = unfrozen_solar ? phidum_unfr : 0.0;
    }

    if (j == NLEVLAK - 1) {
      phi_soil = unfrozen_solar ? rsfout * sabg_val * (1.0 - betaprime_val) : 0.0;
    }
  }

  // =====================================================================
  // 5) Thermal properties and initial energy content
  // =====================================================================

  double cv_lake[NLEVLAK];
  for (int j = 0; j < NLEVLAK; ++j) {
    cv_lake[j] = dz_lake_l[j] * (cwat * (1.0 - lake_icefrac[j])
                                + cice_eff * lake_icefrac[j]);
  }

  // Snow/soil thermal properties
  double tk_ss[NLEVTOT], cv_ss[NLEVTOT]; // snow+soil
  double tktopsoillay;
  SoilThermPropLake(c, d, t_soisno, h2osoi_liq, h2osoi_ice, snl_val,
                    tk_ss, cv_ss, tktopsoillay);

  // Initial energy (ocvts) — lake
  double ocvts = 0.0;
  double t_lake_bef[NLEVLAK], t_soisno_bef[NLEVTOT];
  for (int j = 0; j < NLEVLAK; ++j) {
    ocvts += cv_lake[j] * (t_lake[j] - TFRZ)
           + cfus * dz_lake_l[j] * (1.0 - lake_icefrac[j]);
    t_lake_bef[j] = t_lake[j];
  }

  // Initial energy — snow/soil
  for (int j_f = -NLEVSNO + 1; j_f <= NLEVGRND; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (j_f >= jtop_f);
    if (!is_active) continue;
    ocvts += cv_ss[j] * (t_soisno[j] - TFRZ) + HFUS * h2osoi_liq[j];
    if (j_f == 1 && h2osno_val > 0.0 && jtop_f == 1) {
      ocvts -= h2osno_val * HFUS;
    }
    t_soisno_bef[j] = t_soisno[j];
  }

  // =====================================================================
  // 6) Build combined-column tridiagonal system
  // =====================================================================

  // sabg_lyr for snow layers (from patch)
  double sabg_lyr_col[NLEVSNO + 1];
  for (int jj = 0; jj <= NLEVSNO; ++jj) {
    int j_f = jj - NLEVSNO + 1; // j_f = -NLEVSNO+1 .. 1
    bool is_sab = (j_f >= jtop_f);
    sabg_lyr_col[jj] = is_sab ? d.sabg_lyr(p, jj) : 0.0;
  }

  // Combined-column arrays
  double tx[NTOTAL], zx[NTOTAL], cvx[NTOTAL], tkix[NTOTAL];
  double phix[NTOTAL], factx[NTOTAL], fnx[NTOTAL];
  double a_tri[NTOTAL], b_tri[NTOTAL], c1_tri[NTOTAL], r_tri[NTOTAL];
  for (int i = 0; i < NTOTAL; ++i) {
    tx[i] = 0.0; zx[i] = 0.0; cvx[i] = 0.0; tkix[i] = 0.0;
    phix[i] = 0.0; factx[i] = 0.0; fnx[i] = 0.0;
    a_tri[i] = 0.0; b_tri[i] = 0.0; c1_tri[i] = 0.0; r_tri[i] = 0.0;
  }

  // Assemble zx, cvx, phix, tx
  for (int j_c = 0; j_c < NTOTAL; ++j_c) {
    if (j_c < jtop_comb) continue;

    bool is_snow = (j_c < I_LAK0);
    bool is_lake = (j_c >= I_LAK0) && (j_c < I_SOI0);
    bool is_soil = (j_c >= I_SOI0);
    int jl = j_c - I_LAK0; // lake index (may be negative)
    int js = j_c - I_SOI0; // soil offset (may be negative)

    // zx
    if (is_snow) {
      zx[j_c] = z_l[j_c];
    } else if (is_lake) {
      zx[j_c] = z_lake_l[jl];
    } else {
      int j_ss = NLEVSNO + js; // snow+soil index
      zx[j_c] = zx[I_SOI0 - 1] + dz_lake_l[NLEVLAK - 1] / 2.0 + z_l[j_ss];
    }

    // cvx
    if (is_snow) {
      cvx[j_c] = cv_ss[j_c];
    } else if (is_lake) {
      cvx[j_c] = cv_lake[jl];
    } else {
      int j_ss = NLEVSNO + js;
      cvx[j_c] = cv_ss[j_ss];
    }

    // phix
    if (is_snow) {
      phix[j_c] = (j_c == jtop_comb) ? 0.0 : sabg_lyr_col[j_c];
    } else if (is_lake) {
      phix[j_c] = phi[jl];
    } else {
      phix[j_c] = (js == 0) ? phi_soil : 0.0;
    }

    // tx
    if (is_snow) {
      tx[j_c] = t_soisno[j_c];
    } else if (is_lake) {
      tx[j_c] = t_lake[jl];
    } else {
      int j_ss = NLEVSNO + js;
      tx[j_c] = t_soisno[j_ss];
    }
  }

  // Interface thermal conductivities (tkix)
  for (int j_c = 0; j_c < NTOTAL; ++j_c) {
    if (j_c < jtop_comb) continue;
    int jl = j_c - I_LAK0;
    int js = j_c - I_SOI0;

    double dzp = (j_c + 1 < NTOTAL) ? zx[j_c + 1] - zx[j_c] : 1.0;

    if (j_c < NLEVSNO - 1) {
      // Non-bottom snow
      tkix[j_c] = tk_ss[j_c];
    } else if (j_c == NLEVSNO - 1) {
      // Bottom snow → first lake interface
      double denom = tk_ss[j_c] * z_lake_l[0] + tk_lake[0] * (-z_l[j_c]);
      if (denom == 0.0) denom = 1.0e-30;
      tkix[j_c] = tk_lake[0] * tk_ss[j_c] * dzp / denom;
    } else if (j_c >= I_LAK0 && j_c < I_SOI0 - 1) {
      // Non-bottom lake
      double dz_sum = dz_lake_l[jl + 1] + dz_lake_l[jl];
      double denom = tk_lake[jl] * dz_lake_l[jl + 1]
                   + tk_lake[jl + 1] * dz_lake_l[jl];
      if (denom == 0.0) denom = 1.0e-30;
      tkix[j_c] = tk_lake[jl] * tk_lake[jl + 1] * dz_sum / denom;
    } else if (j_c == I_SOI0 - 1) {
      // Bottom lake → first soil
      double z_soil1 = z_l[NLEVSNO];
      double denom = tktopsoillay * dz_lake_l[NLEVLAK - 1] / 2.0
                   + tk_lake[NLEVLAK - 1] * z_soil1;
      if (denom == 0.0) denom = 1.0e-30;
      tkix[j_c] = tktopsoillay * tk_lake[NLEVLAK - 1] * dzp / denom;
    } else if (j_c >= I_SOI0) {
      // Soil
      int j_ss = NLEVSNO + js;
      j_ss = (j_ss < 0) ? 0 : ((j_ss >= NLAY) ? NLAY - 1 : j_ss);
      tkix[j_c] = tk_ss[j_ss];
    }
  }

  // fnx and factx
  int jbot_comb = NTOTAL - 1;
  for (int j_c = 0; j_c < NTOTAL; ++j_c) {
    if (j_c < jtop_comb) continue;
    double safe_cvx = Kokkos::fmax(cvx[j_c], 1.0e-30);
    factx[j_c] = dtime / safe_cvx;
    if (j_c < jbot_comb) {
      double safe_dzp = Kokkos::fmax(zx[j_c + 1] - zx[j_c], 1.0e-30);
      fnx[j_c] = tkix[j_c] * (tx[j_c + 1] - tx[j_c]) / safe_dzp;
    } else {
      fnx[j_c] = 0.0;
    }
  }

  // Tridiagonal vectors a, b, c1, r
  for (int j_c = 0; j_c < NTOTAL; ++j_c) {
    if (j_c < jtop_comb) continue;

    bool is_top    = (j_c == jtop_comb);
    bool is_bottom = (j_c == jbot_comb);

    double safe_dzp = (j_c + 1 < NTOTAL)
        ? Kokkos::fmax(zx[j_c + 1] - zx[j_c], 1.0e-30) : 1.0;
    double safe_dzm = (j_c > 0)
        ? Kokkos::fmax(zx[j_c] - zx[j_c - 1], 1.0e-30) : 1.0;

    double tkp = tkix[j_c];
    double tkm = (j_c > 0) ? tkix[j_c - 1] : 0.0;
    double fnxm = (j_c > 0) ? fnx[j_c - 1] : 0.0;

    if (is_top) {
      a_tri[j_c] = 0.0;
      b_tri[j_c] = 1.0 + (1.0 - CNFAC) * factx[j_c] * tkp / safe_dzp;
      c1_tri[j_c] = -(1.0 - CNFAC) * factx[j_c] * tkp / safe_dzp;
      r_tri[j_c] = tx[j_c] + factx[j_c] * (fin + phix[j_c]
                  + CNFAC * fnx[j_c]);
    } else if (is_bottom) {
      a_tri[j_c] = -(1.0 - CNFAC) * factx[j_c] * tkm / safe_dzm;
      b_tri[j_c] = 1.0 + (1.0 - CNFAC) * factx[j_c] * tkm / safe_dzm;
      c1_tri[j_c] = 0.0;
      r_tri[j_c] = tx[j_c] - CNFAC * factx[j_c] * fnxm;
    } else {
      a_tri[j_c] = -(1.0 - CNFAC) * factx[j_c] * tkm / safe_dzm;
      b_tri[j_c] = 1.0 + (1.0 - CNFAC) * factx[j_c] * (tkp / safe_dzp + tkm / safe_dzm);
      c1_tri[j_c] = -(1.0 - CNFAC) * factx[j_c] * tkp / safe_dzp;
      r_tri[j_c] = tx[j_c] + CNFAC * factx[j_c] * (fnx[j_c] - fnxm)
                  + factx[j_c] * phix[j_c];
    }
  }

  // =====================================================================
  // 7) Solve tridiagonal system
  // =====================================================================

  SolveTridiagonal(jtop_comb, a_tri, b_tri, c1_tri, r_tri, tx);

  // Unpack solution → t_lake, t_soisno
  for (int j_c = jtop_comb; j_c < NTOTAL; ++j_c) {
    if (j_c < I_LAK0) {
      t_soisno[j_c] = tx[j_c];  // snow
    } else if (j_c < I_SOI0) {
      t_lake[j_c - I_LAK0] = tx[j_c];  // lake
    } else {
      int j_ss = j_c - NLEVLAK; // maps to snosoi index
      t_soisno[j_ss] = tx[j_c]; // soil
    }
  }

  // =====================================================================
  // 9) Phase change
  // =====================================================================

  double qflx_snomelt_val, qflx_snow_melt_val, eflx_snomelt_val, qflx_snofrz_val;
  int imelt_l[NLEVSNO];
  double snofrz_lyr_l[NLEVSNO];
  PhaseChangeLake(snl_val, dtime, dz_l, dz_lake_l,
                  t_lake, t_soisno, lake_icefrac,
                  h2osoi_liq, h2osoi_ice,
                  h2osno_val, snow_depth_val,
                  cv_ss, cv_lake,
                  qflx_snomelt_val, qflx_snow_melt_val,
                  eflx_snomelt_val, qflx_snofrz_val, imelt_l,
                  snofrz_lyr_l);

  // =====================================================================
  // 10) Convective mixing
  // =====================================================================

  ConvectiveMixing(t_lake, lake_icefrac, dz_lake_l, rhow);

  // =====================================================================
  // 11) Re-evaluate thermal properties & energy check
  // =====================================================================

  // Recompute lake cv
  for (int j = 0; j < NLEVLAK; ++j) {
    cv_lake[j] = dz_lake_l[j] * (cwat * (1.0 - lake_icefrac[j])
                                + cice_eff * lake_icefrac[j]);
  }

  // Recompute snow/soil thermal properties
  double tk_ss2[NLEVTOT], cv_ss2[NLEVTOT];
  double tktopsoillay2;
  SoilThermPropLake(c, d, t_soisno, h2osoi_liq, h2osoi_ice, snl_val,
                    tk_ss2, cv_ss2, tktopsoillay2);

  // Final energy (ncvts) — lake
  double ncvts = 0.0;
  double fin_total = fin;  // start with eflx_gnet (top boundary flux)
  double hc_soisno_val = 0.0;
  double hc_soi_val = 0.0;

  for (int j = 0; j < NLEVLAK; ++j) {
    ncvts += cv_lake[j] * (t_lake[j] - TFRZ)
           + cfus * dz_lake_l[j] * (1.0 - lake_icefrac[j]);
    fin_total += phi[j];
    hc_soisno_val += cv_lake[j] * t_lake[j] / 1.0e6;
  }

  // Final energy — snow/soil
  for (int j_f = -NLEVSNO + 1; j_f <= NLEVGRND; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    bool is_active = (j_f >= jtop_f);
    if (!is_active) continue;

    ncvts += cv_ss2[j] * (t_soisno[j] - TFRZ) + HFUS * h2osoi_liq[j];

    if (j_f < 1) {
      fin_total += phix[j];
    }
    if (j_f == 1) {
      if (h2osno_val > 0.0 && jtop_f == 1) {
        ncvts -= h2osno_val * HFUS;
      }
      fin_total += phi_soil;
    }
    hc_soisno_val += cv_ss2[j] * t_soisno[j] / 1.0e6;
    if (j_f >= 1) {
      hc_soi_val += cv_ss2[j] * t_soisno[j] / 1.0e6;
    }
  }

  // Energy conservation check & correction
  double err_c = (ncvts - ocvts) / dtime - fin_total;
  double errsoi_val = err_c;
  if (Kokkos::fabs(err_c) < 0.10) {
    eflx_sh_tot    -= err_c;
    eflx_sh_grnd   -= err_c;
    eflx_soil_grnd += err_c;
    eflx_gnet      += err_c;
    errsoi_val = 0.0;
  }

  // Lake ice thickness
  double lake_icethick_val = 0.0;
  for (int j = 0; j < NLEVLAK; ++j) {
    lake_icethick_val += lake_icefrac[j] * dz_lake_l[j] * DENH2O / DENICE;
  }

  // =====================================================================
  // Write outputs
  // =====================================================================

  // Column 1D
  d.lake_icethick(c)   = lake_icethick_val;
  d.savedtke1(c)       = savedtke1_val;
  d.betaprime(c)       = betaprime_val;
  d.lakeresist(c)      = 0.0; // use_lch4=false
  d.hc_soi(c)          = hc_soi_val;
  d.hc_soisno(c)       = hc_soisno_val;
  d.errsoi(c)          = errsoi_val;
  d.h2osno_out(c)      = h2osno_val;
  d.snow_depth_out(c)  = snow_depth_val;
  d.qflx_snofrz_col(c) = qflx_snofrz_val;
  d.qflx_snomelt(c)    = qflx_snomelt_val;
  d.qflx_snow_melt(c)  = qflx_snow_melt_val;
  d.eflx_snomelt(c)    = eflx_snomelt_val;

  // Column 2D
  for (int j = 0; j < NLEVLAK; ++j) {
    d.t_lake_out(c, j) = t_lake[j];
    d.lake_icefrac_out(c, j) = lake_icefrac[j];
  }
  for (int j = 0; j < NLEVTOT; ++j) {
    d.t_soisno_out(c, j)    = t_soisno[j];
    d.h2osoi_liq_out(c, j)  = h2osoi_liq[j];
    d.h2osoi_ice_out(c, j)  = h2osoi_ice[j];
    d.frac_iceold(c, j)     = frac_iceold[j];
  }
  // Snow slots only: LakeHydrology's melt compaction reads them.
  for (int j = 0; j < NLEVSNO; ++j) d.imelt(c, j) = imelt_l[j];
  if (d.qflx_snofrz_lyr.size() > 0)
    for (int j = 0; j < NLEVSNO; ++j) d.qflx_snofrz_lyr(c, j) = snofrz_lyr_l[j];

  // Patch 1D
  d.eflx_sh_tot_out(p)    = eflx_sh_tot;
  d.eflx_sh_grnd_out(p)   = eflx_sh_grnd;
  d.eflx_soil_grnd_out(p) = eflx_soil_grnd;
  d.eflx_gnet_out(p)      = eflx_gnet;
}

} // namespace ELMXX

#endif // ELMXX_LAKE_TEMPERATURE_IMPL_H
