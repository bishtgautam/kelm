#ifndef ELMXX_SOIL_TEMPERATURE_IMPL_H
#define ELMXX_SOIL_TEMPERATURE_IMPL_H

/// @file SoilTemperatureImpl.h
/// Kokkos kernels for the SoilTemperature solve (non-urban natural columns).
///
/// Translated from ELMpy:
///   soil_thermal_properties.py  → SoilThermalProperties()
///   heat_diffusion.py           → HeatDiffusionFluxAndFactor()
///   soil_temperature_matrix.py  → AssemblePentadiagonalMatrix()
///   soil_temperature_rhs.py     → AssembleRHSVector()
///   band_diagonal.py            → SolvePentadiagonal()
///   phase_change.py             → PhaseChangeBeta()
///   soil_temperature.py         → SoilTemperatureNonUrban() (orchestrator)
///
/// 21-layer absolute indexing:
///   snow[0..4] | SSW[5] | soil[6..20]
///   j_abs = nlevsno + snl + 1  (first active snow, or nlevsno+1 for no-snow)

#include "private/Constants.h"
#include "private/SoilTemperatureData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace ELMXX {

// ── Local constants ────────────────────────────────────────────────

namespace SoilTempCon {
  constexpr double THK_BEDROCK  = 3.0;       // bedrock thermal conductivity
  constexpr double THIN_SFCLAYER = 1.0e-10;  // minimum cv in snow
  constexpr int FIRST_SOIL = NLEVSNO + 1;    // absolute index of first soil layer (6)
  constexpr int J_SSW      = NLEVSNO;        // SSW slot (5)
  constexpr int N21        = NLEVSNO + 1 + NLEVGRND; // 21
  constexpr int MAXN       = N21;             // max system size

  /// The layer physically below slot j.
  ///
  /// This layout inserts a standing-surface-water node at slot NLEVSNO,
  /// between the snow and the soil. ELM's conductivity and flux chains have no
  /// such node -- they couple snow j = 0 straight to soil j = 1 and carry
  /// standing water separately in tk_h2osfc -- so taking j+1 blindly at the
  /// bottom snow layer pairs it with the SSW slot and the snow/soil interface
  /// is never formed at all.
  KOKKOS_INLINE_FUNCTION
  constexpr int below(int j) {
    return (j == NLEVSNO - 1) ? FIRST_SOIL : (j + 1);
  }
} // namespace SoilTempCon

// ═══════════════════════════════════════════════════════════════════════
// 1. SoilThermalProperties — tk, cv, tk_h2osfc for one column
// ═══════════════════════════════════════════════════════════════════════

/// Compute within-layer conductivity (thk), interface conductivity (tk),
/// heat capacity (cv), and standing-water conductivity (tk_h2osfc).
KOKKOS_INLINE_FUNCTION
void SoilThermalProperties(
    int c,
    const SoilTemperatureData &d,
    double *tk,          // [N21] interface conductivity
    double *cv,          // [N21] heat capacity
    double &tk_h2osfc)   // standing-water conductivity
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);

  double thk[N21];
  for (int i = 0; i < N21; ++i) { thk[i] = 0.0; tk[i] = 0.0; cv[i] = 0.0; }
  tk_h2osfc = 0.0;

  // ── Soil layers: j_abs = FIRST_SOIL..FIRST_SOIL+NLEVGRND-1 ─────
  for (int js = 0; js < NLEVGRND; ++js) {
    const int j = FIRST_SOIL + js;
    const double liq_j = d.h2osoi_liq(c, j);
    const double ice_j = d.h2osoi_ice(c, j);
    const double dz_j  = d.dz(c, j);
    const double t_j   = d.t_soisno(c, j);
    const double ws    = d.watsat(c, js);

    // Bedrock: below nlevbed
    if (js + 1 > d.nlevbed(c)) {
      thk[j] = THK_BEDROCK;
    } else {
      // Johansen (1975) / Farouki (1981)
      const double satw_raw = (liq_j / DENH2O + ice_j / DENICE)
                            / Kokkos::fmax(dz_j * ws, 1.0e-30);
      const double satw = Kokkos::fmin(1.0, satw_raw);

      // ELM's `.1e-6_r8` is 1e-7, not 1e-6.
      if (satw > 1.0e-7) {
        // Kersten number
        double dke;
        if (t_j >= TFRZ) {
          dke = Kokkos::fmax(0.0, Kokkos::log10(Kokkos::fmax(satw, 1.0e-30)) + 1.0);
        } else {
          dke = satw;
        }
        // Liquid fraction
        const double vol_liq = liq_j / (DENH2O * dz_j);
        const double vol_ice = ice_j / (DENICE * dz_j);
        const double vol_w   = vol_liq + vol_ice;
        const double fl = (vol_w > 1.0e-30) ? (vol_liq / vol_w) : 0.0;
        // Saturated conductivity (geometric mean)
        const double dksat = d.tkmg(c, js)
                           * Kokkos::pow(TKWAT, fl * ws)
                           * Kokkos::pow(TKICE, (1.0 - fl) * ws);
        thk[j] = dke * dksat + (1.0 - dke) * d.tkdry(c, js);
      } else {
        thk[j] = d.tkdry(c, js);
      }
    }

    // Heat capacity (de Vries 1963)
    cv[j] = d.csol(c, js) * (1.0 - ws) * dz_j
          + ice_j * CPICE + liq_j * CPLIQ;
  }

  // Add h2osno to top soil cv when no explicit snow layers
  if (snl_val == 0 && d.h2osno(c) > 0.0) {
    cv[FIRST_SOIL] += CPICE * d.h2osno(c);
  }

  // ── Snow layers: Jordan (1991) conductivity ─────────────────────
  if (snl_val < 0) {
    const int j_start = NLEVSNO + snl_val; // 0-based first active snow
    const double frac = Kokkos::fmax(d.frac_sno_eff(c), 1.0e-10);
    for (int j = j_start; j < NLEVSNO; ++j) {
      const double safe_dz = Kokkos::fmax(d.dz(c, j), 1.0e-10);
      const double bw = (d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j))
                       / (frac * safe_dz);
      thk[j] = TKAIR + (7.75e-5 * bw + 1.105e-6 * bw * bw) * (TKICE - TKAIR);

      // Snow heat capacity
      cv[j] = (CPLIQ * d.h2osoi_liq(c, j) + CPICE * d.h2osoi_ice(c, j)) / frac;
      cv[j] = Kokkos::fmax(cv[j], THIN_SFCLAYER);
    }
  }

  // ── Interface thermal conductivity (harmonic mean) ──────────────
  {
    const int j_start = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
    const int j_end   = FIRST_SOIL + NLEVGRND - 1; // last soil = 20

    for (int j = j_start; j <= j_end; ++j) {
      if (j < j_end) {
        const int jn = below(j);   // skips the SSW node; see SoilTempCon::below
        const double dz_span = d.z(c, jn) - d.z(c, j);
        if (dz_span > 1.0e-10) {
          const double dz_lower = d.zi(c, j + 1) - d.z(c, j);
          const double dz_upper = d.z(c, jn) - d.zi(c, j + 1);
          const double denom = thk[j] * dz_upper + thk[jn] * dz_lower;
          if (denom > 1.0e-30) {
            tk[j] = thk[j] * thk[jn] * dz_span / denom;
          } else {
            tk[j] = 0.5 * (thk[j] + thk[jn]);
          }
        } else {
          tk[j] = 0.5 * (thk[j] + thk[jn]);
        }
      } else {
        // Bottom: insulated boundary
        tk[j] = 0.0;
      }
    }
  }

  // ── Standing surface water conductivity ─────────────────────────
  {
    const double zh2osfc = 1.0e-3 * (0.5 * d.h2osfc(c));
    const double z_top = d.z(c, FIRST_SOIL);
    const double thk_top = thk[FIRST_SOIL];
    const double denom = TKWAT * z_top + thk_top * zh2osfc;
    if (denom > 1.0e-30) {
      tk_h2osfc = TKWAT * thk_top * (z_top + zh2osfc) / denom;
    } else {
      tk_h2osfc = TKWAT;
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 2. HeatDiffusionFluxAndFactor — fn and fact for one column
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void HeatDiffusionFluxAndFactor(
    int c,
    const SoilTemperatureData &d,
    const double *tk,    // [N21] interface conductivity
    const double *cv,    // [N21] heat capacity
    double *fn,          // [N21] output: heat flux at interfaces
    double *fact)        // [N21] output: dtime/cv factor
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double dt = d.dtime;

  const int j_top = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
  const int j_bot = FIRST_SOIL + NLEVGRND - 1; // 20

  for (int j = 0; j < N21; ++j) { fn[j] = 0.0; fact[j] = 0.0; }

  // fact = dt/cv for all active layers
  for (int j = j_top; j <= j_bot; ++j) {
    fact[j] = dt / Kokkos::fmax(cv[j], 1.0e-30);
  }

  // Top-layer CAPR correction
  {
    // The layer below the top one. For a SINGLE snow layer the top layer is
    // also the bottom snow layer, so its neighbour is the first soil layer --
    // two slots down, past the standing-water node. With two or more snow
    // layers the neighbour is genuine snow and j_top+1 happens to be right,
    // which is why this only ever showed up at snl == -1.
    const int jn = below(j_top);
    const double dz_top = d.dz(c, j_top);
    const double z_top = d.z(c, j_top);
    const double zi_prev = d.zi(c, j_top); // zi at index j_top (zi has size N21+1)
    const double z_next = d.z(c, jn);
    const double dz_total = 0.5 * (z_top - zi_prev + CAPR * (z_next - zi_prev));
    if (dz_total > 1.0e-10) {
      fact[j_top] = (dt / Kokkos::fmax(cv[j_top], 1.0e-30))
                  * dz_top / Kokkos::fmax(dz_total, 1.0e-10);
    }
  }

  // fn = tk * (T[below] - T[j]) / (z[below] - z[j]) for non-bottom layers.
  // Uses the same neighbour rule as tk: at the bottom snow layer the layer
  // below is the first SOIL layer, not the standing-water node between them.
  for (int j = j_top; j < j_bot; ++j) {
    const int jn = below(j);
    const double dz_iface = d.z(c, jn) - d.z(c, j);
    if (dz_iface > 1.0e-10) {
      fn[j] = tk[j] * (d.t_soisno(c, jn) - d.t_soisno(c, j)) / dz_iface;
    }
  }

  // Bottom: prescribed flux
  fn[j_bot] = d.eflx_bot(c);
}

// ═══════════════════════════════════════════════════════════════════════
// 3. AssemblePentadiagonalMatrix — 5-band matrix for one column
// ═══════════════════════════════════════════════════════════════════════

/// band[0]=sub2, band[1]=sub1, band[2]=diag, band[3]=super1, band[4]=super2
KOKKOS_INLINE_FUNCTION
void AssemblePentadiagonalMatrixEx(
    int c,
    const SoilTemperatureData &d,
    const double *tk,
    const double *fact,
    double tk_h2osfc,
    int nlevbed_c,
    double bmatrix[5][SoilTempCon::N21])
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double dhsdT_c = d.dhsdT(c);
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);

  // Initialize to zero
  for (int b = 0; b < 5; ++b)
    for (int j = 0; j < N21; ++j)
      bmatrix[b][j] = 0.0;

  // ── Snow layers ──────────────────────────────────────────────────
  if (snl_val < 0) {
    const int j_start = NLEVSNO + snl_val; // first active snow
    for (int j = j_start; j < NLEVSNO; ++j) {
      const int jn = below(j);            // skips the SSW node
      const double dzp = d.z(c, jn) - d.z(c, j);
      const bool is_top = (j == j_start);
      // The band holding the coupling to the layer below: the bottom snow
      // layer reaches the first SOIL layer, which is TWO slots down because
      // the SSW node sits between them -- that is what the second
      // super-diagonal of this pentadiagonal system is for.
      const int band_below = (jn == j + 1) ? 3 : 4;

      if (is_top) {
        bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j] * tk[j] / dzp
                       - fact[j] * dhsdT_c;
        bmatrix[band_below][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;
      } else {
        const double dzm = d.z(c, j) - d.z(c, j - 1);
        const double tk_above = tk[j - 1];
        bmatrix[1][j] = -(1.0 - CNFAC) * fact[j] * tk_above / dzm;
        bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j]
                       * (tk[j] / dzp + tk_above / dzm);
        bmatrix[band_below][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;
      }
    }
  }

  // ── SSW layer (slot J_SSW = 5) ──────────────────────────────────
  //
  // ALWAYS 1.0, not only when there is standing water. The RHS already treats
  // this slot as a passthrough when frac_h2osfc is zero, so leaving the
  // diagonal at zero gives the system an ALL-ZERO ROW -- singular. With snow
  // present the solve spans this slot, and the result was temperatures of
  // 1e39. With no snow the slot is outside [jtop, jbot] and never mattered,
  // which is why the brazil twins never saw it.
  bmatrix[2][J_SSW] = 1.0;

  // ── Soil layers ─────────────────────────────────────────────────
  for (int js = 0; js < NLEVGRND; ++js) {
    const int j = FIRST_SOIL + js;
    const int jlast = nlevbed_c; // Fortran 1-based
    const int jf = js + 1;      // Fortran j (1-based)

    if (jf == 1 && snl_val == 0) {
      // Case A: top soil, no snow
      const double dzp = d.z(c, j + 1) - d.z(c, j);
      bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j] * tk[j] / dzp
                     - fact[j] * dhsdT_c;
      bmatrix[3][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;

      // h2osfc correction on diagonal
      if (frac_h2o > 0.0) {
        const double dzm_h2o = 0.5 * d.dz_h2osfc(c) + d.z(c, FIRST_SOIL);
        bmatrix[2][j] += frac_h2o * ((1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o
                                     + fact[j] * dhsdT_c);
      }
    } else if (jf == 1 && snl_val < 0) {
      // Case B: snow-soil interface. The layer above is the bottom SNOW
      // layer, two slots up, not the SSW node directly above.
      const int j_above = NLEVSNO - 1;
      const double dzp = d.z(c, j + 1) - d.z(c, j);
      const double dzm = d.z(c, j) - d.z(c, j_above);
      const double tk_above = tk[j_above];
      bmatrix[0][j] = -(1.0 - CNFAC) * fact[j] * frac_sno * tk_above / dzm;
      bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j]
                     * (tk[j] / dzp + frac_sno * tk_above / dzm)
                     - (1.0 - frac_sno) * fact[j] * dhsdT_c;
      bmatrix[3][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;

      // h2osfc correction
      if (frac_h2o > 0.0) {
        const double dzm_h2o = 0.5 * d.dz_h2osfc(c) + d.z(c, FIRST_SOIL);
        bmatrix[2][j] += frac_h2o * ((1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o
                                     + fact[j] * dhsdT_c);
      }
    } else if (jf >= 2 && jf < jlast) {
      // Case C: interior soil
      const double dzp = d.z(c, j + 1) - d.z(c, j);
      const double dzm = d.z(c, j) - d.z(c, j - 1);
      const double tk_above = tk[j - 1];
      bmatrix[1][j] = -(1.0 - CNFAC) * fact[j] * tk_above / dzm;
      bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j]
                     * (tk[j] / dzp + tk_above / dzm);
      bmatrix[3][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;
    } else if (jf == jlast) {
      // Case D: bottom (bedrock)
      const double dzm = d.z(c, j) - d.z(c, j - 1);
      const double tk_above = tk[j - 1];
      bmatrix[1][j] = -(1.0 - CNFAC) * fact[j] * tk_above / dzm;
      bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j] * tk_above / dzm;
    }
  }
}

/// Convenience wrapper for the NON-URBAN column.
///
/// The bound is NLEVGRND, not nlevbed. ELM sets jbot = nlevgrnd for every
/// non-urban column (SoilTemperatureMod.F90:335) and uses nlevbed only to
/// swap in bedrock THERMAL PROPERTIES below it (thk_bedrock at :1012, and
/// cv = csol*dz at :1138). Bounding the solve by nlevbed instead moves the
/// zero-flux bottom boundary from ~42 m up to ~2.5 m and freezes the five
/// bedrock layers at their initial values -- which is what this did, and
/// which the validation sweep caught as layers 11-15 disagreeing by exactly
/// the amount ELM moved them.
KOKKOS_INLINE_FUNCTION
void AssemblePentadiagonalMatrix(
    int c,
    const SoilTemperatureData &d,
    const double *tk,
    const double *fact,
    double tk_h2osfc,
    double bmatrix[5][SoilTempCon::N21])
{
  AssemblePentadiagonalMatrixEx(c, d, tk, fact, tk_h2osfc, NLEVGRND, bmatrix);
}

// ═══════════════════════════════════════════════════════════════════════
// 4. AssembleRHSVector — RHS for one column
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void AssembleRHSVectorEx(
    int c,
    const SoilTemperatureData &d,
    const double *fn,
    const double *fact,
    double fn_h2osfc,
    double c_h2osfc,
    int nlevbed_c,
    double rvector[SoilTempCon::N21])
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double hs_ts = d.hs_top_snow(c);
  const double hs_s  = d.hs_soil(c);
  const double hs_h  = d.hs_h2osfc(c);
  const double dhsdT_c = d.dhsdT(c);
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);
  const double dt = d.dtime;

  for (int j = 0; j < N21; ++j) rvector[j] = 0.0;

  // ── Snow RHS ────────────────────────────────────────────────────
  if (snl_val < 0) {
    const int j_start = NLEVSNO + snl_val;
    for (int j = j_start; j < NLEVSNO; ++j) {
      const double t_j = d.t_soisno(c, j);
      if (j == j_start) {
        // Top snow
        rvector[j] = t_j + fact[j] * (hs_ts - dhsdT_c * t_j + CNFAC * fn[j]);
      } else {
        // Interior snow
        rvector[j] = t_j + CNFAC * fact[j] * (fn[j] - fn[j - 1])
                   + fact[j] * d.sabg_lyr(c, j);
      }
    }
  }

  // ── SSW RHS ─────────────────────────────────────────────────────
  if (frac_h2o > 0.0 && c_h2osfc > 0.0) {
    const double fact_h2o = dt / c_h2osfc;
    const double flux_in = fn[FIRST_SOIL]; // fn at top soil face (lower)
    const double flux_out = fn_h2osfc;
    rvector[J_SSW] = d.t_h2osfc(c)
                   + fact_h2o * (hs_h - dhsdT_c * d.t_h2osfc(c)
                                 + CNFAC * (flux_in - flux_out));
  } else {
    // No SSW: passthrough (identity row, rhs = temperature of SSW slot)
    rvector[J_SSW] = d.t_soisno(c, J_SSW);
  }

  // ── Soil RHS ────────────────────────────────────────────────────
  for (int js = 0; js < NLEVGRND; ++js) {
    const int j = FIRST_SOIL + js;
    const int jlast = nlevbed_c;
    const int jf = js + 1;
    const double t_j = d.t_soisno(c, j);
    // fn at the upper face. With snow present the face above the first soil
    // layer belongs to the bottom snow layer, two slots up.
    const double fn_above = (jf == 1 && snl_val < 0) ? fn[NLEVSNO - 1]
                                                     : fn[j - 1];

    if (jf == 1 && snl_val == 0) {
      // Case A: top soil, no snow
      rvector[j] = t_j + fact[j] * (hs_ts - dhsdT_c * t_j + CNFAC * fn[j]);
    } else if (jf == 1 && snl_val < 0) {
      // Case B: snow-soil interface
      const double frac_bare = 1.0 - frac_sno - frac_h2o;
      double rt = t_j;
      // bare-soil contribution
      rt += fact[j] * frac_bare * (hs_s - dhsdT_c * t_j);
      // flux divergence
      rt += fact[j] * CNFAC * (fn[j] - frac_sno * fn_above)
          + frac_sno * fact[j] * d.sabg_lyr(c, j);
      // h2osfc contribution
      if (frac_h2o > 0.0) {
        rt += fact[j] * frac_h2o
            * (CNFAC * (fn[j] - fn_h2osfc) - dhsdT_c * t_j);
      }
      rvector[j] = rt;
    } else if (jf >= 2 && jf < jlast) {
      // Case C: interior soil
      rvector[j] = t_j + CNFAC * fact[j] * (fn[j] - fn_above);
    } else if (jf == jlast) {
      // Case D: bottom
      rvector[j] = t_j - CNFAC * fact[j] * fn_above + fact[j] * fn[j];
    }
  }
}

/// Convenience wrapper for the NON-URBAN column.
///
/// The bound is NLEVGRND, not nlevbed. ELM sets jbot = nlevgrnd for every
/// non-urban column (SoilTemperatureMod.F90:335) and uses nlevbed only to
/// swap in bedrock THERMAL PROPERTIES below it (thk_bedrock at :1012, and
/// cv = csol*dz at :1138). Bounding the solve by nlevbed instead moves the
/// zero-flux bottom boundary from ~42 m up to ~2.5 m and freezes the five
/// bedrock layers at their initial values -- which is what this did, and
/// which the validation sweep caught as layers 11-15 disagreeing by exactly
/// the amount ELM moved them.
KOKKOS_INLINE_FUNCTION
void AssembleRHSVector(
    int c,
    const SoilTemperatureData &d,
    const double *fn,
    const double *fact,
    double fn_h2osfc,
    double c_h2osfc,
    double rvector[SoilTempCon::N21])
{
  AssembleRHSVectorEx(c, d, fn, fact, fn_h2osfc, c_h2osfc, NLEVGRND, rvector);
}

// ═══════════════════════════════════════════════════════════════════════
// 5. SolvePentadiagonal — direct dense solve for one column
// ═══════════════════════════════════════════════════════════════════════

/// Build dense matrix from 5-band storage and solve via Gaussian elimination.
/// Active rows are jtop..jbot (inclusive). Stack-allocated, GPU-safe.
KOKKOS_INLINE_FUNCTION
void SolvePentadiagonal(
    int jtop, int jbot,
    const double bmatrix[5][SoilTempCon::N21],
    const double *rhs,
    double *x)          // [N21] solution
{
  using namespace SoilTempCon;
  const int n = jbot - jtop + 1;
  if (n <= 0) return;

  // Build dense n×n matrix on stack
  double A[MAXN][MAXN];
  double b[MAXN];
  for (int i = 0; i < n; ++i) {
    for (int jj = 0; jj < n; ++jj) A[i][jj] = 0.0;
    const int j_abs = jtop + i;
    A[i][i] = bmatrix[2][j_abs]; // diagonal
    if (i > 0)     A[i][i - 1] = bmatrix[1][j_abs]; // sub1
    if (i < n - 1) A[i][i + 1] = bmatrix[3][j_abs]; // super1
    if (i > 1)     A[i][i - 2] = bmatrix[0][j_abs]; // sub2
    if (i < n - 2) A[i][i + 2] = bmatrix[4][j_abs]; // super2
    b[i] = rhs[j_abs];
  }

  // Gaussian elimination with partial pivoting
  for (int k = 0; k < n; ++k) {
    // Find pivot
    int pivot = k;
    double max_val = Kokkos::fabs(A[k][k]);
    for (int i = k + 1; i < n; ++i) {
      if (Kokkos::fabs(A[i][k]) > max_val) {
        max_val = Kokkos::fabs(A[i][k]);
        pivot = i;
      }
    }
    // Swap rows
    if (pivot != k) {
      for (int jj = 0; jj < n; ++jj) {
        double tmp = A[k][jj]; A[k][jj] = A[pivot][jj]; A[pivot][jj] = tmp;
      }
      double tmp = b[k]; b[k] = b[pivot]; b[pivot] = tmp;
    }
    // Eliminate below
    const double akk = A[k][k];
    if (Kokkos::fabs(akk) < 1.0e-30) continue;
    for (int i = k + 1; i < n; ++i) {
      const double factor = A[i][k] / akk;
      for (int jj = k; jj < n; ++jj) {
        A[i][jj] -= factor * A[k][jj];
      }
      b[i] -= factor * b[k];
    }
  }

  // Back substitution
  for (int i = n - 1; i >= 0; --i) {
    double sum = b[i];
    for (int jj = i + 1; jj < n; ++jj) {
      sum -= A[i][jj] * x[jtop + jj];
    }
    if (Kokkos::fabs(A[i][i]) > 1.0e-30) {
      x[jtop + i] = sum / A[i][i];
    } else {
      x[jtop + i] = 0.0;
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 6. PhaseChangeBeta — freeze/thaw corrections for one column
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void PhaseChangeBetaEx(
    int c,
    const SoilTemperatureData &d,
    const double *fact,
    double *t,           // [N21] temperature (modified in-place)
    double *liq,         // [N21] liquid (modified)
    double *ice,         // [N21] ice (modified)
    double &xmf_out,     // accumulated phase-change heat [W/m²]
    int nlevsoil_eff)    // number of soil layers to process
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double dt    = d.dtime;
  const double dhsdT_c = d.dhsdT(c);
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);
  const double h2osno_c = d.h2osno(c);
  const int is_soil_c = d.col_is_soil(c);
  const int is_crop_c = d.col_is_crop(c);
  const int col_type  = d.col_itype(c);

  xmf_out = 0.0;

  // ELM zeroes imelt for every layer before the identification block.
  // Published in ELM's NLEVTOT ordering, which differs from the _p1 layout
  // used here: _p1 slot NLEVSNO is the standing-water node and has no NLEVTOT
  // counterpart, so soil slots shift down by one.
  for (int jj = 0; jj < NLEVTOT; ++jj) d.imelt(c, jj) = 0;

  // ── First active layer ──────────────────────────────────────────
  const int snl_abs = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;

  // Supercool storage applies to soil/crop/road_perv only
  const bool can_supercool = (is_soil_c != 0) || (is_crop_c != 0)
                           || (col_type == ICOL_ROAD_PERV);

  // ── Process each layer ──────────────────────────────────────────
  auto process_layer = [&](int j_abs, bool is_snow) {
    const double wice0 = ice[j_abs];
    const double wliq0 = liq[j_abs];
    const double wmass0 = wice0 + wliq0;
    const double t_old = t[j_abs];

    // Determine phase-change direction
    int imelt_j = 0;
    // Supercooled-water limit for this layer, set in the soil branch below and
    // reused by the ice update. Carried rather than recomputed; see there.
    double supercool_j = 0.0;
    if (is_snow) {
      if (wice0 > 0.0 && t_old > TFRZ) imelt_j = 1; // melt
      else if (wliq0 > 0.0 && t_old < TFRZ) imelt_j = 2; // freeze
    } else {
      // Soil layer
      const int js = j_abs - FIRST_SOIL;
      // Supercooled water limit, from Zhao (1997) and Koren (1999).
      //
      // COMPUTED ONCE, FROM THE UNCLAMPED TEMPERATURE, and reused by the ice
      // update below. ELM does the same (SoilTemperatureMod:1553-1559): it
      // evaluates supercool in the identification block and then reads the
      // stored value. Recomputing it later is not equivalent, because by then
      // t has been clamped to TFRZ -- and with t == TFRZ, smp goes to zero
      // while the exponent -1/bsw is negative, so (smp/sucsat)^(-1/bsw)
      // diverges and supercool becomes enormous. Every layer then satisfies
      // wmass0 < supercool, all the ice melts, and xmf comes out at +2141 W/m2
      // where ELM has -7.6.
      supercool_j = 0.0;
      if (can_supercool && t_old < TFRZ) {
        const double smp = HFUS * (TFRZ - t_old) / (GRAV * t_old) * 1000.0;
        supercool_j = d.watsat(c, js) * Kokkos::pow(smp / d.sucsat(c, js), -1.0 / d.bsw(c, js))
                    * d.dz(c, j_abs) * 1000.0;
      }
      const double supercool = supercool_j;
      if (wice0 > 0.0 && t_old > TFRZ) {
        imelt_j = 1;
      } else if (wliq0 > supercool && t_old < TFRZ) {
        imelt_j = 2;
      }
      // Special: thin snow on top soil
      if (j_abs == FIRST_SOIL && snl_val == 0 && h2osno_c > 0.0 && t_old > TFRZ) {
        imelt_j = 1;
      }
    }

    // NOT published to d.imelt. Doing so enables SnowCompaction's melt branch
    // and regresses 1x1_glc: t_grnd 0.97 -> 1.29 K, t_soisno 0.25 -> 1.52 K.
    //
    // Measured against ELM at ts 1220-1223: ELM's imelt on the ACTIVE snow
    // layers is 0 there, and so is ELMxx's -- they agree. What differs is the
    // pack itself: ELM holds snl = -3 while ELMxx holds 0/-1, so swe_old is
    // legitimately zero for layers ELMxx does not have. The melt branch is
    // therefore being enabled on top of a snowpack whose LAYER STRUCTURE
    // already disagrees (G11), and that is what has to be fixed first.

    if (imelt_j == 0) return;

    // Clamp temperature to TFRZ and compute tinc
    t[j_abs] = TFRZ;
    const double tinc = TFRZ - t_old;

    // ── Compute energy residual (hm) ──────────────────────────────
    const bool is_top_active = (j_abs == snl_abs);
    const bool is_first_soil = (j_abs == FIRST_SOIL);
    double hm;

    if (is_top_active) {
      if (is_snow) {
        hm = frac_sno * (dhsdT_c * tinc - tinc / fact[j_abs]);
      } else {
        hm = dhsdT_c * tinc - tinc / fact[j_abs];
        if (is_first_soil && frac_h2o != 0.0) {
          hm -= frac_h2o * dhsdT_c * tinc;
        }
      }
    } else if (is_first_soil) {
      hm = (1.0 - frac_sno - frac_h2o) * dhsdT_c * tinc - tinc / fact[j_abs];
    } else {
      if (is_snow) {
        hm = -frac_sno * (tinc / fact[j_abs]);
      } else {
        hm = -tinc / fact[j_abs];
      }
    }

    // Safety: melt but hm<0 → zero; freeze but hm>0 → zero
    if (imelt_j == 1 && hm < 0.0) { hm = 0.0; imelt_j = 0; }
    if (imelt_j == 2 && hm > 0.0) { hm = 0.0; imelt_j = 0; }
    if (imelt_j == 0) { t[j_abs] = t_old; return; }

    double xm = hm * dt / HFUS;

    // ── Thin snow special handling ────────────────────────────────
    // ELM (SoilTemperatureMod.F90 ~1650): when there is no discrete snow
    // layer (snl==0) but an unlayered snow slab sits on soil layer 1
    // (h2osno>0), melt energy computed for that layer melts the SLAB
    // first, not the soil ice -- h2osno and snow_depth are written back
    // directly here, proportionally. This block used to compute the
    // diversion (correctly protecting soil ice from over-melting) but
    // never wrote the result back to h2osno/snow_depth -- found by code
    // inspection: SoilTemperatureData declared both views but nothing
    // here ever assigned to them. See STATUS.md, G11, for the
    // trajectory-level signature this was found investigating (a
    // persistent, growing h2osno bias in the unlayered regime) and the
    // measured effect of this fix.
    if (!is_snow && is_first_soil && snl_val == 0 && h2osno_c > 0.0 && xm > 0.0) {
      const double temp1 = h2osno_c;
      const double h2osno_new = Kokkos::fmax(0.0, temp1 - xm);
      const double heatr_thin = hm - HFUS * (temp1 - h2osno_new) / dt;
      d.h2osno(c) = h2osno_new;
      d.snow_depth(c) *= h2osno_new / temp1;
      if (heatr_thin > 0.0) {
        xm = heatr_thin * dt / HFUS;
        hm = heatr_thin;
      } else {
        xm = 0.0; hm = 0.0;
      }
    }

    // ── Update ice and liquid ─────────────────────────────────────
    double heatr = 0.0;
    if (xm > 0.0) {
      // Melting
      ice[j_abs] = Kokkos::fmax(0.0, wice0 - xm);
      heatr = hm - HFUS * (wice0 - ice[j_abs]) / dt;
    } else if (xm < 0.0) {
      // Freezing
      if (is_snow) {
        ice[j_abs] = Kokkos::fmin(wmass0, wice0 - xm);
      } else {
        // The value from the identification block above, NOT a fresh one:
        // t has been clamped to TFRZ by now. See the note there.
        const double supercool = supercool_j;
        if (wmass0 < supercool) {
          ice[j_abs] = 0.0;
        } else {
          ice[j_abs] = Kokkos::fmin(wmass0 - supercool, wice0 - xm);
        }
      }
      heatr = hm - HFUS * (wice0 - ice[j_abs]) / dt;
    }
    liq[j_abs] = Kokkos::fmax(0.0, wmass0 - ice[j_abs]);

    // ── Temperature correction with leftover heat ─────────────────
    if (Kokkos::fabs(heatr) > 0.0) {
      if (is_top_active) {
        if (is_snow) {
          if (frac_sno > 0.0) {
            const double denom = 1.0 - fact[j_abs] * dhsdT_c;
            if (Kokkos::fabs(denom) > 1.0e-30) {
              t[j_abs] += (fact[j_abs] / frac_sno) * heatr / denom;
            }
          }
        } else {
          // Top soil
          const double denom = 1.0 - (1.0 - frac_h2o) * fact[j_abs] * dhsdT_c;
          if (Kokkos::fabs(denom) > 1.0e-30) {
            t[j_abs] += fact[j_abs] * heatr / denom;
          }
        }
      } else if (is_first_soil) {
        const double denom = 1.0 - (1.0 - frac_sno - frac_h2o) * fact[j_abs] * dhsdT_c;
        if (Kokkos::fabs(denom) > 1.0e-30) {
          t[j_abs] += fact[j_abs] * heatr / denom;
        }
      } else {
        if (is_snow) {
          if (frac_sno > 0.0) {
            t[j_abs] += (fact[j_abs] / frac_sno) * heatr;
          }
        } else {
          t[j_abs] += fact[j_abs] * heatr;
        }
      }

      // Snow: clamp to TFRZ if both phases coexist
      if (is_snow && liq[j_abs] * ice[j_abs] > 0.0) {
        t[j_abs] = TFRZ;
      }
    }

    // Accumulate xmf
    xmf_out += HFUS * (wice0 - ice[j_abs]) / dt;
  };

  // Process snow layers
  if (snl_val < 0) {
    const int j_start = NLEVSNO + snl_val;
    for (int j = j_start; j < NLEVSNO; ++j) {
      process_layer(j, /*is_snow=*/true);
    }
  }

  // Process soil layers
  for (int js = 0; js < nlevsoil_eff; ++js) {
    process_layer(FIRST_SOIL + js, /*is_snow=*/false);
  }
}

/// Convenience wrapper: processes all NLEVGRND soil layers.
KOKKOS_INLINE_FUNCTION
void PhaseChangeBeta(
    int c,
    const SoilTemperatureData &d,
    const double *fact,
    double *t,
    double *liq,
    double *ice,
    double &xmf_out)
{
  PhaseChangeBetaEx(c, d, fact, t, liq, ice, xmf_out, NLEVGRND);
}

// ═══════════════════════════════════════════════════════════════════════
// 7. SoilTemperatureNonUrban — main orchestrator for one column
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void SoilTemperatureNonUrban(int c, const SoilTemperatureData &d)
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const int nlevbed_c = d.nlevbed(c);

  // ── Step 1: Thermal properties ──────────────────────────────────
  double tk[N21], cv[N21];
  double tk_h2osfc;
  SoilThermalProperties(c, d, tk, cv, tk_h2osfc);

  // ── Step 2: Heat diffusion ──────────────────────────────────────
  double fn[N21], fact[N21];
  HeatDiffusionFluxAndFactor(c, d, tk, cv, fn, fact);

  // Store diagnostics
  for (int j = 0; j < N21; ++j) {
    d.fact_out(c, j) = fact[j];
    d.fn_out(c, j)   = fn[j];
  }

  // ── Step 3: h2osfc flux and heat capacity ───────────────────────
  double fn_h2osfc = 0.0;
  double c_h2osfc  = 0.0;
  if (d.frac_h2osfc(c) > 0.0) {
    // fn_h2osfc = tk_h2osfc * (t_h2osfc - t_soil_top) (explicit part)
    fn_h2osfc = tk_h2osfc
              * (d.t_h2osfc(c) - d.t_soisno(c, FIRST_SOIL));
    c_h2osfc = 4.188e6 * d.dz_h2osfc(c);
  }

  // ── Step 4: Matrix assembly ─────────────────────────────────────
  double bmatrix[5][N21];
  AssemblePentadiagonalMatrix(c, d, tk, fact, tk_h2osfc, bmatrix);

  // ── Step 5: RHS assembly ────────────────────────────────────────
  double rvector[N21];
  AssembleRHSVector(c, d, fn, fact, fn_h2osfc, c_h2osfc, rvector);

  // ── Step 6: Solve ───────────────────────────────────────────────
  // jtop/jbot in 21-layer indexing
  const int jtop = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
  // ELM's jbot is nlevgrnd for a non-urban column, not nlevbed; see the
  // wrapper note above. nlevbed still selects bedrock thermal properties.
  const int jbot = FIRST_SOIL + NLEVGRND - 1;

  double t_new[N21];
  for (int j = 0; j < N21; ++j) t_new[j] = d.t_soisno(c, j);
  SolvePentadiagonal(jtop, jbot, bmatrix, rvector, t_new);

  // SSW temperature
  double t_h2osfc_new;
  if (d.frac_h2osfc(c) > 0.0) {
    t_h2osfc_new = t_new[J_SSW];
  } else {
    t_h2osfc_new = t_new[FIRST_SOIL];
  }

  // ── Step 7: Phase change ────────────────────────────────────────
  double liq_new[N21], ice_new[N21];
  for (int j = 0; j < N21; ++j) {
    liq_new[j] = d.h2osoi_liq(c, j);
    ice_new[j] = d.h2osoi_ice(c, j);
  }

  double xmf_val;
  PhaseChangeBeta(c, d, fact, t_new, liq_new, ice_new, xmf_val);

  // Ice GAINED by each snow layer during phase change, which is ELM's
  // qflx_snofrz_lyr = max(0, h2osoi_ice - wice0)/dtime. ice_new started as a
  // copy of d.h2osoi_ice, so the pre-change value is still readable there.
  // The _p1 snow half is already in ELM order, so slot j maps straight across.
  for (int j = 0; j < NLEVSNO; ++j) {
    d.qflx_snofrz_lyr(c, j) =
        Kokkos::fmax(0.0, ice_new[j] - d.h2osoi_ice(c, j)) / d.dtime;
  }

  // ── Step 8: Ground temperature ──────────────────────────────────
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);
  double t_grnd;
  if (snl_val < 0) {
    const int j_snow_top = NLEVSNO + snl_val;
    t_grnd = frac_sno * t_new[j_snow_top]
           + (1.0 - frac_sno - frac_h2o) * t_new[FIRST_SOIL]
           + frac_h2o * t_h2osfc_new;
  } else {
    t_grnd = (1.0 - frac_h2o) * t_new[FIRST_SOIL]
           + frac_h2o * t_h2osfc_new;
  }

  // ── Write outputs ───────────────────────────────────────────────
  for (int j = 0; j < N21; ++j) {
    d.t_soisno_out(c, j) = t_new[j];
    d.h2osoi_liq_out(c, j) = liq_new[j];
    d.h2osoi_ice_out(c, j) = ice_new[j];
  }
  d.t_h2osfc_out(c) = t_h2osfc_new;
  d.xmf(c) = xmf_val;
  d.t_grnd_out(c) = t_grnd;
}

// ═══════════════════════════════════════════════════════════════════════
// 8. SoilThermalPropertiesUrban — tk, cv for urban columns
// ═══════════════════════════════════════════════════════════════════════
//
// Uses prescribed thk_urban/cv_urban for the first NLEVURB soil layers.
// For road columns (NLEVURB..NLEVGRND-1), computes standard Johansen/cv.
// For nonroad columns, layers > NLEVURB have thk=0, cv=0 (system truncated).
// At the nonroad bottom layer, interface tk = thk (building boundary).

KOKKOS_INLINE_FUNCTION
void SoilThermalPropertiesUrban(
    int c,
    const SoilTemperatureData &d,
    double *tk,          // [N21] output: interface conductivity
    double *cv,          // [N21] output: heat capacity
    double &tk_h2osfc)   // output: standing-water conductivity
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const int col_type = d.col_itype(c);
  const bool is_nonroad = (col_type == ICOL_ROOF ||
                           col_type == ICOL_SUNWALL ||
                           col_type == ICOL_SHADEWALL);

  double thk[N21];
  for (int i = 0; i < N21; ++i) { thk[i] = 0.0; tk[i] = 0.0; cv[i] = 0.0; }
  tk_h2osfc = 0.0;

  // ── First NLEVURB soil layers: prescribed ───────────────────────
  for (int js = 0; js < NLEVURB; ++js) {
    const int j = FIRST_SOIL + js;
    thk[j] = d.thk_urban(c, js);
    cv[j]  = d.cv_urban(c, js);
  }

  // ── Remaining soil layers (road columns only): standard Johansen ──
  if (!is_nonroad) {
    for (int js = NLEVURB; js < NLEVGRND; ++js) {
      const int j = FIRST_SOIL + js;
      const double liq_j = d.h2osoi_liq(c, j);
      const double ice_j = d.h2osoi_ice(c, j);
      const double dz_j  = d.dz(c, j);
      const double t_j   = d.t_soisno(c, j);
      const double ws    = d.watsat(c, js);

      if (js + 1 > d.nlevbed(c)) {
        thk[j] = THK_BEDROCK;
      } else {
        const double satw_raw = (liq_j / DENH2O + ice_j / DENICE)
                              / Kokkos::fmax(dz_j * ws, 1.0e-30);
        const double satw = Kokkos::fmin(1.0, satw_raw);
        // Keep the road-column Johansen threshold consistent with ELM.
        if (satw > 1.0e-7) {
          double dke;
          if (t_j >= TFRZ) {
            dke = Kokkos::fmax(0.0, Kokkos::log10(Kokkos::fmax(satw, 1.0e-30)) + 1.0);
          } else {
            dke = satw;
          }
          const double vol_liq = liq_j / (DENH2O * dz_j);
          const double vol_ice = ice_j / (DENICE * dz_j);
          const double vol_w   = vol_liq + vol_ice;
          const double fl = (vol_w > 1.0e-30) ? (vol_liq / vol_w) : 0.0;
          const double dksat = d.tkmg(c, js)
                             * Kokkos::pow(TKWAT, fl * ws)
                             * Kokkos::pow(TKICE, (1.0 - fl) * ws);
          thk[j] = dke * dksat + (1.0 - dke) * d.tkdry(c, js);
        } else {
          thk[j] = d.tkdry(c, js);
        }
      }

      // Heat capacity (de Vries 1963)
      cv[j] = d.csol(c, js) * (1.0 - ws) * dz_j
            + ice_j * CPICE + liq_j * CPLIQ;
    }
  }

  // ── Snow layers: Jordan (1991) ──────────────────────────────────
  if (snl_val < 0) {
    const int j_start = NLEVSNO + snl_val;
    const double frac = Kokkos::fmax(d.frac_sno_eff(c), 1.0e-10);
    for (int j = j_start; j < NLEVSNO; ++j) {
      const double safe_dz = Kokkos::fmax(d.dz(c, j), 1.0e-10);
      const double bw = (d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j))
                       / (frac * safe_dz);
      thk[j] = TKAIR + (7.75e-5 * bw + 1.105e-6 * bw * bw) * (TKICE - TKAIR);
      cv[j] = (CPLIQ * d.h2osoi_liq(c, j) + CPICE * d.h2osoi_ice(c, j)) / frac;
      cv[j] = Kokkos::fmax(cv[j], THIN_SFCLAYER);
    }
  }

  // ── Interface thermal conductivity ──────────────────────────────
  {
    const int j_start = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
    const int j_end = is_nonroad
                    ? (FIRST_SOIL + NLEVURB - 1)
                    : (FIRST_SOIL + NLEVGRND - 1);

    for (int j = j_start; j <= j_end; ++j) {
      if (j < j_end) {
        const int jn = j + 1;
        const double dz_span = d.z(c, jn) - d.z(c, j);
        if (dz_span > 1.0e-10) {
          const double dz_lower = d.zi(c, j + 1) - d.z(c, j);
          const double dz_upper = d.z(c, jn) - d.zi(c, j + 1);
          const double denom = thk[j] * dz_upper + thk[jn] * dz_lower;
          if (denom > 1.0e-30) {
            tk[j] = thk[j] * thk[jn] * dz_span / denom;
          } else {
            tk[j] = 0.5 * (thk[j] + thk[jn]);
          }
        } else {
          tk[j] = 0.5 * (thk[j] + thk[jn]);
        }
      } else {
        // Bottom layer
        if (is_nonroad) {
          // Building boundary: tk = thk (prescribed)
          tk[j] = thk[j];
        } else {
          // Insulated boundary
          tk[j] = 0.0;
        }
      }
    }
  }

  // ── Standing surface water conductivity ─────────────────────────
  // (Urban has frac_h2osfc=0, computed for robustness)
  {
    const double zh2osfc = 1.0e-3 * (0.5 * d.h2osfc(c));
    const double z_top = d.z(c, FIRST_SOIL);
    const double thk_top = thk[FIRST_SOIL];
    const double denom = TKWAT * z_top + thk_top * zh2osfc;
    if (denom > 1.0e-30) {
      tk_h2osfc = TKWAT * thk_top * (z_top + zh2osfc) / denom;
    } else {
      tk_h2osfc = TKWAT;
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 9. HeatDiffusionFluxAndFactorUrbanNonroad — no CAPR, building BC
// ═══════════════════════════════════════════════════════════════════════
//
// For nonroad urban columns (roof, sunwall, shadewall):
//   - No CAPR adjustment on the top-layer fact
//   - Bottom flux at NLEVURB uses building temperature BC

KOKKOS_INLINE_FUNCTION
void HeatDiffusionFluxAndFactorUrbanNonroad(
    int c,
    const SoilTemperatureData &d,
    const double *tk,
    const double *cv,
    double *fn,
    double *fact)
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double dt = d.dtime;

  const int j_top = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
  const int j_bot = FIRST_SOIL + NLEVURB - 1; // bottom urban layer

  for (int j = 0; j < N21; ++j) { fn[j] = 0.0; fact[j] = 0.0; }

  // fact = dtime/cv for all active layers (NO CAPR correction)
  for (int j = j_top; j <= j_bot; ++j) {
    fact[j] = dt / Kokkos::fmax(cv[j], 1.0e-30);
  }

  // fn: standard temperature-gradient flux for non-bottom layers
  for (int j = j_top; j < j_bot; ++j) {
    const double dz_iface = d.z(c, j + 1) - d.z(c, j);
    if (dz_iface > 1.0e-10) {
      fn[j] = tk[j] * (d.t_soisno(c, j + 1) - d.t_soisno(c, j)) / dz_iface;
    }
  }

  // Bottom: building-temperature BC
  // fn = tk * (T_building - CNFAC * T_bottom) / dzp
  {
    const double dzp = d.zi(c, j_bot + 1) - d.z(c, j_bot);
    if (dzp > 1.0e-10) {
      fn[j_bot] = tk[j_bot]
                * (d.t_building(c) - CNFAC * d.t_soisno(c, j_bot))
                / dzp;
    } else {
      fn[j_bot] = tk[j_bot]
                * (d.t_building(c) - CNFAC * d.t_soisno(c, j_bot));
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 10. SoilTemperatureUrban — main orchestrator for one urban column
// ═══════════════════════════════════════════════════════════════════════
//
// Handles all 5 urban column types:
//   - Nonroad (roof/sunwall/shadewall): NLEVURB layers, building BC,
//     no CAPR, prescribed thk/cv, building-heat output.
//   - Road (imperv/perv): full nlevgrnd, same as natural except
//     hs/dhsdT are pre-computed with urban ground-heat-flux overrides.

KOKKOS_INLINE_FUNCTION
void SoilTemperatureUrban(int c, const SoilTemperatureData &d)
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const int col_type = d.col_itype(c);
  const bool is_nonroad = (col_type == ICOL_ROOF ||
                           col_type == ICOL_SUNWALL ||
                           col_type == ICOL_SHADEWALL);

  // Effective nlevbed: NLEVURB for nonroad, d.nlevbed(c) for road
  const int nlevbed_eff = is_nonroad ? NLEVURB : d.nlevbed(c);

  // ── Step 1: Thermal properties (with urban overrides) ───────────
  double tk[N21], cv[N21];
  double tk_h2osfc;
  SoilThermalPropertiesUrban(c, d, tk, cv, tk_h2osfc);

  // ── Step 2: Heat diffusion ──────────────────────────────────────
  double fn[N21], fact[N21];
  if (is_nonroad) {
    HeatDiffusionFluxAndFactorUrbanNonroad(c, d, tk, cv, fn, fact);
  } else {
    // Road columns: standard heat diffusion (WITH CAPR)
    HeatDiffusionFluxAndFactor(c, d, tk, cv, fn, fact);
  }

  // Store diagnostics
  for (int j = 0; j < N21; ++j) {
    d.fact_out(c, j) = fact[j];
    d.fn_out(c, j)   = fn[j];
  }

  // ── Step 3: h2osfc flux (urban has frac_h2osfc=0, but handle) ──
  double fn_h2osfc = 0.0;
  double c_h2osfc  = 0.0;
  if (d.frac_h2osfc(c) > 0.0) {
    fn_h2osfc = tk_h2osfc
              * (d.t_h2osfc(c) - d.t_soisno(c, FIRST_SOIL));
    c_h2osfc = 4.188e6 * d.dz_h2osfc(c);
  }

  // ── Step 4: Matrix assembly ─────────────────────────────────────
  double bmatrix[5][N21];
  AssemblePentadiagonalMatrixEx(c, d, tk, fact, tk_h2osfc, nlevbed_eff, bmatrix);

  // Building BC correction for nonroad: implicit coupling to T_building
  //   bmatrix[diag, jbot] += (1-CNFAC) * fact * tk / dzp
  if (is_nonroad) {
    const int jbot = FIRST_SOIL + NLEVURB - 1;
    const double dzp = d.zi(c, jbot + 1) - d.z(c, jbot);
    if (dzp > 1.0e-10) {
      bmatrix[2][jbot] += (1.0 - CNFAC) * fact[jbot] * tk[jbot] / dzp;
    }
  }

  // ── Step 5: RHS assembly ────────────────────────────────────────
  double rvector[N21];
  AssembleRHSVectorEx(c, d, fn, fact, fn_h2osfc, c_h2osfc, nlevbed_eff, rvector);

  // ── Step 6: Solve ───────────────────────────────────────────────
  const int jtop = (snl_val < 0) ? (NLEVSNO + snl_val) : FIRST_SOIL;
  const int jbot = FIRST_SOIL + nlevbed_eff - 1;

  double t_new[N21];
  for (int j = 0; j < N21; ++j) t_new[j] = d.t_soisno(c, j);
  SolvePentadiagonal(jtop, jbot, bmatrix, rvector, t_new);

  // SSW temperature
  double t_h2osfc_new;
  if (d.frac_h2osfc(c) > 0.0) {
    t_h2osfc_new = t_new[J_SSW];
  } else {
    t_h2osfc_new = t_new[FIRST_SOIL];
  }

  // ── Step 7: Phase change (urban-aware layer limits) ─────────────
  double liq_new[N21], ice_new[N21];
  for (int j = 0; j < N21; ++j) {
    liq_new[j] = d.h2osoi_liq(c, j);
    ice_new[j] = d.h2osoi_ice(c, j);
  }

  // Nonroad: only NLEVURB soil layers; Road: all NLEVGRND
  const int nlevsoil_pc = is_nonroad ? NLEVURB : NLEVGRND;
  double xmf_val;
  PhaseChangeBetaEx(c, d, fact, t_new, liq_new, ice_new, xmf_val, nlevsoil_pc);

  // ── Step 8: Post-solve ──────────────────────────────────────────
  // eflx_building_heat for nonroad
  if (is_nonroad) {
    const int jbot_urb = FIRST_SOIL + NLEVURB - 1;
    const double dzp = d.zi(c, jbot_urb + 1) - d.z(c, jbot_urb);
    if (dzp > 1.0e-10) {
      const double fn_pre = fn[jbot_urb]; // pre-solve flux
      const double fn_post = tk[jbot_urb]
                           * (d.t_building(c) - t_new[jbot_urb]) / dzp;
      d.eflx_building_heat(c) = CNFAC * fn_pre + (1.0 - CNFAC) * fn_post;
    } else {
      d.eflx_building_heat(c) = 0.0;
    }
  } else {
    d.eflx_building_heat(c) = 0.0;
  }

  // Ground temperature
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);
  double t_grnd;
  if (snl_val < 0) {
    const int j_snow_top = NLEVSNO + snl_val;
    t_grnd = frac_sno * t_new[j_snow_top]
           + (1.0 - frac_sno - frac_h2o) * t_new[FIRST_SOIL]
           + frac_h2o * t_h2osfc_new;
  } else {
    t_grnd = (1.0 - frac_h2o) * t_new[FIRST_SOIL]
           + frac_h2o * t_h2osfc_new;
  }

  // ── Write outputs ───────────────────────────────────────────────
  for (int j = 0; j < N21; ++j) {
    d.t_soisno_out(c, j) = t_new[j];
    d.h2osoi_liq_out(c, j) = liq_new[j];
    d.h2osoi_ice_out(c, j) = ice_new[j];
  }
  d.t_h2osfc_out(c) = t_h2osfc_new;
  d.xmf(c) = xmf_val;
  d.t_grnd_out(c) = t_grnd;
}

} // namespace ELMXX

#endif // ELMXX_SOIL_TEMPERATURE_IMPL_H
