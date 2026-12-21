#ifndef KELM_SOIL_TEMPERATURE_IMPL_H
#define KELM_SOIL_TEMPERATURE_IMPL_H

/// @file SoilTemperatureImpl.h
/// Kokkos kernels for the SoilTemperature solve (non-urban natural columns).
///
/// Translated from ELMpy:
///   soil_thermal_properties.py  → SoilThermProp()
///   heat_diffusion.py           → ComputeHeatDiffFluxAndFactor()
///   soil_temperature_matrix.py  → AssemblePentadiagonalMatrix()
///   soil_temperature_rhs.py     → AssembleRHSVector()
///   band_diagonal.py            → SolvePentadiagonal()
///   phase_change.py             → PhaseChangeBeta()
///   soil_temperature.py         → SoilTemperatureNonUrban() (orchestrator)
///
/// 21-layer absolute indexing:
///   snow[0..4] | SSW[5] | soil[6..20]
///   j_abs = nlevsno + snl + 1  (first active snow, or nlevsno+1 for no-snow)

#include "main/Constants.h"
#include "biogeophys/SoilTemperatureData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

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
// 1. SoilThermProp — tk, cv, tk_h2osfc for one column
// ═══════════════════════════════════════════════════════════════════════

/// Compute within-layer conductivity (thk), interface conductivity (tk),
/// heat capacity (cv), and standing-water conductivity (tk_h2osfc).
// ELM: SoilTemperatureMod :: SoilThermProp
KOKKOS_INLINE_FUNCTION
void SoilThermProp(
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

  // ELM's istice branch: a glacier column's layers are ice and water, with no
  // soil solids and no bedrock (its soil properties are spval).
  const bool glacier = d.lun_itype(c) == ISTICE;

  // ── Soil layers: j_abs = FIRST_SOIL..FIRST_SOIL+NLEVGRND-1 ─────
  for (int js = 0; js < NLEVGRND; ++js) {
    const int j = FIRST_SOIL + js;
    const double liq_j = d.h2osoi_liq(c, j);
    const double ice_j = d.h2osoi_ice(c, j);
    const double dz_j  = d.dz(c, j);
    const double t_j   = d.t_soisno(c, j);

    if (glacier) {
      // ELM: SoilTemperatureMod :: SoilThermProp (istice: thk, cv)
      thk[j] = (t_j < TFRZ) ? TKICE : TKWAT;
      cv[j]  = ice_j * CPICE + liq_j * CPLIQ;
      continue;
    }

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
          + (ice_j * CPICE + liq_j * CPLIQ);  // ELM's grouping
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
// 2. ComputeHeatDiffFluxAndFactor — fn and fact for one column
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilTemperatureMod :: ComputeHeatDiffFluxAndFactor
KOKKOS_INLINE_FUNCTION
void ComputeHeatDiffFluxAndFactor(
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
// 2b. H2osfcThermalScalars — dz_h2osfc and c_h2osfc for one column
// ═══════════════════════════════════════════════════════════════════════
//
// ELM computes both every step from the CURRENT h2osfc and frac_h2osfc,
// inside SoilTemperature (SoilTemperatureMod.F90:418-427). Neither is model
// state; dz_h2osfc is a pure local there and c_h2osfc is kept only so
// PhaseChangeH2osfc can read it later in the same call.
//
// kELM used to READ naturalCol.dz_h2osfc instead. That view is seeded to 0.0
// by kelm_soil_kernel_init and written by nothing else on the coupled path
// -- the dead-view trap again -- so c_h2osfc = 4.188e6 * 0 = 0 for the whole
// run. Every standing-water term then either divided by zero or was skipped
// by a `c_h2osfc > 0` guard, leaving the SSW node of the pentadiagonal solve
// unsolved and its temperature free-running. That is inert on 1x1_brazil,
// where frac_h2osfc is 0 in every column and every step, and it is what broke
// 1x1_glc the moment the new Drainage started routing excess layer-1 liquid
// into h2osfc (G20).
//
// The 1e-6 floor is ELM's own `thin_sfclayer` (SoilTemperatureMod.F90:126) --
// NOT SoilTempCon::THIN_SFCLAYER, which is 1e-10 and is the minimum snow heat
// capacity, a different quantity that happens to share the name.
// ELM: SoilTemperatureMod :: SoilTemperature (h2osfc thermal block)
KOKKOS_INLINE_FUNCTION
void H2osfcThermalScalars(int c, const SoilTemperatureData &d,
                          double &dz_h2osfc, double &c_h2osfc)
{
  constexpr double thin_sfclayer = 1.0e-6;
  const double h2osfc_c = d.h2osfc(c);
  const double frac_c   = d.frac_h2osfc(c);
  if (h2osfc_c > thin_sfclayer && frac_c > thin_sfclayer) {
    c_h2osfc  = Kokkos::fmax(thin_sfclayer, CPLIQ * h2osfc_c / frac_c);
    dz_h2osfc = Kokkos::fmax(thin_sfclayer, 1.0e-3 * h2osfc_c / frac_c);
  } else {
    c_h2osfc  = thin_sfclayer;
    dz_h2osfc = thin_sfclayer;
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 3. AssemblePentadiagonalMatrix — 5-band matrix for one column
// ═══════════════════════════════════════════════════════════════════════

/// band[0]=sub2, band[1]=sub1, band[2]=diag, band[3]=super1, band[4]=super2
// ELM: SoilTemperatureMod :: SetMatrix
KOKKOS_INLINE_FUNCTION
void AssemblePentadiagonalMatrixEx(
    int c,
    const SoilTemperatureData &d,
    const double *tk,
    const double *fact,
    double tk_h2osfc,
    double dz_h2osfc,    // ELM's local, from H2osfcThermalScalars
    double c_h2osfc,     // ELM's col_es%c_h2osfc, same source
    int nlevbed_c,
    double bmatrix[5][SoilTempCon::N21])
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const double dhsdT_c = d.dhsdT(c);
  const double frac_sno = d.frac_sno_eff(c);
  const double frac_h2o = d.frac_h2osfc(c);
  const double dt = d.dtime;
  // ELM's dzm for every standing-water coefficient: half the water layer plus
  // the depth of the first soil node (SoilTemperatureMod.F90:3990, 4679, 4726,
  // 4779 -- the same expression in all four).
  const double dzm_h2o = 0.5 * dz_h2osfc + d.z(c, FIRST_SOIL);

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
  // The diagonal is ALWAYS set, not only when there is standing water. The RHS
  // treats this slot as a passthrough when frac_h2osfc is zero, so leaving the
  // diagonal at zero gives the system an ALL-ZERO ROW -- singular. With snow
  // present the solve spans this slot, and the result was temperatures of
  // 1e39. With no snow the slot is outside [jtop, jbot] and never mattered,
  // which is why the brazil twins never saw it.
  //
  // With standing water the row is ELM's, which this had been missing
  // entirely: SetMatrix_StandingSurfaceWater (:4677) for the diagonal and
  // SetMatrix_StandingSurfaceWater_Soil (:4732) for the coupling down to the
  // first soil layer. Without them the water node was decoupled from the
  // column and advanced by an explicit forward-Euler step whose stability
  // limit a millimetre of water is nowhere near -- t_h2osfc ran away, and
  // t_grnd with it, because t_grnd is a frac_h2osfc-weighted average of the
  // two. Gated on frac_h2osfc so a column without surface water keeps the
  // identity row it has always had; ELM writes its (harmless, thin_sfclayer)
  // version unconditionally and then discards the answer.
  if (frac_h2o > 0.0) {
    const double fact_h2o = dt / c_h2osfc;
    bmatrix[2][J_SSW] = 1.0
                      + (1.0 - CNFAC) * fact_h2o * tk_h2osfc / dzm_h2o
                      - fact_h2o * dhsdT_c;
    bmatrix[3][J_SSW] = -(1.0 - CNFAC) * fact_h2o * tk_h2osfc / dzm_h2o;
  } else {
    bmatrix[2][J_SSW] = 1.0;
  }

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

      // h2osfc correction on the diagonal (SetMatrix_Soil, :3995) and the
      // sub-diagonal entry that couples the top soil layer back to the water
      // node (SetMatrix_Soil_StandingSurfaceWater, :4778). Band 1 is free in
      // this row: the layer one slot up IS the SSW node.
      if (frac_h2o > 0.0) {
        bmatrix[2][j] += frac_h2o * ((1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o
                                     + fact[j] * dhsdT_c);
        bmatrix[1][j] = -frac_h2o * (1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o;
      }
    } else if (jf == 1 && snl_val < 0) {
      // Case B: snow-soil interface. The layer above is the bottom SNOW
      // layer, two slots up, not the SSW node directly above.
      const int j_above = NLEVSNO - 1;
      const double dzp = d.z(c, j + 1) - d.z(c, j);
      const double dzm = d.z(c, j) - d.z(c, j_above);
      const double tk_above = tk[j_above];
      // ELM's factor order (SetMatrix_SoilSnow): frac_sno first.
      bmatrix[0][j] = -frac_sno * (1.0 - CNFAC) * fact[j] * tk_above / dzm;
      bmatrix[2][j] = 1.0 + (1.0 - CNFAC) * fact[j]
                     * (tk[j] / dzp + frac_sno * tk_above / dzm)
                     - (1.0 - frac_sno) * fact[j] * dhsdT_c;
      bmatrix[3][j] = -(1.0 - CNFAC) * fact[j] * tk[j] / dzp;

      // h2osfc correction, same pair as Case A. Note band 0 already holds the
      // coupling to the bottom SNOW layer two slots up; band 1 is still the
      // SSW node directly above, so the two never collide.
      if (frac_h2o > 0.0) {
        bmatrix[2][j] += frac_h2o * ((1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o
                                     + fact[j] * dhsdT_c);
        bmatrix[1][j] = -frac_h2o * (1.0 - CNFAC) * fact[j] * tk_h2osfc / dzm_h2o;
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
// ELM: SoilTemperatureMod :: SetMatrix
KOKKOS_INLINE_FUNCTION
void AssemblePentadiagonalMatrix(
    int c,
    const SoilTemperatureData &d,
    const double *tk,
    const double *fact,
    double tk_h2osfc,
    double dz_h2osfc,
    double c_h2osfc,
    double bmatrix[5][SoilTempCon::N21])
{
  AssemblePentadiagonalMatrixEx(c, d, tk, fact, tk_h2osfc, dz_h2osfc, c_h2osfc,
                                NLEVGRND, bmatrix);
}

// ═══════════════════════════════════════════════════════════════════════
// 4. AssembleRHSVector — RHS for one column
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilTemperatureMod :: SetRHSVec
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
  //
  // ELM's SetRHSVec_StandingSurfaceWater (:2583). fn_h2osfc is passed in with
  // ELM's sign and scaling, tk_h2osfc*(t_soil_1 - t_h2osfc)/dzm; the version
  // this used to build for itself had the sign reversed AND omitted the /dzm,
  // then added a spurious fn at the top soil face on top of it.
  if (frac_h2o > 0.0) {
    const double fact_h2o = dt / c_h2osfc;
    rvector[J_SSW] = d.t_h2osfc(c)
                   + fact_h2o * (hs_h - dhsdT_c * d.t_h2osfc(c)
                                 + CNFAC * fn_h2osfc);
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
      // Case A: top soil, no snow. ELM takes its `j == snl+1` branch here
      // (SetRHSVec_SoilNonUrban, :2972), hs_top_snow and all.
      double rt = t_j + fact[j] * (hs_ts - dhsdT_c * t_j + CNFAC * fn[j]);
      // ELM's SetRHSVec_Soil_StandingSurfaceWater (:3040) applies to rt(c,1)
      // for EVERY column with surface water, snow or no snow. This branch
      // used to omit it entirely -- the snow-free, standing-water column was
      // the case nothing covered.
      if (frac_h2o > 0.0) {
        rt -= frac_h2o * fact[j] * ((hs_s - dhsdT_c * t_j) + CNFAC * fn_h2osfc);
      }
      rvector[j] = rt;
    } else if (jf == 1 && snl_val < 0) {
      // Case B: snow-soil interface (SetRHSVec_SoilNonUrban, :2975), then the
      // same standing-water subtraction. Written in ELM's own composition --
      // (1 - frac_sno) here and the frac_h2osfc term subtracted separately --
      // rather than the algebraically-merged (1 - frac_sno - frac_h2osfc)
      // form this had, which agreed with ELM on hs_soil but double-counted
      // the dhsdT*t_1 term and carried an fn[j] that ELM does not have.
      // sabg_lyr is indexed in the _p1 layout here -- snow 0..4, the SSW node
      // at NLEVSNO, soil layer 1 at FIRST_SOIL -- which is the convention
      // test_soiltemp_val seeds and the one the producer was corrected to
      // write on 2026-09-03 (SoilTemperature_GroundHeatFluxImpl.h).
      double rt = t_j
                + fact[j] * ((1.0 - frac_sno) * (hs_s - dhsdT_c * t_j)
                             + CNFAC * (fn[j] - frac_sno * fn_above))
                + frac_sno * fact[j] * d.sabg_lyr(c, j);
      if (frac_h2o > 0.0) {
        rt -= frac_h2o * fact[j] * ((hs_s - dhsdT_c * t_j) + CNFAC * fn_h2osfc);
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
// ELM: SoilTemperatureMod :: SetRHSVec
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
#ifdef KELM_VALIDATE_WITH_LAPACK
extern "C" void dgbsv_(int *, int *, int *, int *, double *, int *, int *,
                       double *, int *, int *);
#endif

// ELM: SoilTemperatureMod :: SolveTemperature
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
#ifdef KELM_VALIDATE_WITH_LAPACK
  // kELM-only, validation builds: solve with the host LAPACK's dgbsv, as ELM
  // does (BandDiagonalMod). ELM's solution then depends on which LAPACK it
  // links -- Accelerate's differs from reference LAPACK by ULPs -- so this is
  // the only way to remove the solver from a bit-level comparison. Host only.
  {
    int nn = n, kl = 2, ku = 2, nrhs = 1, ldab = 7, ldb = n, info = 0;
    int ipiv[MAXN];
    double ab[7 * MAXN];
    for (int q = 0; q < 7 * MAXN; ++q) ab[q] = 0.0;
    for (int i = 0; i < n; ++i) {
      const int j_abs = jtop + i;
      // A(i,j) -> ab(kl+ku+i-j, j), column-major, 0-based.
      ab[(kl + ku) + i * ldab] = bmatrix[2][j_abs];
      if (i > 0)     ab[(kl + ku + 1) + (i - 1) * ldab] = bmatrix[1][j_abs];
      if (i < n - 1) ab[(kl + ku - 1) + (i + 1) * ldab] = bmatrix[3][j_abs];
      if (i > 1)     ab[(kl + ku + 2) + (i - 2) * ldab] = bmatrix[0][j_abs];
      if (i < n - 2) ab[(kl + ku - 2) + (i + 2) * ldab] = bmatrix[4][j_abs];
      x[j_abs] = rhs[j_abs];
    }
    dgbsv_(&nn, &kl, &ku, &nrhs, ab, &ldab, ipiv, x + jtop, &ldb, &info);
    return;
  }
#endif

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

// ELM: SoilTemperatureMod :: Phasechange_beta
KOKKOS_INLINE_FUNCTION
void PhaseChangeBetaEx(
    int c,
    const SoilTemperatureData &d,
    const double *fact,
    double *t,           // [N21] temperature (modified in-place)
    double *liq,         // [N21] liquid (modified)
    double *ice,         // [N21] ice (modified)
    double &xmf_out,     // accumulated phase-change heat [W/m²]
    double &snomelt_out, // accumulated snowmelt [mm/s]  (ELM qflx_snomelt)
    double &snow_melt_out, // net snow melt [mm/s]       (ELM qflx_snow_melt)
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
  // ELM zeroes both at the top of PhaseChange (SoilTemperatureMod.F90:1387,
  // 1394), before the layer loop.
  snomelt_out = 0.0;
  snow_melt_out = 0.0;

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

    // imelt is published below, after the hm safety corrections -- ELM's final
    // value is the post-correction one (SoilTemperatureMod.F90:1637-1643 are
    // its last writes). Layers that reach the early return keep the 0 set by
    // the zeroing loop above, which is what ELM has for them too.
    //
    // This publish was withheld until 2026-09-10 because enabling
    // SnowCompaction's melt branch regressed 1x1_glc (t_grnd 0.97 -> 1.29 K).
    // The reason recorded then was that the branch was being switched on over
    // a snowpack whose LAYER STRUCTURE already disagreed with ELM -- snl = -3
    // against 0/-1 at ts 1220-1223, so swe_old was legitimately zero for
    // layers kELM did not have. G26/G27/G28 fixed that: snl now disagrees at
    // 33 of 1488 steps in the annual run, against 371 before.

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

    // Publish to the shared NLEVTOT view (d.imelt IS naturalCol.imelt), which
    // SnowCompaction reads for its melt-compaction term ddz3. The layouts
    // differ by the standing-water node: _p1 keeps it at NLEVSNO, NLEVTOT has
    // no counterpart, so the snow half maps straight across and soil shifts
    // down one. Writing j_abs unconverted would put soil layer 1 where ELM
    // has layer 2, and run one past the end of the array at the bottom.
    d.imelt(c, is_snow ? j_abs : j_abs - 1) = imelt_j;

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
      // The slab mass that melted is ELM's qflx_snomelt for this case, and
      // its latent heat is ELM's xmf (SoilTemperatureMod.F90:1563-1565).
      // ELM *assigns* xmf there rather than accumulating; that is equivalent
      // to the += used here, because this branch is gated on j == 1 and on
      // snl == 0, so layer 1 is the first layer processed and xmf is still 0.
      // Neither the melt mass nor its heat was recorded before 2026-09-02.
      const double slab_melt = Kokkos::fmax(0.0, temp1 - h2osno_new) / dt;
      snomelt_out = slab_melt;
      snow_melt_out = slab_melt;
      xmf_out += HFUS * slab_melt;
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

    // Snow-layer melt. ELM: `if (imelt(c,j) == 1 .and. j < 1)` --- j < 1 is
    // exactly the snow half of the column (SoilTemperatureMod.F90:1623).
    // qflx_snow_melt is deliberately NOT accumulated here: ELM sets it only
    // in the thin-snow branch above, and SnowWater recomputes it from the
    // layered snowpack's own outflow (SnowHydrologyMod.F90:460).
    if (is_snow && imelt_j == 1) {
      snomelt_out += Kokkos::fmax(0.0, wice0 - ice[j_abs]) / dt;
    }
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
// ELM: SoilTemperatureMod :: Phasechange_beta
KOKKOS_INLINE_FUNCTION
void PhaseChangeBeta(
    int c,
    const SoilTemperatureData &d,
    const double *fact,
    double *t,
    double *liq,
    double *ice,
    double &xmf_out,
    double &snomelt_out,
    double &snow_melt_out)
{
  PhaseChangeBetaEx(c, d, fact, t, liq, ice, xmf_out, snomelt_out,
                    snow_melt_out, NLEVGRND);
}

// ═══════════════════════════════════════════════════════════════════════
// 6b. PhaseChangeH2osfc — freezing of standing surface water
// ═══════════════════════════════════════════════════════════════════════
//
// Port of ELM's PhaseChangeH2osfc (SoilTemperatureMod.F90:1082-1290), which
// kELM did not have. ELM calls it between the temperature solve and
// Phasechange_beta (:632); freezing only, never melting -- melting standing
// water is not a phase change ELM tracks here.
//
// Why its absence was fatal rather than merely incomplete: nothing else in
// the model can remove surface water once it is below freezing. t_h2osfc is
// pinned to tfrz by this routine and the excess energy goes into ice that
// joins the snowpack; without it the water node just keeps cooling, and
// t_grnd is a frac_h2osfc-weighted average that follows it down. On 1x1_glc
// t_h2osfc reached 221 K and dragged the monthly-mean TG to 115 K.
//
// qflx_h2osfc_to_ice IS carried: it is the snow balance's only source term
// for pond ice, and errh2osno is meaningless without it. ELM's urban branch
// is still not ported, since every kELM urban column has frac_h2osfc = 0 and
// this routine returns immediately there.
//
// Index note: ELM's t_soisno(c,0)/h2osoi_ice(c,0)/fact(c,0) are the BOTTOM
// snow layer, which is slot NLEVSNO-1 in the _p1 layout -- not the SSW slot,
// which ELM's arrays do not have.
// ELM: SoilTemperatureMod :: PhaseChangeH2osfc
KOKKOS_INLINE_FUNCTION
void PhaseChangeH2osfc(
    int c,
    const SoilTemperatureData &d,
    const double *fact,          // [N21]
    double c_h2osfc,
    double *t,                   // [N21] post-solve temperatures (modified)
    double *ice,                 // [N21] ice (modified)
    double &t_h2osfc,            // in/out, post-solve SSW temperature
    double &xmf_h2osfc_out,
    double &eflx_h2osfc_to_snow_out,
    double &qflx_h2osfc_to_ice_out)
{
  using namespace SoilTempCon;
  constexpr int J_SNOW_BOT = NLEVSNO - 1;   // ELM's layer 0

  xmf_h2osfc_out           = 0.0;
  eflx_h2osfc_to_snow_out  = 0.0;
  qflx_h2osfc_to_ice_out   = 0.0;

  const double frac_h2o = d.frac_h2osfc(c);
  if (!(frac_h2o > 0.0) || t_h2osfc > TFRZ) return;

  const double dt       = d.dtime;
  const int    snl_val  = d.snl(c);
  const double frac_sno = d.frac_sno_eff(c);
  const double dhsdT_c  = d.dhsdT(c);

  const double tinc = TFRZ - t_h2osfc;
  t_h2osfc = TFRZ;

  // Energy absorbed beyond the freezing temperature, and the mass it freezes.
  const double hm = frac_h2o * (dhsdT_c * tinc - tinc * c_h2osfc / dt);
  const double xm = hm * dt / HFUS;
  const double temp1 = d.h2osfc(c) + xm;

  const double z_avg = frac_sno * d.snow_depth(c);
  double rho_avg = (z_avg > 0.0)
                 ? Kokkos::fmin(800.0, d.h2osno(c) / z_avg)
                 : 200.0;

  if (temp1 >= 0.0) {
    // ── Part of the pond froze: move that ice into the snow column ──
    d.h2osno(c)   -= xm;
    d.int_snow(c) -= xm;
    if (snl_val < 0) ice[J_SNOW_BOT] -= xm;
    d.h2osfc(c)   += xm;

    xmf_h2osfc_out         = hm;
    // xm < 0 here (hm is the energy DEFICIT), so the flux into the snow is
    // positive, which is the sign snow_sources wants.
    qflx_h2osfc_to_ice_out = -xm / dt;

    if (frac_sno > 0.0 && snl_val < 0) {
      d.snow_depth(c) = d.h2osno(c) / (rho_avg * frac_sno);
    } else {
      d.snow_depth(c) = d.h2osno(c) / DENICE;
    }

    // Re-equilibrate the bottom snow layer against the ice just added.
    if (snl_val == 0) {
      t[J_SNOW_BOT] = t_h2osfc;    // initialize for the next step
    } else {
      const double c1 = (snl_val == -1)
                      ? frac_sno * (dt / fact[J_SNOW_BOT] - dhsdT_c * dt)
                      : frac_sno / fact[J_SNOW_BOT] * dt;
      const double c2 = -CPLIQ * xm - frac_h2o * dhsdT_c * dt;
      t[J_SNOW_BOT] = (c1 * t[J_SNOW_BOT] + c2 * t_h2osfc) / (c1 + c2);
      eflx_h2osfc_to_snow_out = (t_h2osfc - t[J_SNOW_BOT]) * c2 / dt;
    }

  } else {
    // ── The whole pond froze ──
    const double h2osfc_old = d.h2osfc(c);
    rho_avg = (d.h2osno(c) * rho_avg + h2osfc_old * DENICE)
            / (d.h2osno(c) + h2osfc_old);
    d.h2osno(c)   += h2osfc_old;
    d.int_snow(c) += h2osfc_old;
    if (snl_val < 0) ice[J_SNOW_BOT] += h2osfc_old;

    qflx_h2osfc_to_ice_out = h2osfc_old / dt;

    // Excess energy cools the newly frozen layer. ELM's comment notes this
    // uses the LIQUID heat capacity on purpose: switching to ice would break
    // its own balance check, which does not know about the substitution.
    t_h2osfc -= temp1 * HFUS / (dt * dhsdT_c - c_h2osfc);
    xmf_h2osfc_out = hm - frac_h2o * temp1 * HFUS / dt;

    if (snl_val == 0) {
      t[J_SNOW_BOT] = t_h2osfc;    // initialize for the next step
    } else {
      const double c1 = (snl_val == -1)
                      ? frac_sno * (dt / fact[J_SNOW_BOT] - dhsdT_c * dt)
                      : frac_sno / fact[J_SNOW_BOT] * dt;
      const double c2 = frac_h2o * (c_h2osfc - dt * dhsdT_c);
      t[J_SNOW_BOT] = (c1 * t[J_SNOW_BOT] + c2 * t_h2osfc) / (c1 + c2);
      t_h2osfc = t[J_SNOW_BOT];
    }

    d.h2osfc(c) = 0.0;

    if (frac_sno > 0.0 && snl_val < 0) {
      d.snow_depth(c) = d.h2osno(c) / (rho_avg * frac_sno);
    } else {
      d.snow_depth(c) = d.h2osno(c) / DENICE;
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════
// 7. SoilTemperatureNonUrban — main orchestrator for one column
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilTemperatureMod :: SoilTemperature (non-urban columns)
KOKKOS_INLINE_FUNCTION
void SoilTemperatureNonUrban(int c, const SoilTemperatureData &d)
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const int nlevbed_c = d.nlevbed(c);

  // ── Step 1: Thermal properties ──────────────────────────────────
  double tk[N21], cv[N21];
  double tk_h2osfc;
  SoilThermProp(c, d, tk, cv, tk_h2osfc);

  // ── Step 2: Heat diffusion ──────────────────────────────────────
  double fn[N21], fact[N21];
  ComputeHeatDiffFluxAndFactor(c, d, tk, cv, fn, fact);

  // Store diagnostics
  for (int j = 0; j < N21; ++j) {
    d.fact_out(c, j) = fact[j];
    d.fn_out(c, j)   = fn[j];
  }

  // ── Step 3: h2osfc thermal scalars and interface flux ───────────
  //
  // Both scalars are recomputed here from the current h2osfc/frac_h2osfc, as
  // ELM does (SoilTemperatureMod.F90:418-427). They used to come from a view
  // seeded to zero at init and never written again; see H2osfcThermalScalars.
  double dz_h2osfc_c, c_h2osfc;
  H2osfcThermalScalars(c, d, dz_h2osfc_c, c_h2osfc);
  d.dz_h2osfc(c) = dz_h2osfc_c;
  d.c_h2osfc(c)  = c_h2osfc;

  // ELM's fn_h2osfc: the conductive flux from the top soil layer UP into the
  // water, over the half-water-plus-first-soil-node distance
  // (SetRHSVec_StandingSurfaceWater, :2582). Computed for every column, not
  // only wet ones, exactly as ELM does.
  const double dzm_h2o_flux = 0.5 * dz_h2osfc_c + d.z(c, FIRST_SOIL);
  const double fn_h2osfc = tk_h2osfc
                         * (d.t_soisno(c, FIRST_SOIL) - d.t_h2osfc(c))
                         / dzm_h2o_flux;

  // ── Step 4: Matrix assembly ─────────────────────────────────────
  double bmatrix[5][N21];
  AssemblePentadiagonalMatrix(c, d, tk, fact, tk_h2osfc, dz_h2osfc_c,
                              c_h2osfc, bmatrix);

  // ── Step 5: RHS assembly ────────────────────────────────────────
  double rvector[N21];
  AssembleRHSVector(c, d, fn, fact, fn_h2osfc, c_h2osfc, rvector);

  // ── Step 6: Solve ───────────────────────────────────────────────
  // jtop/jbot in 21-layer indexing. ELM's jtop is snl(c), and its solve
  // vector runs (snow : h2osfc : soil), so the standing-water row is inside
  // the band even for a snow-free column -- which is exactly the column that
  // has standing water. Bounding at FIRST_SOIL instead left the SSW row
  // unsolved whenever snl == 0. With frac_h2osfc == 0 the row is an identity
  // row decoupled from the soil block, so including it changes nothing.
  const int jtop = (snl_val < 0) ? (NLEVSNO + snl_val) : J_SSW;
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

  // ELM freezes standing surface water first, and Phasechange_beta then runs
  // on the snow column that freezing may have just added mass to
  // (SoilTemperatureMod.F90:632-635).
  double xmf_h2osfc_val, eflx_h2osfc_to_snow_val;
  double qflx_h2osfc_to_ice_val;
  PhaseChangeH2osfc(c, d, fact, c_h2osfc, t_new, ice_new, t_h2osfc_new,
                    xmf_h2osfc_val, eflx_h2osfc_to_snow_val,
                    qflx_h2osfc_to_ice_val);
  d.xmf_h2osfc(c) = xmf_h2osfc_val;
  d.eflx_h2osfc_to_snow(c) = eflx_h2osfc_to_snow_val;
  d.qflx_h2osfc_to_ice(c) = qflx_h2osfc_to_ice_val;

  // ELM's wice0, the reference for qflx_snofrz_lyr, is captured INSIDE
  // Phasechange_beta -- i.e. after the standing-water freeze has already
  // deposited its ice in the bottom snow layer. Snapshot it here for the same
  // reason, rather than reading d.h2osoi_ice below: that view still holds the
  // pre-freeze value and would report the pond's ice as snow re-freezing,
  // which SnowAge_grain would then age as if it were.
  double ice_pre_beta[NLEVSNO];
  for (int j = 0; j < NLEVSNO; ++j) ice_pre_beta[j] = ice_new[j];

  double xmf_val, qflx_snomelt_val, qflx_snow_melt_val;
  PhaseChangeBeta(c, d, fact, t_new, liq_new, ice_new, xmf_val,
                  qflx_snomelt_val, qflx_snow_melt_val);
  d.qflx_snomelt(c) = qflx_snomelt_val;
  d.qflx_snow_melt(c) = qflx_snow_melt_val;

  // Ice GAINED by each snow layer during phase change, which is ELM's
  // qflx_snofrz_lyr = max(0, h2osoi_ice - wice0)/dtime. ice_new started as a
  // copy of d.h2osoi_ice, so the pre-change value is still readable there.
  // The _p1 snow half is already in ELM order, so slot j maps straight across.
  for (int j = 0; j < NLEVSNO; ++j) {
    d.qflx_snofrz_lyr(c, j) =
        Kokkos::fmax(0.0, ice_new[j] - ice_pre_beta[j]) / d.dtime;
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
// 8. SoilThermPropUrban — tk, cv for urban columns
// ═══════════════════════════════════════════════════════════════════════
//
// Uses prescribed thk_urban/cv_urban for the first NLEVURB soil layers.
// For road columns (NLEVURB..NLEVGRND-1), computes standard Johansen/cv.
// For nonroad columns, layers > NLEVURB have thk=0, cv=0 (system truncated).
// At the nonroad bottom layer, interface tk = thk (building boundary).

// ELM: SoilTemperatureMod :: SoilThermProp (urban columns)
KOKKOS_INLINE_FUNCTION
void SoilThermPropUrban(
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
            + (ice_j * CPICE + liq_j * CPLIQ);  // ELM's grouping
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
        // The bottom snow layer's neighbour is soil layer 1, past the
        // standing-water node (SoilTempCon::below), as in SoilThermProp. This
        // was j + 1 -- the SSW slot, at z = 0 -- so a road under its first
        // snow layer got a wrong snow/soil interface conductivity: open item
        // U-S1, 0.97 K on nhcell's pervious road at its first snow layer.
        const int jn = below(j);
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
// 9. ComputeHeatDiffFluxAndFactorUrbanNonroad — no CAPR, building BC
// ═══════════════════════════════════════════════════════════════════════
//
// For nonroad urban columns (roof, sunwall, shadewall):
//   - No CAPR adjustment on the top-layer fact
//   - Bottom flux at NLEVURB uses building temperature BC

// ELM: SoilTemperatureMod :: ComputeHeatDiffFluxAndFactor (urban roof and walls)
KOKKOS_INLINE_FUNCTION
void ComputeHeatDiffFluxAndFactorUrbanNonroad(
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

  // fn: standard temperature-gradient flux for non-bottom layers. The
  // bottom snow layer's neighbour is soil layer 1, past the standing-water
  // node (SoilTempCon::below) -- j + 1 here put a roof under its first snow
  // layer against the SSW slot (nhcell roofs, 0.5 K at their first layer).
  for (int j = j_top; j < j_bot; ++j) {
    const int jn = below(j);
    const double dz_iface = d.z(c, jn) - d.z(c, j);
    if (dz_iface > 1.0e-10) {
      fn[j] = tk[j] * (d.t_soisno(c, jn) - d.t_soisno(c, j)) / dz_iface;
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

// ELM: SoilTemperatureMod :: SoilTemperature (urban columns)
KOKKOS_INLINE_FUNCTION
void SoilTemperatureUrban(int c, const SoilTemperatureData &d)
{
  using namespace SoilTempCon;
  const int snl_val = d.snl(c);
  const int col_type = d.col_itype(c);
  const bool is_nonroad = (col_type == ICOL_ROOF ||
                           col_type == ICOL_SUNWALL ||
                           col_type == ICOL_SHADEWALL);

  // Bottom of the solve: NLEVURB for roof/walls, NLEVGRND for roads -- ELM's
  // jbot (SoilTemperatureMod.F90:328-333). Not nlevbed: that only selects
  // bedrock thermal properties (SoilThermPropUrban). Bounding roads by nlevbed
  // froze their five bedrock layers and insulated layer 10, the same defect
  // the natural wrapper had (see AssemblePentadiagonalMatrix).
  const int nlevbed_eff = is_nonroad ? NLEVURB : NLEVGRND;

  // ── Step 1: Thermal properties (with urban overrides) ───────────
  double tk[N21], cv[N21];
  double tk_h2osfc;
  SoilThermPropUrban(c, d, tk, cv, tk_h2osfc);

  // ── Step 2: Heat diffusion ──────────────────────────────────────
  double fn[N21], fact[N21];
  if (is_nonroad) {
    ComputeHeatDiffFluxAndFactorUrbanNonroad(c, d, tk, cv, fn, fact);
  } else {
    // Road columns: standard heat diffusion (WITH CAPR)
    ComputeHeatDiffFluxAndFactor(c, d, tk, cv, fn, fact);
  }

  // Store diagnostics
  for (int j = 0; j < N21; ++j) {
    d.fact_out(c, j) = fact[j];
    d.fn_out(c, j)   = fn[j];
  }

  // ── Step 3: h2osfc flux (urban has frac_h2osfc=0, but handle) ──
  double dz_h2osfc_c, c_h2osfc;
  H2osfcThermalScalars(c, d, dz_h2osfc_c, c_h2osfc);
  const double dzm_h2o_flux = 0.5 * dz_h2osfc_c + d.z(c, FIRST_SOIL);
  const double fn_h2osfc = tk_h2osfc
                         * (d.t_soisno(c, FIRST_SOIL) - d.t_h2osfc(c))
                         / dzm_h2o_flux;

  // ── Step 4: Matrix assembly ─────────────────────────────────────
  double bmatrix[5][N21];
  AssemblePentadiagonalMatrixEx(c, d, tk, fact, tk_h2osfc, dz_h2osfc_c,
                                c_h2osfc, nlevbed_eff, bmatrix);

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
  // ELM's PhaseChange computes snowmelt on urban columns too; the coupled
  // urban snow hydrology consumes it (Stage 6.7). The replay tests allocate
  // no such views, so write only where they exist.
  double xmf_val, urban_snomelt, urban_snow_melt;
  PhaseChangeBetaEx(c, d, fact, t_new, liq_new, ice_new, xmf_val,
                    urban_snomelt, urban_snow_melt, nlevsoil_pc);
  if (d.qflx_snomelt.extent(0) > 0) d.qflx_snomelt(c) = urban_snomelt;
  if (d.qflx_snow_melt.extent(0) > 0) d.qflx_snow_melt(c) = urban_snow_melt;
  // ELM's qflx_snofrz_lyr = max(0, h2osoi_ice - wice0)/dtime, on urban
  // columns as on soil ones (SnowAge_grain and QSNOFRZ read it). No
  // standing-water freeze precedes it here, so wice0 is the step's ice.
  if (d.qflx_snofrz_lyr.extent(0) > 0) {
    for (int j = 0; j < NLEVSNO; ++j)
      d.qflx_snofrz_lyr(c, j) = Kokkos::fmax(0.0, ice_new[j] - d.h2osoi_ice(c, j)) / d.dtime;
  }

  // ── Step 8: Post-solve ──────────────────────────────────────────
  // eflx_building_heat for nonroad. ELM re-forms the pre-solve flux here
  // from the start-of-step temperature, tk*(t_building - tssbef)/dzp
  // (SoilTemperature, "fn(c,j) = tk(c,j) * (t_building(l) - tssbef(c,j))"),
  // not the solver's fn, which carries cnfac*T. d.t_soisno is that
  // start-of-step temperature.
  if (is_nonroad) {
    const int jbot_urb = FIRST_SOIL + NLEVURB - 1;
    const double dzp = d.zi(c, jbot_urb + 1) - d.z(c, jbot_urb);
    if (dzp > 1.0e-10) {
      const double fn_pre = tk[jbot_urb]
                          * (d.t_building(c) - d.t_soisno(c, jbot_urb)) / dzp;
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

} // namespace KELM

#endif // KELM_SOIL_TEMPERATURE_IMPL_H
