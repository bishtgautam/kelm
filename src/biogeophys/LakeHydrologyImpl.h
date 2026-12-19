#ifndef KELM_LAKE_HYDROLOGY_IMPL_H
#define KELM_LAKE_HYDROLOGY_IMPL_H

/// @file LakeHydrologyImpl.h
/// Kokkos kernel for lake hydrology: snow dynamics, soil saturation,
/// and water balance closure.
///
/// Translated from LakeHydrologyMod.F90 via ELMpy lake_hydrology.py.
/// Uses multi-pass host function with inline snow sub-routine helpers.
///
/// Snow layer index convention (matching Fortran/ELMpy):
///   Physical index j:  0..NLEVSNO-1 are snow slots, NLEVSNO..NLEVTOT-1 soil.
///   Fortran layer j_f: snl+1..0 maps to j = j_f + NLEVSNO - 1.
///   j=NLEVSNO-1 (=4) is always the bottom snow layer (Fortran j_f=0).
///
/// zi convention: zi has NLEVTOT+1 elements (indices 0..NLEVTOT).
///   zi(c, NLEVSNO) = 0.0  (snow/soil interface).
///   For Fortran zi(-1), use index NLEVSNO-1 (=4).

#include "main/Constants.h"
#include "biogeophys/LakeHydrologyData.h"
#include "biogeophys/AerosolImpl.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_MathematicalFunctions.hpp>

namespace KELM {

// ── Snow hydrology constants ────────────────────────────────────────

namespace LakeHydroCon {
  constexpr double WIMP  = 0.05;       // water impermeable porosity threshold
  constexpr double SSI   = 0.033;      // irreducible water saturation of snow
  constexpr double SC2   = 23.0e-3;    // overburden compaction [m³/kg]
  constexpr double SC3   = 2.777e-6;   // destructive metamorphism rate [1/s]
  constexpr double SC4   = 0.04;       // temperature factor [1/K]
  constexpr double SC5   = 2.0;        // liquid water enhancement factor
  constexpr double SDM   = 100.0;      // upper density limit for DM [kg/m³]
  constexpr double ETA0  = 9.0e5;      // viscosity coefficient [kg·s/m²]
  constexpr double DZMIN[NLEVSNO] = {0.010, 0.015, 0.025, 0.055, 0.115};
} // namespace LakeHydroCon


// ═══════════════════════════════════════════════════════════════════════
// combo — Enthalpy-Conserving Layer Combination
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void combo(double dz1, double wliq1, double wice1, double t1,
           double dz2, double wliq2, double wice2, double t2,
           double &dzc, double &wliqc, double &wicec, double &tc) {
  dzc   = dz1 + dz2;
  wicec = wice1 + wice2;
  wliqc = wliq1 + wliq2;
  double h1 = (CPICE * wice1 + CPLIQ * wliq1) * (t1 - TFRZ) + HFUS * wliq1;
  double h2 = (CPICE * wice2 + CPLIQ * wliq2) * (t2 - TFRZ) + HFUS * wliq2;
  double hc = h1 + h2;
  double denom = CPICE * wicec + CPLIQ * wliqc;
  tc = (denom > 0.0) ? TFRZ + (hc - HFUS * wliqc) / denom : TFRZ;
}



// kELM-only: aerosol species q (bcphi, bcpho, ocphi, ocpho, dst1-4 -- the
// shared species order) of snow slot j. Lake snow carries them only on the
// coupled path; laer(d) says whether this data does.
KOKKOS_INLINE_FUNCTION bool laer(const LakeHydrologyData &d) {
  return d.mss_bcphi.size() > 0;
}
KOKKOS_INLINE_FUNCTION double &lmss(const LakeHydrologyData &d, int q, int c, int j) {
  switch (q) {
    case 0: return d.mss_bcphi(c, j);
    case 1: return d.mss_bcpho(c, j);
    case 2: return d.mss_ocphi(c, j);
    case 3: return d.mss_ocpho(c, j);
    case 4: return d.mss_dst1(c, j);
    case 5: return d.mss_dst2(c, j);
    case 6: return d.mss_dst3(c, j);
    default: return d.mss_dst4(c, j);
  }
}
constexpr int LAKE_NAER = 8;

// ═══════════════════════════════════════════════════════════════════════
// snowwater_column — Liquid percolation through snow layers
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void snowwater_column(int c, const LakeHydrologyData &d) {
  using namespace LakeHydroCon;

  const double dt = d.dtime;
  const int snl_c = d.snl(c);
  if (snl_c >= 0) return; // no snow

  const double fse = Kokkos::fmax(d.frac_sno_eff(c), 1.0e-30);
  const int jtop = snl_c + NLEVSNO; // 0-based top active snow layer

  // ── Sublimation / frost renewal of top layer ──
  double ice_top = d.h2osoi_ice(c, jtop);
  double liq_top = d.h2osoi_liq(c, jtop);

  // Column-level sub/dew: read from patch p=c (1 pft per lake col)
  const double qsub   = d.qflx_sub_snow(c);
  const double qegrnd  = d.qflx_evap_grnd(c);
  const double qdsnow = d.qflx_dew_snow(c);
  const double qdgrnd = d.qflx_dew_grnd(c);
  const double qrain  = d.qflx_rain_grnd(c);

  if (d.do_capsnow(c)) {
    double wgdif = ice_top - fse * qsub * dt;
    double ice_new = Kokkos::fmax(wgdif, 0.0);
    double liq_new = liq_top + Kokkos::fmin(wgdif, 0.0);
    liq_new -= fse * qegrnd * dt;
    d.h2osoi_ice(c, jtop) = ice_new;
    d.h2osoi_liq(c, jtop) = liq_new;
  } else {
    double wgdif = ice_top + fse * (qdsnow - qsub) * dt;
    double ice_new = Kokkos::fmax(wgdif, 0.0);
    double liq_new = liq_top + Kokkos::fmin(wgdif, 0.0);
    liq_new += fse * (qrain + qdgrnd - qegrnd) * dt;
    d.h2osoi_ice(c, jtop) = ice_new;
    d.h2osoi_liq(c, jtop) = liq_new;
  }

  // ── Fix negative liquid: propagate deficit downward ──
  for (int j = jtop; j < NLEVSNO; ++j) {
    if (d.h2osoi_liq(c, j) < 0.0) {
      double deficit = d.h2osoi_liq(c, j);
      d.h2osoi_liq(c, j) = 0.0;
      if (j + 1 < NLEVTOT) {
        d.h2osoi_liq(c, j + 1) += deficit;
      }
    } else {
      break; // no more negative
    }
  }

  // ── Porosity and effective porosity ──
  double vol_ice[NLEVSNO], vol_liq[NLEVSNO], eff_porosity[NLEVSNO];
  for (int k = 0; k < NLEVSNO; ++k) {
    vol_ice[k] = 0.0;
    vol_liq[k] = 0.0;
    eff_porosity[k] = 0.0;
  }
  for (int j = jtop; j < NLEVSNO; ++j) {
    double dz_j = d.dz(c, j);
    double safe_denom_ice = Kokkos::fmax(dz_j * fse * DENICE, 1.0e-30);
    double safe_denom_liq = Kokkos::fmax(dz_j * fse * DENH2O, 1.0e-30);
    double vi = Kokkos::fmin(1.0, d.h2osoi_ice(c, j) / safe_denom_ice);
    double ep = 1.0 - vi;
    double vl = Kokkos::fmin(ep, d.h2osoi_liq(c, j) / safe_denom_liq);
    vol_ice[j] = vi;
    eff_porosity[j] = ep;
    vol_liq[j] = vl;
  }

  // ── Liquid flow through snow layers ──
  double qin = 0.0;
  double qout = 0.0;
  // ELM SnowWater: aerosol scavenged by the meltwater, species by species, in
  // the same top-down cascade; what leaves a layer arrives in the next.
  const bool aer = laer(d);
  constexpr double scvng[LAKE_NAER] = {0.20, 0.03, 0.20, 0.03,
                                       0.02, 0.02, 0.01, 0.01};
  double qin_aer[LAKE_NAER] = {};

  for (int j = jtop; j < NLEVSNO; ++j) {
    // Add incoming water
    d.h2osoi_liq(c, j) += qin;
    if (aer) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, j) += qin_aer[q];

    // vol_liq[j] is deliberately NOT recomputed after adding qin: ELM's
    // SnowWater (which lake hydrology calls, LakeHydrologyMod.F90:487) takes
    // qout from the pre-inflow vol_liq, so inflow cannot drain further in the
    // same step. Same defect and fix as SnowWaterColumn (SnowHydrologyImpl.h).

    if (j < NLEVSNO - 1) {
      // Interior layer: drain excess above irreducible saturation
      bool wimp_block = (eff_porosity[j] < WIMP) || (eff_porosity[j + 1] < WIMP);
      double qout_j = Kokkos::fmax(0.0,
          (vol_liq[j] - SSI * eff_porosity[j]) * d.dz(c, j) * fse);
      // Limit by pore space below
      double cap_below = (1.0 - vol_ice[j + 1] - vol_liq[j + 1])
                         * d.dz(c, j + 1) * fse;
      qout_j = Kokkos::fmin(qout_j, cap_below);
      if (wimp_block) qout_j = 0.0;
      qout = qout_j * 1000.0; // convert to kg/m²
    } else {
      // Bottom snow layer: no capacity limit
      qout = Kokkos::fmax(0.0,
          (vol_liq[j] - SSI * eff_porosity[j]) * d.dz(c, j) * fse) * 1000.0;
    }
    d.h2osoi_liq(c, j) -= qout;
    qin = qout;
    if (aer) {
      // ELM's guard: a defined snow layer can hold no mass at all.
      const double mss_liqice =
          Kokkos::fmax(d.h2osoi_liq(c, j) + d.h2osoi_ice(c, j), 1.0e-30);
      for (int q = 0; q < LAKE_NAER; ++q) {
        double &m = lmss(d, q, c, j);
        double out = qout * scvng[q] * (m / mss_liqice);
        if (out > m) out = m;
        m -= out;
        qin_aer[q] = out;
      }
    }
  }

  // ── Adjust layer thickness for expanded water ──
  for (int j = jtop; j < NLEVSNO; ++j) {
    double dz_min = d.h2osoi_liq(c, j) / DENH2O + d.h2osoi_ice(c, j) / DENICE;
    d.dz(c, j) = Kokkos::fmax(d.dz(c, j), dz_min);
  }

  // ── Bottom outflow to soil ──
  d.qflx_snow_melt(c) += qout / dt;
  d.qflx_top_soil(c) = qout / dt
                        + (1.0 - d.frac_sno_eff(c)) * qrain;

  // ELM AerosolMod :: AerosolFluxes, called at the end of SnowWater: the
  // deposition goes into the TOP snow layer after the meltwater cascade
  // (d.modal_aer: ELM's MODAL_AER mapping; see AerosolImpl.h).
  if (aer) {
    double bc_phi, bc_pho, oc_phi, oc_pho;
    CarbonDepositionSplit(d.forc_aer(c, 0), d.forc_aer(c, 1), d.forc_aer(c, 2),
                          d.modal_aer, bc_phi, bc_pho);
    CarbonDepositionSplit(d.forc_aer(c, 3), d.forc_aer(c, 4), d.forc_aer(c, 5),
                          d.modal_aer, oc_phi, oc_pho);
    const double dep[LAKE_NAER] = {bc_phi, bc_pho, oc_phi, oc_pho,
        d.forc_aer(c, 6) + d.forc_aer(c, 7), d.forc_aer(c, 8) + d.forc_aer(c, 9),
        d.forc_aer(c, 10) + d.forc_aer(c, 11), d.forc_aer(c, 12) + d.forc_aer(c, 13)};
    for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, jtop) += dep[q] * dt;
    // ELM: SnowHydrologyMod :: SnowWater (MODAL_AER block), top layer only.
    if (d.modal_aer) {
      const double frc = SublimatedFraction(d.qflx_sub_snow(c), dt,
          d.h2osoi_liq(c, jtop), d.h2osoi_ice(c, jtop));
      TransferCarbonOutOfIce(frc, lmss(d, 0, c, jtop), lmss(d, 1, c, jtop));
      TransferCarbonOutOfIce(frc, lmss(d, 2, c, jtop), lmss(d, 3, c, jtop));
    }
  }
}


// ═══════════════════════════════════════════════════════════════════════
// snowcompaction_column — Destructive / overburden / melt compaction
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void snowcompaction_column(int c, const LakeHydrologyData &d) {
  using namespace LakeHydroCon;

  const double dt = d.dtime;
  const int snl_c = d.snl(c);
  if (snl_c >= 0) return;

  const double fse = Kokkos::fmax(d.frac_sno_eff(c), 1.0e-30);
  const int jtop = snl_c + NLEVSNO;
  double burden = 0.0;

  for (int j = jtop; j < NLEVSNO; ++j) {
    double wx = d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
    double safe_fse_dz = Kokkos::fmax(fse * d.dz(c, j), 1.0e-30);
    double voidr = 1.0 - (d.h2osoi_ice(c, j) / DENICE
                          + d.h2osoi_liq(c, j) / DENH2O) / safe_fse_dz;

    if (voidr > 0.001 && d.h2osoi_ice(c, j) > 0.1) {
      double bi = d.h2osoi_ice(c, j) / safe_fse_dz;
      double fi = d.h2osoi_ice(c, j) / Kokkos::fmax(wx, 1.0e-30);
      double td = TFRZ - d.t_soisno(c, j);

      // Destructive metamorphism
      double dexpf = Kokkos::exp(-SC4 * td);
      double ddz1 = -SC3 * dexpf;
      if (bi > SDM) ddz1 *= Kokkos::exp(-46.0e-3 * (bi - SDM));
      if (d.h2osoi_liq(c, j) > 0.01 * d.dz(c, j) * fse) ddz1 *= SC5;

      // Overburden compaction
      double ddz2 = -(burden + wx / 2.0)
                     * Kokkos::exp(-0.08 * td - SC2 * bi) / ETA0;

      // Melt compaction
      double ddz3 = 0.0;
      if (d.imelt(c, j) == 1) {
        double fice_old = Kokkos::fmax(d.frac_iceold(c, j), 1.0e-30);
        ddz3 = -1.0 / dt * Kokkos::fmax(0.0, (d.frac_iceold(c, j) - fi) / fice_old);
      }

      double pdzdtc = ddz1 + ddz2 + ddz3;
      double dz_min = (d.h2osoi_ice(c, j) / DENICE
                       + d.h2osoi_liq(c, j) / DENH2O) / fse;
      d.dz(c, j) = Kokkos::fmax(d.dz(c, j) * (1.0 + pdzdtc * dt), dz_min);
    }
    burden += wx;
  }
}


// ═══════════════════════════════════════════════════════════════════════
// combinesnowlayers_column — Merge thin snow layers
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void combinesnowlayers_column(int c, const LakeHydrologyData &d) {
  const double lsadz = LakeHydrologyData::lsadz;
  const double fse = Kokkos::fmax(d.frac_sno_eff(c), 1.0e-30);

  int snl_c = d.snl(c);
  if (snl_c >= 0) return;

  // ── Phase 1: Remove layers with negligible ice (≤ 0.01 kg/m²) ──
  d.qflx_sl_top_soil(c) = 0.0;

  int j_f = snl_c + 1;
  while (j_f <= 0) {
    int j = j_f + NLEVSNO - 1;
    if (d.h2osoi_ice(c, j) <= 0.01) {
      if (j_f != 0) {
        // Transfer to layer below
        int jn = j + 1;
        d.h2osoi_liq(c, jn) += d.h2osoi_liq(c, j);
        d.h2osoi_ice(c, jn) += d.h2osoi_ice(c, j);
        d.dz(c, jn) += d.dz(c, j);
        // The aerosol goes down with the water -- only into snow, as ELM's.
        if (laer(d)) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, jn) += lmss(d, q, c, j);
      }
      // A lake's bottom layer (j_f == 0) transfers nothing; ELM records its
      // mass in qflx_sl_top_soil only inside the shift below, i.e. only when
      // layers sit above it. A lone melted-out layer leaves it 0.
      // Shift layers above down by one
      if (j_f > snl_c + 1 && snl_c < -1) {
        if (j_f == 0)
          d.qflx_sl_top_soil(c) =
              (d.h2osoi_liq(c, j) + d.h2osoi_ice(c, j)) / d.dtime;
        for (int ii_f = j_f; ii_f > snl_c + 1; --ii_f) {
          int ii = ii_f + NLEVSNO - 1;
          d.t_soisno(c, ii)    = d.t_soisno(c, ii - 1);
          d.h2osoi_liq(c, ii)  = d.h2osoi_liq(c, ii - 1);
          d.h2osoi_ice(c, ii)  = d.h2osoi_ice(c, ii - 1);
          d.snw_rds(c, ii)     = d.snw_rds(c, ii - 1);
          d.dz(c, ii)          = d.dz(c, ii - 1);
          if (laer(d)) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, ii) = lmss(d, q, c, ii - 1);
        }
      }
      snl_c += 1;
      d.snl(c) = snl_c;
      if (snl_c >= 0) break;
    } else {
      j_f += 1;
    }
  }

  // ── Recompute h2osno and snow_depth ──
  d.h2osno(c) = 0.0;
  d.snow_depth(c) = 0.0;
  snl_c = d.snl(c);
  if (snl_c < 0) {
    for (int j_f2 = snl_c + 1; j_f2 <= 0; ++j_f2) {
      int j = j_f2 + NLEVSNO - 1;
      d.h2osno(c) += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
      d.snow_depth(c) += d.dz(c, j);
    }
  }

  // ── Check if remaining snow is too thin — remove all ──
  if (d.snow_depth(c) > 0.0 && d.snow_depth(c) < 0.01 + lsadz) {
    snl_c = d.snl(c);
    double zwliq = 0.0, zwice = 0.0;
    for (int j_f2 = snl_c + 1; j_f2 <= 0; ++j_f2) {
      int j = j_f2 + NLEVSNO - 1;
      zwliq += d.h2osoi_liq(c, j);
      zwice += d.h2osoi_ice(c, j);
    }
    d.snl(c) = 0;
    d.h2osno(c) = zwice;
    snl_c = 0;
    if (laer(d))
      for (int q = 0; q < LAKE_NAER; ++q)
        for (int k = 0; k < NLEVSNO; ++k) lmss(d, q, c, k) = 0.0;
  }
  if (d.h2osno(c) <= 0.0) {
    d.snow_depth(c) = 0.0;
    d.frac_sno_eff(c) = 0.0;
  }

  // ── Phase 2: Merge thin layers (2+ layers remaining) ──
  snl_c = d.snl(c);
  if (snl_c < -1) {
    const double dzminloc[NLEVSNO] = {
      LakeHydroCon::DZMIN[0] + lsadz,
      LakeHydroCon::DZMIN[1] + lsadz,
      LakeHydroCon::DZMIN[2] + lsadz,
      LakeHydroCon::DZMIN[3] + lsadz,
      LakeHydroCon::DZMIN[4] + lsadz
    };

    int mssi = 0;
    int i_f = snl_c + 1;
    while (i_f <= 0) {
      if (mssi >= NLEVSNO) break;
      int i = i_f + NLEVSNO - 1;
      double mass_dens = 0.0;
      if (d.dz(c, i) > 0.0) {
        mass_dens = (d.h2osoi_ice(c, i) + d.h2osoi_liq(c, i))
                    / (fse * d.dz(c, i));
      }

      if ((fse * d.dz(c, i) < dzminloc[mssi]) || (mass_dens < 50.0)) {
        // Choose neighbor
        int neibor_f;
        if (i_f == snl_c + 1) {
          neibor_f = i_f + 1;
        } else if (i_f == 0) {
          neibor_f = i_f - 1;
        } else {
          neibor_f = i_f + 1;
          if ((d.dz(c, i - 1) + d.dz(c, i)) < (d.dz(c, i + 1) + d.dz(c, i))) {
            neibor_f = i_f - 1;
          }
        }

        int jj_f, ll_f;
        if (neibor_f > i_f) {
          jj_f = neibor_f; ll_f = i_f;
        } else {
          jj_f = i_f; ll_f = neibor_f;
        }
        int jj = jj_f + NLEVSNO - 1;
        int ll = ll_f + NLEVSNO - 1;

        // Mass-weighted rds
        double total_mass = d.h2osoi_liq(c, jj) + d.h2osoi_ice(c, jj)
                          + d.h2osoi_liq(c, ll) + d.h2osoi_ice(c, ll);
        if (total_mass > 0.0) {
          d.snw_rds(c, jj) = (d.snw_rds(c, jj)
                              * (d.h2osoi_liq(c, jj) + d.h2osoi_ice(c, jj))
                              + d.snw_rds(c, ll)
                              * (d.h2osoi_liq(c, ll) + d.h2osoi_ice(c, ll)))
                             / total_mass;
        }

        if (laer(d)) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, jj) += lmss(d, q, c, ll);

        // Enthalpy-conserving combination
        double dzc, wliqc, wicec, tc;
        combo(d.dz(c, jj), d.h2osoi_liq(c, jj), d.h2osoi_ice(c, jj), d.t_soisno(c, jj),
              d.dz(c, ll), d.h2osoi_liq(c, ll), d.h2osoi_ice(c, ll), d.t_soisno(c, ll),
              dzc, wliqc, wicec, tc);
        d.dz(c, jj) = dzc;
        d.h2osoi_liq(c, jj) = wliqc;
        d.h2osoi_ice(c, jj) = wicec;
        d.t_soisno(c, jj) = tc;

        // Shift layers above down
        if (jj_f - 1 > snl_c + 1) {
          for (int k_f = jj_f - 1; k_f > snl_c + 1; --k_f) {
            int k = k_f + NLEVSNO - 1;
            d.t_soisno(c, k)    = d.t_soisno(c, k - 1);
            d.h2osoi_ice(c, k)  = d.h2osoi_ice(c, k - 1);
            d.h2osoi_liq(c, k)  = d.h2osoi_liq(c, k - 1);
            d.snw_rds(c, k)     = d.snw_rds(c, k - 1);
            d.dz(c, k)          = d.dz(c, k - 1);
            if (laer(d)) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, k) = lmss(d, q, c, k - 1);
          }
        }
        snl_c += 1;
        d.snl(c) = snl_c;
        if (snl_c >= -1) break;
      } else {
        mssi += 1;
      }
      // ELM's `do i = msn_old+1, 0` advances i after a merge too. Re-checking
      // slot i after its node merged DOWN re-reads a slot now above the pack:
      // it merged a second time with the empty slot above, snl fell to -1
      // and the upper layers' snow left the pack (L5, nhcell March).
      i_f += 1;
    }
  }

  // ── Reset z and zi ──
  snl_c = d.snl(c);
  if (snl_c < 0) {
    for (int j_f2 = 0; j_f2 >= snl_c + 1; --j_f2) {
      int j    = j_f2 + NLEVSNO - 1;
      int j_zi = j_f2 + NLEVSNO;
      d.z(c, j) = d.zi(c, j_zi) - 0.5 * d.dz(c, j);
      d.zi(c, j_zi - 1) = d.zi(c, j_zi) - d.dz(c, j);
    }
  }
}


// ═══════════════════════════════════════════════════════════════════════
// dividesnowlayers_column — Split thick snow layers (lake-specific)
// ═══════════════════════════════════════════════════════════════════════

KOKKOS_INLINE_FUNCTION
void dividesnowlayers_column(int c, const LakeHydrologyData &d) {
  const double lsadz = LakeHydrologyData::lsadz;

  int snl_c = d.snl(c);
  if (snl_c >= 0) return;
  int msno = -snl_c;

  // ── Copy to 1-based working arrays ──
  double dzsno[NLEVSNO], swice[NLEVSNO], swliq[NLEVSNO], tsno[NLEVSNO], rds[NLEVSNO];
  // Aerosol travels with the ice and liquid through every split and cascade.
  const bool aer = laer(d);
  double maer[LAKE_NAER][NLEVSNO] = {};
  for (int k = 0; k < NLEVSNO; ++k) {
    dzsno[k] = 0.0; swice[k] = 0.0; swliq[k] = 0.0; tsno[k] = 0.0; rds[k] = 0.0;
  }
  for (int layer_1 = 1; layer_1 <= msno; ++layer_1) {
    int k = layer_1 - 1;
    int j = layer_1 + snl_c + NLEVSNO - 1;
    dzsno[k] = d.dz(c, j);
    swice[k] = d.h2osoi_ice(c, j);
    swliq[k] = d.h2osoi_liq(c, j);
    tsno[k]  = d.t_soisno(c, j);
    rds[k]   = d.snw_rds(c, j);
    if (aer) for (int q = 0; q < LAKE_NAER; ++q) maer[q][k] = lmss(d, q, c, j);
  }

  // ── 1 layer: possibly split into 2 ──
  if (msno == 1) {
    if (dzsno[0] > 0.03 + 2.0 * lsadz) {
      msno = 2;
      dzsno[1] = dzsno[0] / 2.0;
      swice[1] = swice[0] / 2.0;
      swliq[1] = swliq[0] / 2.0;
      tsno[1]  = tsno[0];
      rds[1]   = rds[0];
      dzsno[0] = dzsno[1];
      swice[0] = swice[1];
      swliq[0] = swliq[1];
      for (int q = 0; q < LAKE_NAER; ++q) { maer[q][1] = maer[q][0] / 2.0; maer[q][0] = maer[q][1]; }
    }
  }

  // ── 2+ layers: trim layer 1 to max 0.02+lsadz ──
  if (msno > 1) {
    if (dzsno[0] > 0.02 + lsadz) {
      double drr = dzsno[0] - 0.02 - lsadz;
      double propor = drr / dzsno[0];
      double zwice = propor * swice[0];
      double zwliq = propor * swliq[0];
      double propor_keep = (0.02 + lsadz) / dzsno[0];
      swice[0] *= propor_keep;
      swliq[0] *= propor_keep;
      for (int q = 0; q < LAKE_NAER; ++q) {
        const double zaer = propor * maer[q][0];
        maer[q][0] *= propor_keep;
        maer[q][1] += zaer;
      }
      dzsno[0] = 0.02 + lsadz;
      rds[1] = d.modal_aer
          ? (rds[1] * (swliq[1] + swice[1]) + rds[0] * (zwliq + zwice))
            / (swliq[1] + swice[1] + zwliq + zwice)
          : rds[0];

      double dz_c, wl_c, wi_c, t_c;
      combo(dzsno[1], swliq[1], swice[1], tsno[1],
            drr, zwliq, zwice, tsno[0],
            dz_c, wl_c, wi_c, t_c);
      dzsno[1] = dz_c; swliq[1] = wl_c; swice[1] = wi_c; tsno[1] = t_c;

      // Possibly split layer 2 into 2+3
      if (msno <= 2 && dzsno[1] > 0.07 + 2.0 * lsadz) {
        msno = 3;
        double dtdz = (tsno[0] - tsno[1]) / ((dzsno[0] + dzsno[1]) / 2.0);
        dzsno[2] = dzsno[1] / 2.0;
        swice[2] = swice[1] / 2.0;
        swliq[2] = swliq[1] / 2.0;
        dzsno[1] = dzsno[2];
        swice[1] = swice[2];
        swliq[1] = swliq[2];
        for (int q = 0; q < LAKE_NAER; ++q) { maer[q][2] = maer[q][1] / 2.0; maer[q][1] = maer[q][2]; }
        tsno[2] = tsno[1] - dtdz * dzsno[1] / 2.0;
        if (tsno[2] >= TFRZ) {
          tsno[2] = tsno[1];
        } else {
          tsno[1] = tsno[1] + dtdz * dzsno[1] / 2.0;
        }
        rds[2] = rds[1];
      }
    }
  }

  // ── 3+ layers: trim layer 2 to max 0.05+lsadz ──
  if (msno > 2) {
    if (dzsno[1] > 0.05 + lsadz) {
      double drr = dzsno[1] - 0.05 - lsadz;
      double propor = drr / dzsno[1];
      double zwice = propor * swice[1];
      double zwliq = propor * swliq[1];
      double propor_keep = (0.05 + lsadz) / dzsno[1];
      swice[1] *= propor_keep;
      swliq[1] *= propor_keep;
      for (int q = 0; q < LAKE_NAER; ++q) {
        const double zaer = propor * maer[q][1];
        maer[q][1] *= propor_keep;
        maer[q][2] += zaer;
      }
      dzsno[1] = 0.05 + lsadz;
      rds[2] = d.modal_aer
          ? (rds[2] * (swliq[2] + swice[2]) + rds[1] * (zwliq + zwice))
            / (swliq[2] + swice[2] + zwliq + zwice)
          : rds[1];

      double dz_c, wl_c, wi_c, t_c;
      combo(dzsno[2], swliq[2], swice[2], tsno[2],
            drr, zwliq, zwice, tsno[1],
            dz_c, wl_c, wi_c, t_c);
      dzsno[2] = dz_c; swliq[2] = wl_c; swice[2] = wi_c; tsno[2] = t_c;

      if (msno <= 3 && dzsno[2] > 0.18 + 2.0 * lsadz) {
        msno = 4;
        double dtdz = (tsno[1] - tsno[2]) / ((dzsno[1] + dzsno[2]) / 2.0);
        dzsno[3] = dzsno[2] / 2.0;
        swice[3] = swice[2] / 2.0;
        swliq[3] = swliq[2] / 2.0;
        dzsno[2] = dzsno[3];
        swice[2] = swice[3];
        swliq[2] = swliq[3];
        for (int q = 0; q < LAKE_NAER; ++q) { maer[q][3] = maer[q][2] / 2.0; maer[q][2] = maer[q][3]; }
        tsno[3] = tsno[2] - dtdz * dzsno[2] / 2.0;
        if (tsno[3] >= TFRZ) {
          tsno[3] = tsno[2];
        } else {
          tsno[2] = tsno[2] + dtdz * dzsno[2] / 2.0;
        }
        rds[3] = rds[2];
      }
    }
  }

  // ── 4+ layers: trim layer 3 to max 0.11+lsadz ──
  if (msno > 3) {
    if (dzsno[2] > 0.11 + lsadz) {
      double drr = dzsno[2] - 0.11 - lsadz;
      double propor = drr / dzsno[2];
      double zwice = propor * swice[2];
      double zwliq = propor * swliq[2];
      double propor_keep = (0.11 + lsadz) / dzsno[2];
      swice[2] *= propor_keep;
      swliq[2] *= propor_keep;
      for (int q = 0; q < LAKE_NAER; ++q) {
        const double zaer = propor * maer[q][2];
        maer[q][2] *= propor_keep;
        maer[q][3] += zaer;
      }
      dzsno[2] = 0.11 + lsadz;
      rds[3] = d.modal_aer
          ? (rds[3] * (swliq[3] + swice[3]) + rds[2] * (zwliq + zwice))
            / (swliq[3] + swice[3] + zwliq + zwice)
          : rds[2];

      double dz_c, wl_c, wi_c, t_c;
      combo(dzsno[3], swliq[3], swice[3], tsno[3],
            drr, zwliq, zwice, tsno[2],
            dz_c, wl_c, wi_c, t_c);
      dzsno[3] = dz_c; swliq[3] = wl_c; swice[3] = wi_c; tsno[3] = t_c;

      if (msno <= 4 && dzsno[3] > 0.41 + 2.0 * lsadz) {
        msno = 5;
        double dtdz = (tsno[2] - tsno[3]) / ((dzsno[2] + dzsno[3]) / 2.0);
        dzsno[4] = dzsno[3] / 2.0;
        swice[4] = swice[3] / 2.0;
        swliq[4] = swliq[3] / 2.0;
        dzsno[3] = dzsno[4];
        swice[3] = swice[4];
        swliq[3] = swliq[4];
        for (int q = 0; q < LAKE_NAER; ++q) { maer[q][4] = maer[q][3] / 2.0; maer[q][3] = maer[q][4]; }
        tsno[4] = tsno[3] - dtdz * dzsno[3] / 2.0;
        if (tsno[4] >= TFRZ) {
          tsno[4] = tsno[3];
        } else {
          tsno[3] = tsno[3] + dtdz * dzsno[3] / 2.0;
        }
        rds[4] = rds[3];
      }
    }
  }

  // ── 5 layers: trim layer 4 to max 0.23+lsadz ──
  if (msno > 4) {
    if (dzsno[3] > 0.23 + lsadz) {
      double drr = dzsno[3] - 0.23 - lsadz;
      double propor = drr / dzsno[3];
      double zwice = propor * swice[3];
      double zwliq = propor * swliq[3];
      double propor_keep = (0.23 + lsadz) / dzsno[3];
      swice[3] *= propor_keep;
      swliq[3] *= propor_keep;
      for (int q = 0; q < LAKE_NAER; ++q) {
        const double zaer = propor * maer[q][3];
        maer[q][3] *= propor_keep;
        maer[q][4] += zaer;
      }
      dzsno[3] = 0.23 + lsadz;
      rds[4] = d.modal_aer
          ? (rds[4] * (swliq[4] + swice[4]) + rds[3] * (zwliq + zwice))
            / (swliq[4] + swice[4] + zwliq + zwice)
          : rds[3];

      double dz_c, wl_c, wi_c, t_c;
      combo(dzsno[4], swliq[4], swice[4], tsno[4],
            drr, zwliq, zwice, tsno[3],
            dz_c, wl_c, wi_c, t_c);
      dzsno[4] = dz_c; swliq[4] = wl_c; swice[4] = wi_c; tsno[4] = t_c;
    }
  }

  // ── Update snl and copy working arrays back ──
  d.snl(c) = -msno;
  snl_c = -msno;
  for (int j_f = snl_c + 1; j_f <= 0; ++j_f) {
    int j = j_f + NLEVSNO - 1;
    int k = j_f - snl_c - 1;
    d.dz(c, j)          = dzsno[k];
    d.h2osoi_ice(c, j)  = swice[k];
    d.h2osoi_liq(c, j)  = swliq[k];
    d.t_soisno(c, j)    = tsno[k];
    d.snw_rds(c, j)     = rds[k];
    if (aer) for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, j) = maer[q][k];
  }

  // ── Reset z and zi ──
  for (int j_f = 0; j_f >= snl_c + 1; --j_f) {
    int j    = j_f + NLEVSNO - 1;
    int j_zi = j_f + NLEVSNO;
    d.z(c, j) = d.zi(c, j_zi) - 0.5 * d.dz(c, j);
    d.zi(c, j_zi - 1) = d.zi(c, j_zi) - d.dz(c, j);
  }
}


// ═══════════════════════════════════════════════════════════════════════
// LakeHydrology — Multi-pass host function
// ═══════════════════════════════════════════════════════════════════════

// ELM: LakeHydrologyMod :: LakeHydrology
static void LakeHydrology(LakeHydrologyData &d) {
  const int nc = d.numCols;
  const int np = d.numPatches;
  const double dt = d.dtime;
  const double lsadz = LakeHydrologyData::lsadz;

  // ================================================================
  // Pass 1: begwb + depth integrals (column loop)
  // ================================================================
  Kokkos::parallel_for("LakeHydro_begwb", nc, KOKKOS_LAMBDA(const int c) {
    // ELM snowdp (HydrologyNoDrainage): sampled after LakeTemperature has
    // melted thin snow and before this routine adds the step's snowfall.
    d.snowdp(c) = d.snow_depth(c) * d.frac_sno_eff(c);
    for (int j = NLEVSNO; j < NLEVTOT; ++j) {
      d.begwb(c) += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
      d.h2osoi_liq_depth_intg(c) += d.h2osoi_liq(c, j);
      d.h2osoi_ice_depth_intg(c) += d.h2osoi_ice(c, j);
    }
  });
  Kokkos::fence();

  // ================================================================
  // Pass 2: Precipitation partitioning (patch loop)
  // ================================================================
  Kokkos::parallel_for("LakeHydro_precip", np, KOKKOS_LAMBDA(const int p) {
    int c = d.patchColumn(p);
    int t = d.patchTopounit(p);

    d.qflx_prec_grnd(p) = d.forc_snow(t) + d.forc_rain(t);

    if (d.do_capsnow(c)) {
      d.qflx_snwcp_ice(p) = d.forc_snow(t);
      d.qflx_snwcp_liq(p) = d.forc_rain(t);
      d.qflx_snow_grnd_patch(p) = 0.0;
      d.qflx_rain_grnd(p) = 0.0;
    } else {
      d.qflx_snwcp_ice(p) = 0.0;
      d.qflx_snwcp_liq(p) = 0.0;
      d.qflx_snow_grnd_patch(p) = d.forc_snow(t);
      d.qflx_rain_grnd(p) = d.forc_rain(t);
    }
  });
  Kokkos::fence();

  // ================================================================
  // Pass 3: Snow accumulation + sublimation/dew + col averages
  // ================================================================
  Kokkos::parallel_for("LakeHydro_snow_accum", nc, KOKKOS_LAMBDA(const int c) {
    // Column-level copies from patch (1 pft per lake col, p == c)
    const int p = c; // 1:1 mapping for lakes
    const int t = d.colTopounit(c);

    // Column averages from patch
    double qflx_snow_grnd_col = d.qflx_snow_grnd_patch(p);
    double qflx_rain_grnd_col = d.qflx_rain_grnd(p);

    // ── Step 3: Snow accumulation ──
    double forc_t_c = d.forc_t(t);
    double bifall;
    if (forc_t_c > TFRZ + 2.0) {
      bifall = 50.0 + 1.7 * 17.0 * Kokkos::sqrt(17.0); // 17^1.5
    } else if (forc_t_c > TFRZ - 15.0) {
      double x = forc_t_c - TFRZ + 15.0;
      bifall = 50.0 + 1.7 * x * Kokkos::sqrt(x); // x^1.5
    } else {
      bifall = 50.0;
    }
    double safe_bifall = Kokkos::fmax(bifall, 1.0e-30);

    double dz_snowf = 0.0;
    if (!d.do_capsnow(c)) {
      dz_snowf = qflx_snow_grnd_col / safe_bifall;
    }
    d.snow_depth(c) += dz_snowf * dt;
    d.h2osno(c) += qflx_snow_grnd_col * dt;

    // New node creation
    int snl_before = d.snl(c);
    const int j0 = NLEVSNO - 1;

    if (snl_before == 0 && qflx_snow_grnd_col > 0.0
        && d.snow_depth(c) >= 0.01 + lsadz) {
      d.snl(c) = -1;
      d.dz(c, j0)          = d.snow_depth(c);
      d.z(c, j0)           = -0.5 * d.dz(c, j0);
      d.zi(c, NLEVSNO - 1) = -d.dz(c, j0);
      d.t_soisno(c, j0)    = Kokkos::fmin(TFRZ, forc_t_c);
      d.h2osoi_ice(c, j0)  = d.h2osno(c);
      d.h2osoi_liq(c, j0)  = 0.0;
      d.frac_iceold(c, j0) = 1.0;
      d.snw_rds(c, j0)     = SNW_RDS_MIN;
    } else if (snl_before < 0) {
      // Update existing top snow layer
      int jtop = snl_before + NLEVSNO;
      d.h2osoi_ice(c, jtop) += dt * qflx_snow_grnd_col;
      d.dz(c, jtop) += dz_snowf * dt;
    }

    // ── Step 4: Sublimation and dew ──
    double evap = d.qflx_evap_soi(p);
    double abs_evap = Kokkos::fabs(evap);
    bool has_snow = d.snl(c) < 0;
    int jtop = has_snow ? d.snl(c) + NLEVSNO : j0;
    double ice_jtop = d.h2osoi_ice(c, jtop);
    double liq_jtop = d.h2osoi_liq(c, jtop);
    double total_water = ice_jtop + liq_jtop;
    double t_grnd_c = d.t_grnd(c);
    double t_top_c = d.t_soisno(c, jtop);

    double qflx_evap_grnd_p = 0.0;
    double qflx_sub_snow_p = 0.0;
    double qflx_dew_snow_p = 0.0;
    double qflx_dew_grnd_p = 0.0;

    if (has_snow) {
      if (evap >= 0.0) {
        // Sublimation + liquid evap
        double safe_total = Kokkos::fmax(total_water, 1.0e-30);
        double evap_lim = Kokkos::fmin(evap, total_water / dt);
        qflx_evap_grnd_p = Kokkos::fmax(evap_lim * liq_jtop / safe_total, 0.0);
        qflx_sub_snow_p = evap_lim - qflx_evap_grnd_p;
      } else {
        // Dew/frost
        int snl_f_p = d.snl(c) + 1; // Fortran top layer index
        if (t_grnd_c < TFRZ && t_top_c < TFRZ) {
          qflx_dew_snow_p = abs_evap;
        } else if (snl_f_p < 0 || (t_grnd_c == TFRZ && t_top_c == TFRZ)) {
          qflx_dew_grnd_p = abs_evap;
        }

        // Cap-snow dew handling
        if (d.do_capsnow(c)) {
          d.qflx_snwcp_ice(p) += qflx_dew_snow_p;
          d.qflx_snwcp_liq(p) += qflx_dew_grnd_p;
        }
      }
    } else {
      // No snow
      if (evap >= 0.0) {
        qflx_sub_snow_p = Kokkos::fmin(evap, d.h2osno(c) / dt);
        qflx_evap_grnd_p = evap - qflx_sub_snow_p;
      } else {
        if (t_grnd_c < TFRZ - 0.1) {
          qflx_dew_snow_p = abs_evap;
        } else {
          qflx_dew_grnd_p = abs_evap;
        }
      }

      // h2osno and snow_depth update for no-snow case
      double h2osno_delta;
      if (d.do_capsnow(c)) {
        h2osno_delta = -qflx_sub_snow_p * dt;
        d.qflx_snwcp_ice(p) += qflx_dew_snow_p;
        d.qflx_snwcp_liq(p) += qflx_dew_grnd_p;
      } else {
        h2osno_delta = (-qflx_sub_snow_p + qflx_dew_snow_p) * dt;
      }
      double h2osno_old = d.h2osno(c);
      double h2osno_new = Kokkos::fmax(h2osno_old + h2osno_delta, 0.0);
      double safe_old = Kokkos::fmax(h2osno_old, 1.0e-30);
      double sd_new = (h2osno_old > 0.0)
                       ? d.snow_depth(c) * h2osno_new / safe_old
                       : h2osno_new / LakeHydrologyData::snow_bd;
      d.h2osno(c) = h2osno_new;
      d.snow_depth(c) = sd_new;
    }

    d.qflx_evap_grnd(p) = qflx_evap_grnd_p;
    d.qflx_sub_snow(p) = qflx_sub_snow_p;
    d.qflx_dew_snow(p) = qflx_dew_snow_p;
    d.qflx_dew_grnd(p) = qflx_dew_grnd_p;

    // ── Step 5: Column averages (1 pft per lake col) ──
    // snwcp_ice/liq already updated above
    // (No additional averaging needed since p == c)

    // ── Step 6: frac_sno_eff ──
    d.frac_sno_eff(c) = (d.h2osno(c) > 0.0) ? 1.0 : 0.0;
  });
  Kokkos::fence();

  // ================================================================
  // Pass 4: Snow dynamics (per-column, inline sub-routines)
  // ================================================================
  Kokkos::parallel_for("LakeHydro_snow_physics", nc, KOKKOS_LAMBDA(const int c) {
    // ELM builds filter_shlakesnowc here, before SnowWater, and never
    // rebuilds it this step (CombineSnowLayers takes it inout but leaves
    // it). Step 14 zeroes the empty snow slots of every column IN it.
    d.in_snow_filter(c) = (d.snl(c) < 0) ? 1 : 0;

    // ── Step 7: SnowWater ──
    snowwater_column(c, d);

    // ── Step 8: Soil saturation maintenance ──
    for (int j_f = 1; j_f <= NLEVSOI; ++j_f) {
      int j_soil = j_f - 1;
      int j = j_f + NLEVSNO - 1;
      double vol_j = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                   + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
      d.h2osoi_vol(c, j_soil) = vol_j;
      if (vol_j < d.watsat(c, j_soil)) {
        d.h2osoi_liq(c, j) = (d.watsat(c, j_soil) * d.dz(c, j)
                              - d.h2osoi_ice(c, j) / DENICE) * DENH2O;
      } else if (d.h2osoi_liq(c, j) > d.watsat(c, j_soil) * DENH2O * d.dz(c, j)) {
        d.h2osoi_liq(c, j) = d.watsat(c, j_soil) * DENH2O * d.dz(c, j);
      }
    }

    // ── Step 9: SnowCompaction ──
    snowcompaction_column(c, d);

    // ── Step 10: CombineSnowLayers ──
    combinesnowlayers_column(c, d);

    // ── Step 11: DivideSnowLayers ──
    if (d.snl(c) < 0) {
      dividesnowlayers_column(c, d);
    }
  });
  Kokkos::fence();

  // ================================================================
  // Pass 5: Post-snow cleanup (per-column + patch)
  // ================================================================
  Kokkos::parallel_for("LakeHydro_cleanup", nc, KOKKOS_LAMBDA(const int c) {
    const int p = c;
    const int j0 = NLEVSNO - 1;

    // ── Step 12: Single unfrozen snow layer removal ──
    if (d.snl(c) == -1 && d.h2osoi_ice(c, j0) == 0.0) {
      double heatrem = CPLIQ * d.h2osoi_liq(c, j0) * (d.t_soisno(c, j0) - TFRZ);
      double heat_rate = heatrem / dt;
      double orig_gnet = d.eflx_gnet(p);

      d.eflx_sh_tot(p)    += heat_rate;
      d.eflx_sh_grnd(p)   += heat_rate;
      d.eflx_soil_grnd(p) -= heat_rate;
      d.eflx_gnet(p)       = orig_gnet - heat_rate;
      d.eflx_grnd_lake(p)  = (orig_gnet - heat_rate) - heat_rate;

      d.qflx_sl_top_soil(c) += d.h2osno(c);
      d.snl(c) = 0;
      d.h2osno(c) = 0.0;
      d.snow_depth(c) = 0.0;
    } else {
      // eflx_grnd_lake = eflx_gnet for non-removal columns
      d.eflx_grnd_lake(p) = d.eflx_gnet(p);
    }

    // ── Step 13: Snow melt over unfrozen lake top ──
    if (d.t_lake(c, 0) > TFRZ && d.lake_icefrac(c, 0) == 0.0 && d.snl(c) < 0) {
      double sumsnowice = 0.0;
      double heatsum = 0.0;
      int snl_c = d.snl(c);
      for (int j_f = snl_c + 1; j_f <= 0; ++j_f) {
        int j = j_f + NLEVSNO - 1;
        sumsnowice += d.h2osoi_ice(c, j);
        heatsum += (d.h2osoi_ice(c, j) * CPICE + d.h2osoi_liq(c, j) * CPLIQ)
                   * (TFRZ - d.t_soisno(c, j));
      }
      double heatsum_final = heatsum + sumsnowice * HFUS;
      double heatrem = (d.t_lake(c, 0) - TFRZ) * CPLIQ * DENH2O * d.dz_lake(c, 0)
                       - heatsum_final;

      if (heatrem + DENH2O * d.dz_lake(c, 0) * HFUS > 0.0) {
        d.qflx_snomelt(c)    += d.h2osno(c) / dt;
        d.eflx_snomelt(c)    += d.h2osno(c) * HFUS / dt;
        d.qflx_snow_melt(c)  += d.qflx_snomelt(c);
        d.qflx_sl_top_soil(c) += d.h2osno(c);
        d.h2osno(c) = 0.0;
        d.snow_depth(c) = 0.0;
        d.snl(c) = 0;

        double safe_dz = Kokkos::fmax(d.dz_lake(c, 0), 1.0e-30);
        if (heatrem > 0.0) {
          d.t_lake(c, 0) -= heatrem / (CPLIQ * DENH2O * safe_dz);
        } else {
          d.t_lake(c, 0) = TFRZ;
          d.lake_icefrac(c, 0) = -heatrem / (DENH2O * safe_dz * HFUS);
        }
      }
    }

    // ── Step 14: Zero empty snow layers ──
    // Gated on membership of ELM's snow filter, not on the current snl: a
    // pack that melts out this step (snl -> 0) is still in the filter, and
    // ELM zeroes all its slots. Gating on snl < 0 left them stale (glc lake,
    // Jan-Mar replay, 2026-10-04); harmless to the physics, which reads snow
    // slots only above snl, but not ELM's state.
    int snl_c = d.snl(c);
    if (d.in_snow_filter(c)) {
      for (int j_f = -NLEVSNO + 1; j_f <= 0; ++j_f) {
        int j = j_f + NLEVSNO - 1;
        if (j_f <= snl_c && snl_c > -NLEVSNO) {
          d.h2osoi_ice(c, j) = 0.0;
          d.h2osoi_liq(c, j) = 0.0;
          d.t_soisno(c, j) = 0.0;
          d.dz(c, j) = 0.0;
          d.z(c, j) = 0.0;
          int j_zi = j_f + NLEVSNO - 1;
          if (j_zi >= 0) d.zi(c, j_zi) = 0.0;
        }
      }
    }

    // ── ELM AerosolMod :: AerosolMasses (lakesnowc/lakenosnowc, after
    // LakeHydrology): every snow slot above the pack holds no aerosol, so a
    // slot that later goes live starts clean. Plus the deposition
    // diagnostics, which ELM sets on every column, snow or not. ──
    if (laer(d)) {
      for (int k = 0; k < NLEVSNO; ++k)
        if (k < d.snl(c) + NLEVSNO)
          for (int q = 0; q < LAKE_NAER; ++q) lmss(d, q, c, k) = 0.0;
      d.flx_bc_dep(c) = d.forc_aer(c, 0) + d.forc_aer(c, 1) + d.forc_aer(c, 2);
      d.flx_oc_dep(c) = d.forc_aer(c, 3) + d.forc_aer(c, 4) + d.forc_aer(c, 5);
      double dst = 0.0;
      for (int k = 6; k < 14; ++k) dst += d.forc_aer(c, k);
      d.flx_dst_dep(c) = dst;
    }

    // ── Step 16: Snow diagnostic sums ──
    d.snowice(c) = 0.0;
    d.snowliq(c) = 0.0;
    snl_c = d.snl(c);
    if (snl_c < 0) {
      for (int j_f = snl_c + 1; j_f <= 0; ++j_f) {
        int j = j_f + NLEVSNO - 1;
        d.snowice(c) += d.h2osoi_ice(c, j);
        d.snowliq(c) += d.h2osoi_liq(c, j);
      }
    }
  });
  Kokkos::fence();

  // ================================================================
  // Pass 6: Water balance + diagnostics (per-column)
  // ================================================================
  Kokkos::parallel_for("LakeHydro_waterbal", nc, KOKKOS_LAMBDA(const int c) {
    const int p = c;
    const int t = d.colTopounit(c);
    const int g = d.colGridcell(c);

    // ── Step 17: Ending water balance ──
    d.endwb(c) = d.h2osno(c);
    for (int j = NLEVSNO; j < NLEVTOT; ++j) {
      d.endwb(c) += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
    }
    // Recompute h2osoi_vol
    for (int j_f = 1; j_f <= NLEVGRND; ++j_f) {
      int j_soil = j_f - 1;
      int j = j_f + NLEVSNO - 1;
      d.h2osoi_vol(c, j_soil) = d.h2osoi_liq(c, j) / (d.dz(c, j) * DENH2O)
                               + d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE);
    }

    // ── Step 18: Water balance closure ──
    d.qflx_surf(c) = 0.0;
    d.qflx_drain(c) = 0.0;
    d.qflx_infl(c) = 0.0;

    d.qflx_qrgwl(c) = d.forc_rain(t) + d.forc_snow(t)
                     - d.qflx_evap_tot(p) - d.qflx_snwcp_ice(p)
                     - (d.endwb(c) - d.begwb(c)) / dt
                     + d.qflx_floodg(g);
    d.qflx_floodc(c) = d.qflx_floodg(g);
    d.qflx_runoff(c) = d.qflx_drain(c) + d.qflx_qrgwl(c);
    d.qflx_top_soil(c) = d.qflx_rain_grnd(p) + d.qflx_snomelt(c);

    // ── Step 19: Top-layer diagnostics ──
    int snl_c = d.snl(c);
    if (snl_c < 0) {
      int jtop = snl_c + NLEVSNO;
      d.h2osno_top(c) = d.h2osoi_ice(c, jtop) + d.h2osoi_liq(c, jtop);
    } else {
      // ELM's rebuilt no-snow filter: the grain radius goes with the pack.
      d.h2osno_top(c) = 0.0;
      for (int k = 0; k < NLEVSNO; ++k) d.snw_rds(c, k) = 0.0;
      d.snot_top(c)    = SPVAL;
      d.dTdz_top(c)    = SPVAL;
      d.snw_rds_top(c) = SPVAL;
      d.sno_liq_top(c) = SPVAL;
    }
  });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_LAKE_HYDROLOGY_IMPL_H
