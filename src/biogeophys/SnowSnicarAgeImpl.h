#ifndef KELM_SNOW_SNICAR_AGE_IMPL_H
#define KELM_SNOW_SNICAR_AGE_IMPL_H

/// @file SnowSnicarAgeImpl.h
/// Snow effective grain radius evolution -- port of ELM SnowAge_grain.
///
/// Three contributions, summed:
///   1. Dry aging (vapour redistribution). Flanner & Zender (2006); the
///      microphysics is pre-fitted into a (T, dT/dz, density) lookup table,
///      so what is ported here is the table index arithmetic plus
///          dr/dt = drdt0 * (tau / (dr_fresh + tau))^(1/kappa)
///   2. Wet aging (liquid water redistribution). Brun (1989).
///   3. Re-freezing, which is assumed to clump into a large fixed radius.
///
/// The new radius is a MASS-WEIGHTED MEAN over old, fresh and re-frozen snow,
/// not just the aged value -- fresh snowfall resets the top layer toward
/// SNW_RDS_MIN, which is what keeps a snowing column bright.

#include "biogeophys/SnowSnicarAgeData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Advance grain radius for one column over one timestep.
// ELM: SnowSnicarMod :: SnowAge_grain
KOKKOS_INLINE_FUNCTION
void SnowAgeGrainColumn(const int c, const SnowAgeData &d,
                        const SnowAgeTables &t) {
  const double pi = Kokkos::numbers::pi_v<double>;
  const double dtime = d.dtime;

  const int flag = d.filt_flag(c);

  // Outside both of ELM's filters: not this routine's column at all. Such a
  // column can still be carrying snow mass, so this must be a hard skip and
  // not a snl or h2osno test.
  if (flag == 0) return;

  // nosnowc: snow mass but no layer yet. Reset to the fresh radius so the
  // layer, when it forms, starts bright.
  if (flag == 2) {
    if (d.h2osno(c) > 0.0) d.snw_rds(c, NLEVSNO - 1) = SNW_RDS_MIN;
    return;
  }

  const int snl = d.snl(c);

  const int snl_top = NLEVSNO + snl;      // first slot holding real snow
  const int snl_btm = NLEVSNO - 1;        // soil-adjacent slot
  const double frac_sno = d.frac_sno(c);

  for (int i = snl_top; i <= snl_btm; ++i) {
    const double liq = d.h2osoi_liq(c, i);
    const double ice = d.h2osoi_ice(c, i);
    const double h2osno_lyr = liq + ice;

    // Effective (snow-covered) layer thickness. ELM scales dz by frac_sno
    // here, so a partly covered layer ages as the thinner column it is.
    const double cdz = frac_sno * d.dz(c, i);

    // ── Temperature gradient across the layer ──
    // The bottom snow layer reaches into the first soil layer, which is why
    // t_soisno carries NLEVSNO+1 slots.
    double t_snotop, t_snobtm;
    const double dz_i = d.dz(c, i);
    {
      const double dz_dn = d.dz(c, i + 1);   // slot NLEVSNO is the soil layer
      t_snobtm = (d.t_soisno(c, i + 1) * dz_i + d.t_soisno(c, i) * dz_dn)
               / (dz_i + dz_dn);
    }
    if (i == snl_top) {
      t_snotop = d.t_soisno(c, snl_top);
    } else {
      const double dz_up = d.dz(c, i - 1);
      t_snotop = (d.t_soisno(c, i - 1) * dz_i + d.t_soisno(c, i) * dz_up)
               / (dz_i + dz_up);
    }

    const double dTdz = Kokkos::fabs((t_snotop - t_snobtm) / cdz);

    // ── Lookup table indices ──
    // Floor of 50 kg/m3 because that is where the density axis starts; below
    // it the index would go negative.
    double rhos = h2osno_lyr / cdz;
    rhos = Kokkos::fmax(50.0, rhos);

    int T_idx    = static_cast<int>(Kokkos::round((d.t_soisno(c, i) - 223.0) / 5.0));
    int Tgrd_idx = static_cast<int>(Kokkos::round(dTdz / 10.0));
    int rhos_idx = static_cast<int>(Kokkos::round((rhos - 50.0) / 50.0));

    // ELM computes these 1-based and clamps to [1, idx_*_max]; these are the
    // same clamps expressed 0-based.
    if (T_idx    < 0)                 T_idx    = 0;
    if (T_idx    > IDX_T_MAX - 1)     T_idx    = IDX_T_MAX - 1;
    if (Tgrd_idx < 0)                 Tgrd_idx = 0;
    if (Tgrd_idx > IDX_TGRD_MAX - 1)  Tgrd_idx = IDX_TGRD_MAX - 1;
    if (rhos_idx < 0)                 rhos_idx = 0;
    if (rhos_idx > IDX_RHOS_MAX - 1)  rhos_idx = IDX_RHOS_MAX - 1;

    const double bst_tau   = t.tau(T_idx, Tgrd_idx, rhos_idx);
    const double bst_kappa = t.kappa(T_idx, Tgrd_idx, rhos_idx);
    const double bst_drdt0 = t.drdt0(T_idx, Tgrd_idx, rhos_idx);

    // ── 1. Dry aging ──
    double dr_fresh = d.snw_rds(c, i) - SNW_RDS_MIN;
    // ELM's MODAL_AER guard. It also aborts on dr_fresh < -1e-8, which a
    // device kernel cannot; the radius is floored at SNW_RDS_MIN below.
    if (d.modal_aer && Kokkos::fabs(dr_fresh) < 1.0e-8) dr_fresh = 0.0;
    double dr = (bst_drdt0
                 * Kokkos::pow(bst_tau / (dr_fresh + bst_tau), 1.0 / bst_kappa))
              * (dtime / 3600.0);

    // ── 2. Wet aging ──
    // Capped at 0.1: Brun's fit is not meant to extrapolate to slush.
    const double frc_liq = Kokkos::fmin(0.1, liq / h2osno_lyr);
    const double dr_wet = 1.0e18
        * (dtime * (C2_LIQ_BRUN89 * frc_liq * frc_liq * frc_liq)
           / (4.0 * pi * d.snw_rds(c, i) * d.snw_rds(c, i)));
    dr += dr_wet;

    // ELM's flg_snoage_scl / xdrdt scaling is off by default and xdrdt is
    // 1.0, so the branch is a no-op and is not carried.

    // ── 3. Mass-weighted blend of old, fresh and re-frozen snow ──
    const double newsnow = (d.do_capsnow(c) != 0)
        ? Kokkos::fmax(0.0, d.qflx_snwcp_ice(c) * dtime)
        : Kokkos::fmax(0.0, d.qflx_snow_grnd(c) * dtime);

    const double refrzsnow = Kokkos::fmax(0.0, d.qflx_snofrz_lyr(c, i) * dtime);

    double frc_refrz   = refrzsnow / h2osno_lyr;
    // Only the top layer receives snowfall.
    double frc_newsnow = (i == snl_top) ? (newsnow / h2osno_lyr) : 0.0;
    double frc_oldsnow;
    if ((frc_refrz + frc_newsnow) > 1.0) {
      frc_refrz   = frc_refrz / (frc_refrz + frc_newsnow);
      frc_newsnow = 1.0 - frc_refrz;
      frc_oldsnow = 0.0;
    } else {
      frc_oldsnow = 1.0 - frc_refrz - frc_newsnow;
    }

    double rds_new = (d.snw_rds(c, i) + dr) * frc_oldsnow
                   + SNW_RDS_MIN   * frc_newsnow
                   + SNW_RDS_REFRZ * frc_refrz;

    if (rds_new < SNW_RDS_MIN) rds_new = SNW_RDS_MIN;
    if (rds_new > SNW_RDS_MAX) rds_new = SNW_RDS_MAX;
    d.snw_rds(c, i) = rds_new;

    if (i == snl_top) {
      d.snot_top(c)    = d.t_soisno(c, i);
      d.dTdz_top(c)    = dTdz;
      d.snw_rds_top(c) = rds_new;
      d.sno_liq_top(c) = liq / h2osno_lyr;
    }
  }
}


/// Dispatch grain aging over all columns.
// ELM: SnowSnicarMod :: SnowAge_grain (column dispatch)
inline void SnowAgeGrain(const SnowAgeData &d, const SnowAgeTables &t) {
  Kokkos::parallel_for("SnowAge_grain", d.numCols,
      KOKKOS_LAMBDA(const int c) { SnowAgeGrainColumn(c, d, t); });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_SNOW_SNICAR_AGE_IMPL_H
