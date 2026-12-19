#ifndef KELM_SNOW_SNICAR_RT_IMPL_H
#define KELM_SNOW_SNICAR_RT_IMPL_H

/// @file SnowSnicarRTImpl.h
/// SNICAR-AD snow radiative transfer: delta-Eddington adding-doubling.
///
/// Port of ELM SnowSnicarMod SNICAR_AD_RT (use_snicar_ad = .true.), clean
/// snow only -- see the scope note in SnowSnicarRTData.h.
///
/// Provenance for the physics:
///   Briegleb & Light (2007), delta-Eddington multiple scattering for the
///   CCSM sea-ice component; Dang et al. (2019) for the SNICAR-AD form.

#include "biogeophys/SnowSnicarRTData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace snicar_detail {

// Gaussian quadrature over zenith angle for the diffuse recalculation of
// rdif/tdif. The delta-Eddington closed form for rdif is biased low and can
// go negative, so ELM integrates rdir/tdir directly over 8 angles instead.
constexpr int NGMAX = 8;

KOKKOS_INLINE_FUNCTION double difgauspt(int i) {
  const double v[NGMAX] = {0.9894009, 0.9445750, 0.8656312, 0.7554044,
                           0.6178762, 0.4580168, 0.2816036, 0.0950125};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double difgauswt(int i) {
  const double v[NGMAX] = {0.0271525, 0.0622535, 0.0951585, 0.1246290,
                           0.1495960, 0.1691565, 0.1826034, 0.1894506};
  return v[i];
}

// Shape-factor coefficients for non-spherical grains (He et al.). Index runs
// over the seven tabulated wavelengths the band interpolation samples.
KOKKOS_INLINE_FUNCTION double g_b0(int i) {
  const double v[7] = {9.76029E-01, 9.67798E-01, 1.00111E+00, 1.00224E+00,
                       9.64295E-01, 9.97475E-01, 9.97475E-01};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_b1(int i) {
  const double v[7] = {5.21042E-01, 4.96181E-01, 1.83711E-01, 1.37082E-01,
                       5.50598E-02, 8.48743E-02, 8.48743E-02};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_b2(int i) {
  const double v[7] = {-2.66792E-04, 1.14088E-03, 2.37011E-04, -2.35905E-04,
                       8.40449E-04, -4.71484E-04, -4.71484E-04};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_c0(int i) {
  const double v[7] = {7.938904E-1, 8.030084E-1, 8.513932E-1, 8.692241E-1,
                       7.085850E-1, 6.412701E-1, 6.412701E-1};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_c1(int i) {
  const double v[7] = {-3.987320E-1, -3.723287E-1, -3.924784E-1, -3.259404E-1,
                       4.429054E-2, -1.726586E-1, -1.726586E-1};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_c2(int i) {
  const double v[7] = {1.349959E-1, 1.115697E-1, 9.853958E-2, 5.557793E-2,
                       -1.233493E-1, 0.0, 0.0};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_p0(int i) {
  const double v[7] = {5.292852E-1, 5.425909E-1, 5.601598E-1, 6.023407E-1,
                       6.473899E-1, 4.634944E-1, 4.634944E-1};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_p1(int i) {
  const double v[7] = {1.140557E-1, 1.143152E-1, 1.143814E-1, 1.071238E-1,
                       1.353873E-1, 1.914431E-1, 1.914431E-1};
  return v[i];
}
KOKKOS_INLINE_FUNCTION double g_F07_p2(int i) {
  const double v[7] = {3.165543E-3, 2.014810E-3, 1.780838E-3, 6.987734E-4,
                       -1.882932E-2, -2.277872E-2, -2.277872E-2};
  return v[i];
}

// Spectral weights for the 5-band scheme, snicar_atm_type = 'default'. Band 0
// is the whole visible and carries weight 1; bands 1-4 partition the NIR.
KOKKOS_INLINE_FUNCTION double flx_wgt(int bnd, int flg_slr_in) {
  const double dir[NUMRAD_SNW] = {1.0, 0.49352158521175, 0.18099494230665,
                                  0.12094898498813, 0.20453448749347};
  const double dif[NUMRAD_SNW] = {1.0, 0.58581507618433, 0.20156903770812,
                                  0.10917889346386, 0.10343699264369};
  return (flg_slr_in == FLG_SLR_DIRECT) ? dir[bnd] : dif[bnd];
}

/// Band-dependent linear interpolation of the two shape terms onto the band
/// centre. The sample wavelengths and targets are ELM's, verbatim.
KOKKOS_INLINE_FUNCTION
void shape_interp(int bnd, const double *Cg, const double *F07,
                  double &g_Cg_intp, double &gg_F07_intp) {
  int lo, hi;
  double w0, w1, target;
  switch (bnd) {
    case 0: lo = 0; hi = 1; w0 = 0.475; w1 = 1.055; target = 0.50; break;
    case 1: lo = 0; hi = 1; w0 = 0.475; w1 = 1.055; target = 0.85; break;
    case 2: lo = 1; hi = 2; w0 = 1.055; w1 = 1.655; target = 1.10; break;
    case 3: lo = 1; hi = 2; w0 = 1.055; w1 = 1.655; target = 1.35; break;
    default: lo = 4; hi = 5; w0 = 3.00;  w1 = 3.75;  target = 3.25; break;
  }
  const double f = (target - w0) / (w1 - w0);
  g_Cg_intp   = (Cg[hi]  - Cg[lo])  * f + Cg[lo];
  gg_F07_intp = (F07[hi] - F07[lo]) * f + F07[lo];
}

} // namespace snicar_detail


/// 0-based index of a grain radius [um] on the BC enhancement table. ELM's
/// radius is an integer, so its divisions truncate; its nint() does nothing.
// ELM: SnowSnicarMod :: SNICAR_AD_RT (idx_bcint_icerds)
KOKKOS_INLINE_FUNCTION
int BcIntIceIndex(const int snw_rds) {
  int idx;
  if (snw_rds < 125)      idx = snw_rds / 50;
  else if (snw_rds < 175) idx = 2;
  else                    idx = snw_rds / 250 + 2;
  if (idx < 1)          idx = 1;
  if (idx > NICE_BCINT) idx = NICE_BCINT;
  return idx - 1;
}

/// Run SNICAR-AD for one column. Writes albout(c,:) and flx_abs(c,:,:).
// ELM: SnowSnicarMod :: SNICAR_AD_RT
KOKKOS_INLINE_FUNCTION
void SnicarAdRtColumn(const int c, const SnicarData &d,
                      const SnicarOptics &opt) {
  using namespace snicar_detail;

  constexpr double c0 = 0.0, c1 = 1.0, c3 = 3.0, c4 = 4.0, c6 = 6.0;
  constexpr double cp01 = 0.01, cp5 = 0.5, cp75 = 0.75, c1p5 = 1.5;
  constexpr double trmin = 0.001, argmax = 10.0, puny = 1.0e-11;
  constexpr double mu_75 = 0.2588;   // cos(75 deg)
  constexpr double sza_a0 = 0.085730, sza_a1 = -0.630883, sza_a2 = 1.303723;
  constexpr double sza_b0 = 1.467291, sza_b1 = -3.338043, sza_b2 = 6.807489;
  const double pi = Kokkos::numbers::pi_v<double>;

  const double coszen = d.coszen(c);
  const double h2osno = d.h2osno(c);

  // No sun, or no snow at all: albedo is zero, and nothing is absorbed.
  if (!(coszen > c0) || !(h2osno > c0)) {
    d.albout(c, 0) = c0;
    d.albout(c, 1) = c0;
    for (int i = 0; i <= NLEVSNO; ++i)
      for (int b = 0; b < NUMRAD; ++b) d.flx_abs(c, i, b) = c0;
    return;
  }

  for (int i = 0; i <= NLEVSNO; ++i)
    for (int b = 0; b < NUMRAD; ++b) d.flx_abs(c, i, b) = c0;

  // Sun but only a trace of snow: hand back the underlying surface albedo.
  if (h2osno < MIN_SNW) {
    d.albout(c, 0) = d.albsfc(c, 0);
    d.albout(c, 1) = d.albsfc(c, 1);
    return;
  }

  // ── Local snowpack ───────────────────────────────────────────────
  // Slots are ELM-ordered: index NLEVSNO-1 is soil-adjacent (ELM's layer 0),
  // and snl_top is the first slot holding real snow.
  double h2o_liq[NLEVSNO], h2o_ice[NLEVSNO];
  int    rds[NLEVSNO];
  int    snl_top;
  int    flg_nosnl;
  const int snl_btm = NLEVSNO - 1;

  if (d.snl(c) > -1) {
    // Snow mass with no snow layer yet. ELM invents a single layer carrying
    // the whole mass at the fresh-snow radius, and puts the absorbed energy
    // in that fictitious layer -- SurfaceRadiation is written to cope, and
    // if a layer appears before then the energy lands correctly.
    flg_nosnl = 1;
    snl_top = snl_btm;
    for (int i = 0; i < NLEVSNO; ++i) {
      h2o_liq[i] = c0; h2o_ice[i] = c0; rds[i] = 0;
    }
    h2o_ice[snl_btm] = h2osno;
    h2o_liq[snl_btm] = c0;
    rds[snl_btm]     = static_cast<int>(Kokkos::round(SNW_RDS_MIN));
  } else {
    flg_nosnl = 0;
    snl_top = NLEVSNO + d.snl(c);
    for (int i = 0; i < NLEVSNO; ++i) {
      h2o_liq[i] = d.h2osno_liq(c, i);
      h2o_ice[i] = d.h2osno_ice(c, i);
      // ELM passes nint(snw_rds) -- the table axis is integer microns.
      rds[i] = static_cast<int>(Kokkos::round(d.snw_rds(c, i)));
    }
  }

  // fineTOP: the snow seen by the sun is the mass per unit slope area.
  // A pack with no layers scales only the invented layer, a layered pack
  // every slot, as ELM does.
  // The aerosol path scales with the snow: ELM forms it as
  // L_aer = L_snw * mss_cnc_aer from the scaled L_snw, so aer_scale carries
  // the same cos(slope) into d.mss_aer (an aerosol mass, not a concentration).
  // ELM: SnowSnicarMod :: SNICAR_AD_RT (use_finetop_rad block; L_aer)
  double aer_scale[NLEVSNO];
  for (int i = 0; i < NLEVSNO; ++i) aer_scale[i] = c1;
  if (d.use_finetop) {
    const double cs = d.cos_slope(c);
    if (flg_nosnl == 1) {
      h2o_liq[snl_btm] = h2o_liq[snl_btm] * cs;
      h2o_ice[snl_btm] = h2o_ice[snl_btm] * cs;
      aer_scale[snl_btm] = cs;
    } else {
      for (int i = 0; i < NLEVSNO; ++i) {
        h2o_liq[i] = h2o_liq[i] * cs;
        h2o_ice[i] = h2o_ice[i] * cs;
        aer_scale[i] = cs;
      }
    }
  }

  const double exp_min = Kokkos::exp(-argmax);
  const double mu_not  = Kokkos::fmax(coszen, cp01);

  double albout_lcl[NUMRAD_SNW];
  double flx_abs_lcl[NLEVSNO + 1][NUMRAD_SNW];
  for (int i = 0; i <= NLEVSNO; ++i)
    for (int b = 0; b < NUMRAD_SNW; ++b) flx_abs_lcl[i][b] = c0;

  // ── Loop over the five SNICAR bands ──────────────────────────────
  for (int bnd = 0; bnd < NUMRAD_SNW; ++bnd) {

    double tau_star[NLEVSNO], omega_star[NLEVSNO], g_star[NLEVSNO];

    for (int i = snl_top; i <= snl_btm; ++i) {
      const int ri = rds[i] - SNW_RDS_MIN_TBL;

      double ss_alb, asm_prm, ext_cff;
      if (d.flg_slr_in == FLG_SLR_DIRECT) {
        ss_alb  = opt.ss_alb_drc(bnd, ri);
        asm_prm = opt.asm_prm_drc(bnd, ri);
        ext_cff = opt.ext_cff_mss_drc(bnd, ri);
      } else {
        ss_alb  = opt.ss_alb_dfs(bnd, ri);
        asm_prm = opt.asm_prm_dfs(bnd, ri);
        ext_cff = opt.ext_cff_mss_dfs(bnd, ri);
      }

      // Non-spherical grain correction. ELM's default shape is a hexagonal
      // plate, so this is the live path, not the sphere shortcut.
      if (d.snow_shape > SNOW_SHAPE_SPHERE) {
        double Cg[7], F07[7];
        double diam_ice, AR_tmp, fs_ratio;
        bool   use_log_form;

        if (d.snow_shape == SNOW_SHAPE_SPHEROID) {
          diam_ice = 2.0 * rds[i];
          fs_ratio = 0.929 / 0.788;
          AR_tmp   = 0.5;
          use_log_form = false;
        } else if (d.snow_shape == SNOW_SHAPE_HEXAGONAL_PLATE) {
          diam_ice = 2.0 * rds[i];
          fs_ratio = 0.788 / 0.788;
          AR_tmp   = 2.5;
          use_log_form = true;
        } else {  // Koch snowflake
          diam_ice = 2.0 * rds[i] / 0.544;
          fs_ratio = 0.712 / 0.788;
          AR_tmp   = 2.5;
          use_log_form = true;
        }

        for (int k = 0; k < 7; ++k) {
          Cg[k] = g_b0(k) * Kokkos::pow(fs_ratio, g_b1(k))
                          * Kokkos::pow(diam_ice, g_b2(k));
          F07[k] = use_log_form
              ? (g_F07_p0(k) + g_F07_p1(k) * Kokkos::log(AR_tmp)
                             + g_F07_p2(k) * Kokkos::pow(Kokkos::log(AR_tmp), 2.0))
              : (g_F07_c0(k) + g_F07_c1(k) * AR_tmp
                             + g_F07_c2(k) * AR_tmp * AR_tmp);
        }

        double g_Cg_intp, gg_F07_intp;
        shape_interp(bnd, Cg, F07, g_Cg_intp, gg_F07_intp);
        const double g_ice_F07 =
            gg_F07_intp + (c1 - gg_F07_intp) / ss_alb / 2.0;
        asm_prm = g_ice_F07 * g_Cg_intp;
      }

      // ELM's ceiling on the asymmetry parameter. NOT exercised by the
      // 1x1_glc reference -- perturbing it there changes nothing -- so it is
      // carried for fidelity, not because it has been validated.
      if (asm_prm > 0.99) asm_prm = 0.99;

      // ── Weighted-Mie mixing over snow + the eight aerosol species ──
      // ELM SnowSnicarMod.F90:2714-2739. tau adds; omega is tau-weighted; g
      // is tau*omega-weighted. d.mss_aer * aer_scale is ELM's L_aer (the
      // concentration round trip cancels -- see SnowSnicarRTData.h).
      const double L_snw   = h2o_ice[i] + h2o_liq[i];
      const double tau_snw = L_snw * ext_cff;

      double tau_sum = c0, omega_sum = c0, g_sum = c0;
      // ELM zeroes the aerosol in the two deepest NIR bands of the 5-band
      // scheme (SnowSnicarMod.F90, band loop: "if numrad_snw == 5 and
      // bnd_idx == 4 or 5, mss_cnc_aer_lcl = 0"), i.e. 0-based bands 3-4.
      // Including it there brightened kELM's NIR snow albedo: in those
      // bands ice absorbs strongly and dust mostly scatters.
      const int naer_bnd = (bnd >= 3) ? 0 : NAER_SNW;
      for (int j = 0; j < naer_bnd; ++j) {
        if (!DO_SNO_OC && (j == 2 || j == 3)) continue;   // OC: see SnowSnicarRTData.h
        // Plain `i`: everything in SnicarData is ELM-ordered (slot
        // NLEVSNO-1 soil-adjacent), the same index h2o_ice and rds use. The
        // H7 reflection happens once, where naturalCol's mss_* are copied
        // into mss_aer -- not here.
        // BC inside the grains (species 0) absorbs more, by grain size.
        const double ext_aer = (j == 0)
            ? opt.ext_cff_mss_aer(j, bnd) * opt.bcint_enh(BcIntIceIndex(rds[i]), bnd)
            : opt.ext_cff_mss_aer(j, bnd);
        const double tau_aer = d.mss_aer(c, i, j) * aer_scale[i] * ext_aer;
        const double ss_aer = opt.ss_alb_aer(j, bnd);
        tau_sum   += tau_aer;
        omega_sum += tau_aer * ss_aer;
        g_sum     += tau_aer * ss_aer * opt.asm_prm_aer(j, bnd);
      }

      const double tau = tau_sum + tau_snw;
      // tau is strictly positive here: this loop only runs over live snow
      // layers, where L_snw > 0 and ext_cff > 0.
      const double omega = (omega_sum + ss_alb * tau_snw) / tau;
      const double g     = (g_sum + asm_prm * ss_alb * tau_snw)
                         / (tau * omega);

      // Delta transformation (always on for snow).
      g_star[i]     = g / (c1 + g);
      omega_star[i] = ((c1 - g * g) * omega) / (c1 - omega * g * g);
      tau_star[i]   = (c1 - omega * g * g) * tau;
    }

    // ── Adding-doubling solution ───────────────────────────────────
    const int itf_btm = snl_btm + 1;   // bottom interface (ground)

    double trndir[NLEVSNO + 1], trntdr[NLEVSNO + 1], trndif[NLEVSNO + 1];
    double rupdir[NLEVSNO + 1], rupdif[NLEVSNO + 1], rdndif[NLEVSNO + 1];
    double rdir[NLEVSNO], rdif_a[NLEVSNO], rdif_b[NLEVSNO];
    double tdir[NLEVSNO], tdif_a[NLEVSNO], tdif_b[NLEVSNO], trnlay[NLEVSNO];

    for (int i = snl_top; i <= itf_btm; ++i) {
      trndir[i] = c0; trntdr[i] = c0; trndif[i] = c0;
      rupdir[i] = c0; rupdif[i] = c0; rdndif[i] = c0;
    }
    trndir[snl_top] = c1;
    trntdr[snl_top] = c1;
    trndif[snl_top] = c1;
    rdndif[snl_top] = c0;

    for (int i = snl_top; i <= snl_btm; ++i) {
      rdir[i] = c0; rdif_a[i] = c0; rdif_b[i] = c0;
      tdir[i] = c0; tdif_a[i] = c0; tdif_b[i] = c0; trnlay[i] = c0;

      // Only solve a layer if enough radiation reaches the interface above.
      if (trntdr[i] > trmin) {
        const double ts = tau_star[i];
        const double ws = omega_star[i];
        const double gs = g_star[i];

        const double lm = Kokkos::sqrt(c3 * (c1 - ws) * (c1 - ws * gs));
        const double ue = c1p5 * (c1 - ws * gs) / lm;
        const double extins = Kokkos::fmax(exp_min, Kokkos::exp(-lm * ts));
        const double ne = ((ue + c1) * (ue + c1) / extins)
                        - ((ue - c1) * (ue - c1) * extins);

        rdif_a[i] = (ue * ue - c1) * (c1 / extins - extins) / ne;
        tdif_a[i] = c4 * ue / ne;

        trnlay[i] = Kokkos::fmax(exp_min, Kokkos::exp(-ts / mu_not));

        double alp = cp75 * ws * mu_not
                   * ((c1 + gs * (c1 - ws)) / (c1 - lm * lm * mu_not * mu_not));
        double gam = cp5 * ws
                   * ((c1 + c3 * gs * (c1 - ws) * mu_not * mu_not)
                      / (c1 - lm * lm * mu_not * mu_not));
        double apg = alp + gam;
        double amg = alp - gam;

        rdir[i] = apg * rdif_a[i] + amg * (tdif_a[i] * trnlay[i] - c1);
        tdir[i] = apg * tdif_a[i]
                + (amg * rdif_a[i] - apg + c1) * trnlay[i];

        // Re-derive rdif/tdif by direct angular integration -- the closed
        // form above is biased low and can go negative.
        const double R1 = rdif_a[i];
        const double T1 = tdif_a[i];
        double swt = c0, smr = c0, smt = c0;
        for (int ng = 0; ng < NGMAX; ++ng) {
          const double mu  = difgauspt(ng);
          const double gwt = difgauswt(ng);
          swt += mu * gwt;
          const double trn = Kokkos::fmax(exp_min, Kokkos::exp(-ts / mu));
          alp = cp75 * ws * mu
              * ((c1 + gs * (c1 - ws)) / (c1 - lm * lm * mu * mu));
          gam = cp5 * ws
              * ((c1 + c3 * gs * (c1 - ws) * mu * mu)
                 / (c1 - lm * lm * mu * mu));
          apg = alp + gam;
          amg = alp - gam;
          const double rdr = apg * R1 + amg * T1 * trn - amg;
          const double tdr = apg * T1 + amg * R1 * trn - apg * trn + trn;
          smr += mu * rdr * gwt;
          smt += mu * tdr * gwt;
        }
        rdif_a[i] = smr / swt;
        tdif_a[i] = smt / swt;

        rdif_b[i] = rdif_a[i];   // homogeneous layer
        tdif_b[i] = tdif_a[i];
      }

      const double refkm1 = c1 / (c1 - rdndif[i] * rdif_a[i]);
      const double tdrrdir = trndir[i] * rdir[i];
      const double tdndif  = trntdr[i] - trndir[i];
      trndir[i + 1] = trndir[i] * trnlay[i];
      trntdr[i + 1] = trndir[i] * tdir[i]
                    + (tdndif + tdrrdir * rdndif[i]) * refkm1 * tdif_a[i];
      rdndif[i + 1] = rdif_b[i]
                    + (tdif_b[i] * rdndif[i] * refkm1 * tdif_a[i]);
      trndif[i + 1] = trndif[i] * refkm1 * tdif_a[i];
    }

    // Underlying ground: visible albedo for band 0, NIR for the rest.
    const double alb_grnd = (bnd == 0) ? d.albsfc(c, 0) : d.albsfc(c, 1);
    rupdir[itf_btm] = alb_grnd;
    rupdif[itf_btm] = alb_grnd;

    for (int i = snl_btm; i >= snl_top; --i) {
      const double refkp1 = c1 / (c1 - rdif_b[i] * rupdif[i + 1]);
      rupdir[i] = rdir[i]
                + (trnlay[i] * rupdir[i + 1]
                   + (tdir[i] - trnlay[i]) * rupdif[i + 1]) * refkp1 * tdif_b[i];
      rupdif[i] = rdif_a[i] + tdif_a[i] * rupdif[i + 1] * refkp1 * tdif_b[i];
    }

    // Net down-minus-up flux at each interface.
    double dftmp[NLEVSNO + 1];
    for (int i = snl_top; i <= itf_btm; ++i) {
      const double refk = c1 / (c1 - rdndif[i] * rupdif[i]);
      double v;
      if (d.flg_slr_in == FLG_SLR_DIRECT) {
        v = trndir[i]
          + (trntdr[i] - trndir[i]) * (c1 - rupdif[i]) * refk
          -  trndir[i] * rupdir[i]  * (c1 - rdndif[i]) * refk;
      } else {
        v = trndif[i] * (c1 - rupdif[i]) * refk;
      }
      if (v < puny) v = c0;
      dftmp[i] = v;
    }

    albout_lcl[bnd] = (d.flg_slr_in == FLG_SLR_DIRECT) ? rupdir[snl_top]
                                                       : rupdif[snl_top];

    for (int i = snl_top; i <= snl_btm; ++i)
      flx_abs_lcl[i][bnd] = dftmp[i] - dftmp[i + 1];

    flx_abs_lcl[itf_btm][bnd] = dftmp[itf_btm];   // absorbed by the ground

    if (flg_nosnl == 1) {
      flx_abs_lcl[snl_btm][bnd] = dftmp[snl_btm] - dftmp[itf_btm];
      flx_abs_lcl[itf_btm][bnd] = dftmp[itf_btm];
    }

    for (int i = snl_top; i <= itf_btm; ++i)
      if (flx_abs_lcl[i][bnd] < c0) flx_abs_lcl[i][bnd] = c0;
  }

  // ── Collapse five bands onto visible + NIR ───────────────────────
  double wgt_sum = c0;
  for (int b = NIR_BND_BGN; b <= NIR_BND_END; ++b)
    wgt_sum += flx_wgt(b, d.flg_slr_in);

  d.albout(c, 0) = albout_lcl[0];
  {
    double s = c0;
    for (int b = NIR_BND_BGN; b <= NIR_BND_END; ++b)
      s += flx_wgt(b, d.flg_slr_in) * albout_lcl[b];
    d.albout(c, 1) = s / wgt_sum;
  }

  for (int i = snl_top; i <= NLEVSNO; ++i) {
    d.flx_abs(c, i, 0) = flx_abs_lcl[i][0];
    double s = c0;
    for (int b = NIR_BND_BGN; b <= NIR_BND_END; ++b)
      s += flx_wgt(b, d.flg_slr_in) * flx_abs_lcl[i][b];
    d.flx_abs(c, i, 1) = s / wgt_sum;
  }

  // High solar zenith correction to the NIR direct albedo (SZA > 75 deg).
  if (mu_not < mu_75 && d.flg_slr_in == FLG_SLR_DIRECT) {
    const double sza_c1 = sza_a0 + sza_a1 * mu_not + sza_a2 * mu_not * mu_not;
    const double sza_c0 = sza_b0 + sza_b1 * mu_not + sza_b2 * mu_not * mu_not;
    const double sza_factor =
        sza_c1 * (Kokkos::log10(static_cast<double>(rds[snl_top])) - c6) + sza_c0;
    const double flx_sza_adjust = d.albout(c, 1) * (sza_factor - c1) * wgt_sum;
    d.albout(c, 1) *= sza_factor;
    d.flx_abs(c, snl_top, 1) -= flx_sza_adjust;
  }
}


/// Dispatch SNICAR-AD over all columns.
// ELM: SnowSnicarMod :: SNICAR_AD_RT (column dispatch)
inline void SnicarAdRt(const SnicarData &d, const SnicarOptics &opt) {
  Kokkos::parallel_for("SNICAR_AD_RT", d.numCols,
      KOKKOS_LAMBDA(const int c) { SnicarAdRtColumn(c, d, opt); });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_SNOW_SNICAR_RT_IMPL_H
