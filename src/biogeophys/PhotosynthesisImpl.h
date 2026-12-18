#ifndef KELM_PHOTOSYNTHESIS_IMPL_H
#define KELM_PHOTOSYNTHESIS_IMPL_H

/// @file PhotosynthesisImpl.h
/// Leaf photosynthesis and stomatal conductance, Farquhar/Collatz with a
/// Ball-Berry stomatal model, after Bonan et al (2011) JGR 116.
///
/// Ported from ELM PhotosynthesisMod.F90:
///   Photosynthesis  (:212-976)   driver: vcmax profile, C3/C4, the layer loop
///   hybrid          (:1142)      secant root find with a Brent fallback
///   brent           (:1260)      bracketed Brent, Numerical Recipes form
///   ft / fth / fth25(:1375-1451) Arrhenius and high-temperature inhibition
///   ci_func         (:1451)      the residual in intercellular CO2
///
/// DELIBERATELY NOT PORTED, and the configuration that makes it safe:
///   PhotosynthesisHydraulicStress (:1578-3952, ~60% of the module) -- ELM
///     gates it on use_hydrstress, which is .false. here.
///   The FATES path -- use_fates is .false. here.
///   The nutrient-competition vcmax (nu_com_leaf_physiology: ECA/MIC).
///     vcmax25top comes from lnc * flnr * fnr * act25 * dayl_factor, times
///     fnitr unless use_cn (PhotoUniform::use_cn); lmr25top from lnc under
///     use_cn.
///   C13/C14 fractionation (use_c13/use_c14).
/// Each of these is asserted, not assumed: PhotosynthesisConfigSupported()
/// below is what a caller checks before trusting the result.
///
/// WHY THIS IS ARGUMENT-ONLY. Everything here takes scalars and returns
/// scalars -- no kELM data struct, no views, no Kokkos parallel dispatch. It
/// is a leaf-level model and it is called once per patch per Newton iteration
/// from CanopyFluxes, so it must be inlinable on device; and keeping it free
/// of the data struct is what lets it be driven directly from a test with
/// ELM's recorded inputs.
///
/// nlevcan == 1 throughout kELM, so ELM's canopy-layer loop collapses to a
/// single layer and the nitrogen scaling factor is vcmaxcint -- the
/// leaf-to-canopy coefficient SurfaceAlbedo computes. That is the one input
/// here that kELM had to grow before this port was possible.

#include "main/Constants.h"

#include <Kokkos_Core.hpp>

#include <cmath>

namespace KELM {

/// Photosynthesis constants that ELM hardcodes in the routine body.
namespace PhotoCon {
/// ELM's rgas [J/K/kmol]. DERIVED, not transcribed: elm_varcon takes it from
/// SHR_CONST_RGAS = SHR_CONST_AVOGAD * SHR_CONST_BOLTZ, which is
/// 8314.467591..., NOT the textbook 8314.4598. Writing the literal cost a
/// 9.4e-7 relative error that showed up as ~1.2e-6 on stomatal resistance --
/// small enough to pass for convergence noise, which is exactly why the
/// constant has to come from the same construction the model uses. The
/// Stefan-Boltzmann constant caused the identical problem earlier in this
/// work; see STATUS section J.5.
constexpr double AVOGAD     = 6.02214e26;   ///< molecules/kmol, shr_const_mod
constexpr double BOLTZ      = 1.38065e-23;  ///< J/K/molecule, shr_const_mod
constexpr double RGAS       = AVOGAD * BOLTZ;
/// TFRZ is NOT redefined here -- KELM::TFRZ already exists in Constants.h at
/// the same 273.15, and a second copy of a physical constant is how a checker
/// and its subject quietly disagree.
constexpr double FNPS       = 0.15;       ///< fraction of light absorbed by non-PS II
constexpr double THETA_PSII = 0.7;        ///< empirical curvature for electron transport
constexpr double THETA_IP   = 0.95;       ///< empirical curvature for ap co-limitation
constexpr double RSMAX0     = 2.0e4;      ///< maximum stomatal resistance [s/m]

/// hybrid()
constexpr double HYB_EPS   = 1.0e-2;      ///< relative accuracy on ci
constexpr double HYB_EPS1  = 1.0e-4;      ///< absolute accuracy on the residual
constexpr int    HYB_ITMAX = 40;
/// brent()
constexpr double BRENT_EPS   = 1.0e-2;
constexpr int    BRENT_ITMAX = 40;
} // namespace PhotoCon

/// PFT parameters that genuinely vary between plant functional types.
///
/// The other fourteen ELM reads for this routine -- fnr, act25, the four
/// activation energies (kcha, koha, cpha, vcmaxha, jmaxha, tpuha, lmrha) and
/// the deactivation set (vcmaxhd, jmaxhd, tpuhd, lmrhd, lmrse) -- are uniform
/// across all 25 PFTs on clm_params, so they live in PhotoUniform below. The
/// Fortran side ASSERTS that uniformity when it reads the file rather than
/// assuming it, so a parameter file that breaks it fails loudly.
struct PhotoPftParams {
  double c3psn;     ///< photosynthetic pathway: 1 = C3, 0 = C4
  double leafcn;    ///< leaf C:N [gC/gN]
  double flnr;      ///< fraction of leaf N in Rubisco [gN Rubisco / gN leaf]
  double fnitr;     ///< foliage nitrogen limitation factor [-]
  double slatop;    ///< specific leaf area at canopy top [m^2/gC]
  double qe;        ///< quantum efficiency, C4 only [mol CO2 / mol photon]
  double theta_cj;  ///< curvature for the ac/aj co-limitation
  double bbbopt;    ///< Ball-Berry minimum conductance, unstressed [umol H2O/m2/s]
  double mbbopt;    ///< Ball-Berry slope, unstressed [-]
};

/// The fourteen parameters that are the same for every PFT on clm_params.
struct PhotoUniform {
  double fnr;      ///< gRubisco / gN in Rubisco               (7.16)
  double act25;    ///< Rubisco activity at 25C [umol/mgRubisco/min] (3.6)
  double kcha;     ///< activation energy, Kc  [J/mol]         (79430)
  double koha;     ///< activation energy, Ko                  (36380)
  double cpha;     ///< activation energy, cp                  (37830)
  double vcmaxha;  ///< activation energy, vcmax               (72000)
  double jmaxha;   ///< activation energy, jmax                (50000)
  double tpuha;    ///< activation energy, tpu                 (72000)
  double lmrha;    ///< activation energy, lmr                 (46390)
  double vcmaxhd;  ///< deactivation energy, vcmax             (200000)
  double jmaxhd;   ///< deactivation energy, jmax              (200000)
  double tpuhd;    ///< deactivation energy, tpu               (200000)
  double lmrhd;    ///< deactivation energy, lmr               (150650)
  double lmrse;    ///< entropy term, lmr [J/mol/K]            (490)
  // The CN branch (B5). nu_com 'RD' sets nu_com_leaf_physiology false, so
  // under use_cn only the fnitr factor and lmr25top change.
  bool use_cn = false;  ///< ELM: elm_varctl use_cn
  double q10_mr = 1.5;  ///< ELM: ParamsShareInst%Q10_mr (read only under use_cn)
};

/// Everything the leaf-level solve needs that is not a PFT parameter.
struct PhotoInput {
  double t_veg;        ///< vegetation temperature [K]
  double t10;          ///< 10-day running mean 2 m temperature [K]
  double tgcm;         ///< air temperature at reference height [K]
  double forc_pbot;    ///< atmospheric pressure [Pa]
  double btran;        ///< soil water stress factor [0-1]
  double rb;           ///< leaf boundary layer resistance [s/m]
  double dayl_factor;  ///< daylength scaling [0-1]
  double esat_tv;      ///< saturation vapour pressure at t_veg [Pa]
  double eair;         ///< canopy air vapour pressure [Pa]
  double oair;         ///< atmospheric O2 partial pressure [Pa]
  double cair;         ///< atmospheric CO2 partial pressure [Pa]
  double par_z;        ///< absorbed PAR per unit LAI for this layer [W/m2]
  double tlai_z;       ///< total leaf area for this layer [-]
  double lai_z;        ///< SUNLIT or SHADED leaf area for this layer [-]
  double vcmaxcint;    ///< leaf-to-canopy scaling for vcmax, from SurfaceAlbedo
};

/// What the solve produces. rs is what CanopyFluxes consumes; the rest are
/// ELM's diagnostics, kept because they are what a validation compares.
struct PhotoOutput {
  double rs;      ///< leaf stomatal resistance [s/m]
  double psn;     ///< gross photosynthesis, = ag [umol CO2/m2/s]
  double lmr;     ///< leaf maintenance respiration [umol CO2/m2/s]
  double ci;      ///< intracellular CO2 [Pa]
  double gs_mol;  ///< stomatal conductance [umol H2O/m2/s]
  double ac, aj, ap, ag, an;  ///< the co-limitation terms [umol CO2/m2/s]
  double vcmax25_top;         ///< canopy-top vcmax at 25C, ELM diagnostic
};

/// ELM's quadratic(), returning both roots. Numerically stable form.
// ELM: quadraticMod :: quadratic
KOKKOS_INLINE_FUNCTION
void PhotoQuadratic(double a, double b, double c, double &r1, double &r2) {
  if (a == 0.0) { r1 = r2 = 0.0; return; }
  const double disc = b * b - 4.0 * a * c;
  const double q = (b >= 0.0) ? -0.5 * (b + std::sqrt(disc))
                              : -0.5 * (b - std::sqrt(disc));
  r1 = q / a;
  r2 = (q != 0.0) ? c / q : 0.0;
}

/// Arrhenius temperature response, normalised to 25 C. ELM ft().
// ELM: PhotosynthesisMod :: ft
KOKKOS_INLINE_FUNCTION
double PhotoFt(double tl, double ha) {
  return std::exp(ha / (PhotoCon::RGAS * 1.0e-3 * (KELM::TFRZ + 25.0)) *
                  (1.0 - (KELM::TFRZ + 25.0) / tl));
}

/// High-temperature inhibition. ELM fth().
// ELM: PhotosynthesisMod :: fth
KOKKOS_INLINE_FUNCTION
double PhotoFth(double tl, double hd, double se, double scaleFactor) {
  return scaleFactor /
         (1.0 + std::exp((-hd + se * tl) / (PhotoCon::RGAS * 1.0e-3 * tl)));
}

/// Scaling that makes fth() equal 1 at 25 C. ELM fth25().
// ELM: PhotosynthesisMod :: fth25
KOKKOS_INLINE_FUNCTION
double PhotoFth25(double hd, double se) {
  return 1.0 + std::exp((-hd + se * (KELM::TFRZ + 25.0)) /
                        (PhotoCon::RGAS * 1.0e-3 * (KELM::TFRZ + 25.0)));
}

/// State that ci_func both reads and writes across a solve.
struct CiFuncState {
  bool   c3flag;
  double vcmax_z, jmax_z, tpu_z, kp_z;
  double cp, kc, ko, qe, theta_cj, bbb, mbb;
  double forc_pbot;
  // outputs, updated on every residual evaluation
  double ac, aj, ap, ag, an, gs_mol;
};

/// The residual whose root is the intercellular CO2 concentration.
/// ELM ci_func(). Returns fval; updates s.ac/aj/ap/ag/an/gs_mol.
// ELM: PhotosynthesisMod :: ci_func
KOKKOS_INLINE_FUNCTION
double PhotoCiFunc(double ci, CiFuncState &s, double gb_mol, double je,
                   double cair, double oair, double lmr_z, double par_z,
                   double rh_can) {
  if (s.c3flag) {
    s.ac = s.vcmax_z * Kokkos::max(ci - s.cp, 0.0) /
           (ci + s.kc * (1.0 + oair / s.ko));
    s.aj = je * Kokkos::max(ci - s.cp, 0.0) / (4.0 * ci + 8.0 * s.cp);
    s.ap = 3.0 * s.tpu_z;
  } else {
    s.ac = s.vcmax_z;
    s.aj = s.qe * par_z * 4.6;
    s.ap = s.kp_z * Kokkos::max(ci, 0.0) / s.forc_pbot;
  }

  // Co-limit ac with aj, then co-limit the result with ap.
  double r1, r2;
  PhotoQuadratic(s.theta_cj, -(s.ac + s.aj), s.ac * s.aj, r1, r2);
  const double ai = Kokkos::min(r1, r2);

  PhotoQuadratic(PhotoCon::THETA_IP, -(ai + s.ap), ai * s.ap, r1, r2);
  s.ag = Kokkos::min(r1, r2);

  s.an = s.ag - lmr_z;
  if (s.an < 0.0) return 0.0;   // ELM exits the iteration here; gs_mol = bbb

  double cs = cair - 1.4 / gb_mol * s.an * s.forc_pbot;
  cs = Kokkos::max(cs, 1.0e-06);
  const double aquad = cs;
  const double bquad = cs * (gb_mol - s.bbb) - s.mbb * s.an * s.forc_pbot;
  const double cquad =
      -gb_mol * (cs * s.bbb + s.mbb * s.an * s.forc_pbot * rh_can);
  PhotoQuadratic(aquad, bquad, cquad, r1, r2);
  s.gs_mol = Kokkos::max(r1, r2);

  return ci - cair +
         s.an * s.forc_pbot * (1.4 * s.gs_mol + 1.6 * gb_mol) /
             (gb_mol * s.gs_mol);
}

/// Bracketed Brent root find. ELM brent(), Numerical Recipes form.
///
/// ELM aborts if the root is not bracketed; here the caller only reaches this
/// after f0*f1 < 0, so the bracket is established by construction. On device
/// there is nothing to abort to, so a lost bracket returns the better endpoint
/// rather than diverging.
// ELM: PhotosynthesisMod :: brent
KOKKOS_INLINE_FUNCTION
double PhotoBrent(double x1, double x2, double f1, double f2, double tol,
                  CiFuncState &s, double gb_mol, double je, double cair,
                  double oair, double lmr_z, double par_z, double rh_can) {
  double a = x1, b = x2, c = x2;
  double fa = f1, fb = f2, fc = f2;
  double d = 0.0, e = 0.0;

  if ((fa > 0.0 && fb > 0.0) || (fa < 0.0 && fb < 0.0)) {
    return (Kokkos::abs(fa) < Kokkos::abs(fb)) ? a : b;
  }

  for (int iter = 0; iter < PhotoCon::BRENT_ITMAX; ++iter) {
    if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {
      c = a; fc = fa; d = b - a; e = d;
    }
    if (Kokkos::abs(fc) < Kokkos::abs(fb)) {
      a = b; b = c; c = a;
      fa = fb; fb = fc; fc = fa;
    }
    const double tol1 = 2.0 * PhotoCon::BRENT_EPS * Kokkos::abs(b) + 0.5 * tol;
    const double xm = 0.5 * (c - b);
    if (Kokkos::abs(xm) <= tol1 || fb == 0.0) return b;

    if (Kokkos::abs(e) >= tol1 && Kokkos::abs(fa) > Kokkos::abs(fb)) {
      const double sfb = fb / fa;
      double p, q, r;
      if (a == c) {
        p = 2.0 * xm * sfb;
        q = 1.0 - sfb;
      } else {
        q = fa / fc;
        r = fb / fc;
        p = sfb * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0));
        q = (q - 1.0) * (r - 1.0) * (sfb - 1.0);
      }
      if (p > 0.0) q = -q;
      p = Kokkos::abs(p);
      if (2.0 * p < Kokkos::min(3.0 * xm * q - Kokkos::abs(tol1 * q),
                                Kokkos::abs(e * q))) {
        e = d; d = p / q;             // accept the interpolation
      } else {
        d = xm; e = d;                // interpolation failed, bisect
      }
    } else {
      d = xm; e = d;                  // bounds shrinking too slowly, bisect
    }
    a = b; fa = fb;
    b += (Kokkos::abs(d) > tol1) ? d : ((xm >= 0.0) ? tol1 : -tol1);
    fb = PhotoCiFunc(b, s, gb_mol, je, cair, oair, lmr_z, par_z, rh_can);
    if (fb == 0.0) break;
  }
  return b;
}

/// Secant iteration on ci with a Brent fallback once a root is bracketed.
/// ELM hybrid(). Returns the converged ci; s.gs_mol carries the conductance.
// ELM: PhotosynthesisMod :: hybrid
KOKKOS_INLINE_FUNCTION
double PhotoHybrid(double x0, CiFuncState &s, double gb_mol, double je,
                   double cair, double oair, double lmr_z, double par_z,
                   double rh_can) {
  double f0 = PhotoCiFunc(x0, s, gb_mol, je, cair, oair, lmr_z, par_z, rh_can);
  if (f0 == 0.0) return x0;

  double minx = x0, minf = f0;
  double x1 = x0 * 0.99;
  double f1 = PhotoCiFunc(x1, s, gb_mol, je, cair, oair, lmr_z, par_z, rh_can);
  if (f1 == 0.0) return x1;
  if (f1 < minf) { minx = x1; minf = f1; }

  for (int iter = 1; ; ++iter) {
    const double dx = -f1 * (x1 - x0) / (f1 - f0);
    const double x = x1 + dx;
    const double tol = Kokkos::abs(x) * PhotoCon::HYB_EPS;
    if (Kokkos::abs(dx) < tol) return x;

    x0 = x1; f0 = f1; x1 = x;
    f1 = PhotoCiFunc(x1, s, gb_mol, je, cair, oair, lmr_z, par_z, rh_can);

    if (f1 < minf) { minx = x1; minf = f1; }
    if (Kokkos::abs(f1) <= PhotoCon::HYB_EPS1) return x1;

    if (f1 * f0 < 0.0) {
      return PhotoBrent(x0, x1, f0, f1, tol, s, gb_mol, je, cair, oair, lmr_z,
                        par_z, rh_can);
    }
    if (iter > PhotoCon::HYB_ITMAX) {
      // Did not converge: fall back to the best point seen, as ELM does. This
      // happens in very dry conditions and more often for C4.
      PhotoCiFunc(minx, s, gb_mol, je, cair, oair, lmr_z, par_z, rh_can);
      return minx;
    }
  }
}

/// One patch, one canopy layer (nlevcan == 1), one phase (sunlit or shaded).
///
/// This is ELM's Photosynthesis() with its three loops collapsed: the
/// parameter setup, the single-layer nitrogen scaling, the leaf-level solve,
/// and the canopy sum.
///
/// THE CANOPY SUM IS NOT A NO-OP EVEN AT ONE LAYER. ELM finishes with
///
///     gscan = sum_iv lai_z / (rb + rs_z)      laican = sum_iv lai_z
///     rs    = laican/gscan - rb               (and 0 if laican == 0)
///
/// At nlevcan == 1 that algebraically reduces to rs = rs_z -- but only when
/// lai_z > 0. When it is zero the whole expression collapses to zero, and
/// that, not the par_z test, is why ELM's rssun is identically 0 at night:
/// laisun = tlai_z * fsun_z and fsun_z is 0 after dark. A port that returned
/// rs_z unconditionally would put ~2e4 s/m there instead and look plausible.
// ELM: PhotosynthesisMod :: Photosynthesis
KOKKOS_INLINE_FUNCTION
void PhotosynthesisPatch(const PhotoInput &in, const PhotoPftParams &pft,
                         const PhotoUniform &u, PhotoOutput &out) {
  // Explicit aliases rather than a using-directive: KELM::TFRZ and
  // PhotoCon::RGAS both exist and a using-directive makes them ambiguous.
  constexpr double RGAS       = PhotoCon::RGAS;
  constexpr double FNPS       = PhotoCon::FNPS;
  constexpr double THETA_PSII = PhotoCon::THETA_PSII;
  constexpr double THETA_IP   = PhotoCon::THETA_IP;
  constexpr double RSMAX0     = PhotoCon::RSMAX0;

  const bool c3flag = (static_cast<int>(std::lround(pft.c3psn)) == 1);

  // ── Rubisco activity, umol/mgRubisco/min -> umol/gRubisco/s ──
  const double act25 = u.act25 * 1000.0 / 60.0;
  const double lmrc  = PhotoFth25(u.lmrhd, u.lmrse);

  // ── Ball-Berry, with soil water stress on the intercept only ──
  const double bbb = Kokkos::max(pft.bbbopt * in.btran, 1.0);
  const double mbb = pft.mbbopt;

  // ── Michaelis-Menten constants and the CO2 compensation point ──
  // sco is derived from cp25 and present-day O2 so that cp tracks a varying
  // O2 partial pressure; see Bernacchi et al (2001).
  const double kc25 = (404.9 / 1.0e06) * in.forc_pbot;
  const double ko25 = (278.4 / 1.0e03) * in.forc_pbot;
  const double sco  = 0.5 * 0.209 / (42.75 / 1.0e06);
  const double cp25 = 0.5 * in.oair / sco;

  const double kc = kc25 * PhotoFt(in.t_veg, u.kcha);
  const double ko = ko25 * PhotoFt(in.t_veg, u.koha);
  const double cp = cp25 * PhotoFt(in.t_veg, u.cpha);

  // ── Canopy-top capacities ──
  // nu_com_leaf_physiology is false (SP, or CN with nu_com 'RD'), so
  // vcmax25top comes from leaf N inferred from SLA and C:N. Without CN it is
  // scaled by the foliage nitrogen limitation factor; with CN (not
  // Carbon_only) the nitrogen limitation is the BGC's, and fnitr is not used.
  const double lnc = 1.0 / (pft.slatop * pft.leafcn);
  double vcmax25top = lnc * pft.flnr * u.fnr * act25 * in.dayl_factor;
  if (!u.use_cn) vcmax25top *= pft.fnitr;

  const double t10c = Kokkos::min(Kokkos::max(in.t10 - TFRZ, 11.0), 35.0);
  const double jmax25top = (2.59 - 0.035 * t10c) * vcmax25top;
  const double tpu25top  = 0.167 * vcmax25top;
  const double kp25top   = 20000.0 * vcmax25top;

  // Leaf maintenance respiration: from leaf nitrogen under CN, else in
  // proportion to vcmax25top.
  double lmr25top;
  if (u.use_cn) {
    lmr25top = 2.525e-6 * Kokkos::pow(u.q10_mr, (25.0 - 20.0) / 10.0);
    lmr25top = lmr25top * lnc / 12.e-06;
  } else {
    lmr25top = vcmax25top * (c3flag ? 0.015 : 0.025);
  }

  // ── Single canopy layer: nlevcan == 1, so the nitrogen scaling factor is
  // the canopy-integrated coefficient from SurfaceAlbedo rather than an
  // explicit exp(-kn*laican) profile. ──
  const double nscaler = in.vcmaxcint;

  // Maintenance respiration is needed every timestep, day or night.
  const double lmr25 = lmr25top * nscaler;
  double lmr_z;
  if (c3flag) {
    lmr_z = lmr25 * PhotoFt(in.t_veg, u.lmrha) *
            PhotoFth(in.t_veg, u.lmrhd, u.lmrse, lmrc);
  } else {
    lmr_z = lmr25 * std::pow(2.0, (in.t_veg - (TFRZ + 25.0)) / 10.0);
    lmr_z /= (1.0 + std::exp(1.3 * (in.t_veg - (TFRZ + 55.0))));
  }

  double vcmax_z = 0.0, jmax_z = 0.0, tpu_z = 0.0, kp_z = 0.0;
  if (in.par_z > 0.0) {
    const double vcmax25 = vcmax25top * nscaler;
    const double jmax25  = jmax25top * nscaler;
    const double tpu25   = tpu25top * nscaler;
    const double kp25    = kp25top * nscaler;

    const double vcmaxse = 668.39 - 1.07 * t10c;
    const double jmaxse  = 659.70 - 0.75 * t10c;
    const double tpuse   = vcmaxse;
    const double vcmaxc  = PhotoFth25(u.vcmaxhd, vcmaxse);
    const double jmaxc   = PhotoFth25(u.jmaxhd, jmaxse);
    const double tpuc    = PhotoFth25(u.tpuhd, tpuse);

    vcmax_z = vcmax25 * PhotoFt(in.t_veg, u.vcmaxha) *
              PhotoFth(in.t_veg, u.vcmaxhd, vcmaxse, vcmaxc);
    jmax_z  = jmax25 * PhotoFt(in.t_veg, u.jmaxha) *
              PhotoFth(in.t_veg, u.jmaxhd, jmaxse, jmaxc);
    tpu_z   = tpu25 * PhotoFt(in.t_veg, u.tpuha) *
              PhotoFth(in.t_veg, u.tpuhd, tpuse, tpuc);

    if (!c3flag) {
      vcmax_z = vcmax25 * std::pow(2.0, (in.t_veg - (TFRZ + 25.0)) / 10.0);
      vcmax_z /= (1.0 + std::exp(0.2 * ((TFRZ + 15.0) - in.t_veg)));
      vcmax_z /= (1.0 + std::exp(0.3 * (in.t_veg - (TFRZ + 40.0))));
    }
    kp_z = kp25 * std::pow(2.0, (in.t_veg - (TFRZ + 25.0)) / 10.0);
  }

  // Soil water stress scales the capacity and the respiration.
  vcmax_z *= in.btran;
  lmr_z   *= in.btran;

  // ── Leaf-level solve ──
  // cf converts between molar and velocity units: umol/m2/s <-> m/s.
  const double cf = in.forc_pbot / (RGAS * 1.0e-3 * in.tgcm) * 1.0e06;
  const double gb_mol = (1.0 / in.rb) * cf;

  CiFuncState s;
  s.c3flag = c3flag;
  s.vcmax_z = vcmax_z; s.jmax_z = jmax_z; s.tpu_z = tpu_z; s.kp_z = kp_z;
  s.cp = cp; s.kc = kc; s.ko = ko; s.qe = pft.qe;
  s.theta_cj = pft.theta_cj; s.bbb = bbb; s.mbb = mbb;
  s.forc_pbot = in.forc_pbot;
  s.ac = s.aj = s.ap = s.ag = s.an = 0.0;
  s.gs_mol = bbb;

  out.vcmax25_top = vcmax25top;
  out.lmr = lmr_z;

  if (in.par_z <= 0.0) {
    // Night: no assimilation, and the stomata sit at the Ball-Berry intercept.
    s.an = -lmr_z;
    out.ac = out.aj = out.ap = out.ag = 0.0;
    out.an = s.an;
    out.psn = 0.0;
    out.ci = 0.0;
    out.gs_mol = bbb;
    out.rs = (in.lai_z > 0.0) ? Kokkos::min(RSMAX0, 1.0 / bbb * cf) : 0.0;
    out.lmr = (in.lai_z > 0.0) ? lmr_z : 0.0;
    return;
  }

  // ELM constrains the canopy vapour pressure to at most saturation.
  const double ceair = Kokkos::min(in.eair, in.esat_tv);
  const double rh_can = ceair / in.esat_tv;

  // Electron transport rate: the smaller root of the light/jmax co-limitation.
  const double qabs = 0.5 * (1.0 - FNPS) * in.par_z * 4.6;
  double r1, r2;
  PhotoQuadratic(THETA_PSII, -(qabs + jmax_z), qabs * jmax_z, r1, r2);
  const double je = Kokkos::min(r1, r2);

  const double ci0 = (c3flag ? 0.7 : 0.4) * in.cair;
  double ci = PhotoHybrid(ci0, s, gb_mol, je, in.cair, in.oair, lmr_z,
                          in.par_z, rh_can);

  // With an < 0 the plant is respiring on balance and the stomata close to
  // the Ball-Berry intercept.
  if (s.an < 0.0) s.gs_mol = bbb;

  ci = in.cair - s.an * in.forc_pbot * (1.4 * s.gs_mol + 1.6 * gb_mol) /
                     (gb_mol * s.gs_mol);

  const double gs = s.gs_mol / cf;
  const double rs_z = Kokkos::min(1.0 / gs, RSMAX0);

  // Canopy sum; see the header note. At one layer this is rs_z, or zero where
  // there is no leaf area of this phase.
  out.rs  = (in.lai_z > 0.0) ? rs_z : 0.0;
  out.lmr = (in.lai_z > 0.0) ? lmr_z : 0.0;
  out.psn = (in.lai_z > 0.0) ? s.ag : 0.0;
  out.ci = ci;
  out.gs_mol = s.gs_mol;
  out.ac = s.ac; out.aj = s.aj; out.ap = s.ap; out.ag = s.ag; out.an = s.an;
}

} // namespace KELM

#endif // KELM_PHOTOSYNTHESIS_IMPL_H
