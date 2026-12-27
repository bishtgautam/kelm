#ifndef KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_IMPL_H
#define KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_IMPL_H

/// @file PhotosynthesisHydraulicStressImpl.h
/// Plant hydraulics (PHS): photosynthesis, stomatal conductance and
/// transpiration of the sunlit and the shaded leaf, solved together with the
/// water potential of the plant. ELM's use_hydrstress.
///
/// Ported from ELM PhotosynthesisMod.F90:
///   PhotosynthesisHydraulicStress  the driver, one patch, nlevcan == 1
///   hybrid_PHS, brent_PHS          the root find in ci, both leaves at once
///   ci_func_PHS                    the residual in ci
///   calcstress                     the stress factors bsun and bsha
///   spacF, spacA                   flux divergence of the plant, its matrix
///   getvegwp, getqflx              potentials from fluxes, fluxes from gs
///   plc, d1plc                     the vulnerability curve
///
/// Argument-only like PhotosynthesisImpl.h, and for the same reasons.
///
/// ELM's behaviour is kept where it looks odd, because the aim is ELM's
/// answer. The ones a reader would otherwise "fix":
///   - spacF and spacA use kmax of the sunlit and the shaded leaf for
///     xylem-to-leaf and kmax(xyl) for root-to-xylem; getvegwp uses kmax(xyl)
///     and kmax(root) for the same two.
///   - spacA tests lai <= tol_lai, spacF lai < tol_lai.
///   - brent_PHS uses the sunlit tolerance for both leaves, and hybrid_PHS
///     keeps its result only as x0, which the next pass overwrites.
///   - night is the sunlit PAR for both leaves. Then vegwp(sun) = 1 is the
///     flag that calcstress reads.
///   - bsun and bsha below 0.01 become 0.
/// Not ported: C13/C14, the nutrient-competition vcmax
/// (nu_com_leaf_physiology), and ELM's log messages.

#include "biogeophys/PhotosynthesisImpl.h"
#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Constants ELM hardcodes in the plant hydraulics routines.
namespace PhsCon {
/// Plant segments, 0-based (ELM: sun=1, sha=2, xyl=3, root=4).
constexpr int SUN = 0, SHA = 1, XYL = 2, ROOT = 3;
constexpr double PI            = 3.14159265358979323846;  ///< ELM: rpi
constexpr double C_TO_B        = 2.0;      ///< ELM: c_to_b, biomass per carbon
constexpr double CROOT_LATERAL = 0.25;     ///< ELM: croot_lateral_length [m]
constexpr double ROOT_RADIUS   = 0.29e-03; ///< ELM: veg_vp%root_radius [m]
constexpr double ROOT_DENSITY  = 0.31e06;  ///< ELM: veg_vp%root_density [g/m3]
constexpr double VEGWP_COLD    = -2.5e4;   ///< ELM: vegwp_patch cold start [mm]
constexpr double TOL_LAI       = 0.001;    ///< minimum lai where transpiration is computed
} // namespace PhsCon

/// Hydraulic parameters of one PFT.
struct PhsPftParams {
  double kmax[NVEGWCS];   ///< ELM: params_inst%kmax — plant segment max conductance [1/s]
  double psi50[NVEGWCS];  ///< ELM: params_inst%psi50 — potential at 50% loss of conductance [mm]
  double ck[NVEGWCS];     ///< ELM: params_inst%ck — shape of the vulnerability curve [-]
};

/// What the plant hydraulics need of one patch and its column.
struct PhsPlant {
  PhsPftParams par;
  double laisun, laisha;  ///< sunlit, shaded leaf area [-]
  double elai, esai;      ///< exposed leaf and stem area [-]
  double tsai;            ///< total stem area [-]
  double htop;            ///< canopy top [m]
  double fdry;            ///< dry, green fraction of the foliage [-]
  double forc_pbot;       ///< atmospheric pressure [Pa]
  double forc_rho;        ///< air density [kg/m3]
  double tgcm;            ///< air temperature at reference height [K]
  double qsatl, qaf;      ///< leaf saturation and canopy air humidity [kg/kg]
  double k_soil_root[NLEVSOI];  ///< soil-to-root conductance [1/s]
  double smp[NLEVSOI];          ///< soil matric potential [mm]
  double z[NLEVSOI];            ///< layer node depth [m]
};

/// Vulnerability curve: the fraction of the conductance left at potential x.
// ELM: PhotosynthesisMod :: plc
KOKKOS_INLINE_FUNCTION
double Plc(double x, double psi50, double ck) {
  double plc;
  if (x >= 0.0) {
    plc = 1.0;
  } else {
    plc = Kokkos::pow(2.0, -Kokkos::pow(x / psi50, ck));
  }
  if (plc < 0.005) plc = 0.0;
  return plc;
}

/// Its derivative. No 0.005 cut here, as in ELM.
// ELM: PhotosynthesisMod :: d1plc
KOKKOS_INLINE_FUNCTION
double D1Plc(double x, double psi50, double ck) {
  if (x >= 0.0) return 0.0;
  const double r = Kokkos::pow(x / psi50, ck);
  return -ck * Kokkos::log(2.0) * Kokkos::pow(2.0, -r) * r / x;
}

/// Soil-to-root conductance of one layer j (0-based). It depends on nothing
/// that changes in the canopy iteration, so once per step equals ELM.
// ELM: PhotosynthesisMod :: PhotosynthesisHydraulicStress (root-soil interface conductance)
KOKKOS_INLINE_FUNCTION
double SoilRootConductance(int j, double tlai, double tsai, double slatop,
                           double froot_leaf, double krmax, double rootfr,
                           double dz, double z, double hksat, double hk,
                           double smp, double psi50_root, double ck_root) {
  using namespace PhsCon;
  const double froot_carbon = tlai / slatop * froot_leaf;
  double root_biomass_density = C_TO_B * froot_carbon * rootfr / dz;
  root_biomass_density = Kokkos::max(C_TO_B * 1.0, root_biomass_density);
  const double root_cross_sec_area = PI * (ROOT_RADIUS * ROOT_RADIUS);
  const double root_length_density =
      root_biomass_density / (ROOT_DENSITY * root_cross_sec_area);
  const double rai = (tsai + tlai) * froot_leaf * rootfr;
  const double r_soil = Kokkos::sqrt(1.0 / (PI * root_length_density));
  double soil_conductance = Kokkos::min(hksat, hk) / (1.0e3 * r_soil);
  const double fs = Plc(smp, psi50_root, ck_root);
  double root_conductance = (fs * rai * krmax) / (CROOT_LATERAL + z);
  soil_conductance = Kokkos::max(soil_conductance, 1.0e-16);
  root_conductance = Kokkos::max(root_conductance, 1.0e-16);
  const double rs_resis = 1.0 / soil_conductance + 1.0 / root_conductance;
  // The top layer takes up nothing.
  return (rai * rootfr > 0.0 && j > 0) ? 1.0 / rs_resis : 0.0;
}

/// Transpiration of the two leaves from their conductances (havegs), or the
/// conductances from the transpiration.
// ELM: PhotosynthesisMod :: getqflx
KOKKOS_INLINE_FUNCTION
void GetQflx(const PhsPlant &v, double gb_mol, double &gs_mol_sun,
             double &gs_mol_sha, double &qflx_sun, double &qflx_sha,
             bool havegs) {
  const double cf = v.forc_pbot / (PhotoCon::RGAS * 1.0e-3 * v.tgcm) * 1.0e6;
  const double wtl = (v.elai + v.esai) * gb_mol;
  const double efpot = v.forc_rho * wtl * (v.qsatl - v.qaf);
  if (havegs) {
    qflx_sun = 0.0;
    qflx_sha = 0.0;
    if (efpot > 0.0 && v.elai > 0.0) {
      if (gs_mol_sun > 0.0) {
        const double rppdry_sun = v.fdry / gb_mol *
            (v.laisun / (1.0 / gb_mol + 1.0 / gs_mol_sun)) / v.elai;
        qflx_sun = efpot * rppdry_sun / cf;
      }
      if (gs_mol_sha > 0.0) {
        const double rppdry_sha = v.fdry / gb_mol *
            (v.laisha / (1.0 / gb_mol + 1.0 / gs_mol_sha)) / v.elai;
        qflx_sha = efpot * rppdry_sha / cf;
      }
    }
  } else {
    gs_mol_sun = (qflx_sun > 0.0)
        ? gb_mol * qflx_sun * cf * v.elai /
              (efpot * v.fdry * v.laisun - qflx_sun * cf * v.elai)
        : 0.0;
    gs_mol_sha = (qflx_sha > 0.0)
        ? gb_mol * qflx_sha * cf * v.elai /
              (efpot * v.fdry * v.laisha - qflx_sha * cf * v.elai)
        : 0.0;
  }
}

/// Plant water potentials x that carry the transpiration of the given
/// conductances, and the water the soil gives for them.
// ELM: PhotosynthesisMod :: getvegwp
KOKKOS_INLINE_FUNCTION
void GetVegWp(const PhsPlant &v, double (&x)[NVEGWCS], double gb_mol,
              double gs_mol_sun, double gs_mol_sha, double &soilflux) {
  using namespace PhsCon;
  const PhsPftParams &par = v.par;
  const double grav1 = 1000.0 * v.htop;

  double qflx_sun, qflx_sha;
  GetQflx(v, gb_mol, gs_mol_sun, gs_mol_sha, qflx_sun, qflx_sha, true);

  // Root.
  double sum_k = 0.0, sum_smp = 0.0, sum_ksmp = 0.0;
  for (int j = 0; j < NLEVSOI; ++j) {
    const double head = v.smp[j] - 1000.0 * v.z[j];
    sum_k += v.k_soil_root[j];
    sum_smp += head;
    sum_ksmp += v.k_soil_root[j] * head;
  }
  if (Kokkos::abs(sum_k) == 0.0) {
    x[ROOT] = sum_smp / NLEVSOI;
  } else {
    x[ROOT] = (sum_ksmp - qflx_sun - qflx_sha) / sum_k;
  }

  // Xylem.
  const double fr = Plc(x[ROOT], par.psi50[ROOT], par.ck[ROOT]);
  if (v.tsai > 0.0 && fr > 0.0) {
    x[XYL] = x[ROOT] - grav1 -
             (qflx_sun + qflx_sha) / (fr * par.kmax[ROOT] / v.htop * v.tsai);
  } else {
    x[XYL] = x[ROOT] - grav1;
  }

  // Leaves.
  const double fx = Plc(x[XYL], par.psi50[XYL], par.ck[XYL]);
  if (v.laisha > 0.0 && fx > 0.0) {
    x[SHA] = x[XYL] - (qflx_sha / (fx * par.kmax[XYL] * v.laisha));
  } else {
    x[SHA] = x[XYL];
  }
  if (v.laisun > 0.0 && fx > 0.0) {
    x[SUN] = x[XYL] - (qflx_sun / (fx * par.kmax[XYL] * v.laisun));
  } else {
    x[SUN] = x[XYL];
  }

  soilflux = 0.0;
  for (int j = 0; j < NLEVSOI; ++j)
    soilflux += v.k_soil_root[j] * (v.smp[j] - x[ROOT] - 1000.0 * v.z[j]);
}

/// Flux divergence f of each plant segment at the potentials x.
// ELM: PhotosynthesisMod :: spacF
KOKKOS_INLINE_FUNCTION
void SpacF(const PhsPlant &v, const double (&x)[NVEGWCS],
           double (&f)[NVEGWCS], double qflx_sun, double qflx_sha) {
  using namespace PhsCon;
  const PhsPftParams &par = v.par;
  const double grav1 = v.htop * 1000.0;

  const double fsto1 = Plc(x[SUN], par.psi50[SUN], par.ck[SUN]);
  const double fsto2 = Plc(x[SHA], par.psi50[SHA], par.ck[SHA]);
  const double fx = Plc(x[XYL], par.psi50[XYL], par.ck[XYL]);
  const double fr = Plc(x[ROOT], par.psi50[ROOT], par.ck[ROOT]);

  double sum_out = 0.0, sum_in = 0.0;
  for (int j = 0; j < NLEVSOI; ++j) {
    sum_out += v.k_soil_root[j] * (x[ROOT] + v.z[j] * 1000.0);
    sum_in += v.k_soil_root[j] * v.smp[j];
  }

  f[SUN] = qflx_sun * fsto1 - v.laisun * par.kmax[SUN] * fx * (x[XYL] - x[SUN]);
  f[SHA] = qflx_sha * fsto2 - v.laisha * par.kmax[SHA] * fx * (x[XYL] - x[SHA]);
  f[XYL] = v.laisun * par.kmax[SUN] * fx * (x[XYL] - x[SUN]) +
           v.laisha * par.kmax[SHA] * fx * (x[XYL] - x[SHA]) -
           v.tsai * par.kmax[XYL] / v.htop * fr * (x[ROOT] - x[XYL] - grav1);
  f[ROOT] = v.tsai * par.kmax[XYL] / v.htop * fr * (x[ROOT] - x[XYL] - grav1) +
            sum_out - sum_in;

  if (v.laisha < TOL_LAI) f[SHA] = x[SHA] - x[XYL];
  if (v.laisun < TOL_LAI) f[SUN] = x[SUN] - x[XYL];
}

/// Inverse of the matrix that relates a change of x to f. Returns false when
/// it cannot be inverted (ELM's flag, with the opposite sense).
// ELM: PhotosynthesisMod :: spacA
KOKKOS_INLINE_FUNCTION
bool SpacA(const PhsPlant &v, const double (&x)[NVEGWCS],
           double (&invA)[NVEGWCS][NVEGWCS], double qflx_sun, double qflx_sha) {
  using namespace PhsCon;
  const PhsPftParams &par = v.par;
  const double grav1 = v.htop * 1000.0;

  const double fx = Plc(x[XYL], par.psi50[XYL], par.ck[XYL]);
  const double fr = Plc(x[ROOT], par.psi50[ROOT], par.ck[ROOT]);
  const double dfsto1 = D1Plc(x[SUN], par.psi50[SUN], par.ck[SUN]);
  const double dfsto2 = D1Plc(x[SHA], par.psi50[SHA], par.ck[SHA]);
  const double dfx = D1Plc(x[XYL], par.psi50[XYL], par.ck[XYL]);
  const double dfr = D1Plc(x[ROOT], par.psi50[ROOT], par.ck[ROOT]);

  double sum_k = 0.0;
  for (int j = 0; j < NLEVSOI; ++j) sum_k += v.k_soil_root[j];

  const double ksun = v.laisun * par.kmax[SUN];
  const double ksha = v.laisha * par.kmax[SHA];
  const double kx = v.tsai * par.kmax[XYL] / v.htop;

  // Indices are ELM's minus one; every element not set here is zero.
  double a00 = -ksun * fx - qflx_sun * dfsto1;
  double a02 = ksun * dfx * (x[XYL] - x[SUN]) + ksun * fx;
  double a11 = -ksha * fx - qflx_sha * dfsto2;
  double a12 = ksha * dfx * (x[XYL] - x[SHA]) + ksha * fx;
  const double a20 = ksun * fx;
  const double a21 = ksha * fx;
  const double a22 = -ksun * dfx * (x[XYL] - x[SUN]) - ksun * fx -
                     ksha * dfx * (x[XYL] - x[SHA]) - ksha * fx - kx * fr;
  const double a23 = kx * dfr * (x[ROOT] - x[XYL] - grav1) + kx * fr;
  const double a32 = kx * fr;
  const double a33 = -kx * fr - kx * dfr * (x[ROOT] - x[XYL] - grav1) - sum_k;

  if (v.laisha <= TOL_LAI) { a11 = -1.0; a12 = 1.0; }
  if (v.laisun <= TOL_LAI) { a00 = -1.0; a02 = 1.0; }

  const double determ = a33 * a11 * a22 * a00 - a33 * a11 * a20 * a02 -
                        a33 * a21 * a12 * a00 - a32 * a00 * a11 * a23;
  if (Kokkos::abs(determ) <= 1.0e-50) return false;
  const double leading = 1.0 / determ;

  invA[0][0] = leading * a33 * a11 * a22 - leading * a33 * a21 * a12 -
               leading * a32 * a11 * a23;
  invA[1][0] = leading * a12 * a33 * a20;
  invA[2][0] = -leading * a33 * a11 * a20;
  invA[3][0] = leading * a32 * a11 * a20;
  invA[0][1] = leading * a02 * a33 * a21;
  invA[1][1] = leading * a33 * a22 * a00 - leading * a33 * a20 * a02 -
               leading * a32 * a00 * a23;
  invA[2][1] = -leading * a00 * a33 * a21;
  invA[3][1] = leading * a32 * a00 * a21;
  invA[0][2] = -leading * a02 * a11 * a33;
  invA[1][2] = -leading * a12 * a00 * a33;
  invA[2][2] = leading * a11 * a00 * a33;
  invA[3][2] = -leading * a32 * a00 * a11;
  invA[0][3] = leading * a02 * a23 * a11;
  invA[1][3] = leading * a12 * a23 * a00;
  invA[2][3] = -leading * a23 * a00 * a11;
  invA[3][3] = leading * a11 * a22 * a00 - leading * a11 * a20 * a02 -
               leading * a21 * a12 * a00;
  return true;
}

/// Stress factors of the two leaves: the conductance the plant can supply
/// water for, over the unstressed one. Newton iteration on x. At night
/// (x[SUN] > 0 on entry) it also returns the final x and the transpiration;
/// by day qflx_tran_veg is left alone.
// ELM: PhotosynthesisMod :: calcstress
KOKKOS_INLINE_FUNCTION
void CalcStress(const PhsPlant &v, double (&x)[NVEGWCS], double &bsun,
                double &bsha, double gb_mol, double gs_mol_sun,
                double gs_mol_sha, double &qflx_tran_veg) {
  using namespace PhsCon;
  constexpr int ITMAX = 50;
  constexpr double TOLF = 1.0e-6, TOLDX = 1.0e-9;
  const PhsPftParams &par = v.par;

  const bool night = x[SUN] > 0.0;
  if (night) x[SUN] = x[SHA];

  double gs0sun = gs_mol_sun, gs0sha = gs_mol_sha;
  double qflx_sun, qflx_sha, soilflux;
  GetQflx(v, gb_mol, gs0sun, gs0sha, qflx_sun, qflx_sha, true);

  bool algebraic = false;  // ELM: flag
  if ((v.laisun > TOL_LAI || v.laisha > TOL_LAI) &&
      (qflx_sun > 0.0 || qflx_sha > 0.0)) {
    double f[NVEGWCS], dx[NVEGWCS], A[NVEGWCS][NVEGWCS];
    for (int iter = 1;; ++iter) {
      SpacF(v, x, f, qflx_sun, qflx_sha);
      const double fnorm = Kokkos::sqrt(f[0] * f[0] + f[1] * f[1] +
                                        f[2] * f[2] + f[3] * f[3]);
      if (fnorm < TOLF * (qflx_sun + qflx_sha)) break;
      if (iter > ITMAX) break;

      if (!SpacA(v, x, A, qflx_sun, qflx_sha)) {
        algebraic = true;
        break;
      }
      double dxmax = 0.0;
      for (int i = 0; i < NVEGWCS; ++i) {
        dx[i] = A[i][0] * f[0] + A[i][1] * f[1] + A[i][2] * f[2] + A[i][3] * f[3];
        dxmax = Kokkos::max(dxmax, Kokkos::abs(dx[i]));
      }
      if (dxmax > 50000.0)
        for (int i = 0; i < NVEGWCS; ++i) dx[i] = 50000.0 * dx[i] / dxmax;
      for (int i = 0; i < NVEGWCS; ++i) x[i] += dx[i];
      if (Kokkos::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2] +
                       dx[3] * dx[3]) < TOLDX)
        break;
    }
  } else {
    algebraic = true;
  }

  if (algebraic) {
    GetVegWp(v, x, gb_mol, gs0sun, gs0sha, soilflux);
    bsun = Plc(x[SUN], par.psi50[SUN], par.ck[SUN]);
    bsha = Plc(x[SHA], par.psi50[SHA], par.ck[SHA]);
  } else {
    double qsun = qflx_sun * Plc(x[SUN], par.psi50[SUN], par.ck[SUN]);
    double qsha = qflx_sha * Plc(x[SHA], par.psi50[SHA], par.ck[SHA]);
    GetQflx(v, gb_mol, gs0sun, gs0sha, qsun, qsha, false);
    bsun = (qflx_sun > 0.0) ? gs0sun / gs_mol_sun
                            : Plc(x[SUN], par.psi50[SUN], par.ck[SUN]);
    bsha = (qflx_sha > 0.0) ? gs0sha / gs_mol_sha
                            : Plc(x[SHA], par.psi50[SHA], par.ck[SHA]);
  }
  if (bsun < 0.01) bsun = 0.0;
  if (bsha < 0.01) bsha = 0.0;

  if (night) {
    GetVegWp(v, x, gb_mol, bsun * gs_mol_sun, bsha * gs_mol_sha, soilflux);
    qflx_tran_veg = (soilflux < 0.0) ? 0.0 : soilflux;
  }
}

/// One leaf (sunlit or shaded) of the solve in ci.
struct PhsLeaf {
  double vcmax_z, tpu_z, kp_z;  ///< capacities at leaf temperature
  double je;                    ///< electron transport rate
  double lmr_z;                 ///< maintenance respiration, unstressed
  double par_z;                 ///< absorbed PAR [W/m2]
  double b = 1.0;               ///< stress factor, ELM: bsun / bsha
  double gs0 = 0.0;             ///< unstressed conductance, ELM: gs0sun / gs0sha
  double ac = 0.0, aj = 0.0, ap = 0.0, ag = 0.0, an = 0.0, gs_mol = 0.0;
};

/// What the two leaves share in the solve in ci.
struct PhsLeafShared {
  bool c3flag;
  double cp, kc, ko, qe, theta_cj, bbb, mbb;
  double gb_mol, cair, oair, rh_can, forc_pbot;
};

/// Gross and net assimilation of one leaf at ci.
// ELM: PhotosynthesisMod :: ci_func_PHS (ac, aj, ap, ag, an)
KOKKOS_INLINE_FUNCTION
void CiFuncPHSAssimilation(double ci, const PhsLeafShared &s, PhsLeaf &l) {
  if (s.c3flag) {
    l.ac = l.b * l.vcmax_z * Kokkos::max(ci - s.cp, 0.0) /
           (ci + s.kc * (1.0 + s.oair / s.ko));
    l.aj = l.je * Kokkos::max(ci - s.cp, 0.0) / (4.0 * ci + 8.0 * s.cp);
    l.ap = 3.0 * l.tpu_z;
  } else {
    l.ac = l.b * l.vcmax_z;
    l.aj = s.qe * l.par_z * 4.6;
    l.ap = l.kp_z * Kokkos::max(ci, 0.0) / s.forc_pbot;
  }
  double r1, r2;
  PhotoQuadratic(s.theta_cj, -(l.ac + l.aj), l.ac * l.aj, r1, r2);
  const double ai = Kokkos::min(r1, r2);
  PhotoQuadratic(PhotoCon::THETA_IP, -(ai + l.ap), ai * l.ap, r1, r2);
  l.ag = Kokkos::max(0.0, Kokkos::min(r1, r2));
  l.an = l.ag - l.b * l.lmr_z;
}

/// Conductance of one leaf from its net assimilation, and the residual in ci.
/// fval is left alone when an < 0 (the caller has set it to 0).
// ELM: PhotosynthesisMod :: ci_func_PHS (gs_mol, fval)
KOKKOS_INLINE_FUNCTION
void CiFuncPHSConductance(double ci, const PhsLeafShared &s, PhsLeaf &l,
                          double &fval) {
  double cs = s.cair - 1.4 / s.gb_mol * l.an * s.forc_pbot;
  cs = Kokkos::max(cs, 10.0e-06);
  const double b0 = Kokkos::max(l.b * s.bbb, 1.0);
  const double bquad = cs * (s.gb_mol - b0) - s.mbb * l.an * s.forc_pbot;
  const double cquad =
      -s.gb_mol * (cs * b0 + s.mbb * l.an * s.forc_pbot * s.rh_can);
  double r1, r2;
  PhotoQuadratic(cs, bquad, cquad, r1, r2);
  l.gs_mol = Kokkos::max(r1, r2);
  if (l.an >= 0.0) {
    if (l.gs_mol > 0.0) {
      fval = ci - s.cair +
             l.an * s.forc_pbot * (1.4 * l.gs_mol + 1.6 * s.gb_mol) /
                 (s.gb_mol * l.gs_mol);
    } else {
      fval = ci - s.cair;
    }
  }
}

/// The residuals in ci of the two leaves. With bflag the stress factors are
/// updated first, from the unstressed conductances gs0.
// ELM: PhotosynthesisMod :: ci_func_PHS
KOKKOS_INLINE_FUNCTION
void CiFuncPHS(const PhsPlant &v, const PhsLeafShared &s, double (&x)[NVEGWCS],
               double cisun, double cisha, double &fvalsun, double &fvalsha,
               PhsLeaf &sun, PhsLeaf &sha, bool bflag, double &qflx_tran_veg) {
  if (bflag)
    CalcStress(v, x, sun.b, sha.b, s.gb_mol, sun.gs0, sha.gs0, qflx_tran_veg);

  CiFuncPHSAssimilation(cisun, s, sun);
  CiFuncPHSAssimilation(cisha, s, sha);

  if (sun.an < 0.0) {
    sun.gs_mol = Kokkos::max(sun.b * s.bbb, 1.0);
    fvalsun = 0.0;
  }
  if (sha.an < 0.0) {
    sha.gs_mol = Kokkos::max(sha.b * s.bbb, 1.0);
    fvalsha = 0.0;
  }
  if (sun.an < 0.0 && sha.an < 0.0) return;

  // ELM solves for gs of both leaves here, also for one with an < 0.
  CiFuncPHSConductance(cisun, s, sun, fvalsun);
  CiFuncPHSConductance(cisha, s, sha, fvalsha);
}

/// Brent's method on the two leaves at once. The caller has bracketed both.
// ELM: PhotosynthesisMod :: brent_PHS
KOKKOS_INLINE_FUNCTION
void BrentPHS(const PhsPlant &v, const PhsLeafShared &sh, double (&x)[NVEGWCS],
              const double (&x1)[2], const double (&x2)[2],
              const double (&f1)[2], const double (&f2)[2], double tol,
              PhsLeaf &sun, PhsLeaf &sha, double (&xout)[2],
              double &qflx_tran_veg) {
  constexpr int ITMAX = 20;
  constexpr double EPS = 1.0e-4;
  double a[2], b[2], c[2], d[2] = {0.0, 0.0}, e[2] = {0.0, 0.0};
  double fa[2], fb[2], fc[2], tol1[2], xm[2];
  for (int i = 0; i < 2; ++i) {
    a[i] = x1[i]; b[i] = x2[i]; c[i] = b[i];
    fa[i] = f1[i]; fb[i] = f2[i]; fc[i] = fb[i];
  }

  for (int iter = 0; iter < ITMAX; ++iter) {
    for (int i = 0; i < 2; ++i) {
      if ((fb[i] > 0.0 && fc[i] > 0.0) || (fb[i] < 0.0 && fc[i] < 0.0)) {
        c[i] = a[i]; fc[i] = fa[i]; d[i] = b[i] - a[i]; e[i] = d[i];
      }
      if (Kokkos::abs(fc[i]) < Kokkos::abs(fb[i])) {
        a[i] = b[i]; b[i] = c[i]; c[i] = a[i];
        fa[i] = fb[i]; fb[i] = fc[i]; fc[i] = fa[i];
      }
      tol1[i] = 2.0 * EPS * Kokkos::abs(b[i]) + 0.5 * tol;
      xm[i] = 0.5 * (c[i] - b[i]);
    }
    if ((Kokkos::abs(xm[0]) <= tol1[0] || fb[0] == 0.0) &&
        (Kokkos::abs(xm[1]) <= tol1[1] || fb[1] == 0.0))
      break;

    for (int i = 0; i < 2; ++i) {
      if (Kokkos::abs(e[i]) >= tol1[i] && Kokkos::abs(fa[i]) > Kokkos::abs(fb[i])) {
        const double s = fb[i] / fa[i];
        double p, q;
        if (a[i] == c[i]) {
          p = 2.0 * xm[i] * s;
          q = 1.0 - s;
        } else {
          q = fa[i] / fc[i];
          const double r = fb[i] / fc[i];
          p = s * (2.0 * xm[i] * q * (q - r) - (b[i] - a[i]) * (r - 1.0));
          q = (q - 1.0) * (r - 1.0) * (s - 1.0);
        }
        if (p > 0.0) q = -q;
        p = Kokkos::abs(p);
        if (2.0 * p < Kokkos::min(3.0 * xm[i] * q - Kokkos::abs(tol1[i] * q),
                                  Kokkos::abs(e[i] * q))) {
          e[i] = d[i]; d[i] = p / q;
        } else {
          d[i] = xm[i]; e[i] = d[i];
        }
      } else {
        d[i] = xm[i]; e[i] = d[i];
      }
      a[i] = b[i]; fa[i] = fb[i];
      // Fortran sign(tol1, xm): the magnitude of tol1 with the sign of xm.
      b[i] += (Kokkos::abs(d[i]) > tol1[i]) ? d[i]
                                            : Kokkos::copysign(tol1[i], xm[i]);
    }
    CiFuncPHS(v, sh, x, b[0], b[1], fb[0], fb[1], sun, sha, false, qflx_tran_veg);
    if (fb[0] == 0.0 && fb[1] == 0.0) break;
  }
  xout[0] = b[0];
  xout[1] = b[1];
}

/// ci of the two leaves, their stress factors, the plant water potentials
/// and the transpiration. cisun and cisha hold the first guess on entry.
// ELM: PhotosynthesisMod :: hybrid_PHS
KOKKOS_INLINE_FUNCTION
void HybridPHS(const PhsPlant &v, const PhsLeafShared &s, double &cisun,
               double &cisha, PhsLeaf &sun, PhsLeaf &sha,
               double (&vegwp)[NVEGWCS], double &qflx_tran_veg) {
  constexpr double TOLDB = 1.0e-2, EPS = 1.0e-2, EPS1 = 1.0e-4;
  constexpr int ITMAX = 3;

  double x[NVEGWCS];
  double x0sun = cisun, x0sha = cisha, x1sun = cisun, x1sha = cisha;
  double f0sun = 0.0, f0sha = 0.0, f1sun = 0.0, f1sha = 0.0;
  bool bflag = false;
  double b0sun = -1.0, b0sha = -1.0;
  sun.b = 1.0;
  sha.b = 1.0;

  for (int iter1 = 1;; ++iter1) {  // the stress factors
    for (int i = 0; i < NVEGWCS; ++i) x[i] = vegwp[i];
    x0sun = Kokkos::max(0.1, x1sun);
    x1sun = 0.99 * x1sun;
    x0sha = Kokkos::max(0.1, x1sha);
    x1sha = 0.99 * x1sha;
    const double tolsun = Kokkos::abs(x1sun) * EPS;
    const double tolsha = Kokkos::abs(x1sha) * EPS;

    CiFuncPHS(v, s, x, x0sun, x0sha, f0sun, f0sha, sun, sha, bflag, qflx_tran_veg);
    const double dbsun = b0sun - sun.b;
    const double dbsha = b0sha - sha.b;
    b0sun = sun.b;
    b0sha = sha.b;
    bflag = false;
    CiFuncPHS(v, s, x, x1sun, x1sha, f1sun, f1sha, sun, sha, bflag, qflx_tran_veg);

    double minf = 0.0, minxsun = x1sun, minxsha = x1sha;
    for (int iter2 = 1;; ++iter2) {  // ci
      if (Kokkos::abs(f0sun) < EPS1 && Kokkos::abs(f0sha) < EPS1) {
        x1sun = x0sun;
        x1sha = x0sha;
        break;
      }
      if (Kokkos::abs(f1sun) < EPS1 && Kokkos::abs(f1sha) < EPS1) break;

      const double dxsun = (f1sun - f0sun == 0.0)
          ? 0.5 * (x1sun + x0sun) - x1sun
          : -f1sun * (x1sun - x0sun) / (f1sun - f0sun);
      const double dxsha = (f1sha - f0sha == 0.0)
          ? 0.5 * (x1sha + x0sha) - x1sha
          : -f1sha * (x1sha - x0sha) / (f1sha - f0sha);
      x0sun = x1sun;
      x1sun = x1sun + dxsun;
      x0sha = x1sha;
      x1sha = x1sha + dxsha;

      // f0 is not moved along with x0: ELM does not either.
      CiFuncPHS(v, s, x, x1sun, x1sha, f1sun, f1sha, sun, sha, bflag, qflx_tran_veg);

      if (Kokkos::abs(dxsun) < tolsun && Kokkos::abs(dxsha) < tolsha) {
        x0sun = x1sun;
        x0sha = x1sha;
        break;
      }
      if (iter2 == 1 || Kokkos::abs(f1sun + f1sha) < minf) {
        minf = Kokkos::abs(f1sun + f1sha);
        minxsun = x1sun;
        minxsha = x1sha;
      }
      if (Kokkos::abs(f1sun) < EPS1 && Kokkos::abs(f1sha) < EPS1) break;

      if (f1sun * f0sun < 0.0 && f1sha * f0sha < 0.0) {
        // Its root goes to x0, which the next pass overwrites; what stays is
        // the leaf state (gs_mol, an, ag) of its last evaluation.
        const double xa[2] = {x0sun, x0sha}, xb[2] = {x1sun, x1sha};
        const double ya[2] = {f0sun, f0sha}, yb[2] = {f1sun, f1sha};
        double root[2];
        BrentPHS(v, s, x, xa, xb, ya, yb, tolsun, sun, sha, root, qflx_tran_veg);
        x0sun = root[0];
        x0sha = root[1];
        break;
      }
      if (iter2 > ITMAX) {
        x1sun = minxsun;
        x1sha = minxsha;
        CiFuncPHS(v, s, x, x1sun, x1sha, f1sun, f1sha, sun, sha, bflag, qflx_tran_veg);
        break;
      }
    }

    if (sun.b > 0.01) sun.gs0 = sun.gs_mol / sun.b;
    if (sha.b > 0.01) sha.gs0 = sha.gs_mol / sha.b;
    bflag = true;
    if (Kokkos::abs(dbsun) < TOLDB && Kokkos::abs(dbsha) < TOLDB) break;
    if (iter1 > ITMAX) break;
  }
  cisun = x1sun;
  cisha = x1sha;

  double soilflux;
  GetVegWp(v, x, s.gb_mol, sun.gs_mol, sha.gs_mol, soilflux);
  for (int i = 0; i < NVEGWCS; ++i) vegwp[i] = x[i];
  qflx_tran_veg = (soilflux < 0.0) ? 0.0 : soilflux;
}

/// Leaf inputs of the plant hydraulics solve. The fields are PhotoInput's,
/// with both leaves where they differ and no btran, which is an output.
struct PhsInput {
  double t_veg, t10, rb, dayl_factor, esat_tv, eair, oair, cair;
  double parsun_z, parsha_z;          ///< absorbed PAR per unit LAI [W/m2]
  double laisun_z, laisha_z;          ///< sunlit, shaded leaf area of the layer [-]
  double vcmaxcintsun, vcmaxcintsha;  ///< leaf-to-canopy scaling, from SurfaceAlbedo
};

/// What the plant hydraulics solve returns, besides vegwp. The leaf outputs
/// are PhotoOutput's; its ac, aj, ap and vcmax25_top are not set.
struct PhsOutput {
  PhotoOutput sun, sha;
  double bsun, bsha;      ///< stress factors of the leaves [0-1]
  double btran;           ///< their mean, weighted by leaf area [0-1]
  double qflx_tran_veg;   ///< transpiration [mm/s]
};

/// One patch, one canopy layer, both leaves. vegwp is read and written.
// ELM: PhotosynthesisMod :: PhotosynthesisHydraulicStress
KOKKOS_INLINE_FUNCTION
void PhotosynthesisHydraulicStressPatch(const PhsInput &in, const PhsPlant &v,
                                        const PhotoPftParams &pft,
                                        const PhotoUniform &u,
                                        double (&vegwp)[NVEGWCS],
                                        PhsOutput &out) {
  using Kokkos::exp;
  using Kokkos::pow;
  constexpr double RSMAX0 = PhotoCon::RSMAX0;
  const double t_veg = in.t_veg;
  const bool c3flag = (static_cast<int>(Kokkos::round(pft.c3psn)) == 1);
  const double act25 = u.act25 * 1000.0 / 60.0;
  const double lmrc = PhotoFth25(u.lmrhd, u.lmrse);

  PhsLeafShared s;
  s.c3flag = c3flag;
  s.qe = pft.qe;
  s.theta_cj = pft.theta_cj;
  // Not scaled by the soil water stress here, unlike Photosynthesis.
  s.bbb = pft.bbbopt;
  s.mbb = pft.mbbopt;
  s.cair = in.cair;
  s.oair = in.oair;
  s.forc_pbot = v.forc_pbot;
  const double kc25 = (404.9 / 1.0e06) * v.forc_pbot;
  const double ko25 = (278.4 / 1.0e03) * v.forc_pbot;
  const double sco = 0.5 * 0.209 / (42.75 / 1.0e06);
  const double cp25 = 0.5 * in.oair / sco;
  s.kc = kc25 * PhotoFt(t_veg, u.kcha);
  s.ko = ko25 * PhotoFt(t_veg, u.koha);
  s.cp = cp25 * PhotoFt(t_veg, u.cpha);

  // Canopy-top capacities, as in PhotosynthesisPatch.
  const double lnc = 1.0 / (pft.slatop * pft.leafcn);
  double vcmax25top = lnc * pft.flnr * u.fnr * act25 * in.dayl_factor;
  if (!u.use_cn) vcmax25top *= pft.fnitr;
  const double t10c = Kokkos::min(Kokkos::max(in.t10 - TFRZ, 11.0), 35.0);
  const double jmax25top = (2.59 - 0.035 * t10c) * vcmax25top;
  const double tpu25top = 0.167 * vcmax25top;
  const double kp25top = 20000.0 * vcmax25top;
  double lmr25top;
  if (u.use_cn) {
    lmr25top = 2.525e-6 * pow(u.q10_mr, (25.0 - 20.0) / 10.0);
    lmr25top = lmr25top * lnc / 12.e-06;
  } else {
    lmr25top = vcmax25top * (c3flag ? 0.015 : 0.025);
  }

  const double cf = v.forc_pbot / (PhotoCon::RGAS * 1.0e-3 * v.tgcm) * 1.0e06;
  const double gb = 1.0 / in.rb;
  s.gb_mol = gb * cf;

  // The sunlit PAR decides for both leaves.
  const bool night = in.parsun_z <= 0.0;
  const double nscaler[2] = {in.vcmaxcintsun, in.vcmaxcintsha};
  const double par_z[2] = {in.parsun_z, in.parsha_z};
  const double q10 = pow(2.0, (t_veg - (TFRZ + 25.0)) / 10.0);
  PhsLeaf leaf[2];
  for (int i = 0; i < 2; ++i) {
    PhsLeaf &l = leaf[i];
    l.par_z = par_z[i];
    const double lmr25 = lmr25top * nscaler[i];
    if (c3flag) {
      l.lmr_z = lmr25 * PhotoFt(t_veg, u.lmrha) *
                PhotoFth(t_veg, u.lmrhd, u.lmrse, lmrc);
    } else {
      l.lmr_z = lmr25 * q10;
      l.lmr_z = l.lmr_z / (1.0 + exp(1.3 * (t_veg - (TFRZ + 55.0))));
    }
    l.vcmax_z = l.tpu_z = l.kp_z = l.je = 0.0;
    if (night) continue;

    const double vcmax25 = vcmax25top * nscaler[i];
    const double jmax25 = jmax25top * nscaler[i];
    const double tpu25 = tpu25top * nscaler[i];
    const double kp25 = kp25top * nscaler[i];
    const double vcmaxse = 668.39 - 1.07 * t10c;
    const double jmaxse = 659.70 - 0.75 * t10c;
    const double vcmaxc = PhotoFth25(u.vcmaxhd, vcmaxse);
    const double jmaxc = PhotoFth25(u.jmaxhd, jmaxse);
    const double tpuc = PhotoFth25(u.tpuhd, vcmaxse);
    if (c3flag) {
      l.vcmax_z = vcmax25 * PhotoFt(t_veg, u.vcmaxha) *
                  PhotoFth(t_veg, u.vcmaxhd, vcmaxse, vcmaxc);
    } else {
      l.vcmax_z = vcmax25 * q10;
      l.vcmax_z = l.vcmax_z / (1.0 + exp(0.2 * ((TFRZ + 15.0) - t_veg)));
      l.vcmax_z = l.vcmax_z / (1.0 + exp(0.3 * (t_veg - (TFRZ + 40.0))));
    }
    const double jmax_z = jmax25 * PhotoFt(t_veg, u.jmaxha) *
                          PhotoFth(t_veg, u.jmaxhd, jmaxse, jmaxc);
    l.tpu_z = tpu25 * PhotoFt(t_veg, u.tpuha) *
              PhotoFth(t_veg, u.tpuhd, vcmaxse, tpuc);
    l.kp_z = kp25 * q10;

    const double qabs = 0.5 * (1.0 - PhotoCon::FNPS) * par_z[i] * 4.6;
    double r1, r2;
    PhotoQuadratic(PhotoCon::THETA_PSII, -(qabs + jmax_z), qabs * jmax_z, r1, r2);
    l.je = Kokkos::min(r1, r2);
  }

  double ci[2] = {0.0, 0.0};
  double rs_z[2];
  if (night) {
    vegwp[PhsCon::SUN] = 1.0;  // the flag for night that CalcStress reads
    CalcStress(v, vegwp, leaf[0].b, leaf[1].b, s.gb_mol, s.bbb, s.bbb,
               out.qflx_tran_veg);
    for (int i = 0; i < 2; ++i) {
      leaf[i].an = leaf[i].ag - leaf[i].b * leaf[i].lmr_z;
      leaf[i].gs_mol = Kokkos::max(leaf[i].b * s.bbb, 1.0);
      rs_z[i] = Kokkos::min(RSMAX0, 1.0 / leaf[i].gs_mol * cf);
    }
  } else {
    s.rh_can = Kokkos::min(in.eair, in.esat_tv) / in.esat_tv;
    ci[0] = ci[1] = (c3flag ? 0.7 : 0.4) * in.cair;
    HybridPHS(v, s, ci[0], ci[1], leaf[0], leaf[1], vegwp, out.qflx_tran_veg);
    for (int i = 0; i < 2; ++i) {
      PhsLeaf &l = leaf[i];
      // After the transpiration was computed, as in ELM.
      if (l.an < 0.0) l.gs_mol = Kokkos::max(l.b * s.bbb, 1.0);
      ci[i] = in.cair - l.an * v.forc_pbot *
                            (1.4 * l.gs_mol + 1.6 * s.gb_mol) /
                            (s.gb_mol * l.gs_mol);
      const double gs = l.gs_mol / cf;
      rs_z[i] = Kokkos::min(1.0 / gs, RSMAX0);
    }
  }

  // Canopy sum over the one layer; see PhotosynthesisPatch.
  const double lai_z[2] = {in.laisun_z, in.laisha_z};
  PhotoOutput *po[2] = {&out.sun, &out.sha};
  for (int i = 0; i < 2; ++i) {
    const bool lit = lai_z[i] > 0.0;
    po[i]->rs = lit ? rs_z[i] : 0.0;
    po[i]->psn = lit ? leaf[i].ag : 0.0;
    po[i]->lmr = lit ? leaf[i].lmr_z : 0.0;  // not scaled by b, as in ELM
    po[i]->ci = ci[i];
    po[i]->gs_mol = leaf[i].gs_mol;
    po[i]->ag = leaf[i].ag;
    po[i]->an = leaf[i].an;
  }

  out.bsun = leaf[0].b;
  out.bsha = leaf[1].b;
  const double laican = lai_z[0] + lai_z[1];
  out.btran = (laican > 0.0)
      ? out.bsun * (lai_z[0] / laican) + out.bsha * (lai_z[1] / laican)
      : out.bsun;
}

} // namespace KELM

#endif // KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_IMPL_H
