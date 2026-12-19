/// @file SurfaceAlbedoImpl.h
/// SurfaceAlbedo: SoilAlbedo plus the Sellers two-stream canopy solution.
///
/// Ported from kelmSurfaceAlbedoKernelMod.F90, which this replaces. That
/// Fortran kernel replays against ELM restarts at 2.4e-15 over 68 restarts and
/// a full diurnal cycle, so it is the reference.
///
/// Snow albedo is held at the cold-start constant because SNICAR is not
/// ported; see the deferred-track notes in plans/STATUS.md.
#ifndef KELM_SURFACE_ALBEDO_IMPL_H
#define KELM_SURFACE_ALBEDO_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SurfaceAlbedoData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace SurfAlbCon {
  constexpr int MXSOIL_COLOR = 20;
  constexpr double BETADS = 0.5;
  constexpr double BETAIS = 0.5;
  constexpr double MPE    = 1.0e-6;
  constexpr double EXTKN  = 0.30;    ///< leaf nitrogen decay coefficient
  constexpr double ALBSND_CONST = 0.6;  ///< cold-start snow albedo, SNICAR unported
  constexpr double ALBSNI_CONST = 0.6;

  /// Snow single-scattering albedo by band, ELM elm_varcon.
  KOKKOS_INLINE_FUNCTION double omegas(int ib) { return (ib == 0) ? 0.8 : 0.4; }

  /// Saturated and dry soil albedo by colour class and band,
  /// ELM SurfaceAlbedoType.F90:201. Indexed [band][class-1].
  KOKKOS_INLINE_FUNCTION double albsat(int isc, int ib) {
    constexpr double vis[MXSOIL_COLOR] = {
        0.25,0.23,0.21,0.20,0.19,0.18,0.17,0.16,0.15,0.14,
        0.13,0.12,0.11,0.10,0.09,0.08,0.07,0.06,0.05,0.04};
    constexpr double nir[MXSOIL_COLOR] = {
        0.50,0.46,0.42,0.40,0.38,0.36,0.34,0.32,0.30,0.28,
        0.26,0.24,0.22,0.20,0.18,0.16,0.14,0.12,0.10,0.08};
    return (ib == 0) ? vis[isc - 1] : nir[isc - 1];
  }
  KOKKOS_INLINE_FUNCTION double albdry(int isc, int ib) {
    constexpr double vis[MXSOIL_COLOR] = {
        0.36,0.34,0.32,0.31,0.30,0.29,0.28,0.27,0.26,0.25,
        0.24,0.23,0.22,0.20,0.18,0.16,0.14,0.12,0.10,0.08};
    constexpr double nir[MXSOIL_COLOR] = {
        0.61,0.57,0.53,0.51,0.49,0.48,0.45,0.43,0.41,0.39,
        0.37,0.35,0.33,0.31,0.29,0.27,0.25,0.23,0.21,0.16};
    return (ib == 0) ? vis[isc - 1] : nir[isc - 1];
  }
} // namespace SurfAlbCon

// ─────────────────────────────────────────────────────────────────────────
// TOP: sub-grid topographic effect on surface solar radiation
// (ELM: use_top_solar_rad; Hao et al. 2021, GMD). A regression on the cell's
// sky view factor, terrain configuration factor, elevation std. dev. and
// slope/aspect gives four adjustment factors; the patch albedo and
// transmission are then rescaled so that albedo + absorbed + transmitted
// still sums to one (energy is conserved by construction).
// ─────────────────────────────────────────────────────────────────────────

/// The four TOP factors for one patch, band-independent. All zero -- the
/// identity adjustment -- where ELM's regression does not apply.
struct AlbedoTopFactorSet {
  double f_dir  = 0.0;  // ELM: surfalb_vars%f_dir    direct
  double f_rdir = 0.0;  // ELM: surfalb_vars%f_rdir   reflected-direct
  double f_dif  = 0.0;  // ELM: surfalb_vars%f_dif    diffuse
  double f_rdif = 0.0;  // ELM: surfalb_vars%f_rdif   reflected-diffuse
};

namespace SurfAlbTop {
  // ELM's coefficient tables, (coefficient, izen) with izen 0..7 and
  // column 0 a copy of column 1 (Albedo_TOP_Adjustment's DATA statements).
  // Stored [izen][coefficient].
  KOKKOS_INLINE_FUNCTION double coeffDir(int k, int iz) {
    constexpr double t[8][3] = {
        {2.045E+1, 6.792E-1, -2.103E+1}, {2.045E+1, 6.792E-1, -2.103E+1},
        {1.993E+0, 9.284E-1, -2.911E+0}, {5.900E-2, 9.863E-1, -1.045E+0},
        {5.270E-3, 9.942E-1, -9.995E-1}, {2.977E-3, 9.959E-1, -9.990E-1},
        {2.977E-3, 9.959E-1, -9.990E-1}, {8.347E-3, 0.0,      -8.393E-3}};
    return t[iz][k];
  }
  KOKKOS_INLINE_FUNCTION double coeffRdir(int k, int iz) {
    constexpr double t[8][3] = {
        { 2.351E-1, 1.590E-1, -2.332E-1}, { 2.351E-1, 1.590E-1, -2.332E-1},
        { 1.368E-1, 1.642E-1, -1.358E-1}, { 1.254E-1, 1.653E-1, -1.247E-1},
        { 1.274E-1, 1.635E-1, -1.267E-1}, { 1.314E-1, 1.623E-1, -1.307E-1},
        { 1.359E-1, 1.620E-1, -1.352E-1}, {-4.463E-6, 1.556E-1,  1.287E-3}};
    return t[iz][k];
  }
  KOKKOS_INLINE_FUNCTION double coeffDif(int k, int iz) {
    constexpr double t[8][4] = {
        {3.146E-7, 4.385E+0, 6.723E-3, -4.382E+0}, {3.146E-7, 4.385E+0, 6.723E-3, -4.382E+0},
        {6.001E-7, 4.068E+0, 2.456E-2, -4.085E+0}, {7.436E-7, 3.911E+0, 5.606E-2, -3.960E+0},
        {7.806E-7, 3.763E+0, 1.049E-1, -3.863E+0}, {7.581E-7, 3.559E+0, 1.734E-1, -3.727E+0},
        {7.015E-7, 3.298E+0, 2.543E-1, -3.547E+0}, {6.359E-7, 2.984E+0, 0.0,      -2.984E+0}};
    return t[iz][k];
  }
  KOKKOS_INLINE_FUNCTION double coeffRdif(int k, int iz) {
    constexpr double t[8][3] = {
        { 1.493E-1, 1.621E-1, -1.483E-1}, { 1.493E-1, 1.621E-1, -1.483E-1},
        { 1.462E-1, 1.654E-1, -1.454E-1}, { 1.454E-1, 1.673E-1, -1.446E-1},
        { 1.465E-1, 1.683E-1, -1.457E-1}, { 1.443E-1, 1.682E-1, -1.435E-1},
        { 1.446E-1, 1.686E-1, -1.439E-1}, {-3.427E-6, 1.576E-1,  1.199E-3}};
    return t[iz][k];
  }
} // namespace SurfAlbTop

/// The TOP factors for a patch whose cell is at (lat, lon) [radians], for the
/// next radiation step (jday = ELM's nextsw_cday, decl = declinp1). Returns
/// false, leaving the factors zero, where ELM's regression does not apply:
/// night, |lat| >= 1.047 rad (60 deg), or a flat cell (stdev_elev <= 0).
// ELM: SurfaceAlbedoMod :: Albedo_TOP_Adjustment (factor computation)
KOKKOS_INLINE_FUNCTION
bool AlbedoTopFactors(double cosz, double lat, double lon, double decl,
                      double jday, double stdev_elev, double sky_view,
                      double terrain_config, double sinsl_cosas,
                      double sinsl_sinas, AlbedoTopFactorSet &f) {
  using namespace SurfAlbTop;
  constexpr double pi = 3.14159265358979323846;   // ELM's local literal
  f = AlbedoTopFactorSet{};
  if (!(cosz > 0.0 && Kokkos::fabs(lat) < 1.047 && stdev_elev > 0.0)) return false;

  const double next_tod = 86400.0 * (jday - static_cast<double>(static_cast<int>(jday)));
  double lon_180 = lon;
  if (lon_180 > pi) lon_180 = lon_180 - 2.0 * pi;

  double local_timeofday = next_tod + lon_180 / pi * 180.0 * 240.0;
  if (local_timeofday >= 86400.0) local_timeofday = local_timeofday - 86400.0;
  if (local_timeofday < 0.0)      local_timeofday = local_timeofday + 86400.0;

  double solar_inc;
  if (cosz == 1.0) {
    solar_inc = 1.0;
  } else {
    const double sinz = Kokkos::sqrt(1.0 - cosz * cosz);
    double azi = (Kokkos::sin(lat) * cosz - Kokkos::sin(decl)) / (Kokkos::cos(lat) * sinz);
    azi = Kokkos::fmax(-1.0, Kokkos::fmin(1.0, azi));
    azi = Kokkos::acos(-azi);
    if (local_timeofday >= 43200.0) azi = 2.0 * pi - azi;
    azi = pi / 2.0 - azi;
    solar_inc = 1.0 + (sinz / cosz) * (Kokkos::cos(azi) * sinsl_cosas
                                     + Kokkos::sin(azi) * sinsl_sinas);
  }

  const int izen = static_cast<int>((cosz + 0.05) / 0.15);
  // kELM-only guard: at cosz == 1 exactly, izen is 7 and ELM reads column 8,
  // one past its tables. That column's weight dzen1 is ~0 there, so clamping
  // to 7 keeps ELM's answer wherever ELM's is defined.
  const int iz1 = (izen + 1 > 7) ? 7 : izen + 1;
  const double dzen1 = (cosz - (izen * 0.15 - 0.05)) / 0.15;
  const double dzen2 = 1.0 - dzen1;

  double t1, t2;
  t1 = coeffDir(0, izen) * sky_view + coeffDir(1, izen) * solar_inc + coeffDir(2, izen);
  t2 = coeffDir(0, iz1)  * sky_view + coeffDir(1, iz1)  * solar_inc + coeffDir(2, iz1);
  f.f_dir = Kokkos::fmax(-1.0, t2 * dzen1 + t1 * dzen2);

  t1 = coeffRdir(0, izen) * sky_view + coeffRdir(1, izen) * terrain_config + coeffRdir(2, izen);
  t2 = coeffRdir(0, iz1)  * sky_view + coeffRdir(1, iz1)  * terrain_config + coeffRdir(2, iz1);
  f.f_rdir = t2 * dzen1 + t1 * dzen2;

  t1 = coeffDif(0, izen) * stdev_elev + coeffDif(1, izen) * sky_view
     + coeffDif(2, izen) * solar_inc  + coeffDif(3, izen);
  t2 = coeffDif(0, iz1)  * stdev_elev + coeffDif(1, iz1)  * sky_view
     + coeffDif(2, iz1)  * solar_inc  + coeffDif(3, iz1);
  f.f_dif = Kokkos::fmax(-1.0, t2 * dzen1 + t1 * dzen2);

  t1 = coeffRdif(0, izen) * sky_view + coeffRdif(1, izen) * terrain_config + coeffRdif(2, izen);
  t2 = coeffRdif(0, iz1)  * sky_view + coeffRdif(1, iz1)  * terrain_config + coeffRdif(2, iz1);
  f.f_rdif = t2 * dzen1 + t1 * dzen2;
  return true;
}

/// Rescale one band's albedo and fluxes by a TOP factor pair (f_x, f_rx):
/// alb' = fp*alb - (fp - 1), fp = 1 + f_x + f_rx*alb/0.1, floored at alb' = 0.
/// Returns fp, by which the caller also scales its absorbed/transmitted
/// fluxes. With f_x = f_rx = 0 it is the identity (fp = 1).
// ELM: SurfaceAlbedoMod :: TwoStream (use_top_solar_rad blocks) and
//      Albedo_TOP_Adjustment (non-vegetated branch)
KOKKOS_INLINE_FUNCTION
double AlbedoTopAdjust(double f_x, double f_rx, double &alb) {
  const double f_r = f_rx * (alb / 0.1);
  double fp = 1.0 + f_x + f_r;
  double adj = fp * alb - (fp - 1.0);
  if (adj <= 0.0) {
    adj = 0.0;
    fp = 1.0 / (1.0 - alb);
  }
  alb = adj;
  return fp;
}

/// The non-vegetated adjustment (bare ground, lake), for one patch and band,
/// applied to what SurfaceAlbedo's non-vegetated path left.
// ELM: SurfaceAlbedoMod :: Albedo_TOP_Adjustment (is_veg = .false.)
template <class V2>
KOKKOS_INLINE_FUNCTION
void AlbedoTopAdjustNonVeg(const AlbedoTopFactorSet &f, int p, int ib,
                           const V2 &albd, const V2 &albi, const V2 &fabd,
                           const V2 &fabi, const V2 &ftdd, const V2 &ftid,
                           const V2 &ftii) {
  double a = albd(p, ib);
  const double fd = AlbedoTopAdjust(f.f_dir, f.f_rdir, a);
  albd(p, ib) = a;
  fabd(p, ib) *= fd;
  ftdd(p, ib) *= fd;
  ftid(p, ib) *= fd;
  a = albi(p, ib);
  const double fi = AlbedoTopAdjust(f.f_dif, f.f_rdif, a);
  albi(p, ib) = a;
  fabi(p, ib) *= fi;
  ftii(p, ib) *= fi;
}

/// Soil albedo only. Split out from the ground combine because SNICAR needs
/// the underlying soil albedo as an INPUT -- ELM passes albsfc = albsoi -- so
/// the two cannot happen in one pass once SNICAR is in the loop.
// ELM: SurfaceAlbedoMod :: SoilAlbedo
inline void ComputeSoilAlbedo(const SurfaceAlbedoData &d) {
  using namespace SurfAlbCon;
  Kokkos::parallel_for(
      "SoilAlbedo", d.numCols, KOKKOS_LAMBDA(const int c) {
        for (int ib = 0; ib < NUMRAD; ++ib) {
          d.albsod(c, ib) = 0.0; d.albsoi(c, ib) = 0.0;
          d.albgrd(c, ib) = 0.0; d.albgri(c, ib) = 0.0;
        }
        // ELM passes cosinc_col here (= coszen_col without fineTOP).
        if (d.cosinc(c) <= 0.0) return;
        const int isc = d.soil_color(c);
        // use_surfdata_soil_albedo: the column's own albedos, for every soil
        // column (ELM: albsat_col/albdry_col). Otherwise colour 0 = no soil albedo.
        const bool own = d.use_surfdata_soil_albedo;
        if (!own && (isc < 1 || isc > MXSOIL_COLOR)) return;
        const double inc = Kokkos::fmax(0.11 - 0.40 * d.h2osoi_vol(c, 0), 0.0);
        for (int ib = 0; ib < NUMRAD; ++ib) {
          const double asat = own ? d.albsat_col(c, ib) : albsat(isc, ib);
          const double adry = own ? d.albdry_col(c, ib) : albdry(isc, ib);
          d.albsod(c, ib) = Kokkos::fmin(asat + inc, adry);
          d.albsoi(c, ib) = d.albsod(c, ib);
        }
      });
  Kokkos::fence();
}

/// Combine soil and snow into the ground albedo.
/// ELM's albsnd_hst/albsni_hst pass (SurfaceAlbedoMod.F90:744-755).
///
/// A separate loop from the ground combine on purpose: ELM runs it over every
/// non-urban column, not only the sunlit ones, because the zero it writes at
/// night is itself the answer SurfaceRadiation needs. Fusing it into
/// ComputeGroundAlbedo -- which returns early when coszen <= 0 -- would leave
/// the previous step's daytime albedo standing overnight.
// ELM: SurfaceAlbedoMod :: SurfaceAlbedo (albsnd_hst / albsni_hst block)
inline void ComputeSnowAlbedoHistory(const SurfaceAlbedoData &d) {
  using namespace SurfAlbCon;
  const bool use_snicar = d.use_snicar;
  Kokkos::parallel_for(
      "SnowAlbedoHistory", d.numCols, KOKKOS_LAMBDA(const int c) {
        const bool lit_and_snowy = (d.coszen(c) > 0.0) && (d.h2osno(c) > 0.0);
        for (int ib = 0; ib < NUMRAD; ++ib) {
          if (lit_and_snowy) {
            d.albsnd_hst(c, ib) = use_snicar ? d.albsnd(c, ib) : ALBSND_CONST;
            d.albsni_hst(c, ib) = use_snicar ? d.albsni(c, ib) : ALBSNI_CONST;
          } else {
            d.albsnd_hst(c, ib) = 0.0;
            d.albsni_hst(c, ib) = 0.0;
          }
        }
      });
  Kokkos::fence();
}

// ELM: SurfaceAlbedoMod :: SurfaceAlbedo (ground albedo block)
inline void ComputeGroundAlbedo(const SurfaceAlbedoData &d) {
  using namespace SurfAlbCon;
  const bool use_snicar = d.use_snicar;
  Kokkos::parallel_for(
      "GroundAlbedo", d.numCols, KOKKOS_LAMBDA(const int c) {
        if (d.coszen(c) <= 0.0) return;
        const int isc = d.soil_color(c);
        if (!d.use_surfdata_soil_albedo && (isc < 1 || isc > MXSOIL_COLOR)) return;
        const double fsno = d.frac_sno(c);
        for (int ib = 0; ib < NUMRAD; ++ib) {
          const double asnd = use_snicar ? d.albsnd(c, ib) : ALBSND_CONST;
          const double asni = use_snicar ? d.albsni(c, ib) : ALBSNI_CONST;
          d.albgrd(c, ib) = d.albsod(c, ib) * (1.0 - fsno) + asnd * fsno;
          d.albgri(c, ib) = d.albsoi(c, ib) * (1.0 - fsno) + asni * fsno;
        }
      });
  Kokkos::fence();
}

/// Sellers canopy two-stream, per patch. Split out so the natural entry point
/// can interleave SNICAR between the soil and ground albedo passes without
/// duplicating this.
// ELM: SurfaceAlbedoMod :: TwoStream
inline void ComputeCanopyTwoStream(const SurfaceAlbedoData &d) {
  using namespace SurfAlbCon;

  Kokkos::parallel_for(
      "TwoStream", d.numPatches, KOKKOS_LAMBDA(const int p) {
        for (int ib = 0; ib < NUMRAD; ++ib) {
          d.albd(p, ib) = 1.0; d.albi(p, ib) = 1.0;
          d.fabd(p, ib) = 0.0; d.fabi(p, ib) = 0.0;
          d.ftdd(p, ib) = 0.0; d.ftid(p, ib) = 0.0; d.ftii(p, ib) = 0.0;
        }
        d.fsun_z(p) = 0.0;
        d.fabd_sun_z(p) = 0.0; d.fabi_sun_z(p) = 0.0;
        d.fabd_sha_z(p) = 0.0; d.fabi_sha_z(p) = 0.0;
        d.vcmaxcintsun(p) = 0.0; d.vcmaxcintsha(p) = 0.0;

        // No minimum LAI here: ELM's 0.05 cutoff is SatellitePhenology's (SP),
        // which has already applied it. BGC's leaf area starts below it.
        const double elai_p = d.elai(p);
        d.nrad(p) = 1;                       // nlevcan == 1 throughout
        d.tlai_z(p) = elai_p;
        if (elai_p > 0.0)
          d.vcmaxcintsha(p) = (1.0 - Kokkos::exp(-EXTKN * elai_p)) / EXTKN / elai_p;

        const int c = d.patch_column(p);
        if (c < 0) return;
        if (d.coszen(c) <= 0.0) return;      // night: ELM computes nothing

        // TOP factors, computed before either branch as ELM does (its
        // Albedo_TOP_Adjustment call precedes TwoStream). All zero -- an
        // exact identity below -- with TOP off or where it does not apply.
        AlbedoTopFactorSet tf;
        if (d.use_top) {
          const int g = d.col_gridcell(c);
          AlbedoTopFactors(d.coszen(c), d.lat_rad(g), d.lon_rad(g), d.declin,
                           d.jday, d.stdev_elev(g), d.sky_view(g),
                           d.terrain_config(g), d.sinsl_cosas(g),
                           d.sinsl_sinas(g), tf);
        }

        const double esai_p = d.esai(p);
        if (elai_p + esai_p <= 0.0) {
          for (int ib = 0; ib < NUMRAD; ++ib) {
            d.albd(p, ib) = d.albgrd(c, ib);
            d.albi(p, ib) = d.albgri(c, ib);
            d.ftdd(p, ib) = 1.0;
            d.ftid(p, ib) = 0.0;
            d.ftii(p, ib) = 1.0;
            if (d.use_top)
              AlbedoTopAdjustNonVeg(tf, p, ib, d.albd, d.albi, d.fabd, d.fabi,
                                    d.ftdd, d.ftid, d.ftii);
          }
          return;
        }

        // ELM's TwoStream gets cosinc_patch (= coszen without fineTOP).
        const double cosz = Kokkos::fmax(0.001, d.cosinc(c));
        // fineTOP: leaf and stem area projected onto the slope (ELM:
        // elaislope/esaislope). The unscaled elai_p/esai_p still weight the
        // leaf and stem optics, as ELM's wl/ws do.
        const double elai_s = d.use_finetop ? elai_p * d.cos_slope(c) : elai_p;
        const double esai_s = d.use_finetop ? esai_p * d.cos_slope(c) : esai_p;
        double chil = Kokkos::fmin(Kokkos::fmax(d.xl(p), -0.4), 0.6);
        if (Kokkos::fabs(chil) <= 0.01) chil = 0.01;
        const double phi1 = 0.5 - 0.633 * chil - 0.330 * chil * chil;
        const double phi2 = 0.877 * (1.0 - 2.0 * phi1);
        const double gdir = phi1 + phi2 * cosz;
        const double twostext = gdir / cosz;
        const double avmu = (1.0 - phi1 / phi2 * Kokkos::log((phi1 + phi2) / phi1)) / phi2;
        const double temp0 = gdir + phi2 * cosz;
        const double temp1 = phi1 * cosz;
        const double temp2v = 1.0 - temp1 / temp0 * Kokkos::log((temp1 + temp0) / temp1);
        const double wl = elai_p / Kokkos::fmax(elai_p + esai_p, MPE);
        const double ws = esai_p / Kokkos::fmax(elai_p + esai_p, MPE);

        for (int ib = 0; ib < NUMRAD; ++ib) {
          const double rho_b = Kokkos::fmax(d.rhol(p, ib) * wl + d.rhos(p, ib) * ws, MPE);
          const double tau_b = Kokkos::fmax(d.taul(p, ib) * wl + d.taus(p, ib) * ws, MPE);
          const double omegal = rho_b + tau_b;
          const double asu = 0.5 * omegal * gdir / temp0 * temp2v;
          const double betadl = (1.0 + avmu * twostext) / (omegal * avmu * twostext) * asu;
          const double half = (1.0 + chil) / 2.0;
          const double betail = 0.5 * ((rho_b + tau_b) + (rho_b - tau_b) * half * half) / omegal;

          double om, betad, betai;
          if (d.t_veg(p) > TFRZ) {
            om = omegal; betad = betadl; betai = betail;
          } else {
            const double fw = d.fwet(p);
            om = (1.0 - fw) * omegal + fw * omegas(ib);
            betad = ((1.0 - fw) * omegal * betadl + fw * omegas(ib) * BETADS) / om;
            betai = ((1.0 - fw) * omegal * betail + fw * omegas(ib) * BETAIS) / om;
          }

          const double b = 1.0 - om + om * betai;
          const double c1 = om * betai;
          const double tmp0 = avmu * twostext;
          const double dd = tmp0 * om * betad;
          const double f = tmp0 * om * (1.0 - betad);
          const double tmp1 = b * b - c1 * c1;
          const double h = Kokkos::sqrt(tmp1) / avmu;
          const double sigma = tmp0 * tmp0 - tmp1;
          const double p1 = b + avmu * h;
          const double p2 = b - avmu * h;
          const double p3 = b + tmp0;
          const double p4 = b - tmp0;
          const double s1 = Kokkos::exp(-Kokkos::fmin(h * (elai_s + esai_s), 40.0));
          const double s2 = Kokkos::exp(-Kokkos::fmin(twostext * (elai_s + esai_s), 40.0));

          // ---- direct beam ----
          double u1 = b - c1 / Kokkos::fmax(d.albgrd(c, ib), MPE);
          double u2 = b - c1 * d.albgrd(c, ib);
          const double u3 = f + c1 * d.albgrd(c, ib);
          double tmp2 = u1 - avmu * h;
          double tmp3 = u1 + avmu * h;
          double d1 = p1 * tmp2 / s1 - p2 * tmp3 * s1;
          double tmp4 = u2 + avmu * h;
          double tmp5 = u2 - avmu * h;
          double d2 = tmp4 / s1 - tmp5 * s1;
          const double h1 = -dd * p4 - c1 * f;
          const double tmp6 = dd - h1 * p3 / sigma;
          const double tmp7 = (dd - c1 - h1 / sigma * (u1 + tmp0)) * s2;
          const double h2 = (tmp6 * tmp2 / s1 - p2 * tmp7) / d1;
          const double h3 = -(tmp6 * tmp3 * s1 - p1 * tmp7) / d1;
          const double h4 = -f * p3 - c1 * dd;
          const double tmp8 = h4 / sigma;
          const double tmp9 = (u3 - tmp8 * (u2 - tmp0)) * s2;
          const double h5 = -(tmp8 * tmp4 / s1 + tmp9) / d2;
          const double h6 = (tmp8 * tmp5 * s1 + tmp9) / d2;

          d.albd(p, ib) = h1 / sigma + h2 + h3;
          d.ftid(p, ib) = h4 * s2 / sigma + h5 * s1 + h6 / s1;
          d.ftdd(p, ib) = s2;
          d.fabd(p, ib) = 1.0 - d.albd(p, ib)
                        - (1.0 - d.albgrd(c, ib)) * d.ftdd(p, ib)
                        - (1.0 - d.albgri(c, ib)) * d.ftid(p, ib);

          // ELM: TwoStream, use_top_solar_rad block (direct). fd = 1 with
          // TOP off, so the products below are exact identities then.
          double fd = 1.0;
          if (d.use_top) {
            double a = d.albd(p, ib);
            fd = AlbedoTopAdjust(tf.f_dir, tf.f_rdir, a);
            d.albd(p, ib) = a;
            d.fabd(p, ib) *= fd;
            d.ftdd(p, ib) *= fd;
            d.ftid(p, ib) *= fd;
          }

          double a1 = h1 / sigma * (1.0 - s2 * s2) / (2.0 * twostext)
                    + h2 * (1.0 - s2 * s1) / (twostext + h)
                    + h3 * (1.0 - s2 / s1) / (twostext - h);
          double a2 = h4 / sigma * (1.0 - s2 * s2) / (2.0 * twostext)
                    + h5 * (1.0 - s2 * s1) / (twostext + h)
                    + h6 * (1.0 - s2 / s1) / (twostext - h);
          const double fabd_sun = (1.0 - om) * (1.0 - s2 + 1.0 / avmu * (a1 + a2)) * fd;
          const double fabd_sha = d.fabd(p, ib) - fabd_sun;

          // ---- diffuse ----
          u1 = b - c1 / Kokkos::fmax(d.albgri(c, ib), MPE);
          u2 = b - c1 * d.albgri(c, ib);
          tmp2 = u1 - avmu * h;
          tmp3 = u1 + avmu * h;
          d1 = p1 * tmp2 / s1 - p2 * tmp3 * s1;
          tmp4 = u2 + avmu * h;
          tmp5 = u2 - avmu * h;
          d2 = tmp4 / s1 - tmp5 * s1;
          const double h7 = (c1 * tmp2) / (d1 * s1);
          const double h8 = (-c1 * tmp3 * s1) / d1;
          const double h9 = tmp4 / (d2 * s1);
          const double h10 = (-tmp5 * s1) / d2;

          d.albi(p, ib) = h7 + h8;
          d.ftii(p, ib) = h9 * s1 + h10 / s1;
          d.fabi(p, ib) = 1.0 - d.albi(p, ib) - (1.0 - d.albgri(c, ib)) * d.ftii(p, ib);

          // ELM: TwoStream, use_top_solar_rad block (diffuse).
          double fi = 1.0;
          if (d.use_top) {
            double a = d.albi(p, ib);
            fi = AlbedoTopAdjust(tf.f_dif, tf.f_rdif, a);
            d.albi(p, ib) = a;
            d.fabi(p, ib) *= fi;
            d.ftii(p, ib) *= fi;
          }

          a1 = h7 * (1.0 - s2 * s1) / (twostext + h) + h8 * (1.0 - s2 / s1) / (twostext - h);
          a2 = h9 * (1.0 - s2 * s1) / (twostext + h) + h10 * (1.0 - s2 / s1) / (twostext - h);
          const double fabi_sun = (1.0 - om) / avmu * (a1 + a2) * fi;
          const double fabi_sha = d.fabi(p, ib) - fabi_sun;

          if (ib == 0) {
            const double t1 = Kokkos::fmin(twostext * (elai_s + esai_s), 40.0);
            const double fsunz = (1.0 - s2) / Kokkos::fmax(t1, MPE);
            d.fsun_z(p) = fsunz;
            const double laisum = elai_s + esai_s;
            if (fsunz > 0.0 && laisum > 0.0) {
              d.fabd_sun_z(p) = fabd_sun / (fsunz * laisum);
              d.fabi_sun_z(p) = fabi_sun / (fsunz * laisum);
            }
            if (fsunz < 1.0 && laisum > 0.0) {
              d.fabd_sha_z(p) = fabd_sha / ((1.0 - fsunz) * laisum);
              d.fabi_sha_z(p) = fabi_sha / ((1.0 - fsunz) * laisum);
            }
            const double extkb = twostext;
            double vsun = (1.0 - Kokkos::exp(-(EXTKN + extkb) * elai_s)) / (EXTKN + extkb);
            double vsha = (1.0 - Kokkos::exp(-EXTKN * elai_s)) / EXTKN - vsun;
            if (elai_s > 0.0) {
              vsun /= (fsunz * elai_s);
              vsha /= ((1.0 - fsunz) * elai_s);
            } else {
              vsun = 0.0; vsha = 0.0;
            }
            d.vcmaxcintsun(p) = vsun;
            d.vcmaxcintsha(p) = vsha;
          }
        }
      });
  Kokkos::fence();
}

/// Full surface albedo with the cold-start snow constant. Kept for callers
/// and tests that have no SNICAR tables.
// ELM: SurfaceAlbedoMod :: SurfaceAlbedo
inline void ComputeSurfaceAlbedo(const SurfaceAlbedoData &d) {
  ComputeSoilAlbedo(d);
  ComputeGroundAlbedo(d);
  ComputeCanopyTwoStream(d);
}

} // namespace KELM

#endif // KELM_SURFACE_ALBEDO_IMPL_H
