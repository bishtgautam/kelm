/// @file SurfaceAlbedoImpl.h
/// SurfaceAlbedo: SoilAlbedo plus the Sellers two-stream canopy solution.
///
/// Ported from elmxxSurfaceAlbedoKernelMod.F90, which this replaces. That
/// Fortran kernel replays against ELM restarts at 2.4e-15 over 68 restarts and
/// a full diurnal cycle, so it is the reference.
///
/// Snow albedo is held at the cold-start constant because SNICAR is not
/// ported; see the deferred-track notes in plans/STATUS.md.
#ifndef ELMXX_SURFACE_ALBEDO_IMPL_H
#define ELMXX_SURFACE_ALBEDO_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SurfaceAlbedoData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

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
        if (d.coszen(c) <= 0.0) return;
        const int isc = d.soil_color(c);
        if (isc < 1 || isc > MXSOIL_COLOR) return;   // colour 0 = no soil albedo
        const double inc = Kokkos::fmax(0.11 - 0.40 * d.h2osoi_vol(c, 0), 0.0);
        for (int ib = 0; ib < NUMRAD; ++ib) {
          d.albsod(c, ib) = Kokkos::fmin(albsat(isc, ib) + inc, albdry(isc, ib));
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
        if (isc < 1 || isc > MXSOIL_COLOR) return;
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

        double elai_p = d.elai(p); if (elai_p < 0.05) elai_p = 0.0;
        d.nrad(p) = 1;                       // nlevcan == 1 throughout
        d.tlai_z(p) = elai_p;
        if (elai_p > 0.0)
          d.vcmaxcintsha(p) = (1.0 - Kokkos::exp(-EXTKN * elai_p)) / EXTKN / elai_p;

        const int c = d.patch_column(p);
        if (c < 0) return;
        if (d.coszen(c) <= 0.0) return;      // night: ELM computes nothing

        double esai_p = d.esai(p); if (esai_p < 0.05) esai_p = 0.0;
        if (elai_p + esai_p <= 0.0) {
          for (int ib = 0; ib < NUMRAD; ++ib) {
            d.albd(p, ib) = d.albgrd(c, ib);
            d.albi(p, ib) = d.albgri(c, ib);
            d.ftdd(p, ib) = 1.0;
            d.ftid(p, ib) = 0.0;
            d.ftii(p, ib) = 1.0;
          }
          return;
        }

        const double cosz = Kokkos::fmax(0.001, d.coszen(c));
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
          const double s1 = Kokkos::exp(-Kokkos::fmin(h * (elai_p + esai_p), 40.0));
          const double s2 = Kokkos::exp(-Kokkos::fmin(twostext * (elai_p + esai_p), 40.0));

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

          double a1 = h1 / sigma * (1.0 - s2 * s2) / (2.0 * twostext)
                    + h2 * (1.0 - s2 * s1) / (twostext + h)
                    + h3 * (1.0 - s2 / s1) / (twostext - h);
          double a2 = h4 / sigma * (1.0 - s2 * s2) / (2.0 * twostext)
                    + h5 * (1.0 - s2 * s1) / (twostext + h)
                    + h6 * (1.0 - s2 / s1) / (twostext - h);
          const double fabd_sun = (1.0 - om) * (1.0 - s2 + 1.0 / avmu * (a1 + a2));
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

          a1 = h7 * (1.0 - s2 * s1) / (twostext + h) + h8 * (1.0 - s2 / s1) / (twostext - h);
          a2 = h9 * (1.0 - s2 * s1) / (twostext + h) + h10 * (1.0 - s2 / s1) / (twostext - h);
          const double fabi_sun = (1.0 - om) / avmu * (a1 + a2);
          const double fabi_sha = d.fabi(p, ib) - fabi_sun;

          if (ib == 0) {
            const double t1 = Kokkos::fmin(twostext * (elai_p + esai_p), 40.0);
            const double fsunz = (1.0 - s2) / Kokkos::fmax(t1, MPE);
            d.fsun_z(p) = fsunz;
            const double laisum = elai_p + esai_p;
            if (fsunz > 0.0 && laisum > 0.0) {
              d.fabd_sun_z(p) = fabd_sun / (fsunz * laisum);
              d.fabi_sun_z(p) = fabi_sun / (fsunz * laisum);
            }
            if (fsunz < 1.0 && laisum > 0.0) {
              d.fabd_sha_z(p) = fabd_sha / ((1.0 - fsunz) * laisum);
              d.fabi_sha_z(p) = fabi_sha / ((1.0 - fsunz) * laisum);
            }
            const double extkb = twostext;
            double vsun = (1.0 - Kokkos::exp(-(EXTKN + extkb) * elai_p)) / (EXTKN + extkb);
            double vsha = (1.0 - Kokkos::exp(-EXTKN * elai_p)) / EXTKN - vsun;
            if (elai_p > 0.0) {
              vsun /= (fsunz * elai_p);
              vsha /= ((1.0 - fsunz) * elai_p);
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

} // namespace ELMXX

#endif // ELMXX_SURFACE_ALBEDO_IMPL_H
