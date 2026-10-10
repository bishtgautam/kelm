/// @file UrbanAlbedoImpl.h
/// Per-landunit urban albedo kernel: incident direct and diffuse solar on the
/// canyon surfaces, urban snow albedo, and multiple reflection in the canyon.
///
/// Produces UrbanRadiation's shortwave inputs (`sabsDir`/`sabsDif` on each of
/// the five surfaces, per unit incident flux) and the urban column and patch
/// albedos. Runs at the end of a step with the NEXT step's `coszen`, as
/// SurfaceAlbedo does (plan Stage 6.7, U3).
///
/// Reference: components/elm/src/biogeophys/UrbanAlbedoMod.F90
/// URBANxx:   urbanxx/src/UrbanShortwaveRad.cpp (the same algorithm, ported
///            earlier; ELMxx follows ELM's arithmetic order instead, so that a
///            replay against ELM agrees at round-off)

#ifndef ELMXX_URBAN_ALBEDO_IMPL_H
#define ELMXX_URBAN_ALBEDO_IMPL_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "data_types/UrbanData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ELM: UrbanAlbedoMod :: net_solar local n, errcrit
constexpr int    URBAN_SW_MAX_ITERATIONS = 50;
constexpr double URBAN_SW_ERRCRIT        = 0.00001;

// ELM: UrbanAlbedoMod :: SnowAlbedo parameters snal0, snal1 -- Marshall (1989)
// with three times LSM's soot; snow age ignored.
constexpr double URBAN_SNOW_ALBEDO_VIS = 0.66;
constexpr double URBAN_SNOW_ALBEDO_NIR = 0.56;

/// Canyon incident solar per unit incident flux, one band.
struct UrbanIncident {
  Real road;       // per unit ground area
  Real sunwall;    // per unit wall area
  Real shadewall;  // per unit wall area
};

/// Direct beam on road and walls, integrated over canyon orientations
/// (Masson 2000). Valid for coszen > 0 only.
// ELM: UrbanAlbedoMod :: incident_direct
// URBANxx: UrbanShortwaveRad.cpp :: ComputeIncidentRadiation
KOKKOS_INLINE_FUNCTION
UrbanIncident UrbanIncidentDirect(const Real coszen, const Real hwr,
                                  const Real sdir) {
  const Real zen    = Kokkos::acos(coszen);
  const Real theta0 = Kokkos::asin(Kokkos::fmin(
      (1.0 / (hwr * Kokkos::tan(Kokkos::fmax(zen, 0.000001)))), 1.0));
  const Real tanzen = Kokkos::tan(zen);

  UrbanIncident s;
  s.shadewall = 0.0;
  s.road = sdir * (2.0 * theta0 / RPI -
                   2.0 / RPI * hwr * tanzen * (1.0 - Kokkos::cos(theta0)));
  s.sunwall = 2.0 * sdir *
              ((1.0 / hwr) * (0.5 - theta0 / RPI) +
               (1.0 / RPI) * tanzen * (1.0 - Kokkos::cos(theta0)));
  return s;
}

/// Diffuse on road and walls: sky view factors.
// ELM: UrbanAlbedoMod :: incident_diffuse
KOKKOS_INLINE_FUNCTION
UrbanIncident UrbanIncidentDiffuse(const Real sdif, const Real vf_sr,
                                   const Real vf_sw) {
  UrbanIncident s;
  s.road      = sdif * vf_sr;
  s.sunwall   = sdif * vf_sw;
  s.shadewall = sdif * vf_sw;
  return s;
}

/// Absorbed and sky-reflected solar per unit incident flux for the four
/// canyon surfaces, one band and one beam type (direct or diffuse).
struct UrbanCanyonSolar {
  Real sabsImproad, sabsPerroad, sabsSunwall, sabsShadewall;
  Real srefImproad, srefPerroad, srefSunwall, srefShadewall;
};

/// Multiple reflection in the canyon for one beam type. ELM runs the direct
/// and the diffuse beam through identical code; this is that code once.
///
/// Non-convergence after 50 reflections aborts ELM. A device kernel cannot
/// abort; the canyon's energy balance (absorbed + reflected = incident) is
/// what the replay test asserts instead.
// ELM: UrbanAlbedoMod :: net_solar (one of its two reflection loops)
KOKKOS_INLINE_FUNCTION
UrbanCanyonSolar UrbanCanyonReflect(const UrbanIncident inc,
                                    const Real albImproad, const Real albPerroad,
                                    const Real albWall,
                                    const Real hwr, const Real wtroadPerv,
                                    const Real vf_sr, const Real vf_wr,
                                    const Real vf_sw, const Real vf_rw,
                                    const Real vf_ww) {
  const Real wtroadImperv = 1.0 - wtroadPerv;

  // Initial absorption and reflection; reflection to sky, road and walls by
  // view factor.
  Real roadA = 0.0;
  Real roadR = 0.0;
  Real improadA = (1.0 - albImproad) * inc.road;
  Real improadR = albImproad * inc.road;
  Real improadRSky = improadR * vf_sr;
  roadA = roadA + improadA * wtroadImperv;
  roadR = roadR + improadR * wtroadImperv;

  Real perroadA = (1.0 - albPerroad) * inc.road;
  Real perroadR = albPerroad * inc.road;
  Real perroadRSky = perroadR * vf_sr;
  roadA = roadA + perroadA * wtroadPerv;
  roadR = roadR + perroadR * wtroadPerv;

  Real roadRSunwall   = roadR * vf_wr;
  Real roadRShadewall = roadR * vf_wr;

  Real sunwallA = (1.0 - albWall) * inc.sunwall;
  Real sunwallR = albWall * inc.sunwall;
  Real sunwallRSky       = sunwallR * vf_sw;
  Real sunwallRRoad      = sunwallR * vf_rw;
  Real sunwallRShadewall = sunwallR * vf_ww;

  Real shadewallA = (1.0 - albWall) * inc.shadewall;
  Real shadewallR = albWall * inc.shadewall;
  Real shadewallRSky     = shadewallR * vf_sw;
  Real shadewallRRoad    = shadewallR * vf_rw;
  Real shadewallRSunwall = shadewallR * vf_ww;

  UrbanCanyonSolar out;
  out.sabsImproad   = improadA;
  out.sabsPerroad   = perroadA;
  out.sabsSunwall   = sunwallA;
  out.sabsShadewall = shadewallA;
  out.srefImproad   = improadRSky;
  out.srefPerroad   = perroadRSky;
  out.srefSunwall   = sunwallRSky;
  out.srefShadewall = shadewallRSky;

  for (int iter = 1; iter <= URBAN_SW_MAX_ITERATIONS; ++iter) {
    // step (1): absorb and reflect what the previous reflection sent.
    // Road receives from the walls (projected to ground area); each wall
    // from the road (projected to wall area) and the opposite wall.
    Real stot = (sunwallRRoad + shadewallRRoad) * hwr;

    roadA = 0.0;
    roadR = 0.0;
    improadA = (1.0 - albImproad) * stot;
    improadR = albImproad * stot;
    roadA = roadA + improadA * wtroadImperv;
    roadR = roadR + improadR * wtroadImperv;
    perroadA = (1.0 - albPerroad) * stot;
    perroadR = albPerroad * stot;
    roadA = roadA + perroadA * wtroadPerv;
    roadR = roadR + perroadR * wtroadPerv;

    stot = roadRSunwall / hwr + shadewallRSunwall;
    sunwallA = (1.0 - albWall) * stot;
    sunwallR = albWall * stot;

    stot = roadRShadewall / hwr + sunwallRShadewall;
    shadewallA = (1.0 - albWall) * stot;
    shadewallR = albWall * stot;

    // step (2): accumulate absorption
    out.sabsImproad   = out.sabsImproad + improadA;
    out.sabsPerroad   = out.sabsPerroad + perroadA;
    out.sabsSunwall   = out.sabsSunwall + sunwallA;
    out.sabsShadewall = out.sabsShadewall + shadewallA;

    // step (3): distribute reflection by view factor
    improadRSky = improadR * vf_sr;
    perroadRSky = perroadR * vf_sr;

    roadRSunwall   = roadR * vf_wr;
    roadRShadewall = roadR * vf_wr;

    sunwallRSky       = sunwallR * vf_sw;
    sunwallRRoad      = sunwallR * vf_rw;
    sunwallRShadewall = sunwallR * vf_ww;

    shadewallRSky     = shadewallR * vf_sw;
    shadewallRRoad    = shadewallR * vf_rw;
    shadewallRSunwall = shadewallR * vf_ww;

    // step (4): accumulate reflection to sky
    out.srefImproad   = out.srefImproad + improadRSky;
    out.srefPerroad   = out.srefPerroad + perroadRSky;
    out.srefSunwall   = out.srefSunwall + sunwallRSky;
    out.srefShadewall = out.srefShadewall + shadewallRSky;

    // step (5): stop once this reflection absorbs almost nothing
    const Real crit = Kokkos::fmax(roadA, Kokkos::fmax(sunwallA, shadewallA));
    if (crit < URBAN_SW_ERRCRIT) break;
  }
  return out;
}

/// Snow-blended albedo of a surface that can hold snow.
// ELM: UrbanAlbedoMod :: SnowAlbedo + UrbanAlbedo "Combine snow-free and snow albedos"
KOKKOS_INLINE_FUNCTION
Real UrbanAlbedoWithSnow(const Real albBase, const Real fracSno,
                         const Real h2osno, const Real coszen, const int ib) {
  const Real albSnow =
      (coszen > 0.0 && h2osno > 0.0)
          ? (ib == 0 ? URBAN_SNOW_ALBEDO_VIS : URBAN_SNOW_ALBEDO_NIR)
          : 0.0;
  return albBase * (1.0 - fracSno) + albSnow * fracSno;
}

/// UrbanAlbedo for one landunit.
///
/// `anySolar` is ELM's `num_solar > 0` over the call's landunits. It matters
/// only to a landunit in the dark: there ELM sets the column albedo to the
/// p2g sentinel if ANY landunit in the call is sunlit, and to 0 if none is.
/// A per-landunit kernel has to be handed that reduction.
///
/// Reads from UrbanData: coszen, canyonHWR, wtRoadPerv, viewFactors,
///   fracSno*/h2osno* (roof, roads), {surface}.baseAlbedoDir/Dif
/// Writes to UrbanData: {surface}.sabsDir/Dif, grndAlbedoDir/Dif,
///   surfAlbedoDir/Dif
// ELM: UrbanAlbedoMod :: UrbanAlbedo
KOKKOS_INLINE_FUNCTION
void UrbanAlbedoLandunit(const int l, const UrbanData& urban,
                         const bool anySolar) {
  const Real coszen = urban.coszen(l);
  const Real hwr    = urban.canyonHWR(l);
  const Real wtPerv = urban.wtRoadPerv(l);
  const auto& vf    = urban.viewFactors;
  const Real vf_sr  = vf.skyFromRoad(l);
  const Real vf_wr  = vf.wallFromRoad(l);
  const Real vf_sw  = vf.skyFromWall(l);
  const Real vf_rw  = vf.roadFromWall(l);
  const Real vf_ww  = vf.otherWallFromWall(l);

  // Sentinels: below the horizon, p2g scaling returns an albedo of 1.
  const Real wallSentinel = 1.0 / (3.0 * hwr);
  const Real roadSentinel = 1.0 / 3.0;

  for (int ib = 0; ib < NUMRAD; ++ib) {
    // Reflected per unit incident flux; ELM's sref_* initial values.
    Real srefRoofDir = 1.0, srefRoofDif = 1.0;
    Real srefSunwallDir = wallSentinel, srefSunwallDif = wallSentinel;
    Real srefShadewallDir = wallSentinel, srefShadewallDif = wallSentinel;
    Real srefImproadDir = roadSentinel, srefImproadDif = roadSentinel;
    Real srefPerroadDir = roadSentinel, srefPerroadDif = roadSentinel;

    Real sabsRoofDir = 0.0, sabsRoofDif = 0.0;
    Real sabsSunwallDir = 0.0, sabsSunwallDif = 0.0;
    Real sabsShadewallDir = 0.0, sabsShadewallDif = 0.0;
    Real sabsImproadDir = 0.0, sabsImproadDif = 0.0;
    Real sabsPerroadDir = 0.0, sabsPerroadDif = 0.0;

    if (anySolar && coszen > 0.0) {
      // Solar fluxes are per unit incoming flux.
      const Real sdir = 1.0;
      const Real sdif = 1.0;

      const UrbanIncident incDir = UrbanIncidentDirect(coszen, hwr, sdir);
      const UrbanIncident incDif = UrbanIncidentDiffuse(sdif, vf_sr, vf_sw);

      const Real albRoofDir = UrbanAlbedoWithSnow(
          urban.roof.rad.baseAlbedoDir(l, ib), urban.roof.snowsoil.frac_sno(l),
          urban.roof.snowsoil.h2osno(l), coszen, ib);
      const Real albRoofDif = UrbanAlbedoWithSnow(
          urban.roof.rad.baseAlbedoDif(l, ib), urban.roof.snowsoil.frac_sno(l),
          urban.roof.snowsoil.h2osno(l), coszen, ib);
      const Real albImproadDir = UrbanAlbedoWithSnow(
          urban.imperviousRoad.rad.baseAlbedoDir(l, ib), urban.imperviousRoad.snowsoil.frac_sno(l),
          urban.imperviousRoad.snowsoil.h2osno(l), coszen, ib);
      const Real albImproadDif = UrbanAlbedoWithSnow(
          urban.imperviousRoad.rad.baseAlbedoDif(l, ib), urban.imperviousRoad.snowsoil.frac_sno(l),
          urban.imperviousRoad.snowsoil.h2osno(l), coszen, ib);
      const Real albPerroadDir = UrbanAlbedoWithSnow(
          urban.perviousRoad.rad.baseAlbedoDir(l, ib), urban.perviousRoad.snowsoil.frac_sno(l),
          urban.perviousRoad.snowsoil.h2osno(l), coszen, ib);
      const Real albPerroadDif = UrbanAlbedoWithSnow(
          urban.perviousRoad.rad.baseAlbedoDif(l, ib), urban.perviousRoad.snowsoil.frac_sno(l),
          urban.perviousRoad.snowsoil.h2osno(l), coszen, ib);
      // Walls hold no snow; ELM has one wall albedo for both.
      const Real albWallDir = urban.sunlitWall.rad.baseAlbedoDir(l, ib);
      const Real albWallDif = urban.sunlitWall.rad.baseAlbedoDif(l, ib);

      const UrbanCanyonSolar dir = UrbanCanyonReflect(
          incDir, albImproadDir, albPerroadDir, albWallDir, hwr, wtPerv,
          vf_sr, vf_wr, vf_sw, vf_rw, vf_ww);
      const UrbanCanyonSolar dif = UrbanCanyonReflect(
          incDif, albImproadDif, albPerroadDif, albWallDif, hwr, wtPerv,
          vf_sr, vf_wr, vf_sw, vf_rw, vf_ww);

      sabsImproadDir = dir.sabsImproad;     srefImproadDir = dir.srefImproad;
      sabsPerroadDir = dir.sabsPerroad;     srefPerroadDir = dir.srefPerroad;
      sabsSunwallDir = dir.sabsSunwall;     srefSunwallDir = dir.srefSunwall;
      sabsShadewallDir = dir.sabsShadewall; srefShadewallDir = dir.srefShadewall;
      sabsImproadDif = dif.sabsImproad;     srefImproadDif = dif.srefImproad;
      sabsPerroadDif = dif.sabsPerroad;     srefPerroadDif = dif.srefPerroad;
      sabsSunwallDif = dif.sabsSunwall;     srefSunwallDif = dif.srefSunwall;
      sabsShadewallDif = dif.sabsShadewall; srefShadewallDif = dif.srefShadewall;

      // Roof: no canyon.
      srefRoofDir = albRoofDir * sdir;
      srefRoofDif = albRoofDif * sdif;
      sabsRoofDir = sdir - srefRoofDir;
      sabsRoofDif = sdif - srefRoofDif;
    }

    urban.roof.rad.sabsDir(l, ib)           = sabsRoofDir;
    urban.roof.rad.sabsDif(l, ib)           = sabsRoofDif;
    urban.sunlitWall.rad.sabsDir(l, ib)     = sabsSunwallDir;
    urban.sunlitWall.rad.sabsDif(l, ib)     = sabsSunwallDif;
    urban.shadedWall.rad.sabsDir(l, ib)     = sabsShadewallDir;
    urban.shadedWall.rad.sabsDif(l, ib)     = sabsShadewallDif;
    urban.imperviousRoad.rad.sabsDir(l, ib) = sabsImproadDir;
    urban.imperviousRoad.rad.sabsDif(l, ib) = sabsImproadDif;
    urban.perviousRoad.rad.sabsDir(l, ib)   = sabsPerroadDir;
    urban.perviousRoad.rad.sabsDif(l, ib)   = sabsPerroadDif;

    // Column albedo: the reflected fraction when anything in the call is
    // sunlit, else 0. Patch albedo: the same, else the sentinel.
    const Real g = anySolar ? 1.0 : 0.0;
    urban.roof.energy.albgrd(l, ib)           = g * srefRoofDir;
    urban.roof.energy.albgri(l, ib)           = g * srefRoofDif;
    urban.sunlitWall.energy.albgrd(l, ib)     = g * srefSunwallDir;
    urban.sunlitWall.energy.albgri(l, ib)     = g * srefSunwallDif;
    urban.shadedWall.energy.albgrd(l, ib)     = g * srefShadewallDir;
    urban.shadedWall.energy.albgri(l, ib)     = g * srefShadewallDif;
    urban.imperviousRoad.energy.albgrd(l, ib) = g * srefImproadDir;
    urban.imperviousRoad.energy.albgri(l, ib) = g * srefImproadDif;
    urban.perviousRoad.energy.albgrd(l, ib)   = g * srefPerroadDir;
    urban.perviousRoad.energy.albgri(l, ib)   = g * srefPerroadDif;

    urban.roof.energy.albd(l, ib)           = srefRoofDir;
    urban.roof.energy.albi(l, ib)           = srefRoofDif;
    urban.sunlitWall.energy.albd(l, ib)     = srefSunwallDir;
    urban.sunlitWall.energy.albi(l, ib)     = srefSunwallDif;
    urban.shadedWall.energy.albd(l, ib)     = srefShadewallDir;
    urban.shadedWall.energy.albi(l, ib)     = srefShadewallDif;
    urban.imperviousRoad.energy.albd(l, ib) = srefImproadDir;
    urban.imperviousRoad.energy.albi(l, ib) = srefImproadDif;
    urban.perviousRoad.energy.albd(l, ib)   = srefPerroadDir;
    urban.perviousRoad.energy.albi(l, ib)   = srefPerroadDif;
  }
}

} // namespace ELMXX

#endif // ELMXX_URBAN_ALBEDO_IMPL_H
