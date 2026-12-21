/// @file UrbanRadiationImpl.h
/// Per-landunit urban longwave and shortwave radiation kernels.
///
/// Translates the iterative multi-reflection LW algorithm and the SW
/// dot-product from ELMpy / Fortran `UrbanRadiationMod.F90` into
/// `KOKKOS_INLINE_FUNCTION`s that operate on a single landunit.
///
/// Called from `ComputeUrbanRadiation()` in UrbanRadiation.cpp via
/// `Kokkos::parallel_for` over all urban landunits.
///
/// Reference: components/elm/src/biogeophys/UrbanRadiationMod.F90
/// ELMpy:     elmpy/biogeophys/urban_radiation.py
/// URBANxx:   urbanxx/src/UrbanLongwaveRad.cpp, UrbanShortwaveRad.cpp

#ifndef KELM_URBAN_RADIATION_IMPL_H
#define KELM_URBAN_RADIATION_IMPL_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "data_types/UrbanData.h"

#include <Kokkos_Core.hpp>
#include "utils/FortranPow.h"

namespace KELM {

// Convergence parameters for the iterative LW multi-reflection algorithm.
constexpr int    LW_MAX_ITERATIONS        = 50;
constexpr double LW_CONVERGENCE_THRESHOLD = 0.001;  // W/m²

// ELM: UrbanRadiationMod :: UrbanRadiation parameter snoem ("should use value
// from Biogeophysics1" -- ELM's own note; it is 0.97 there too)
constexpr double URBAN_SNOW_EMISSIVITY = 0.97;

// ── Stack-local helper structs ──────────────────────────────────────────

/// Longwave flux components for a single surface.
struct LWFluxes {
  Real absorbed;
  Real reflected;
  Real emitted;
};

/// Distribution of radiation leaving a road surface to sky and walls.
struct RoadDistrib {
  Real toSky;
  Real toSunWall;
  Real toShadeWall;
};

/// Distribution of radiation leaving a wall surface to sky, road, and
/// the opposite wall.
struct WallDistrib {
  Real toSky;
  Real toRoad;
  Real toOtherWall;
};

// ── Helper functions ────────────────────────────────────────────────────

/// Compute absorbed, reflected, and emitted LW for a surface.
KOKKOS_INLINE_FUNCTION
LWFluxes ComputeLWFluxes(const Real emissivity,
                         const Real temperature,
                         const Real incoming) {
  LWFluxes f;
  f.absorbed  = emissivity * incoming;
  f.reflected = (1.0 - emissivity) * incoming;
  f.emitted   = emissivity * SB * ElmPow4(temperature);
  return f;
}

/// Distribute radiation leaving a road to sky and both walls.
/// View factors: vf_sr (sky from road), vf_wr (wall from road).
KOKKOS_INLINE_FUNCTION
RoadDistrib DistributeFromRoad(const Real radiation,
                               const Real vf_sr,
                               const Real vf_wr) {
  RoadDistrib d;
  d.toSky       = radiation * vf_sr;
  d.toSunWall   = radiation * vf_wr;
  d.toShadeWall = radiation * vf_wr;
  return d;
}

/// Distribute radiation leaving a wall to sky, road, and opposite wall.
/// View factors: vf_sw (sky from wall), vf_rw (road from wall),
///               vf_ww (other wall from wall).
KOKKOS_INLINE_FUNCTION
WallDistrib DistributeFromWall(const Real radiation,
                               const Real vf_sw,
                               const Real vf_rw,
                               const Real vf_ww) {
  WallDistrib d;
  d.toSky       = radiation * vf_sw;
  d.toRoad      = radiation * vf_rw;
  d.toOtherWall = radiation * vf_ww;
  return d;
}

// ── Per-landunit LW kernel ──────────────────────────────────────────────

/// Compute net and upward longwave radiation for a single urban landunit.
///
/// **Roof** — simple reflection + emission (no canyon interaction):
///   lwup = em·σ·T⁴ + (1−em)·LWdown,  lwnet = lwup − LWdown
///
/// **Canyon** (roads + walls) — iterative multi-reflection:
///   1. Atmospheric LW partitioned to road/walls by view factors
///   2. Surfaces absorb/reflect/emit; emission+reflection distributed to
///      other surfaces via view factors (road↔wall area projection via H/W)
///   3. Iterate until max absorbed flux < 0.001 W/m² or 50 iterations
///
/// Reads from UrbanData:
///   forcLwDownPP, canyonHWR, wtRoadPerv, viewFactors,
///   {roof,sunlitWall,shadedWall,imperviousRoad,perviousRoad}.{emissivity,temperature}
///
/// Stores to UrbanData:
///   {roof,sunlitWall,shadedWall,imperviousRoad,perviousRoad}.{netLongwave,upwardLongwave}
// ELM: UrbanRadiationMod :: net_longwave
KOKKOS_INLINE_FUNCTION
void UrbanLongwaveLandunit(const int l, const UrbanData& urban) {

  // ── Read scalar inputs for this landunit ──────────────────────────
  const Real lwdown    = urban.forcLwDownPP(l);   // ELM: top_af%lwrad_pp
  const Real hwr       = urban.canyonHWR(l);
  const Real wt_perv   = urban.wtRoadPerv(l);
  const Real wt_imperv = 1.0 - wt_perv;

  // Snow on the roof and roads blends their emissivity toward snow's; walls
  // hold none. `emissivity` is the snow-free surfdata value.
  // ELM: UrbanRadiationMod :: UrbanRadiation, em_{roof,improad,perroad}_s
  const Real em_roof    = urban.roof.energy.emg(l) * (1.0 - urban.roof.snowsoil.frac_sno(l)) +
                          URBAN_SNOW_EMISSIVITY * urban.roof.snowsoil.frac_sno(l);
  const Real em_improad = urban.imperviousRoad.energy.emg(l) * (1.0 - urban.imperviousRoad.snowsoil.frac_sno(l)) +
                          URBAN_SNOW_EMISSIVITY * urban.imperviousRoad.snowsoil.frac_sno(l);
  const Real em_perroad = urban.perviousRoad.energy.emg(l) * (1.0 - urban.perviousRoad.snowsoil.frac_sno(l)) +
                          URBAN_SNOW_EMISSIVITY * urban.perviousRoad.snowsoil.frac_sno(l);
  const Real em_sunwall   = urban.sunlitWall.energy.emg(l);
  const Real em_shadewall = urban.shadedWall.energy.emg(l);

  const Real t_roof       = urban.roof.energy.t_grnd(l);
  const Real t_improad    = urban.imperviousRoad.energy.t_grnd(l);
  const Real t_perroad    = urban.perviousRoad.energy.t_grnd(l);
  const Real t_sunwall    = urban.sunlitWall.energy.t_grnd(l);
  const Real t_shadewall  = urban.shadedWall.energy.t_grnd(l);

  const Real vf_sr = urban.viewFactors.skyFromRoad(l);
  const Real vf_sw = urban.viewFactors.skyFromWall(l);
  const Real vf_wr = urban.viewFactors.wallFromRoad(l);
  const Real vf_rw = urban.viewFactors.roadFromWall(l);
  const Real vf_ww = urban.viewFactors.otherWallFromWall(l);

  // ── Roof: no canyon interaction ───────────────────────────────────
  const Real lwup_roof = em_roof * SB * ElmPow4(t_roof)
                       + (1.0 - em_roof) * lwdown;
  urban.roof.energy.eflx_lwrad_out(l) = lwup_roof;
  urban.roof.energy.eflx_lwrad_net(l)    = lwup_roof - lwdown;

  // ── Canyon: atmospheric LW partitioned by view factors ────────────
  const Real lw_to_road = lwdown * vf_sr;
  const Real lw_to_wall = lwdown * vf_sw;

  // Initial fluxes for each surface from atmospheric LW
  auto improad_flux   = ComputeLWFluxes(em_improad,   t_improad,   lw_to_road);
  auto perroad_flux   = ComputeLWFluxes(em_perroad,   t_perroad,   lw_to_road);
  auto sunwall_flux   = ComputeLWFluxes(em_sunwall,   t_sunwall,   lw_to_wall);
  auto shadewall_flux = ComputeLWFluxes(em_shadewall, t_shadewall, lw_to_wall);

  // Weighted road aggregate (for inter-surface distribution)
  Real road_ref = improad_flux.reflected * wt_imperv
                + perroad_flux.reflected * wt_perv;
  Real road_emi = improad_flux.emitted * wt_imperv
                + perroad_flux.emitted * wt_perv;

  // Distribute road reflected/emitted to other surfaces
  auto road_ref_d = DistributeFromRoad(road_ref, vf_sr, vf_wr);
  auto road_emi_d = DistributeFromRoad(road_emi, vf_sr, vf_wr);

  // Distribute wall reflected/emitted to other surfaces
  auto sunwall_ref_d   = DistributeFromWall(sunwall_flux.reflected,
                                            vf_sw, vf_rw, vf_ww);
  auto sunwall_emi_d   = DistributeFromWall(sunwall_flux.emitted,
                                            vf_sw, vf_rw, vf_ww);
  auto shadewall_ref_d = DistributeFromWall(shadewall_flux.reflected,
                                            vf_sw, vf_rw, vf_ww);
  auto shadewall_emi_d = DistributeFromWall(shadewall_flux.emitted,
                                            vf_sw, vf_rw, vf_ww);

  // Initialise running sums: net LW = emission − absorption
  Real lwnet_improad   = improad_flux.emitted   - improad_flux.absorbed;
  Real lwnet_perroad   = perroad_flux.emitted   - perroad_flux.absorbed;
  Real lwnet_sunwall   = sunwall_flux.emitted   - sunwall_flux.absorbed;
  Real lwnet_shadewall = shadewall_flux.emitted - shadewall_flux.absorbed;

  // Initialise running sums: upward LW to sky (reflected + emitted)
  Real lwup_improad   = improad_flux.reflected * vf_sr
                      + improad_flux.emitted   * vf_sr;
  Real lwup_perroad   = perroad_flux.reflected * vf_sr
                      + perroad_flux.emitted   * vf_sr;
  Real lwup_sunwall   = sunwall_ref_d.toSky  + sunwall_emi_d.toSky;
  Real lwup_shadewall = shadewall_ref_d.toSky + shadewall_emi_d.toSky;

  // ── Iterative multi-reflection ────────────────────────────────────
  for (int iter = 0; iter < LW_MAX_ITERATIONS; ++iter) {

    // (1) Compute incoming flux from other surfaces.
    //     Wall → road: project wall area → road area (× H/W)
    const Real lwtot_road =
        (sunwall_ref_d.toRoad   + sunwall_emi_d.toRoad
       + shadewall_ref_d.toRoad + shadewall_emi_d.toRoad) * hwr;

    //     Road + opposite wall → sunwall: project road → wall (÷ H/W)
    const Real lwtot_sunwall =
        (road_ref_d.toSunWall + road_emi_d.toSunWall) / hwr
      + shadewall_ref_d.toOtherWall + shadewall_emi_d.toOtherWall;

    //     Road + opposite wall → shadewall: project road → wall (÷ H/W)
    const Real lwtot_shadewall =
        (road_ref_d.toShadeWall + road_emi_d.toShadeWall) / hwr
      + sunwall_ref_d.toOtherWall + sunwall_emi_d.toOtherWall;

    // Recompute surface fluxes from new incoming radiation
    improad_flux   = ComputeLWFluxes(em_improad,   t_improad,   lwtot_road);
    perroad_flux   = ComputeLWFluxes(em_perroad,   t_perroad,   lwtot_road);
    sunwall_flux   = ComputeLWFluxes(em_sunwall,   t_sunwall,   lwtot_sunwall);
    shadewall_flux = ComputeLWFluxes(em_shadewall, t_shadewall, lwtot_shadewall);

    // Weighted road absorption (for convergence check)
    const Real road_abs = improad_flux.absorbed * wt_imperv
                        + perroad_flux.absorbed * wt_perv;
    road_ref = improad_flux.reflected * wt_imperv
             + perroad_flux.reflected * wt_perv;

    // Zero emission transfers — emission is only counted in the
    // initial pass; after that only reflections bounce.
    sunwall_emi_d.toRoad        = 0.0;
    sunwall_emi_d.toOtherWall   = 0.0;
    shadewall_emi_d.toRoad      = 0.0;
    shadewall_emi_d.toOtherWall = 0.0;
    road_emi_d.toSunWall        = 0.0;
    road_emi_d.toShadeWall      = 0.0;

    // (2) Accumulate net LW (subtract newly absorbed radiation)
    lwnet_improad   -= improad_flux.absorbed;
    lwnet_perroad   -= perroad_flux.absorbed;
    lwnet_sunwall   -= sunwall_flux.absorbed;
    lwnet_shadewall -= shadewall_flux.absorbed;

    // (3) Redistribute reflected radiation for next iteration
    road_ref_d      = DistributeFromRoad(road_ref, vf_sr, vf_wr);
    sunwall_ref_d   = DistributeFromWall(sunwall_flux.reflected,
                                         vf_sw, vf_rw, vf_ww);
    shadewall_ref_d = DistributeFromWall(shadewall_flux.reflected,
                                         vf_sw, vf_rw, vf_ww);

    // (4) Accumulate upward LW to sky (reflected only — emission
    //     to sky was counted in the initial pass)
    lwup_improad   += improad_flux.reflected * vf_sr;
    lwup_perroad   += perroad_flux.reflected * vf_sr;
    lwup_sunwall   += sunwall_ref_d.toSky;
    lwup_shadewall += shadewall_ref_d.toSky;

    // (5) Convergence: stop when max absorbed flux < threshold
    const Real crit = Kokkos::max(
        road_abs,
        Kokkos::max(sunwall_flux.absorbed, shadewall_flux.absorbed));
    if (crit < LW_CONVERGENCE_THRESHOLD) break;
  }

  // ── Store outputs ─────────────────────────────────────────────────
  urban.imperviousRoad.energy.eflx_lwrad_net(l) = lwnet_improad;
  urban.perviousRoad.energy.eflx_lwrad_net(l)   = lwnet_perroad;
  urban.sunlitWall.energy.eflx_lwrad_net(l)     = lwnet_sunwall;
  urban.shadedWall.energy.eflx_lwrad_net(l)     = lwnet_shadewall;

  urban.imperviousRoad.energy.eflx_lwrad_out(l) = lwup_improad;
  urban.perviousRoad.energy.eflx_lwrad_out(l)   = lwup_perroad;
  urban.sunlitWall.energy.eflx_lwrad_out(l)     = lwup_sunwall;
  urban.shadedWall.energy.eflx_lwrad_out(l)     = lwup_shadewall;
}

// ── Per-surface SW helper ───────────────────────────────────────────────

/// Compute absorbed shortwave for a single surface of a single landunit.
///
/// sabg = Σ_band (sabsDir[l,band]*solad[l,band] + sabsDif[l,band]*solai[l,band])
/// fsa = sabg  (urban surfaces have no vegetation canopy)
///
/// @param l       Landunit index
/// @param surf    Per-surface radiation parameters (sabsDir, sabsDif)
/// @param en      The surface's energy record (sabg, fsa)
/// @param solad   Direct beam forcing (numLandunits, NUMRAD)
/// @param solai   Diffuse forcing    (numLandunits, NUMRAD)
// ELM: UrbanRadiationMod :: UrbanRadiation (absorbed shortwave block)
KOKKOS_INLINE_FUNCTION
void UrbanShortwaveSurface(
    const int l,
    const UrbanSurfaceRadData& surf,
    const UrbanSurfaceEnergyData& en,
    const Array2DReal& solad,
    const Array2DReal& solai) {

  Real sabg = 0.0;
  for (int ib = 0; ib < NUMRAD; ++ib) {
    sabg += surf.sabsDir(l, ib) * solad(l, ib)
          + surf.sabsDif(l, ib) * solai(l, ib);
  }

  en.sabg(l)  = sabg;
  en.fsa(l)   = sabg;   // urban: no vegetation → fsa = sabg
}

// ── Per-landunit SW kernel ──────────────────────────────────────────────

/// Compute absorbed shortwave for all 5 urban surfaces of one landunit.
///
/// Reads from UrbanData:
///   forcSoladPP, forcSolaiPP  (plane-parallel forcing, per landunit × band)
///   {roof,sunlitWall,shadedWall,imperviousRoad,perviousRoad}.{sabsDir,sabsDif}
///
/// Stores to UrbanData:
///   {roof,sunlitWall,shadedWall,imperviousRoad,perviousRoad}.{sabg,fsa,fsa_u}
// ELM: UrbanRadiationMod :: UrbanRadiation (absorbed shortwave block)
KOKKOS_INLINE_FUNCTION
void UrbanShortwaveLandunit(const int l, const UrbanData& urban) {
  UrbanShortwaveSurface(l, urban.roof.rad, urban.roof.energy,           urban.forcSoladPP, urban.forcSolaiPP);
  UrbanShortwaveSurface(l, urban.sunlitWall.rad, urban.sunlitWall.energy,     urban.forcSoladPP, urban.forcSolaiPP);
  UrbanShortwaveSurface(l, urban.shadedWall.rad, urban.shadedWall.energy,     urban.forcSoladPP, urban.forcSolaiPP);
  UrbanShortwaveSurface(l, urban.imperviousRoad.rad, urban.imperviousRoad.energy, urban.forcSoladPP, urban.forcSolaiPP);
  UrbanShortwaveSurface(l, urban.perviousRoad.rad, urban.perviousRoad.energy,   urban.forcSoladPP, urban.forcSolaiPP);
}

} // namespace KELM

#endif // KELM_URBAN_RADIATION_IMPL_H
