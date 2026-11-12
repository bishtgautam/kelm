#ifndef KELM_URBAN_FLUXES_IMPL_H
#define KELM_URBAN_FLUXES_IMPL_H

/// @file UrbanFluxesImpl.h
/// Per-landunit KOKKOS_INLINE_FUNCTION kernel for UrbanFluxes.
///
/// Adapted from URBANxx UrbanSurfaceFluxes.cpp.  Uses shared
/// FrictionVelocity.h and QSat.h instead of local copies.
///
/// Algorithm:
///   1. Canyon wind (3 H/W regimes: isolated, wake, skimming)
///   2. 3-iteration Monin-Obukhov loop:
///        FrictionVelocity → resistances → ComputeNewTafAndQaf → stability
///   3. Post-iteration: per-surface cgrnds/cgrndl, SH, LH
///   4. Store taf, qaf, ustar back to views

#include "main/Constants.h"
#include "biogeophys/FrictionVelocity.h"
#include "biogeophys/QSat.h"
#include "data_types/UrbanData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ── Canyon wind (Masson 2000, 3 H/W regimes) ───────────────────────────

// ELM: UrbanFluxesMod :: UrbanFluxes (canyon wind block)
KOKKOS_INLINE_FUNCTION
double ComputeCanyonUWind(double htRoof, double zDTown, double z0Town,
                          double forcHgtU, double windHgtCanyon,
                          double hwr, double ur) {
  // Wind at canyon top via log profile
  const double term1 = Kokkos::log((htRoof - zDTown) / z0Town);
  const double term2 = Kokkos::log((forcHgtU - zDTown) / z0Town);
  const double canyontopWind = ur * term1 / term2;

  const double factor =
      Kokkos::exp(-0.5 * hwr * (1.0 - windHgtCanyon / htRoof));

  if (hwr < 0.5) {
    // Isolated roughness
    return canyontopWind * factor;
  } else if (hwr < 1.0) {
    // Wake interference
    const double f2 = 1.0 + 2.0 * (2.0 / RPI - 1.0) * (hwr - 0.5);
    return canyontopWind * f2 * factor;
  } else {
    // Skimming flow
    return canyontopWind * 2.0 / RPI * factor;
  }
}

// ── Per-landunit UrbanFluxes kernel ─────────────────────────────────────

// ELM: UrbanFluxesMod :: UrbanFluxes
KOKKOS_INLINE_FUNCTION
void UrbanFluxesLandunit(int l, const UrbanData &urban) {

  // ── Atmospheric forcing ──────────────────────────────────────────
  const double forcTVal   = urban.forcT(l);
  const double forcThVal  = urban.forcTh(l);
  const double forcQVal   = urban.forcQ(l);
  const double forcPVal   = urban.forcPbot(l);
  const double forcRhoVal = urban.forcRho(l);
  const double forcUVal   = urban.forcU(l);
  const double forcVVal   = urban.forcV(l);
  const double forcHgtUVal = urban.forcHgtU(l);
  const double forcHgtTVal = urban.forcHgtT(l);

  // ── Canyon geometry ──────────────────────────────────────────────
  const double hwrVal           = urban.canyonHWR(l);
  const double z0TownVal        = urban.z0Town(l);
  const double zDTownVal        = urban.zDTown(l);
  const double htRoofVal        = urban.htRoof(l);
  const double wtRoofVal        = urban.wtRoof(l);
  const double windHgtCanyonVal = urban.windHgtCanyon(l);
  const double wtRoadPervVal    = urban.wtRoadPerv(l);

  // ── Surface temperatures ─────────────────────────────────────────
  const double tRoof      = urban.roof.energy.t_grnd(l);
  const double tSunwall   = urban.sunlitWall.energy.t_grnd(l);
  const double tShadewall = urban.shadedWall.energy.t_grnd(l);
  const double tImproad   = urban.imperviousRoad.energy.t_grnd(l);
  const double tPerroad   = urban.perviousRoad.energy.t_grnd(l);

  // ── Wet fractions ────────────────────────────────────────────────
  const double fwetRoofVal    = urban.fwetRoof(l);
  const double fwetImproadVal = urban.fwetImproad(l);

  // ── Wind speed and initial MO ────────────────────────────────────
  const double ur = Kokkos::fmax(1.0,
      Kokkos::sqrt(forcUVal * forcUVal + forcVVal * forcVVal));

  constexpr double LAPSE_RATE = 0.0098;  // dry adiabatic lapse rate
  const double thm = forcTVal + LAPSE_RATE * forcHgtTVal;
  const double thv = forcThVal * (1.0 + 0.61 * forcQVal);

  double taf = urban.taf(l);
  double qaf = urban.qaf(l);

  double dth  = thm - taf;
  double dqh  = forcQVal - qaf;
  double dthv = dth * (1.0 + 0.61 * forcQVal) + 0.61 * forcThVal * dqh;
  const double zldis = forcHgtUVal - zDTownVal;

  double um, obu;
  MoninObukIni(ur, thv, dthv, zldis, z0TownVal, um, obu);

  // ── Ground humidity of the surfaces that exchange moisture ───────
  // ELM's qg/dqgdT from CanopyTemperature, NOT qsat(t_grnd): under snow qg
  // is the snow/soil blend, and on the pervious road it carries the soil's
  // relative humidity. Walls exchange no moisture and need none.
  // ELM: UrbanFluxesMod :: UrbanFluxes inputs col_ws%qg, col_ws%dqgdT
  const double qsRoof      = urban.roof.energy.qg(l);
  const double qsdTRoof    = urban.roof.energy.dqgdT(l);
  const double qsImproad   = urban.imperviousRoad.energy.qg(l);
  const double qsdTImproad = urban.imperviousRoad.energy.dqgdT(l);
  const double qsPerroad   = urban.perviousRoad.energy.qg(l);
  const double qsdTPerroad = urban.perviousRoad.energy.dqgdT(l);

  // ── Canyon wind ──────────────────────────────────────────────────
  const double canyonUWind = ComputeCanyonUWind(
      htRoofVal, zDTownVal, z0TownVal, forcHgtUVal,
      windHgtCanyonVal, hwrVal, ur);

  // ── 3-iteration MO loop ──────────────────────────────────────────

  // Conductance storage for derivatives computation
  // Per-surface: {wtus, wtuq, wtusUnscl, wtuqUnscl}
  double wtusRoofUnscl = 0.0, wtuqRoofUnscl = 0.0;
  double wtusRoadPervUnscl = 0.0, wtuqRoadPervUnscl = 0.0;
  double wtusRoadImpervUnscl = 0.0, wtuqRoadImpervUnscl = 0.0;
  double wtusSunwallUnscl = 0.0, wtuqSunwallUnscl = 0.0;
  double wtusShadewallUnscl = 0.0, wtuqShadewallUnscl = 0.0;
  // Scaled conductances for derivatives:
  double wtusRoof = 0.0, wtuqRoof = 0.0;
  double wtusRoadPerv = 0.0, wtuqRoadPerv = 0.0;
  double wtusRoadImperv = 0.0, wtuqRoadImperv = 0.0;
  double wtusSunwall = 0.0, wtuqSunwall = 0.0;
  double wtusShadewall = 0.0, wtuqShadewall = 0.0;

  double ustar_val = 0.0, rahu = 0.0, rawu = 0.0, ramu = 0.0;
  // ELM: u10_elm from the last FrictionVelocity call (landunit_index form:
  // one value for every patch of the landunit). No atmospheric gustiness on
  // the urban path, so ugust_total is the last unstable convective velocity.
  double u10_val = 0.0, ugust_total = 0.0;

  for (int iter = 0; iter < 3; ++iter) {
    // Friction velocity (URBANxx uses z0h == z0m for urban, forc_hgt_t == forc_hgt_u)
    ustar_val = ComputeUstar(um, zldis, z0TownVal, obu);
    u10_val = RemoveGustiness(ComputeU10WithGusts(um, zldis, z0TownVal, obu, ustar_val), um,
                              ugust_total);
    // ELM forms ramu here, from this iteration's ustar and the um the
    // stability update below has not yet changed (taux/tauy read it).
    ramu = 1.0 / (ustar_val * ustar_val / um);

    // Scalar transfer coefficients
    const double temp1 = ComputeScalarTransferCoeff(zldis, z0TownVal, obu);
    const double temp2 = temp1;  // z0q == z0h in urban

    rahu = 1.0 / (temp1 * ustar_val);
    rawu = 1.0 / (temp2 * ustar_val);

    // Canyon wind with convective velocity
    const double canyonWind =
        Kokkos::sqrt(canyonUWind * canyonUWind + ustar_val * ustar_val);

    // Canyon resistance (Masson 2000 parameterization)
    const double canyonRes = CPAIR * forcRhoVal / (11.8 + 4.2 * canyonWind);

    // ── Compute conductances ──
    // Roof
    double fwetRoofLocal = fwetRoofVal;
    if (qaf > qsRoof) fwetRoofLocal = 1.0;
    wtusRoof       = wtRoofVal / canyonRes;
    wtusRoofUnscl  = 1.0 / canyonRes;
    wtuqRoof       = fwetRoofLocal * wtRoofVal / canyonRes;
    wtuqRoofUnscl  = fwetRoofLocal / canyonRes;

    // Pervious road
    wtusRoadPerv       = wtRoadPervVal * (1.0 - wtRoofVal) / canyonRes;
    wtusRoadPervUnscl  = 1.0 / canyonRes;
    wtuqRoadPerv       = wtRoadPervVal * (1.0 - wtRoofVal) / canyonRes;
    wtuqRoadPervUnscl  = 1.0 / canyonRes;

    // Impervious road
    double fwetImproadLocal = fwetImproadVal;
    if (qaf > qsImproad) fwetImproadLocal = 1.0;
    wtusRoadImperv       = (1.0 - wtRoadPervVal) * (1.0 - wtRoofVal) / canyonRes;
    wtusRoadImpervUnscl  = 1.0 / canyonRes;
    wtuqRoadImperv       = fwetImproadLocal * (1.0 - wtRoadPervVal) *
                            (1.0 - wtRoofVal) / canyonRes;
    wtuqRoadImpervUnscl  = fwetImproadLocal / canyonRes;

    // Sunlit wall (no latent heat exchange)
    wtusSunwall       = hwrVal * (1.0 - wtRoofVal) / canyonRes;
    wtusSunwallUnscl  = 1.0 / canyonRes;
    wtuqSunwall       = 0.0;
    wtuqSunwallUnscl  = 0.0;

    // Shaded wall (no latent heat exchange)
    wtusShadewall       = hwrVal * (1.0 - wtRoofVal) / canyonRes;
    wtusShadewallUnscl  = 1.0 / canyonRes;
    wtuqShadewall       = 0.0;
    wtuqShadewallUnscl  = 0.0;

    // ── Solve for new taf, qaf ──
    const double tafNumer = thm / rahu
        + tRoof * wtusRoof
        + tPerroad * wtusRoadPerv
        + tImproad * wtusRoadImperv
        + tSunwall * wtusSunwall
        + tShadewall * wtusShadewall;

    const double tafDenom = 1.0 / rahu
        + wtusRoof + wtusRoadPerv + wtusRoadImperv
        + wtusSunwall + wtusShadewall;

    const double qafNumer = forcQVal / rawu
        + qsRoof * wtuqRoof
        + qsPerroad * wtuqRoadPerv
        + qsImproad * wtuqRoadImperv
        + 0.0 * wtuqSunwall    // walls: no moisture exchange
        + 0.0 * wtuqShadewall;

    const double qafDenom = 1.0 / rawu
        + wtuqRoof + wtuqRoadPerv + wtuqRoadImperv
        + wtuqSunwall + wtuqShadewall;

    taf = tafNumer / tafDenom;
    qaf = qafNumer / qafDenom;

    // ── Update stability ──
    dth = thm - taf;
    dqh = forcQVal - qaf;
    const double tstar  = temp1 * dth;
    const double qstar  = temp2 * dqh;
    const double thvstar = tstar * (1.0 + 0.61 * forcQVal)
                         + 0.61 * forcThVal * qstar;
    double zeta = zldis * VKC * GRAV * thvstar
                / (ustar_val * ustar_val * thv);

    if (zeta >= 0.0) {
      zeta = Kokkos::fmax(0.01, Kokkos::fmin(zeta, 2.0));
      um = Kokkos::fmax(ur, 0.1);
    } else {
      zeta = Kokkos::fmax(-100.0, Kokkos::fmin(zeta, -0.01));
      constexpr double BETA = 1.0;
      constexpr double ZII  = 1000.0;
      const double wc = BETA *
          Kokkos::pow(-GRAV * ustar_val * thvstar * ZII / thv, 0.333);
      um = Kokkos::sqrt(ur * ur + wc * wc);
      ugust_total = wc;
    }
    obu = zldis / zeta;
  }

  // ── Post-iteration: derivatives ──────────────────────────────────
  const double wtas = 1.0 / rahu;
  const double wtaq = 1.0 / rawu;

  const double wts_sum = wtas + wtusRoof + wtusRoadPerv + wtusRoadImperv
                       + wtusSunwall + wtusShadewall;
  const double wtq_sum = wtaq + wtuqRoof + wtuqRoadPerv + wtuqRoadImperv
                       + wtuqSunwall + wtuqShadewall;

  // Roof
  urban.roof.energy.cgrnds(l) = forcRhoVal * CPAIR
      * (wtas + wtusRoadPerv + wtusRoadImperv + wtusSunwall + wtusShadewall)
      * (wtusRoofUnscl / wts_sum);
  urban.roof.energy.cgrndl(l) = forcRhoVal
      * (wtaq + wtuqRoadPerv + wtuqRoadImperv + wtuqSunwall + wtuqShadewall)
      * (wtuqRoofUnscl / wtq_sum) * qsdTRoof;

  // Pervious road
  urban.perviousRoad.energy.cgrnds(l) = forcRhoVal * CPAIR
      * (wtas + wtusRoof + wtusRoadImperv + wtusSunwall + wtusShadewall)
      * (wtusRoadPervUnscl / wts_sum);
  urban.perviousRoad.energy.cgrndl(l) = forcRhoVal
      * (wtaq + wtuqRoof + wtuqRoadImperv + wtuqSunwall + wtuqShadewall)
      * (wtuqRoadPervUnscl / wtq_sum) * qsdTPerroad;

  // Impervious road
  urban.imperviousRoad.energy.cgrnds(l) = forcRhoVal * CPAIR
      * (wtas + wtusRoof + wtusRoadPerv + wtusSunwall + wtusShadewall)
      * (wtusRoadImpervUnscl / wts_sum);
  urban.imperviousRoad.energy.cgrndl(l) = forcRhoVal
      * (wtaq + wtuqRoof + wtuqRoadPerv + wtuqSunwall + wtuqShadewall)
      * (wtuqRoadImpervUnscl / wtq_sum) * qsdTImproad;

  // Sunlit wall
  urban.sunlitWall.energy.cgrnds(l) = forcRhoVal * CPAIR
      * (wtas + wtusRoof + wtusRoadPerv + wtusRoadImperv + wtusShadewall)
      * (wtusSunwallUnscl / wts_sum);
  urban.sunlitWall.energy.cgrndl(l) = forcRhoVal
      * (wtaq + wtuqRoof + wtuqRoadPerv + wtuqRoadImperv + wtuqShadewall)
      * (wtuqSunwallUnscl / wtq_sum);

  // Shaded wall
  urban.shadedWall.energy.cgrnds(l) = forcRhoVal * CPAIR
      * (wtas + wtusRoof + wtusRoadPerv + wtusRoadImperv + wtusSunwall)
      * (wtusShadewallUnscl / wts_sum);
  urban.shadedWall.energy.cgrndl(l) = forcRhoVal
      * (wtaq + wtuqRoof + wtuqRoadPerv + wtuqRoadImperv + wtuqSunwall)
      * (wtuqShadewallUnscl / wtq_sum);

  // ── Per-surface heat fluxes ──────────────────────────────────────

  // Roof
  urban.roof.energy.eflx_sh_grnd(l)   = -forcRhoVal * CPAIR * wtusRoofUnscl * (taf - tRoof);
  urban.roof.water.qflx_evap_soi(l) = -forcRhoVal * wtuqRoofUnscl * (qaf - qsRoof);
  urban.roof.water.qflx_tran_veg(l) = 0.0;

  // Impervious road
  urban.imperviousRoad.energy.eflx_sh_grnd(l)   = -forcRhoVal * CPAIR * wtusRoadImpervUnscl * (taf - tImproad);
  urban.imperviousRoad.water.qflx_evap_soi(l) = -forcRhoVal * wtuqRoadImpervUnscl * (qaf - qsImproad);
  urban.imperviousRoad.water.qflx_tran_veg(l) = 0.0;

  // Pervious road (with evap/transpiration partition)
  {
    const double dqhPerv = qaf - qsPerroad;
    urban.perviousRoad.energy.eflx_sh_grnd(l) = -forcRhoVal * CPAIR * wtusRoadPervUnscl * (taf - tPerroad);
    // Soil term if dew, or snow, or no liquid water in the soil column.
    // ELM: UrbanFluxesMod :: UrbanFluxes, "Evaporation assigned to soil term"
    if (dqhPerv > 0.0 || urban.perviousRoad.snowsoil.frac_sno(l) > 0.0 ||
        urban.perviousRoadSoil.soilalpha_u(l) <= 0.0) {
      // Condensation, snow or dry soil → soil evaporation bucket
      urban.perviousRoad.water.qflx_evap_soi(l) = -forcRhoVal * wtuqRoadPervUnscl * dqhPerv;
      urban.perviousRoad.water.qflx_tran_veg(l) = 0.0;
    } else {
      // Evaporation → transpiration bucket
      urban.perviousRoad.water.qflx_evap_soi(l) = 0.0;
      urban.perviousRoad.water.qflx_tran_veg(l) = -forcRhoVal * wtuqRoadPervUnscl * dqhPerv;
    }
  }

  // Sunlit wall (no moisture)
  urban.sunlitWall.energy.eflx_sh_grnd(l)   = -forcRhoVal * CPAIR * wtusSunwallUnscl * (taf - tSunwall);

  // Shaded wall (no moisture)
  urban.shadedWall.energy.eflx_sh_grnd(l)   = -forcRhoVal * CPAIR * wtusShadewallUnscl * (taf - tShadewall);

  // ── Store canyon air and landunit outputs ─────────────────────────
  urban.taf(l) = taf;
  urban.qaf(l) = qaf;
  urban.ustarUrban(l) = ustar_val;
  urban.fvdiag.u10_elm(l) = u10_val;
  urban.fvdiag.fv(l) = ustar_val;
  urban.ramu(l) = ramu;
}

} // namespace KELM

#endif // KELM_URBAN_FLUXES_IMPL_H
