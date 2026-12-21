// VegStructUpdateImpl.h
// ELM: VegStructUpdateMod :: VegStructUpdate
// LAI, SAI and canopy heights from the leaf and dead-stem carbon, on
// albedo steps, after the BGC state updates.
//
// The prognostic-crop branch (iscft) reads the crop's harvest date, which
// crop phenology sets (crop plan C7). Until it is ported every CFT patch is
// unharvested (ELM's harvdate starts at huge(1)), so the post-harvest
// stubble is never taken: exact until a crop is first harvested.
#pragma once

#include "data_types/BgcPatchData.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: VegStructUpdateMod local dtsmonth (seconds in a 30-day month)
constexpr double VEGSTRUCT_DTSMONTH = 2592000.0;
// ELM: shr_const_mod SHR_CONST_PI
constexpr double VEGSTRUCT_PI = 3.14159265358979323846;
// ELM: pftvarcon noveg
constexpr int VEGSTRUCT_NOVEG = 0;

/// The PFT columns VegStructUpdate reads.
// kELM-only: ELM veg_vp / pftvarcon, by itype
struct VegStructPftParams {
  double slatop = 0.0;      // ELM: veg_vp%slatop — SLA at the canopy top [m2/gC]
  double dsladlai = 0.0;    // ELM: veg_vp%dsladlai — dSLA/dLAI [m2/gC]
  double z0mr = 0.0;        // ELM: veg_vp%z0mr — momentum roughness / canopy top height [-]
  double displar = 0.0;     // ELM: veg_vp%displar — displacement height / canopy top height [-]
  double dwood = 0.0;       // ELM: veg_vp%dwood — wood density [gC/m3]
  double bendresist = 0.0;  // ELM: veg_vp%bendresist — bending resistance under snow [-]
  double vegshape = 0.0;    // ELM: veg_vp%vegshape — shape parameter for snow burial [-]
  double stocking = 0.0;    // ELM: veg_vp%stocking — stem density [stems/m2]
  double taper = 0.0;       // ELM: veg_vp%taper — height:radius ratio [-]
  double woody = 0.0;       // ELM: veg_vp%woody — 0 non-woody, 1 tree, 2 shrub
  double crop = 0.0;        // ELM: pftvarcon crop — 1 for a crop PFT
  double iscft = 0.0;       // ELM: pftvarcon iscft — 1 for a prognostic crop type
  double laimx = 0.0;       // ELM: pftvarcon laimx — maximum LAI [m2/m2]
  double ztopmx = 0.0;      // ELM: pftvarcon ztopmx — maximum canopy top height [m]
  double sai_lai = 0.2;     // kELM-only: ELM's tsai/tlai, 0.1 for corn, miscanthus and switchgrass
};

// ELM: CropType harvdate_patch NOT_Harvested (PhenologyMod) and its
// allocation value huge(1): any value >= 999 means not harvested this year.
constexpr int VEGSTRUCT_NOT_HARVESTED = 999;

/// One patch. `forc_hgt_u` is the patch's wind observation height
/// (frictionvel_vars%forc_hgt_u_patch), `snow_depth` its column's.
KOKKOS_INLINE_FUNCTION
void VegStructUpdatePatch(int p, int ivt, const VegStructPftParams &f, int spinup_state,
                          double spinup_mortality_factor, double dt, double leafc, double deadstemc,
                          double snow_depth, double forc_hgt_u, const CanopyStatePatch &cs,
                          const CNStatePatch &cn, int harvdate, double farea_burned) {
  if (ivt != VEGSTRUCT_NOVEG) {
    const double tlai_old = cs.tlai(p);
    const double tsai_old = cs.tsai(p);

    // LAI from leaf C, with SLA increasing linearly with LAI (Thornton & Zimmermann 2007)
    if (f.dsladlai > 0.0) {
      cs.tlai(p) = (f.slatop * (Kokkos::exp(leafc * f.dsladlai) - 1.0)) / f.dsladlai;
    } else {
      cs.tlai(p) = f.slatop * leafc;
    }
    cs.tlai(p) = Kokkos::fmax(0.0, cs.tlai(p));

    // SAI: decay of the old SAI plus the dead leaf area
    double tsai_alpha, tsai_min;
    if (f.crop == 1.0 && f.iscft == 0.0) {  // generic crops
      tsai_alpha = 1.0 - 1.0 * dt / VEGSTRUCT_DTSMONTH;
      tsai_min = 0.1;
    } else {
      tsai_alpha = 1.0 - 0.5 * dt / VEGSTRUCT_DTSMONTH;
      tsai_min = 1.0;
    }
    tsai_min = tsai_min * 0.5;
    cs.tsai(p) = Kokkos::fmax(tsai_alpha * tsai_old + Kokkos::fmax(tlai_old - cs.tlai(p), 0.0), tsai_min);

    if (f.woody >= 1.0) {
      // trees and shrubs: height from the dead-stem C and the stem allometry
      if (spinup_state >= 1) {
        cs.htop(p) = Kokkos::pow((3.0 * deadstemc * spinup_mortality_factor * f.taper * f.taper) /
                                     (VEGSTRUCT_PI * f.stocking * f.dwood),
                                 1.0 / 3.0);
      } else {
        cs.htop(p) = Kokkos::pow((3.0 * deadstemc * f.taper * f.taper) / (VEGSTRUCT_PI * f.stocking * f.dwood),
                                 1.0 / 3.0);
      }
      // keep the canopy below the forcing height
      cs.htop(p) = Kokkos::fmin(cs.htop(p), (forc_hgt_u / (f.displar + f.z0mr)) - 3.0);
      cs.htop(p) = Kokkos::fmax(cs.htop(p), 0.01);
      cs.hbot(p) = Kokkos::fmax(0.0, Kokkos::fmin(3.0, cs.htop(p) - 1.0));
    } else if (f.iscft != 0.0) {
      // prognostic crops
      if (cs.tlai(p) >= f.laimx) cn.peaklai(p) = 1;  // used in CNAllocation
      cs.tsai(p) = f.sai_lai * cs.tlai(p);
      // "stubble" after harvest
      if (harvdate < VEGSTRUCT_NOT_HARVESTED && cs.tlai(p) == 0.0) {
        cs.tsai(p) = 0.25 * (1.0 - farea_burned * 0.90);
        cn.htmx(p) = 0.0;
        cn.peaklai(p) = 0;
      }
      // canopy top and bottom heights
      const double r = Kokkos::fmin(cs.tlai(p) / (f.laimx - 1.0), 1.0);
      cs.htop(p) = f.ztopmx * r * r;  // ELM's integer power **2
      cn.htmx(p) = Kokkos::fmax(cn.htmx(p), cs.htop(p));
      cs.htop(p) = Kokkos::fmax(0.05, Kokkos::fmax(cn.htmx(p), cs.htop(p)));
      cs.hbot(p) = 0.02;
    } else {
      // grasses
      cs.htop(p) = Kokkos::fmax(0.25, cs.tlai(p) * 0.25);
      cs.htop(p) = Kokkos::fmin(cs.htop(p), (forc_hgt_u / (f.displar + f.z0mr)) - 3.0);
      cs.htop(p) = Kokkos::fmax(cs.htop(p), 0.01);
      cs.hbot(p) = Kokkos::fmax(0.0, Kokkos::fmin(0.05, cs.htop(p) - 0.20));
    }
  } else {
    cs.tlai(p) = 0.0;
    cs.tsai(p) = 0.0;
    cs.htop(p) = 0.0;
    cs.hbot(p) = 0.0;
  }

  // snow burial: the fraction of the canopy below the snow
  double fb;
  if (f.woody == 1.0) {
    const double ol = Kokkos::fmin(Kokkos::fmax(snow_depth - cs.hbot(p), 0.0), cs.htop(p) - cs.hbot(p));
    fb = ol / Kokkos::fmax(1.e-06, cs.htop(p) - cs.hbot(p));
  } else if (f.woody == 2.0) {
    const double ol = Kokkos::fmin(Kokkos::fmax(snow_depth - f.bendresist * cs.hbot(p), 0.0),
                                   Kokkos::pow(f.bendresist * (cs.htop(p) - cs.hbot(p)), f.vegshape));
    fb = ol / Kokkos::fmax(1.e-06, f.bendresist * Kokkos::pow(cs.htop(p) - cs.hbot(p), f.vegshape));
  } else {
    fb = Kokkos::fmax(Kokkos::fmin(snow_depth, 0.2), 0.0) / 0.2;
  }

  cs.elai(p) = Kokkos::fmax(cs.tlai(p) * (1.0 - fb), 0.0);
  cs.esai(p) = Kokkos::fmax(cs.tsai(p) * (1.0 - fb), 0.0);

  cs.frac_veg_nosno_alb(p) = (cs.elai(p) + cs.esai(p)) > 0.0 ? 1 : 0;
}

}  // namespace KELM
