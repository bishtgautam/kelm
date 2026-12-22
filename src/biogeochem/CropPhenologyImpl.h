#ifndef KELM_CROP_PHENOLOGY_IMPL_H
#define KELM_CROP_PHENOLOGY_IMPL_H

/// @file CropPhenologyImpl.h
/// The prognostic crop's phenology (ELM PhenologyMod's crop routines), its
/// year counter and climate accumulators (CropType, VegetationDataType
/// veg_es), kELM crop plan C7.
///
/// Per-patch KOKKOS_INLINE_FUNCTIONs on the crop surface: index p is a crop
/// patch, the index of cropBgcPatch and of CropPatchData. They run only on
/// ELM's pcropp and ppercropp filters (CropPatchData::pcrop, ppercrop). Literals, their precision
/// and the order of operations follow ELM: a Fortran default-real literal
/// (0.84, Hparam = 0.0093) is the float nearest it, and x**r with a real
/// exponent is pow(x, r), which gfortran does not fold for r /= 2.

#include "biogeochem/CropImpl.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"
#include "data_types/BgcElementData.h"
#include "biogeochem/PhenologyImpl.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

// ELM: shr_const_mod SHR_CONST_CDAY
constexpr double CROP_CDAY = 86400.0;
// ELM: accumulMod accumResetVal
constexpr double CROP_ACCUM_RESET = -99999.0;

/// Fortran nint: round half away from zero.
// kELM-only: Fortran intrinsic nint
KOKKOS_INLINE_FUNCTION
int CropNint(double x) { return static_cast<int>(x >= 0.0 ? Kokkos::floor(x + 0.5) : -Kokkos::floor(-x + 0.5)); }

/// accumulMod's runaccum update.
// ELM: accumulMod :: update_accum_field_sl (acctype 'runaccum')
KOKKOS_INLINE_FUNCTION
double RunAccumUpdate(double val, double field) {
  if (CropNint(field) == -99999) val = 0.0;
  return Kokkos::fmin(Kokkos::fmax(val + field, 0.0), 99999.0);
}

/// accumulMod's runmean update (nstep > 0).
// ELM: accumulMod :: update_accum_field_sl (acctype 'runmean')
KOKKOS_INLINE_FUNCTION
double CropRunMeanUpdate(double val, double field, int nstep, int period) {
  const int accper = (nstep < period) ? nstep : period;
  return ((accper - 1) * val + field) / accper;
}

/// The crop accumulators at the end of a step (nstep > 0): TREFAV and the
/// daily minimum, TDM10/TDM5, GDD0/8/10 (veg_es), then GDDPLANT/GDDTSOI
/// (crop_vars), in UpdateAccVars' order. t_soi and dz are ELM soil layers
/// 1 and 2.
// ELM: VegetationDataType :: update_acc_vars_veg_es (TREFAV, crop_prog block), CropType :: UpdateAccVars
KOKKOS_INLINE_FUNCTION
void CropAccumulatorsPatch(int p, const CropPatchData &cr, const CropPftParams &pft, double t_ref2m, double latdeg,
                           double t_soi1, double t_soi2, double dz1, double dz2, int nstep, int dtime, int month,
                           int day, int secs) {
  // TREFAV: a timeavg over an hour; extracted only when the hour completes.
  const int ptref = CropNint(3600.0 / dtime);
  if ((nstep % ptref == 1 || ptref == 1) && nstep != 0) cr.trefav(p) = 0.0;
  cr.trefav(p) = cr.trefav(p) + t_ref2m;
  if (nstep % ptref == 0) cr.trefav(p) = cr.trefav(p) / ptref;
  const double trefav = (nstep % ptref != 0) ? SPVAL : cr.trefav(p);
  const bool end_cd = secs == 0;  // ELM: is_end_curr_day
  if (trefav != SPVAL) {
    cr.t_ref2m_max_inst(p) = Kokkos::fmax(trefav, cr.t_ref2m_max_inst(p));
    cr.t_ref2m_min_inst(p) = Kokkos::fmin(trefav, cr.t_ref2m_min_inst(p));
  }
  if (end_cd) {
    cr.t_ref2m_min(p) = cr.t_ref2m_min_inst(p);
    cr.t_ref2m_max_inst(p) = -SPVAL;
    cr.t_ref2m_min_inst(p) = SPVAL;
  } else if (secs == dtime) {
    cr.t_ref2m_min(p) = SPVAL;
  }
  // TDM10, TDM5: running means of the daily minimum.
  double tmin = Kokkos::fmin(cr.t_ref2m_min(p), cr.t_ref2m_min_inst(p));
  if (tmin > 1.e30) tmin = CROP_TKFRZ;
  const int p10 = 10 * CropNint(CROP_CDAY) / dtime;
  const int p5 = 5 * CropNint(CROP_CDAY) / dtime;
  cr.t_a10min(p) = CropRunMeanUpdate(cr.t_a10min(p), tmin, nstep, p10);
  cr.t_a5min(p) = CropRunMeanUpdate(cr.t_a5min(p), tmin, nstep, p5);
  // GDD0: winter cereal resets on 1 September, the others on 1 January.
  const bool first = secs == dtime;
  const bool nh = latdeg >= 0.0, sh = latdeg < 0.0;
  const bool summer = (month > 3 && month < 10 && nh) || ((month > 9 || month < 4) && sh);
  double f;
  if (pft.wcereal != 0.0) {
    if (month == 9 && day == 1 && first)
      f = CROP_ACCUM_RESET;
    else if ((month > 8 || (month < 7 && nh)) || ((month > 3 && month < 10) && sh))
      f = Kokkos::fmax(0.0, Kokkos::fmin(26.0, t_ref2m - CROP_TKFRZ)) * dtime / CROP_CDAY;
    else
      f = 0.0;
  } else {
    if (month == 1 && day == 1 && first)
      f = CROP_ACCUM_RESET;
    else if (summer)
      f = Kokkos::fmax(0.0, Kokkos::fmin(26.0, t_ref2m - CROP_TKFRZ)) * dtime / CROP_CDAY;
    else
      f = 0.0;
  }
  cr.gdd0(p) = RunAccumUpdate(cr.gdd0(p), f);
  const bool reset = month == 1 && day == 1 && first;
  f = reset ? CROP_ACCUM_RESET
            : (summer ? Kokkos::fmax(0.0, Kokkos::fmin(30.0, t_ref2m - (CROP_TKFRZ + 8.0))) * dtime / CROP_CDAY : 0.0);
  cr.gdd8(p) = RunAccumUpdate(cr.gdd8(p), f);
  f = reset ? CROP_ACCUM_RESET
            : (summer ? Kokkos::fmax(0.0, Kokkos::fmin(30.0, t_ref2m - (CROP_TKFRZ + 10.0))) * dtime / CROP_CDAY : 0.0);
  cr.gdd10(p) = RunAccumUpdate(cr.gdd10(p), f);
  // GDDPLANT, GDDTSOI: relative to the planting date.
  if (cr.croplive(p)) {
    f = Kokkos::fmax(0.0, Kokkos::fmin(pft.mxtmp, t_ref2m - (CROP_TKFRZ + pft.baset))) * dtime / CROP_CDAY;
    if (pft.wcereal != 0.0 && cr.cphase(p) > 1) f = f * cr.vf(p);
  } else {
    f = CROP_ACCUM_RESET;
  }
  cr.gddplant(p) = RunAccumUpdate(cr.gddplant(p), f);
  if (cr.croplive(p)) {
    f = Kokkos::fmax(0.0, Kokkos::fmin(pft.mxtmp, ((t_soi1 * dz1 + t_soi2 * dz2) / (dz1 + dz2)) -
                                                      (CROP_TKFRZ + pft.baset))) *
        dtime / CROP_CDAY;
  } else {
    f = CROP_ACCUM_RESET;
  }
  cr.gddtsoi(p) = RunAccumUpdate(cr.gddtsoi(p), f);
}

/// The 20-year GDD means, every step (PhenologyClimate's crop loop).
// ELM: PhenologyMod :: PhenologyClimate (the pcropp loop)
KOKKOS_INLINE_FUNCTION
void PhenologyClimateCropPatch(int p, const CropPatchData &cr, int kmo, int kda, int mcsec) {
  const double yravg = 20.0, yravgm1 = yravg - 1.0;
  if (kmo == 1 && kda == 1 && cr.nyrs_crop_active(p) == 0) {
    cr.gdd020(p) = 0.0;
    cr.gdd820(p) = 0.0;
    cr.gdd1020(p) = 0.0;
  }
  if (kmo == 1 && kda == 1 && mcsec == 0) {
    if (cr.nyrs_crop_active(p) == 1) {
      cr.gdd020(p) = cr.gdd0(p);
      cr.gdd820(p) = cr.gdd8(p);
      cr.gdd1020(p) = cr.gdd10(p);
    }
    cr.gdd020(p) = (yravgm1 * cr.gdd020(p) + cr.gdd0(p)) / yravg;
    cr.gdd820(p) = (yravgm1 * cr.gdd820(p) + cr.gdd8(p)) / yravg;
    cr.gdd1020(p) = (yravgm1 * cr.gdd1020(p) + cr.gdd10(p)) / yravg;
  }
}

/// The planting month from the year's climate, and the monthly records.
/// netrad, eto inputs are the patch's; rain, snow, pbot, rh, wind the
/// column's topounit forcing.
// ELM: PhenologyMod :: CropPlantDate (one pcropp patch)
KOKKOS_INLINE_FUNCTION
void CropPlantDatePatch(int p, const CropPatchData &cr, const CropPftParams &pft, double latdeg, int kmo, int kda,
                        int mcsec, double dt, double t_ref2m, double rain, double snow, double fsa,
                        double eflx_lwrad_net, double eflx_soil_grnd, double pbot, double rh, double wind) {
  const int nmon = 12;
  const double alpha = 0.05, mon = 12.0;
  const int ndaypm[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  const double fracday = dt / PHEN_SECSPDAY;
  const double minplantjday = latdeg > 0.0 ? pft.minplantjday_nh : pft.minplantjday_sh;
  if (kmo == 1 && kda == 1 && cr.nyrs_crop_active(p) == 0) {
    for (int m = 0; m < nmon; ++m) cr.P2E_rm(p, m) = 0.0;
    if (mcsec == 3600) {
      for (int m = 0; m < nmon; ++m) {
        cr.xt(p, m) = 0.0;
        cr.xp(p, m) = 0.0;
        cr.ETo(p, m) = 0.0;
      }
    }
  }
  if (kmo == 1 && kda == 1 && mcsec == 0) {
    if (cr.nyrs_crop_active(p) > 0) {
      // ELM's sum() over a section, left to right.
      cr.P2E_rm(p, 0) = (cr.prev_p2ETo_bar(p, 9) + cr.prev_p2ETo_bar(p, 10)) + cr.prev_p2ETo_bar(p, 11);
      cr.P2E_rm(p, 1) = cr.prev_p2ETo_bar(p, 10) + cr.prev_p2ETo_bar(p, 11);
      cr.P2E_rm(p, 2) = cr.prev_p2ETo_bar(p, 11);
      for (int m = 3; m < nmon; ++m) cr.P2E_rm(p, m) = 0.0;
      double mu_t = 0.0, mu_p = 0.0;
      for (int m = 0; m < nmon; ++m) {
        mu_t = mu_t + (cr.xt_bar(p, m));
        mu_p = mu_p + (cr.xp_bar(p, m));
      }
      mu_t = mu_t / mon;
      mu_p = mu_p / mon;
      double sigmasum_t = 0.0, sigmasum_p = 0.0;
      for (int m = 0; m < nmon; ++m) {
        const double dtm = cr.xt_bar(p, m) - mu_t, dpm = cr.xp_bar(p, m) - mu_p;
        sigmasum_t = sigmasum_t + dtm * dtm;
        sigmasum_p = sigmasum_p + dpm * dpm;
      }
      const double sigma_t = Kokkos::sqrt((1.0 / (mon - 1.0)) * sigmasum_t);
      const double sigma_p = Kokkos::sqrt((1.0 / (mon - 1.0)) * sigmasum_p);
      cr.cvt(p) = sigma_t / mu_t;
      cr.cvp(p) = sigma_p / mu_p;
      cr.P2E_rm(p, 0) = cr.P2E_rm(p, 0) + cr.p2ETo_bar(p, 0);
      cr.P2E_rm(p, 1) = cr.P2E_rm(p, 1) + cr.p2ETo_bar(p, 0) + cr.p2ETo_bar(p, 1);
      cr.P2E_rm(p, 2) = cr.P2E_rm(p, 2) + cr.p2ETo_bar(p, 0) + cr.p2ETo_bar(p, 1) + cr.p2ETo_bar(p, 2);
      for (int m = 3; m < nmon; ++m) {
        double s = 0.0;  // ELM: sum(p2ETo_bar(p, n:m)), n = m-3
        for (int k = m - 3; k <= m; ++k) s = s + cr.p2ETo_bar(p, k);
        cr.P2E_rm(p, m) = cr.P2E_rm(p, m) + s;
      }
    } else {
      cr.cvt(p) = 0.0;
      cr.cvp(p) = 0.0;
    }
    double temp[12], p2e[12];
    for (int m = 0; m < nmon; ++m) {
      temp[m] = cr.xt_bar(p, m);
      p2e[m] = cr.P2E_rm(p, m);
    }
    cr.plantmonth(p) = PlantMonth(pft.planttemp, cr.cvt(p), cr.cvp(p), temp, p2e, static_cast<int>(minplantjday));
    for (int m = 0; m < nmon; ++m) {
      cr.prev_xt_bar(p, m) = cr.xt_bar(p, m);
      cr.prev_xp_bar(p, m) = cr.xp_bar(p, m);
      cr.prev_p2ETo_bar(p, m) = cr.p2ETo_bar(p, m);
      cr.xt(p, m) = 0.0;
      cr.xp(p, m) = 0.0;
      cr.ETo(p, m) = 0.0;
    }
  }
  const int k = kmo - 1;
  cr.xt(p, k) = cr.xt(p, k) + t_ref2m * fracday / ndaypm[k];
  cr.xp(p, k) = cr.xp(p, k) + (rain + snow) * dt;
  const double netrad = fsa + eflx_lwrad_net;
  const double etout = CalculateEto(t_ref2m, netrad, eflx_soil_grnd, pbot, rh, wind, dt);
  cr.ETo(p, k) = cr.ETo(p, k) + etout;
  if (Kokkos::fabs(cr.ETo(p, k)) > 0.0)
    cr.p2ETo(p, k) = cr.xp(p, k) / cr.ETo(p, k);
  else
    cr.p2ETo(p, k) = 0.0;
  if (cr.nyrs_crop_active(p) == 0) {
    cr.prev_xt_bar(p, k) = cr.xt(p, k);
    cr.prev_xp_bar(p, k) = cr.xp(p, k);
    cr.prev_p2ETo_bar(p, k) = cr.p2ETo(p, k);
  }
  cr.xt_bar(p, k) = alpha * cr.xt(p, k) + (1 - alpha) * cr.prev_xt_bar(p, k);
  cr.xp_bar(p, k) = alpha * cr.xp(p, k) + (1 - alpha) * cr.prev_xp_bar(p, k);
  cr.p2ETo_bar(p, k) = alpha * cr.p2ETo(p, k) + (1 - alpha) * cr.prev_p2ETo_bar(p, k);
}

/// The crown temperature of vernalization and cold tolerance [C].
// kELM-only: the expression ELM repeats in vernalization and coldtolerance
KOKKOS_INLINE_FUNCTION
double CropCrownTemperature(double t_ref2m, double snow_depth) {
  const double tfrz = 273.15;  // ELM: elm_varcon tfrz
  if (t_ref2m < tfrz) {
    const double s = Kokkos::fmin(snow_depth * 100.0, 15.0) - 15.0;
    return 2.0 + (t_ref2m - tfrz) * (0.4 + 0.0018 * (s * s));
  }
  return t_ref2m - tfrz;
}

/// ELM assigns tcrown as a whole array here (`tcrown = ...`, no index); kELM
/// sets the patch's own value. CropPhenology's caller copies the last
/// patch's value to the others, as ELM's serial loop leaves them.
// ELM: PhenologyMod :: vernalization
KOKKOS_INLINE_FUNCTION
void VernalizationPatch(int p, const CropPatchData &cr, double t_ref2m, double snow_depth, double dt) {
  const double tfrz = 273.15;
  const double vtmin = -1.3, vtopt = 4.9, vtmax = 15.7;
  cr.tcrown(p) = CropCrownTemperature(t_ref2m, snow_depth);
  const double dt_hr = dt / 3600.0;
  const double alpha = Kokkos::log(2.0) / Kokkos::log((vtmax - vtmin) / (vtopt - vtmin));
  const double tc = t_ref2m - tfrz;
  if (tc >= vtmin && tc <= vtmax) {
    cr.cumvd(p) = cr.cumvd(p) + ((2.0 * (Kokkos::pow(tc - vtmin, alpha)) * Kokkos::pow(vtopt - vtmin, alpha)) -
                                 Kokkos::pow(tc - vtmin, 2.0 * alpha)) /
                                    Kokkos::pow(vtopt - vtmin, 2.0 * alpha) * (dt_hr / 24.0);
  }
  const double c5 = Kokkos::pow(cr.cumvd(p), 5.0);
  cr.vf(p) = c5 / (Kokkos::pow(22.5, 5.0) + c5);
}

/// leafc, lflitcn are the patch's; leaf litterfall is added to.
// ELM: PhenologyMod :: coldtolerance
KOKKOS_INLINE_FUNCTION
void ColdtolerancePatch(int p, const CropPatchData &cr, const BgcPatchData &pat, double t_ref2m, double snow_depth,
                        double lflitcn, double dt, int mcsec) {
  const double Hparam = static_cast<double>(0.0093f), Dparam = static_cast<double>(2.7e-5f);
  const double Sparam = static_cast<double>(1.9f), Rparam = static_cast<double>(0.54f);
  const double lt50max = -23.0;
  const double tbase = 0.0;  // ELM: PhenologyMod tbase (CropPhenologyInit)
  const double dt_hr = dt / 3600.0;
  const double tcrown = CropCrownTemperature(t_ref2m, snow_depth);
  cr.tcrown(p) = tcrown;
  if (tcrown < 10.0) cr.rateh(p) = Hparam * (10.0 - Kokkos::fmax(tcrown, 0.0)) * (cr.lt50(p) - lt50max);
  if ((tcrown >= -4.0 && cr.vf(p) == 1.0) || (tcrown >= 10.0 && cr.vf(p) < 1.0))
    cr.rated(p) = Dparam * (-0.6 + 0.142 * lt50max - cr.lt50(p)) * Kokkos::pow(tcrown + 4.0, 3.0);
  cr.rater(p) = Rparam * (Kokkos::exp(static_cast<double>(0.84f) + static_cast<double>(0.051f) * tcrown) - 2.0) /
                1.85 * (Kokkos::fmin(snow_depth * 100.0, 12.5)) / 12.5;
  cr.rates(p) = (cr.lt50(p) - tcrown) / Kokkos::exp(-(Sparam * (cr.lt50(p) - tcrown)) - 3.74);
  cr.lt50(p) = cr.lt50(p) + (cr.rated(p) + cr.rates(p) + cr.rater(p) - cr.rateh(p)) * (dt_hr / 24.0);
  cr.fsurv(p) = Kokkos::pow(2.0, -Kokkos::pow(Kokkos::fabs(tcrown) / Kokkos::fabs(cr.lt50(p)), 4.0));
  cr.wdd(p) = cr.wdd(p) + (Kokkos::fmax(tbase - tcrown, 0.0) * (1.0 - cr.fsurv(p))) * (dt_hr / 24.0);
  if (cr.wdd(p) > 0.0) {
    cr.accfsurv(p) = cr.accfsurv(p) + cr.fsurv(p);
    cr.countfsurv(p) = cr.countfsurv(p) + 1.0;
  }
  const bool end_cd = mcsec == 0;
  const double leafc = pat.cs.base.leaf(p);
  if (end_cd && cr.wdd(p) > 0.0 && cr.vf(p) < 0.9 && leafc > 10.0) {
    pat.cf.base.leaf_to_litter(p) = pat.cf.base.leaf_to_litter(p) + 5.0 * (1.0 - cr.fsurv(p)) / dt;
    pat.nf.base.leaf_to_litter(p) = pat.nf.base.leaf_to_litter(p) + (5.0 * (1.0 - cr.fsurv(p))) / (dt * lflitcn);
  }
  if (end_cd && cr.wdd(p) > 1.0 && cr.vf(p) > 0.9) {
    const double tempfsurv = cr.accfsurv(p) / cr.countfsurv(p);
    const double prevleafc = leafc;
    pat.cf.base.leaf_to_litter(p) = pat.cf.base.leaf_to_litter(p) + prevleafc * (1.0 - tempfsurv) / dt;
    pat.nf.base.leaf_to_litter(p) =
        pat.nf.base.leaf_to_litter(p) + (prevleafc * (1.0 - tempfsurv)) / (dt * lflitcn);
    cr.accfsurv(p) = 1.0;
    cr.countfsurv(p) = 1.0;
    cr.wdd(p) = 0.0;
  }
}

/// The seed at planting: 1 gC/m2 of leaf transfer, its N and P by the leaf
/// ratios, and the same as a seed flux.
// kELM-only: the block ELM repeats at each planting in CropPhenology
KOKKOS_INLINE_FUNCTION
void CropPlantSeed(int p, const CropPatchData &cr, const BgcPatchData &pat, double leafcn, double leafcp,
                   double dt) {
  pat.cs.base.leaf_xfer(p) = 1.0;
  pat.ns.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcn;
  cr.cf.base.crop_seed_to_leaf(p) = pat.cs.base.leaf_xfer(p) / dt;
  cr.nf.base.crop_seed_to_leaf(p) = pat.ns.base.leaf_xfer(p) / dt;
  pat.ps.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcp;
  cr.pf.base.crop_seed_to_leaf(p) = pat.ps.base.leaf_xfer(p) / dt;
}

/// The seed is taken back: the leaf transfer pools go to 0.
// kELM-only: the block ELM repeats in CropPhenology (never emerged, crop not live)
KOKKOS_INLINE_FUNCTION
void CropRevertSeed(int p, const CropPatchData &cr, const BgcPatchData &pat, double leafcn, double leafcp,
                    double dt) {
  cr.cf.base.crop_seed_to_leaf(p) = cr.cf.base.crop_seed_to_leaf(p) - pat.cs.base.leaf_xfer(p) / dt;
  cr.nf.base.crop_seed_to_leaf(p) = cr.nf.base.crop_seed_to_leaf(p) - pat.ns.base.leaf_xfer(p) / dt;
  cr.pf.base.crop_seed_to_leaf(p) = cr.pf.base.crop_seed_to_leaf(p) - pat.ps.base.leaf_xfer(p) / dt;
}

/// Winter cereal planting resets the cold tolerance state.
// kELM-only: the block ELM repeats at each winter cereal planting in CropPhenology
KOKKOS_INLINE_FUNCTION
void CropWinterCerealReset(int p, const CropPatchData &cr) {
  cr.cumvd(p) = 0.0;
  cr.hdidx(p) = 0.0;
  cr.lt50(p) = -5.0;
  cr.wdd(p) = 0.0;
  cr.rateh(p) = 0.0;
  cr.rated(p) = 0.0;
  cr.rater(p) = 0.0;
  cr.rates(p) = 0.0;
  cr.fsurv(p) = 1.0;
  cr.accfsurv(p) = 1.0;
  cr.countfsurv(p) = 1.0;
  cr.vf(p) = 0.0;
}

/// Planting, emergence, grain fill, harvest and the fertilizer window, on
/// albedo steps. jday is the step's day of year, latdeg the cell's.
/// leafcn/leafcp are AllocPftParams', leaf_long/froot_long/lflitcn the
/// PhenologyPftParams'.
// ELM: PhenologyMod :: CropPhenology (one pcropp patch)
KOKKOS_INLINE_FUNCTION
void CropPhenologyPatch(int p, const CropPatchData &cr, const BgcPatchData &pat, const CropPftParams &pft,
                        double leafcn, double leafcp, double leaf_long, double froot_long, double lflitcn,
                        double latdeg, int jday, int kmo, int mcsec, double dt, double dayspyr, double t10,
                        double t_ref2m, double snow_depth, double wf2, double forc_rain, bool fan_to_bgc_crop) {
  const double ndays_on = 20.0;
  const double minrain = 0.1, minwet = 0.2, maxwet = 0.8;
  const CNStatePatch &cn = pat.cnstate;
  const bool nh = latdeg > 0.0;
  const int jdayyrstart = nh ? 1 : 182;
  const int minplantjday = static_cast<int>(nh ? pft.minplantjday_nh : pft.minplantjday_sh);
  const int maxplantjday = static_cast<int>(nh ? pft.maxplantjday_nh : pft.maxplantjday_sh);
  const bool wcereal = pft.wcereal != 0.0;

  cn.bglfr_leaf(p) = 0.0;
  cn.bglfr_froot(p) = 0.0;
  cn.bgtr(p) = 0.0;
  cn.lgsf(p) = 0.0;
  cr.crpyld(p) = 0.0;
  cr.dmyield(p) = 0.0;

  if (jday == jdayyrstart && mcsec == 0) {
    if (!cr.croplive(p)) {
      cr.cropplant(p) = 0;
      cr.idop(p) = CROP_NOT_PLANTED;
      cr.plantday(p) = CROP_NOT_PLANTED;
    } else if (cr.croplive(p) && wcereal) {
      cr.cropplant(p) = 0;
    } else if (cr.croplive(p) && cr.cvp(p) > 0.4) {
      cr.cropplant(p) = 0;
    }
  }

  if (!cr.croplive(p) && !cr.cropplant(p)) {
    if (wcereal) {
      const bool can_plant = cr.gdd020(p) != SPVAL && cr.gdd020(p) >= pft.gddmin;
      if (cr.t_a5min(p) != SPVAL && cr.t_a5min(p) <= pft.minplanttemp && jday >= minplantjday && can_plant) {
        CropWinterCerealReset(p, cr);
        cr.croplive(p) = 1;
        cr.cropplant(p) = 1;
        cr.idop(p) = jday;
        cr.plantday(p) = jday;
        cr.harvdate(p) = CROP_NOT_HARVESTED;
        cr.harvday(p) = CROP_NOT_HARVESTED;
        cr.gddmaturity(p) = pft.hybgdd;
        CropPlantSeed(p, cr, pat, leafcn, leafcp, dt);
      } else if (jday >= maxplantjday && can_plant) {
        CropWinterCerealReset(p, cr);
        cr.croplive(p) = 1;
        cr.cropplant(p) = 1;
        cr.idop(p) = jday;
        cr.plantday(p) = jday;
        cr.harvday(p) = CROP_NOT_HARVESTED;
        cr.harvdate(p) = CROP_NOT_HARVESTED;
        cr.gddmaturity(p) = pft.hybgdd;
        CropPlantSeed(p, cr, pat, leafcn, leafcp, dt);
      } else {
        cr.gddmaturity(p) = 0.0;
      }
    } else {
      bool t_season = false, p_season = false, no_season = false;
      if (cr.cvp(p) > CROP_TCVP) {
        if (cr.cvt(p) >= CROP_TCVT) {
          double tmin = cr.xt_bar(p, 0);
          for (int m = 1; m < CROP_NMON; ++m) tmin = Kokkos::fmin(tmin, cr.xt_bar(p, m));
          if (tmin < CROP_CST)
            t_season = true;
          else
            p_season = true;
        } else {
          p_season = true;
        }
      } else if (cr.cvt(p) >= CROP_TCVT) {
        t_season = true;
      } else {
        no_season = true;
      }
      if (kmo == cr.plantmonth(p) && cr.gdd820(p) != SPVAL && cr.gdd820(p) >= pft.gddmin) {
        if (((wf2 >= minwet && wf2 <= maxwet) &&
             (t_season && t10 != SPVAL && cr.t_a10min(p) != SPVAL && t10 > pft.planttemp &&
              cr.t_a10min(p) > pft.minplanttemp)) ||
            (p_season && forc_rain > minrain / dt) || (no_season)) {
          cr.croplive(p) = 1;
          cr.cropplant(p) = 1;
          cr.idop(p) = jday;
          cr.plantday(p) = jday;
          cr.harvday(p) = CROP_NOT_HARVESTED;
          cr.harvdate(p) = CROP_NOT_HARVESTED;
          if (pft.soybean != 0.0) cr.gddmaturity(p) = Kokkos::fmin(cr.gdd1020(p), pft.hybgdd);
          if (pft.corn != 0.0) {
            cr.gddmaturity(p) = Kokkos::fmax(950.0, Kokkos::fmin(cr.gdd820(p) * 0.85, pft.hybgdd));
            cr.gddmaturity(p) = Kokkos::fmax(950.0, Kokkos::fmin(cr.gddmaturity(p) + 150.0, 1850.0));
          }
          if (pft.scereal != 0.0) cr.gddmaturity(p) = Kokkos::fmin(cr.gdd020(p), pft.hybgdd);
          CropPlantSeed(p, cr, pat, leafcn, leafcp, dt);
        }
      } else if (kmo == (cr.plantmonth(p) + 1) && cr.gdd820(p) > 0.0 && cr.gdd820(p) != SPVAL) {
        cr.croplive(p) = 1;
        cr.cropplant(p) = 1;
        cr.idop(p) = jday;
        cr.plantday(p) = jday;
        cr.harvday(p) = CROP_NOT_HARVESTED;
        cr.harvdate(p) = CROP_NOT_HARVESTED;
        if (pft.soybean != 0.0) cr.gddmaturity(p) = Kokkos::fmin(cr.gdd1020(p), pft.hybgdd);
        if (pft.corn != 0.0) cr.gddmaturity(p) = Kokkos::fmax(950.0, Kokkos::fmin(cr.gdd820(p) * 0.85, pft.hybgdd));
        if (pft.scereal != 0.0) cr.gddmaturity(p) = Kokkos::fmin(cr.gdd020(p), pft.hybgdd);
        CropPlantSeed(p, cr, pat, leafcn, leafcp, dt);
      } else {
        cr.gddmaturity(p) = 0.0;
      }
    }
    cr.huileaf(p) = pft.lfemerg * cr.gddmaturity(p);
    if (pft.corn != 0.0) {
      const double crmcorn = Kokkos::fmax(73.0, Kokkos::fmin(135.0, (cr.gddmaturity(p) + 53.683) / 13.882));
      cr.huigrain(p) = -0.002 * (crmcorn - 73.0) + pft.grnfill;
      cr.huigrain(p) = Kokkos::fmin(Kokkos::fmax(cr.huigrain(p), pft.grnfill - 0.1), pft.grnfill);
      cr.huigrain(p) = cr.huigrain(p) * cr.gddmaturity(p);
    } else {
      cr.huigrain(p) = pft.grnfill * cr.gddmaturity(p);
    }
  }

  cn.onset_flag(p) = 0.0;
  cn.offset_flag(p) = 0.0;

  const double hui = cr.gddplant(p), leafout = cr.gddtsoi(p);
  if (cr.croplive(p)) {
    cr.cphase(p) = 1.0;
    if (cr.vf(p) != 1.0 && wcereal && hui < 0.7 * cr.huigrain(p)) VernalizationPatch(p, cr, t_ref2m, snow_depth, dt);
    if (wcereal) ColdtolerancePatch(p, cr, pat, t_ref2m, snow_depth, lflitcn, dt, mcsec);
    int idpp;
    if (jday >= cr.idop(p))
      idpp = jday - cr.idop(p);
    else
      idpp = static_cast<int>(dayspyr) + jday - cr.idop(p);
    cn.onset_counter(p) = cn.onset_counter(p) - dt;
    if (leafout >= cr.huileaf(p) && hui < cr.huigrain(p) && idpp < pft.mxmat) {
      cr.cphase(p) = 2.0;
      if (Kokkos::fabs(cn.onset_counter(p)) > 1.e-6) {
        cn.onset_flag(p) = 1.0;
        cn.onset_counter(p) = dt;
        cr.nf.fert_counter(p) = ndays_on * PHEN_SECSPDAY;
        cr.pf.fert_p(p) = cr.fertphosp(p) / cr.nf.fert_counter(p);
        cr.nf.synthfert(p) = cr.fertnitro(p) / cr.nf.fert_counter(p);
        if (!fan_to_bgc_crop)
          cr.nf.manure(p) = (pft.manunitro * 1000.0) / cr.nf.fert_counter(p);
        else
          cr.nf.manure(p) = 0.0;
      } else {
        cn.onset_counter(p) = dt;
      }
    } else if (hui >= cr.gddmaturity(p) || idpp >= pft.mxmat) {
      if (cr.harvdate(p) >= CROP_NOT_HARVESTED) cr.harvdate(p) = jday;
      if (cr.harvday(p) >= CROP_NOT_HARVESTED) cr.harvday(p) = jday;
      cr.croplive(p) = 0;
      cr.cphase(p) = 4.0;
      if (pat.canopy.tlai(p) > 0.0) {
        cn.offset_flag(p) = 1.0;
        cn.offset_counter(p) = dt;
      } else {
        CropRevertSeed(p, cr, pat, leafcn, leafcp, dt);
        pat.cs.base.leaf_xfer(p) = 0.0;
        pat.ns.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcn;
        pat.ps.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcp;
      }
    } else if (hui >= cr.huigrain(p)) {
      cr.cphase(p) = 3.0;
      cn.bglfr_leaf(p) = 1.0 / (leaf_long * dayspyr * PHEN_SECSPDAY);
      cn.bglfr_froot(p) = 1.0 / (froot_long * dayspyr * PHEN_SECSPDAY);
    }
    if (cr.nf.fert_counter(p) <= 0.0) {
      cr.nf.synthfert(p) = 0.0;
      cr.nf.manure(p) = 0.0;
      cr.pf.fert_p(p) = 0.0;
    } else {
      cr.nf.fert_counter(p) = cr.nf.fert_counter(p) - dt;
    }
  } else {
    CropRevertSeed(p, cr, pat, leafcn, leafcp, dt);
    cn.onset_counter(p) = 0.0;
    pat.cs.base.leaf_xfer(p) = 0.0;
    pat.ns.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcn;
    pat.ps.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcp;
  }
}

/// Planting, onset (after a soil GDD sum, or an air one for sugarcane),
/// the fertilizer window and senescence, on albedo steps. A perennial is
/// planted once and stays in its offset period until onset. jday, latdeg,
/// leafcn, leafcp, leaf_long, froot_long as in CropPhenologyPatch; t_soi3 is
/// ELM's soil layer 3. ELM's 1./6. is a single-precision expression.
// ELM: PhenologyMod :: PerennialCropPhenology (one ppercropp patch)
KOKKOS_INLINE_FUNCTION
void PerennialCropPhenologyPatch(int p, const CropPatchData &cr, const BgcPatchData &pat, const CropPftParams &pft,
                                 double leafcn, double leafcp, double leaf_long, double froot_long, double latdeg,
                                 int jday, double dt, double dayspyr, double fracday, double t10, double t_soi3,
                                 bool fan_to_bgc_crop) {
  const double ndays_on = 20.0;
  const CNStatePatch &cn = pat.cnstate;
  const bool nh = latdeg > 0.0;
  const int minplantjday = static_cast<int>(nh ? pft.minplantjday_nh : pft.minplantjday_sh);
  const int maxplantjday = static_cast<int>(nh ? pft.maxplantjday_nh : pft.maxplantjday_sh);
  const bool sugarcane = pft.sugarcane != 0.0;

  cn.bglfr_leaf(p) = 0.0;
  cn.bglfr_froot(p) = 0.0;
  cn.bgtr(p) = 0.0;
  cn.lgsf(p) = 0.0;
  cr.crpyld(p) = 0.0;
  cr.dmyield(p) = 0.0;

  if (!cr.croplive(p)) {
    if (t10 != SPVAL && cr.t_a10min(p) != SPVAL && t10 > pft.planttemp && cr.t_a10min(p) > pft.minplanttemp &&
        jday >= minplantjday && jday <= maxplantjday) {
      cr.croplive(p) = 1;
      cr.gddmaturity(p) = pft.hybgdd;
      cn.offset_flag(p) = 1.0;
      cn.offset_counter(p) = dt;
      cr.harvdate(p) = CROP_NOT_HARVESTED;
      cr.harvday(p) = CROP_NOT_HARVESTED;
      CropPlantSeed(p, cr, pat, leafcn, leafcp, dt);
    }
  }

  if (cr.croplive(p)) {
    if (cn.onset_flag(p) == 1.0) {
      cn.onset_counter(p) = cn.onset_counter(p) - dt;
      if (cr.nf.fert_counter(p) <= 0.0) {
        cr.nf.synthfert(p) = 0.0;
        cr.nf.manure(p) = 0.0;
        cr.pf.fert_p(p) = 0.0;
      } else {
        cr.nf.fert_counter(p) = cr.nf.fert_counter(p) - dt;
      }
      // senescence: harvest this step
      if (cn.onset_counter(p) <= 0.0 && (t10 != SPVAL && t10 < pft.senestemp)) {
        cn.onset_flag(p) = 0.0;
        cn.onset_counter(p) = 0.0;
        cn.offset_flag(p) = 1.0;
        cn.onset_gdd(p) = 0.0;
        cn.offset_counter(p) = dt;
        if (cr.harvdate(p) >= CROP_NOT_HARVESTED) cr.harvdate(p) = jday;
        if (cr.harvday(p) >= CROP_NOT_HARVESTED) cr.harvday(p) = jday;
        cr.croplive(p) = 0;
        cn.bglfr_leaf(p) = 1.0 / (leaf_long * dayspyr * PHEN_SECSPDAY);
        cn.bglfr_froot(p) = 1.0 / (froot_long * dayspyr * PHEN_SECSPDAY);
      }
    }

    if (sugarcane) {
      // ELM's test: the maximum's reset value is -spval, which passes it.
      if (cr.t_ref2m_min_inst(p) != SPVAL && cr.t_ref2m_max_inst(p) != SPVAL)
        cn.onset_gdd(p) = cn.onset_gdd(p) +
                          (Kokkos::fmax(((cr.t_ref2m_min_inst(p) + cr.t_ref2m_max_inst(p)) / 2.0) -
                                            (pft.baset + 273.15),
                                        0.0)) *
                              fracday;
    }

    if (cn.offset_flag(p) == 1.0) {
      if (!sugarcane) {
        if (cn.onset_gddflag(p) == 0.0) {
          cn.onset_gddflag(p) = 1.0;
          cn.onset_gdd(p) = 0.0;
        }
        if (cn.onset_gddflag(p) == 1.0 && t_soi3 > PHEN_TKFRZ)
          cn.onset_gdd(p) = cn.onset_gdd(p) + (t_soi3 - PHEN_TKFRZ) * fracday;
      }
      if (cr.nyrs_crop_active(p) == 0)
        cr.huileaf(p) = pft.lfemerg * cr.gddmaturity(p);
      else
        cr.huileaf(p) = pft.lfemerg * cr.gddmaturity(p) * static_cast<double>(1.0f / 6.0f);
      if ((sugarcane && cn.onset_gdd(p) > cr.huileaf(p)) || (!sugarcane && cn.onset_gdd(p) > pft.gddmin)) {
        cn.onset_flag(p) = 1.0;
        cn.offset_flag(p) = 0.0;
        cr.harvdate(p) = CROP_NOT_HARVESTED;
        cr.harvday(p) = CROP_NOT_HARVESTED;
        cn.onset_gddflag(p) = 0.0;
        cn.onset_counter(p) = pft.min_days_senes * PHEN_SECSPDAY;
        cr.nf.fert_counter(p) = ndays_on * PHEN_SECSPDAY;
        cr.pf.fert_p(p) = cr.fertphosp(p) / cr.nf.fert_counter(p);
        cr.nf.synthfert(p) = cr.fertnitro(p) / cr.nf.fert_counter(p);
        if (!fan_to_bgc_crop)
          cr.nf.manure(p) = (pft.manunitro * 1000.0) / cr.nf.fert_counter(p);
        else
          cr.nf.manure(p) = 0.0;
      }
    }
  } else {
    CropRevertSeed(p, cr, pat, leafcn, leafcp, dt);
    cn.onset_counter(p) = 0.0;
    pat.cs.base.leaf_xfer(p) = 0.0;
    pat.ns.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcn;
    pat.ps.base.leaf_xfer(p) = pat.cs.base.leaf_xfer(p) / leafcp;
  }
}

/// The harvest's yield and its fluxes to the 1-year product pool.
// ELM: PhenologyMod :: CNCropHarvest (one pcropp patch)
KOKKOS_INLINE_FUNCTION
void CNCropHarvestPatch(int p, const CropPatchData &cr, const BgcPatchData &pat, const CropPftParams &pft,
                        double dt) {
  const double cgrain = 0.50;
  const CNStatePatch &cn = pat.cnstate;
  if (cn.offset_flag(p) == 1.0 && cn.offset_counter(p) == dt) {
    const double t1 = 1.0 / dt;
    const double cpool_to_grainc = cr.cf.base.pool_to_grain(p), npool_to_grainn = cr.nf.base.pool_to_grain(p),
                 ppool_to_grainp = cr.pf.base.pool_to_grain(p);
    const double grainc = cr.cs.base.grain(p);
    cr.crpyld(p) = (grainc + cpool_to_grainc * dt) * pft.fyield * pft.convfact / (cgrain * 1000);
    cr.dmyield(p) = (grainc + cpool_to_grainc * dt) * pft.fyield * static_cast<double>(0.01f) / cgrain;
    const VegElementState &cs = pat.cs.base, &ns = pat.ns.base, &ps = pat.ps.base;
    const VegElementFlux &cf = pat.cf.base, &nf = pat.nf.base, &pf = pat.pf.base;
    cr.cf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * cs.leaf(p)) + cf.pool_to_leaf(p));
    cr.cf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * cs.livestem(p)) + cf.pool_to_livestem(p));
    cr.cf.base.hrv_grain_to_prod1(p) = t1 * grainc + cpool_to_grainc;
    cr.nf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * ns.leaf(p)) + nf.pool_to_leaf(p));
    cr.nf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * ns.livestem(p)) + nf.pool_to_livestem(p));
    cr.nf.base.hrv_grain_to_prod1(p) = t1 * cr.ns.base.grain(p) + npool_to_grainn;
    cr.pf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * ps.leaf(p)) + pf.pool_to_leaf(p));
    cr.pf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * ps.livestem(p)) + pf.pool_to_livestem(p));
    cr.pf.base.hrv_grain_to_prod1(p) = t1 * cr.ps.base.grain(p) + ppool_to_grainp;
  }
}

/// A perennial's yield and its harvest fluxes to the 1-year product pool:
/// leaf and stem, and sugarcane's grain (sucrose) pool.
// ELM: PhenologyMod :: CNPerennialCropHarvest (one ppercropp patch)
KOKKOS_INLINE_FUNCTION
void CNPerennialCropHarvestPatch(int p, const CropPatchData &cr, const BgcPatchData &pat, const CropPftParams &pft,
                                 double dt) {
  const double cgrain = 0.447;
  const double p01 = static_cast<double>(0.01f);  // ELM: a default-real 0.01
  const CNStatePatch &cn = pat.cnstate;
  if (cn.offset_flag(p) == 1.0 && cn.offset_counter(p) == dt) {
    const double t1 = 1.0 / dt;
    const bool sugarcane = pft.sugarcane != 0.0;
    const VegElementState &cs = pat.cs.base, &ns = pat.ns.base, &ps = pat.ps.base;
    const VegElementFlux &cf = pat.cf.base, &nf = pat.nf.base, &pf = pat.pf.base;
    if (sugarcane) {
      const double grainc = cr.cs.base.grain(p), cpool_to_grainc = cr.cf.base.pool_to_grain(p);
      cr.crpyld(p) = (grainc + cpool_to_grainc * dt) * pft.fyield * pft.convfact / (cgrain * 1000);
      cr.dmyield(p) = (grainc + cpool_to_grainc * dt) * pft.fyield * p01 / cgrain;
    } else {
      cr.crpyld(p) = pft.presharv *
                     (cs.leaf(p) + cf.pool_to_leaf(p) * dt + cs.livestem(p) + cf.pool_to_livestem(p) * dt) *
                     pft.convfact / (cgrain * 1000);
      cr.dmyield(p) = pft.presharv *
                      (cs.leaf(p) + cf.pool_to_leaf(p) * dt + cs.livestem(p) + cf.pool_to_livestem(p) * dt) * p01 /
                      cgrain;
    }
    cr.cf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * cs.leaf(p)) + cf.pool_to_leaf(p));
    cr.cf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * cs.livestem(p)) + cf.pool_to_livestem(p));
    cr.nf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * ns.leaf(p)) + nf.pool_to_leaf(p));
    cr.nf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * ns.livestem(p)) + nf.pool_to_livestem(p));
    cr.pf.base.hrv_leaf_to_prod1(p) = pft.presharv * ((t1 * ps.leaf(p)) + pf.pool_to_leaf(p));
    cr.pf.base.hrv_livestem_to_prod1(p) = pft.presharv * ((t1 * ps.livestem(p)) + pf.pool_to_livestem(p));
    if (sugarcane) {
      cr.cf.base.hrv_grain_to_prod1(p) = t1 * cr.cs.base.grain(p) + cr.cf.base.pool_to_grain(p);
      cr.nf.base.hrv_grain_to_prod1(p) = t1 * cr.ns.base.grain(p) + cr.nf.base.pool_to_grain(p);
      cr.pf.base.hrv_grain_to_prod1(p) = t1 * cr.ps.base.grain(p) + cr.pf.base.pool_to_grain(p);
    }
  }
}

/// The CNOffsetLitterfall branch of a prognostic crop at harvest (nu_com
/// 'RD'): what is not harvested goes to litter, the live stem too.
// ELM: PhenologyMod :: CNOffsetLitterfall (the iscft branches)
KOKKOS_INLINE_FUNCTION
void CNOffsetLitterfallCropPatch(int p, const CropPatchData &cr, const BgcPatchData &pat, const CropPftParams &pft,
                                 double dt) {
  const CNStatePatch &cn = pat.cnstate;
  if (cn.offset_flag(p) != 1.0) return;
  const VegElementFlux &cf = pat.cf.base, &nf = pat.nf.base, &pf = pat.pf.base;
  const VegElementState &cs = pat.cs.base, &ns = pat.ns.base, &ps = pat.ps.base;
  if (cn.offset_counter(p) == dt) {
    const double t1 = 1.0 / dt;
    cf.leaf_to_litter(p) = (1.0 - pft.presharv) * ((t1 * cs.leaf(p)) + cf.pool_to_leaf(p));
    cf.froot_to_litter(p) = t1 * cs.froot(p) + cf.pool_to_froot(p);
    cr.cf.base.livestem_to_litter(p) = (1.0 - pft.presharv) * ((t1 * cs.livestem(p)) + cf.pool_to_livestem(p));
  } else {
    const double t1 = dt * 2.0 / (cn.offset_counter(p) * cn.offset_counter(p));
    cf.leaf_to_litter(p) = pat.cf.prev_leafc_to_litter(p) +
                           t1 * (cs.leaf(p) - pat.cf.prev_leafc_to_litter(p) * cn.offset_counter(p));
    cf.froot_to_litter(p) = pat.cf.prev_frootc_to_litter(p) +
                            t1 * (cs.froot(p) - pat.cf.prev_frootc_to_litter(p) * cn.offset_counter(p));
  }
  // nu_com == 'RD', iscft
  if (cn.offset_counter(p) == dt) {
    const double t1 = 1.0 / dt;
    nf.leaf_to_litter(p) = (t1 * ns.leaf(p) + nf.pool_to_leaf(p)) - cr.nf.base.hrv_leaf_to_prod1(p);
    pf.leaf_to_litter(p) = (t1 * ps.leaf(p) + pf.pool_to_leaf(p)) - cr.pf.base.hrv_leaf_to_prod1(p);
    nf.froot_to_litter(p) = t1 * ns.froot(p) + nf.pool_to_froot(p);
    pf.froot_to_litter(p) = t1 * ps.froot(p) + pf.pool_to_froot(p);
    cr.nf.base.livestem_to_litter(p) =
        (t1 * ns.livestem(p) + nf.pool_to_livestem(p)) - cr.nf.base.hrv_livestem_to_prod1(p);
    cr.pf.base.livestem_to_litter(p) =
        (t1 * ps.livestem(p) + pf.pool_to_livestem(p)) - cr.pf.base.hrv_livestem_to_prod1(p);
  }
  pat.cf.prev_leafc_to_litter(p) = cf.leaf_to_litter(p);
  pat.cf.prev_frootc_to_litter(p) = cf.froot_to_litter(p);
}

/// The harvest's removal from the crop's live pools, one element.
// ELM: CarbonStateUpdate2Mod :: CarbonStateUpdate2h (and N, P), the iscft block
KOKKOS_INLINE_FUNCTION
void CropHarvestStateUpdate2h(int p, double dt, const VegElementState &s, const CropElementState &cr,
                              const CropElementFlux &f) {
  s.livestem(p) = s.livestem(p) - f.hrv_livestem_to_prod1(p) * dt;
  s.leaf(p) = s.leaf(p) - f.hrv_leaf_to_prod1(p) * dt;
  cr.grain(p) = cr.grain(p) - f.hrv_grain_to_prod1(p) * dt;
}

/// The crop's live stem litter onto its column at level j, one element,
/// with the leaf litter fractions and profile.
// ELM: PhenologyMod :: CNLitterToColumn (the iscft block)
KOKKOS_INLINE_FUNCTION
void StemLitterToColumnElement(int c, int j, int p, const PhenologyPftParams &pft, double wt_col, double leaf_prof,
                               const CropElementFlux &veg, const ColElementFlux &litr) {
  litr.phenology_to_litr_met(c, j) =
      litr.phenology_to_litr_met(c, j) + veg.livestem_to_litter(p) * pft.lf_flab * wt_col * leaf_prof;
  litr.phenology_to_litr_cel(c, j) =
      litr.phenology_to_litr_cel(c, j) + veg.livestem_to_litter(p) * pft.lf_fcel * wt_col * leaf_prof;
  litr.phenology_to_litr_lig(c, j) =
      litr.phenology_to_litr_lig(c, j) + veg.livestem_to_litter(p) * pft.lf_flig * wt_col * leaf_prof;
}

/// One patch's harvest total and its share of the column's, one element.
// ELM: PhenologyMod :: CNCropHarvestPftToColumn (one element)
KOKKOS_INLINE_FUNCTION
void CropHarvestPftToColumnElement(int c, int p, double wtcol, const CropElementFlux &f, const CropColElement &col) {
  f.hrv_crop_to_prod1(p) = f.hrv_leaf_to_prod1(p) + f.hrv_livestem_to_prod1(p) + f.hrv_grain_to_prod1(p);
  col.hrv_crop_to_prod1(c) = col.hrv_crop_to_prod1(c) + f.hrv_crop_to_prod1(p) * wtcol;
}

/// The column seed deficits, p2c over the patches of positive weight.
// ELM: VegetationDataType :: veg_cs/ns/ps_summary (the cropseed*_deficit p2c)
KOKKOS_INLINE_FUNCTION
void CropSeedDeficitP2C(int c, int k0, int np, const Array1DReal &wtcol, const CropPatchData &cr,
                        const CropColumnData &cc) {
  double a = 0.0, b = 0.0, d = 0.0;
  for (int p = k0; p < k0 + np; ++p)
    if (wtcol(p) > 0) {
      a = a + cr.cs.base.cropseed_deficit(p) * wtcol(p);
      b = b + cr.ns.base.cropseed_deficit(p) * wtcol(p);
      d = d + cr.ps.base.cropseed_deficit(p) * wtcol(p);
    }
  cc.c.cropseed_deficit(c) = a;
  cc.n.cropseed_deficit(c) = b;
  cc.p.cropseed_deficit(c) = d;
}

}  // namespace KELM

#endif
