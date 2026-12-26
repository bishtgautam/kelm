#ifndef KELM_FIRE_IMPL_H
#define KELM_FIRE_IMPL_H

/// @file FireImpl.h
/// Burned area and fire fluxes (ELM FireMod, Li et al. 2012, 2013, 2014),
/// kELM BGC plan B4 group (g). No crop: the crop branches are ported (they
/// read the `crop` PFT column) but never taken. The deforestation-fire
/// branches (dtrotr, lfc, fbac) run with transient land cover only
/// (FireClock::transient).
///
/// On 1x1_brazil, tropical trees weigh more than 0.6 of the column, so the
/// burned area is baf_crop + baf_peatf = 0 (no crop, peatf_lf = 0) at every
/// step, and every fire flux is 0. The natural-fire branch (fuel, ignition,
/// spread) is ported but not exercised there.

#include "biogeochem/CarbonStateUpdate1Impl.h"
#include "biogeochem/DecompCascadeCNImpl.h"
#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: shr_const_mod SHR_CONST_PI
constexpr double FIRE_PI = 3.14159265358979323846;
// ELM: shr_const_mod SHR_CONST_TKFRZ [K]
constexpr double FIRE_TKFRZ = 273.15;
// ELM: FireMod secsphr [s]
constexpr double FIRE_SECSPHR = 3600.0;
// ELM: elm_varcon secspday [s]
constexpr double FIRE_SECSPDAY = 86400.0;
// ELM: FireMod borealat [degrees]
constexpr double FIRE_BOREALAT = 40.0;
// ELM: FireMod :: FireArea lfuel, ufuel [gC/m2], g0, cropfire_a1,
// boreal_peatfire_c, non_boreal_peatfire_c
constexpr double FIRE_LFUEL = 75.0;
constexpr double FIRE_UFUEL = 1050.0;
constexpr double FIRE_G0 = 0.05;
// ELM: FireMod :: FireArea cli_scale [1/day]
constexpr double FIRE_CLI_SCALE = 0.035;
constexpr double FIRE_CROPFIRE_A1 = 0.3;
constexpr double FIRE_BOREAL_PEATFIRE_C = 4.2e-5;
constexpr double FIRE_NON_BOREAL_PEATFIRE_C = 0.001;
// ELM: pftvarcon noveg
constexpr int FIRE_NOVEG = 0;

/// The run switches FireArea and FireFluxes read.
// kELM-only: elm_varctl switches of FireMod
struct FireParams {
  int use_nofire = 0;                    // ELM: elm_varctl use_nofire
  double spinup_mortality_factor = 1.0;  // ELM: elm_varctl spinup_mortality_factor
};

/// The PFT columns fire reads.
// kELM-only: ELM veg_vp / pftvarcon, by itype
struct FirePftParams {
  double woody = 0.0;        // ELM: veg_vp%woody
  double needleleaf = 0.0;   // ELM: veg_vp%needleleaf
  double evergreen = 0.0;    // ELM: veg_vp%evergreen
  double climatezone = 0.0;  // ELM: veg_vp%climatezone
  double graminoid = 0.0;    // ELM: veg_vp%graminoid
  double crop = 0.0;         // ELM: veg_vp%crop
  double iscft = 0.0;        // ELM: pftvarcon iscft (a perennial crop has crop = 0)
  double fsr_pft = 0.0;      // ELM: pftvarcon fsr_pft [m/s]
  double fd_pft = 0.0;       // ELM: pftvarcon fd_pft [hr]
  double cc_leaf = 0.0;      // ELM: veg_vp%cc_leaf
  double cc_lstem = 0.0;     // ELM: veg_vp%cc_lstem
  double cc_dstem = 0.0;     // ELM: veg_vp%cc_dstem
  double cc_other = 0.0;     // ELM: veg_vp%cc_other
  double fm_leaf = 0.0;      // ELM: veg_vp%fm_leaf
  double fm_lstem = 0.0;     // ELM: veg_vp%fm_lstem
  double fm_lroot = 0.0;     // ELM: veg_vp%fm_lroot
  double fm_root = 0.0;      // ELM: veg_vp%fm_root
  double fm_droot = 0.0;     // ELM: veg_vp%fm_droot
  double fm_other = 0.0;     // ELM: veg_vp%fm_other
  double lf_flab = 0.0;      // ELM: veg_vp%lf_flab
  double lf_fcel = 0.0;      // ELM: veg_vp%lf_fcel
  double lf_flig = 0.0;      // ELM: veg_vp%lf_flig
  double fr_flab = 0.0;      // ELM: veg_vp%fr_flab
  double fr_fcel = 0.0;      // ELM: veg_vp%fr_fcel
  double fr_flig = 0.0;      // ELM: veg_vp%fr_flig
};

/// ELM's crop test in FireMod: crop == 1 .or. iscft.
// kELM-only: an expression ELM repeats in FireArea and FireFluxes
KOKKOS_INLINE_FUNCTION
bool FireIsCrop(const FirePftParams &pp) { return pp.crop == 1 || pp.iscft == 1; }

/// ELM's non-crop test in FireMod: crop == 0 .and. .not. iscft.
// kELM-only: an expression ELM repeats in FireArea and FireFluxes
KOKKOS_INLINE_FUNCTION
bool FireIsNatural(const FirePftParams &pp) { return pp.crop == 0 && pp.iscft != 1; }

/// One column's forcing and biophysical inputs to FireArea.
// kELM-only: the gridcell, topounit and column values ELM's FireArea reads
struct FireColumnForcing {
  double forc_t;      // ELM: top_as%tbot [K]
  double forc_rh;     // ELM: top_as%rhbot [%]
  double forc_wind;   // ELM: top_as%windbot [m/s]
  double forc_rain;   // ELM: top_af%rain [mm/s]
  double forc_snow;   // ELM: top_af%snow [mm/s]
  double prec60;      // ELM: top_af%prec60d [mm/s]
  double forc_hdm;    // ELM: FireMod forc_hdm [counts/km2]
  double forc_lnfm;   // ELM: FireMod forc_lnfm [flashes/km2/hr]
  double lat;         // ELM: grc_pp%lat [radians]
  double latdeg;      // ELM: grc_pp%latdeg [degrees]
  double wttopounit;  // ELM: col_pp%wttopounit
  double fsat;        // ELM: soilhydrology_vars%fsat_col
  double wf;          // ELM: col_ws%wf
  double wf2;         // ELM: col_ws%wf2
  double tsoi17;      // ELM: col_es%t_soi17cm [K]
  double prec10 = 0.0; // ELM: top_af%prec10d [mm/s], read with transient land cover only
};

/// The clock fields FireArea and FireFluxes read.
// kELM-only: ELM timeinfoMod year_curr, mon_curr, day_curr, secs_curr, nstep_mod
struct FireClock {
  int kyr, kmo, kda, mcsec, nstep;
  bool transient = false;  // ELM: dynSubgridControlMod run_has_transient_landcover()
  double dt = 0.0;         // ELM: dtime_mod [s]
  double dayspyr = 0.0;    // ELM: dayspyr_mod
  /// 00Z on 1 January, when the weights do not change.
  // kELM-only: a test ELM repeats in FireArea and FireFluxes
  KOKKOS_INLINE_FUNCTION bool newYear() const { return kmo == 1 && kda == 1 && mcsec == 0; }
};

/// Burned area of column c, whose patches are k0 .. k0+np-1 in ELM's order.
// ELM: FireMod :: FireArea (one column)
KOKKOS_INLINE_FUNCTION
void FireAreaColumn(int c, int k0, int np, const BgcPatchData &pat, const BgcColumnData &col,
                    const Kokkos::View<FirePftParams *> &fire_pft, const Array1DI4 &itype,
                    const Array1DReal &wtcol, const Array1DReal &btran2,
                    const FireColumnForcing &fo, const FireClock &clk, const FireParams &fp, int spinup_state,
                    int nlevdecomp, const Array1DReal &dzsoi_decomp, const DecompCascadeCon &con,
                    const DecompRateParamsCN &dec) {
  const CNStateColumn &cn = col.cnstate;
  const CNStatePatch &cnp = pat.cnstate;
  // p2c of totvegc, leafc, deadstemc (subgridAveMod :: p2c_1d_filter)
  {
    double a = 0.0, b = 0.0, d = 0.0;
    for (int k = k0; k < k0 + np; ++k)
      if (wtcol(k) > 0) a = a + pat.cs.base.totveg(k) * wtcol(k);
    for (int k = k0; k < k0 + np; ++k)
      if (wtcol(k) > 0) b = b + pat.cs.base.leaf(k) * wtcol(k);
    for (int k = k0; k < k0 + np; ++k)
      if (wtcol(k) > 0) d = d + pat.cs.base.deadstem(k) * wtcol(k);
    col.cs.base.totveg(c) = a;
    col.cs.leafc(c) = b;
    col.cs.deadstemc(c) = d;
  }
  if (clk.nstep == 0) {
    cn.farea_burned(c) = 0.0;
    cn.baf_crop(c) = 0.0;
    cn.baf_peatf(c) = 0.0;
    cn.fbac(c) = 0.0;
    cn.fbac1(c) = 0.0;
    cn.cropf(c) = 0.0;
    return;
  }
  cn.cropf(c) = 0.0;
  cn.lfwt(c) = 0.0;
  for (int k = k0; k < k0 + np; ++k) {
    const FirePftParams &pp = fire_pft(itype(k));
    if (FireIsCrop(pp)) cn.cropf(c) = cn.cropf(c) + wtcol(k);
    if (itype(k) != FIRE_NOVEG && FireIsNatural(pp)) cn.lfwt(c) = cn.lfwt(c) + wtcol(k);
  }
  col.cs.fuelc_crop(c) = 0.0;
  for (int k = k0; k < k0 + np; ++k) {
    const FirePftParams &pp = fire_pft(itype(k));
    if (FireIsCrop(pp) && wtcol(k) > 0.0 && col.cs.leafc(c) > 0.0) {
      col.cs.fuelc_crop(c) =
          col.cs.fuelc_crop(c) +
          (pat.cs.base.leaf(k) + pat.cs.base.leaf_storage(k) + pat.cs.base.leaf_xfer(k)) * wtcol(k) / cn.cropf(c) +
          col.cs.base.totlit(c) * pat.cs.base.leaf(k) / col.cs.leafc(c) * wtcol(k) / cn.cropf(c);
    }
  }
  cn.fsr(c) = 0.0;
  cn.fd(c) = 0.0;
  col.cs.rootc(c) = 0.0;
  cn.lgdp(c) = 0.0;
  cn.lgdp1(c) = 0.0;
  cn.lpop(c) = 0.0;
  double btran_col = 0.0;
  cn.wtlf(c) = 0.0;
  cn.trotr1(c) = 0.0;
  cn.trotr2(c) = 0.0;
  if (clk.transient) cn.dtrotr(c) = 0.0;
  const double gdp = cn.gdp_lf(c);
  for (int k = k0; k < k0 + np; ++k) {
    const FirePftParams &pp = fire_pft(itype(k));
    const double wt = wtcol(k);
    if (FireIsNatural(pp) && cn.cropf(c) < 1.0) {
      // ELM aborts on a NaN btran2 here; a device kernel cannot.
      if (btran2(k) != SPVAL) {
        if (btran2(k) <= 1.0) {
          btran_col = btran_col + btran2(k) * wt;
          cn.wtlf(c) = cn.wtlf(c) + wt;
        }
      }
      if ((pp.needleleaf == 0 && pp.evergreen == 1 && pp.climatezone == 1 && pp.woody == 1.0) && wt > 0.0)
        cn.trotr1(c) = cn.trotr1(c) + wt * fo.wttopounit;
      if ((pp.needleleaf == 0 && pp.evergreen == 0 && pp.climatezone == 1 && pp.woody == 1.0) && wt > 0.0)
        cn.trotr2(c) = cn.trotr2(c) + wt * fo.wttopounit;
      if (clk.transient && pp.needleleaf == 0 && pp.climatezone == 1 && pp.woody == 1.0 && cnp.lfpftd(k) > 0.0)
        cn.dtrotr(c) = cn.dtrotr(c) + cnp.lfpftd(k) * fo.wttopounit;
      col.cs.rootc(c) =
          col.cs.rootc(c) + (pat.cs.base.froot(k) + pat.cs.base.froot_storage(k) + pat.cs.base.froot_xfer(k) +
                             pat.cs.base.deadcroot(k) + pat.cs.base.deadcroot_storage(k) +
                             pat.cs.base.deadcroot_xfer(k) + pat.cs.base.livecroot(k) +
                             pat.cs.base.livecroot_storage(k) + pat.cs.base.livecroot_xfer(k)) *
                                wt;
      cn.fsr(c) = cn.fsr(c) + pp.fsr_pft * wt / (1.0 - cn.cropf(c));
      if (cn.lfwt(c) != 0.0) {
        const double hdmlf = fo.forc_hdm;
        if (hdmlf > 0.1) {
          if (itype(k) != FIRE_NOVEG) {
            if (pp.woody == 2.0 || pp.graminoid == 1) {
              cn.lgdp(c) = cn.lgdp(c) + (0.1 + 0.9 * Kokkos::exp(-1.0 * FIRE_PI * Kokkos::pow(gdp / 8.0, 0.5))) *
                                            wt / (1.0 - cn.cropf(c));
              cn.lgdp1(c) = cn.lgdp1(c) + (0.2 + 0.8 * Kokkos::exp(-1.0 * FIRE_PI * (gdp / 7.0))) * wt / cn.lfwt(c);
              cn.lpop(c) = cn.lpop(c) +
                           (0.2 + 0.8 * Kokkos::exp(-1.0 * FIRE_PI * Kokkos::pow(hdmlf / 450.0, 0.5))) * wt / cn.lfwt(c);
            } else if (pp.woody == 1.0) {
              if (gdp > 20.0) {
                cn.lgdp(c) = cn.lgdp(c) + 0.39 * wt / (1.0 - cn.cropf(c));
              } else {
                cn.lgdp(c) = cn.lgdp(c) + wt / (1.0 - cn.cropf(c));
              }
              if (gdp > 20.0) {
                cn.lgdp1(c) = cn.lgdp1(c) + 0.62 * wt / cn.lfwt(c);
              } else {
                if (gdp > 8.0) {
                  cn.lgdp1(c) = cn.lgdp1(c) + 0.83 * wt / cn.lfwt(c);
                } else {
                  cn.lgdp1(c) = cn.lgdp1(c) + wt / cn.lfwt(c);
                }
              }
              cn.lpop(c) = cn.lpop(c) + (0.4 + 0.6 * Kokkos::exp(-1.0 * FIRE_PI * (hdmlf / 125.0))) * wt / cn.lfwt(c);
            }
          }
        } else {
          cn.lgdp(c) = cn.lgdp(c) + wt / (1.0 - cn.cropf(c));
          cn.lgdp1(c) = cn.lgdp1(c) + wt / cn.lfwt(c);
          cn.lpop(c) = cn.lpop(c) + wt / cn.lfwt(c);
        }
      }
      cn.fd(c) = cn.fd(c) + pp.fd_pft * wt * FIRE_SECSPHR / (1.0 - cn.cropf(c));
    }
  }
  // The year's converted fraction of tropical broadleaf trees: ELM's weights
  // change by the same amount every step but the year's first.
  if (clk.transient) {
    if (cn.dtrotr(c) > 0.0) {
      if (clk.newYear()) cn.lfc(c) = 0.0;
      if (clk.kmo == 1 && clk.kda == 1 && clk.mcsec == clk.dt)
        cn.lfc(c) = cn.dtrotr(c) * clk.dayspyr * FIRE_SECSPDAY / clk.dt;
    } else {
      cn.lfc(c) = 0.0;
    }
  }
  cn.baf_crop(c) = 0.0;
  for (int k = k0; k < k0 + np; ++k)
    if (clk.kmo == 1 && clk.kda == 1 && clk.mcsec == 0) cnp.burndate(k) = 10000;
  for (int k = k0; k < k0 + np; ++k) {
    const FirePftParams &pp = fire_pft(itype(k));
    const double hdmlf = fo.forc_hdm;
    if (fo.forc_t >= FIRE_TKFRZ && FireIsCrop(pp) && clk.kmo == cn.abm_lf(c) && fo.forc_rain + fo.forc_snow == 0.0 &&
        cnp.burndate(k) >= 999 && wtcol(k) > 0.0) {
      const double fhd = 0.04 + 0.96 * Kokkos::exp(-1.0 * FIRE_PI * Kokkos::pow(hdmlf / 350.0, 0.5));
      const double fgdp = 0.01 + 0.99 * Kokkos::exp(-1.0 * FIRE_PI * (gdp / 10.0));
      const double fb =
          Kokkos::max(0.0, Kokkos::min(1.0, (col.cs.fuelc_crop(c) - FIRE_LFUEL) / (FIRE_UFUEL - FIRE_LFUEL)));
      cn.baf_crop(c) = cn.baf_crop(c) + FIRE_CROPFIRE_A1 / FIRE_SECSPHR * fb * fhd * fgdp * wtcol(k);
      if (fb * fhd * fgdp * wtcol(k) > 0.0) cnp.burndate(k) = clk.kda;
    }
  }
  if (fo.latdeg < FIRE_BOREALAT) {
    const double x = Kokkos::max(0.0, Kokkos::min(1.0, (4.0 - fo.prec60 * FIRE_SECSPDAY) / 4.0));
    cn.baf_peatf(c) = FIRE_NON_BOREAL_PEATFIRE_C / FIRE_SECSPHR * (x * x) * cn.peatf_lf(c) * (1.0 - fo.fsat);
  } else {
    cn.baf_peatf(c) = FIRE_BOREAL_PEATFIRE_C / FIRE_SECSPHR *
                      Kokkos::exp(-FIRE_PI * (Kokkos::max(fo.wf2, 0.0) / 0.3)) *
                      Kokkos::max(0.0, Kokkos::min(1.0, (fo.tsoi17 - FIRE_TKFRZ) / 10.0)) * cn.peatf_lf(c) *
                      (1.0 - fo.fsat);
  }
  int i_cwd = -1;
  for (int l = 0; l < DECOMP_CN_NPOOLS; ++l)
    if (con.is_cwd[l + 1]) i_cwd = l;
  const double hdmlf = fo.forc_hdm;
  if (cn.cropf(c) < 1.0) {
    if (cn.trotr1(c) + cn.trotr2(c) > 0.6) {
      cn.farea_burned(c) = Kokkos::min(1.0, cn.baf_crop(c) + cn.baf_peatf(c));
    } else {
      col.cs.fuelc(c) = col.cs.base.totlit(c) + col.cs.base.totveg(c) - col.cs.rootc(c) -
                        col.cs.fuelc_crop(c) * cn.cropf(c);
      if (spinup_state == 1)
        col.cs.fuelc(c) = col.cs.fuelc(c) + ((fp.spinup_mortality_factor - 1.0) * col.cs.deadstemc(c));
      for (int j = 0; j < nlevdecomp; ++j) {
        const double pool = col.cs.base.decomp_pools_vr(c, j, i_cwd);
        if (spinup_state == 1 && clk.kyr < 40) {
          col.cs.fuelc(c) = col.cs.fuelc(c) + pool * dzsoi_decomp(j) * dec.spinup_factor[i_cwd];
        } else if (spinup_state == 1 && clk.kyr >= 40) {
          col.cs.fuelc(c) = col.cs.fuelc(c) + pool * dzsoi_decomp(j) * dec.spinup_factor[i_cwd] / cn.scalaravg(c, j);
        } else {
          col.cs.fuelc(c) = col.cs.fuelc(c) + pool * dzsoi_decomp(j);
        }
      }
      col.cs.fuelc(c) = col.cs.fuelc(c) / (1.0 - cn.cropf(c));
      const double fb = Kokkos::max(0.0, Kokkos::min(1.0, (col.cs.fuelc(c) - FIRE_LFUEL) / (FIRE_UFUEL - FIRE_LFUEL)));
      const double m = Kokkos::max(0.0, fo.wf);
      const double rhf = Kokkos::max(0.0, Kokkos::min(1.0, (fo.forc_rh - 30.0) / (80.0 - 30.0)));
      const double fire_m = Kokkos::exp(-FIRE_PI * ((m / 0.69) * (m / 0.69))) * (1.0 - rhf) *
                            Kokkos::min(1.0, Kokkos::exp(FIRE_PI * (fo.forc_t - FIRE_TKFRZ) / 10.0));
      const double lh = 0.0035 * 6.8 * Kokkos::pow(hdmlf, 0.43) / 30.0 / 24.0;
      const double fs = 1.0 - (0.01 + 0.98 * Kokkos::exp(-0.025 * hdmlf));
      const double ig = (lh + fo.forc_lnfm / (5.16 + 2.16 * Kokkos::cos(3.0 * fo.lat)) * 0.25) * (1.0 - fs) *
                        (1.0 - cn.cropf(c));
      cn.nfire(c) = ig / FIRE_SECSPHR * fb * fire_m * cn.lgdp(c);
      const double Lb_lf = 1.0 + 10.0 * (1.0 - Kokkos::exp(-0.06 * fo.forc_wind));
      double spread_m;
      if (cn.wtlf(c) > 0.0) {
        spread_m = (1.0 - Kokkos::max(0.0, Kokkos::min(1.0, (btran_col / cn.wtlf(c) - 0.3) / (0.7 - 0.3)))) * (1.0 - rhf);
      } else {
        spread_m = 0.0;
      }
      const double s = FIRE_G0 * spread_m * cn.fsr(c) * cn.fd(c) / 1000.0;
      cn.farea_burned(c) = Kokkos::min(
          1.0, (s * s) * cn.lgdp1(c) * cn.lpop(c) * cn.nfire(c) * FIRE_PI * Lb_lf + cn.baf_crop(c) + cn.baf_peatf(c));
    }
    if (clk.transient) {
      const double t1 = cn.trotr1(c), t2 = cn.trotr2(c);
      if (t1 + t2 > 0.6) {
        if (clk.newYear() || cn.dtrotr(c) <= 0.0) {
          cn.fbac1(c) = 0.0;
          cn.farea_burned(c) = cn.baf_crop(c) + cn.baf_peatf(c);
        } else {
          auto unit = [](double x) { return Kokkos::max(0.0, Kokkos::min(1.0, x)); };
          const double cri = (4.0 * t1 + 1.8 * t2) / (t1 + t2);
          const double cli =
              Kokkos::pow(unit((cri - fo.prec60 * FIRE_SECSPDAY) / cri), 0.5) *
              Kokkos::pow(unit((cri - fo.prec10 * FIRE_SECSPDAY) / cri), 0.5) *
              Kokkos::max(0.0005,
                          Kokkos::min(1.0, 19.0 * cn.dtrotr(c) * clk.dayspyr * FIRE_SECSPDAY / clk.dt - 0.001)) *
              unit((0.25 - (fo.forc_rain + fo.forc_snow) * FIRE_SECSPHR) / 0.25);
          cn.farea_burned(c) = cli * (FIRE_CLI_SCALE / FIRE_SECSPDAY) + cn.baf_crop(c) + cn.baf_peatf(c);
          cn.fbac1(c) = Kokkos::max(0.0, cli * (FIRE_CLI_SCALE / FIRE_SECSPDAY) - 2.0 * cn.lfc(c) / clk.dt);
        }
        cn.fbac(c) = cn.fbac1(c) + cn.baf_crop(c) + cn.baf_peatf(c);
      } else {
        cn.fbac(c) = cn.farea_burned(c);
      }
    }
  } else {
    cn.farea_burned(c) = Kokkos::min(1.0, cn.baf_crop(c) + cn.baf_peatf(c));
  }
  if (fp.use_nofire) {
    cn.farea_burned(c) = 0.0;
    cn.baf_crop(c) = 0.0;
    cn.baf_peatf(c) = 0.0;
    cn.fbac(c) = 0.0;
    cn.fbac1(c) = 0.0;
  }
}

/// The fraction of patch k's pools that burns this step.
// kELM-only: the first statements of ELM's FireFluxes patch loop
KOKKOS_INLINE_FUNCTION
double FireFluxesFraction(int c, const FirePftParams &pp, const CNStateColumn &cn, bool transient) {
  if (FireIsNatural(pp) && cn.cropf(c) < 1.0) {
    const double burned = transient ? cn.fbac(c) : cn.farea_burned(c);
    return (burned - cn.baf_crop(c)) / (1.0 - cn.cropf(c));
  }
  if (cn.cropf(c) > 0.0) return cn.baf_crop(c) / cn.cropf(c);
  return 0.0;
}

/// One element's fire fluxes. ELM applies the spinup mortality factor
/// m_veg to dead stem and dead coarse root of C and N, but leaves it off
/// P's dead stem to the atmosphere and P's dead coarse root to litter: the
/// caller passes 1 there (x*1 == x, so the rounding is ELM's).
// kELM-only: the per-element statements of ELM's FireFluxes patch loop
KOKKOS_INLINE_FUNCTION
void FireFluxesElement(int p, double f, const FirePftParams &pp, double mveg_dstem_fire, double mveg_dcroot_fire,
                       double mveg_dstem_lit, double mveg_dcroot_lit, const VegElementState &s,
                       const VegElementFlux &v) {
  const double cco = pp.cc_other;
  v.m_leaf_to_fire(p) = s.leaf(p) * f * pp.cc_leaf;
  v.m_leaf_storage_to_fire(p) = s.leaf_storage(p) * f * cco;
  v.m_leaf_xfer_to_fire(p) = s.leaf_xfer(p) * f * cco;
  v.m_livestem_to_fire(p) = s.livestem(p) * f * pp.cc_lstem;
  v.m_livestem_storage_to_fire(p) = s.livestem_storage(p) * f * cco;
  v.m_livestem_xfer_to_fire(p) = s.livestem_xfer(p) * f * cco;
  v.m_deadstem_to_fire(p) = s.deadstem(p) * mveg_dstem_fire * f * pp.cc_dstem;
  v.m_deadstem_storage_to_fire(p) = s.deadstem_storage(p) * f * cco;
  v.m_deadstem_xfer_to_fire(p) = s.deadstem_xfer(p) * f * cco;
  v.m_froot_to_fire(p) = s.froot(p) * f * 0.0;
  v.m_froot_storage_to_fire(p) = s.froot_storage(p) * f * cco;
  v.m_froot_xfer_to_fire(p) = s.froot_xfer(p) * f * cco;
  v.m_livecroot_to_fire(p) = s.livecroot(p) * f * 0.0;
  v.m_livecroot_storage_to_fire(p) = s.livecroot_storage(p) * f * cco;
  v.m_livecroot_xfer_to_fire(p) = s.livecroot_xfer(p) * f * cco;
  v.m_deadcroot_to_fire(p) = s.deadcroot(p) * mveg_dcroot_fire * f * 0.0;
  v.m_deadcroot_storage_to_fire(p) = s.deadcroot_storage(p) * f * cco;
  v.m_deadcroot_xfer_to_fire(p) = s.deadcroot_xfer(p) * f * cco;
  v.m_pool_to_fire(p) = s.pool(p) * f * cco;

  v.m_leaf_to_litter_fire(p) = s.leaf(p) * f * (1.0 - pp.cc_leaf) * pp.fm_leaf;
  v.m_leaf_storage_to_litter_fire(p) = s.leaf_storage(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_leaf_xfer_to_litter_fire(p) = s.leaf_xfer(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_livestem_to_litter_fire(p) = s.livestem(p) * f * (1.0 - pp.cc_lstem) * pp.fm_droot;
  v.m_livestem_storage_to_litter_fire(p) = s.livestem_storage(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_livestem_xfer_to_litter_fire(p) = s.livestem_xfer(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_livestem_to_deadstem_fire(p) = s.livestem(p) * f * (1.0 - pp.cc_lstem) * (pp.fm_lstem - pp.fm_droot);
  v.m_deadstem_to_litter_fire(p) = s.deadstem(p) * mveg_dstem_lit * f * (1.0 - pp.cc_dstem) * pp.fm_droot;
  v.m_deadstem_storage_to_litter_fire(p) = s.deadstem_storage(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_deadstem_xfer_to_litter_fire(p) = s.deadstem_xfer(p) * f * (1.0 - cco) * pp.fm_other;
  v.m_froot_to_litter_fire(p) = s.froot(p) * f * pp.fm_root;
  v.m_froot_storage_to_litter_fire(p) = s.froot_storage(p) * f * pp.fm_other;
  v.m_froot_xfer_to_litter_fire(p) = s.froot_xfer(p) * f * pp.fm_other;
  v.m_livecroot_to_litter_fire(p) = s.livecroot(p) * f * pp.fm_droot;
  v.m_livecroot_storage_to_litter_fire(p) = s.livecroot_storage(p) * f * pp.fm_other;
  v.m_livecroot_xfer_to_litter_fire(p) = s.livecroot_xfer(p) * f * pp.fm_other;
  v.m_livecroot_to_deadcroot_fire(p) = s.livecroot(p) * f * (pp.fm_lroot - pp.fm_droot);
  v.m_deadcroot_to_litter_fire(p) = s.deadcroot(p) * mveg_dcroot_lit * f * pp.fm_droot;
  v.m_deadcroot_storage_to_litter_fire(p) = s.deadcroot_storage(p) * f * pp.fm_other;
  v.m_deadcroot_xfer_to_litter_fire(p) = s.deadcroot_xfer(p) * f * pp.fm_other;
  v.m_pool_to_litter_fire(p) = s.pool(p) * f * (1.0 - cco) * pp.fm_other;
}

// ELM: FireMod :: FireFluxes (the patch loop)
KOKKOS_INLINE_FUNCTION
void FireFluxesPatch(int p, int c, const FirePftParams &pp, const BgcPatchData &pat, const CNStateColumn &cn,
                     int spinup_state, double spinup_mortality_factor, bool transient = false) {
  const double m_veg = spinup_state == 1 ? spinup_mortality_factor : 1.0;
  const double f = FireFluxesFraction(c, pp, cn, transient);
  const double cco = pp.cc_other;
  FireFluxesElement(p, f, pp, m_veg, m_veg, m_veg, m_veg, pat.cs.base, pat.cf.base);
  pat.cf.m_gresp_storage_to_fire(p) = pat.cs.gresp_storage(p) * f * cco;
  pat.cf.m_gresp_xfer_to_fire(p) = pat.cs.gresp_xfer(p) * f * cco;
  pat.cf.m_gresp_storage_to_litter_fire(p) = pat.cs.gresp_storage(p) * f * (1.0 - cco) * pp.fm_other;
  pat.cf.m_gresp_xfer_to_litter_fire(p) = pat.cs.gresp_xfer(p) * f * (1.0 - cco) * pp.fm_other;
  FireFluxesElement(p, f, pp, m_veg, m_veg, m_veg, m_veg, pat.ns.base, pat.nf.base);
  pat.nf.nutrient.m_retrans_to_fire(p) = pat.ns.nutrient.retrans(p) * f * cco;
  pat.nf.nutrient.m_retrans_to_litter_fire(p) = pat.ns.nutrient.retrans(p) * f * (1.0 - cco) * pp.fm_other;
  FireFluxesElement(p, f, pp, 1.0, m_veg, m_veg, 1.0, pat.ps.base, pat.pf.base);
  pat.pf.nutrient.m_retrans_to_fire(p) = pat.ps.nutrient.retrans(p) * f * cco;
  pat.pf.nutrient.m_retrans_to_litter_fire(p) = pat.ps.nutrient.retrans(p) * f * (1.0 - cco) * pp.fm_other;
}

/// Patch p's fire litter on one element of column c, level j. `met_leaf` is
/// the element's leaf-profile sum, whose terms and order differ by element.
// kELM-only: the per-element statements of ELM's FireFluxes litter loop
KOKKOS_INLINE_FUNCTION
void FireLitterElement(int c, int j, int p, const FirePftParams &pp, double wt, double lp, double fp, double sp,
                       double crp, double met_leaf, const VegElementFlux &v, const ColElementFlux &g) {
  g.fire_mortality_to_cwd(c, j) = g.fire_mortality_to_cwd(c, j) + v.m_deadstem_to_litter_fire(p) * wt * sp;
  g.fire_mortality_to_cwd(c, j) = g.fire_mortality_to_cwd(c, j) + v.m_deadcroot_to_litter_fire(p) * wt * crp;
  g.fire_mortality_to_cwd(c, j) = g.fire_mortality_to_cwd(c, j) + v.m_livestem_to_litter_fire(p) * wt * sp;
  g.fire_mortality_to_cwd(c, j) = g.fire_mortality_to_cwd(c, j) + v.m_livecroot_to_litter_fire(p) * wt * crp;
  g.m_to_litr_met_fire(c, j) =
      g.m_to_litr_met_fire(c, j) +
      (met_leaf * lp +
       (v.m_froot_to_litter_fire(p) * pp.fr_flab + v.m_froot_storage_to_litter_fire(p) +
        v.m_froot_xfer_to_litter_fire(p)) * fp +
       (v.m_livestem_storage_to_litter_fire(p) + v.m_livestem_xfer_to_litter_fire(p) +
        v.m_deadstem_storage_to_litter_fire(p) + v.m_deadstem_xfer_to_litter_fire(p)) * sp +
       (v.m_livecroot_storage_to_litter_fire(p) + v.m_livecroot_xfer_to_litter_fire(p) +
        v.m_deadcroot_storage_to_litter_fire(p) + v.m_deadcroot_xfer_to_litter_fire(p)) * crp) *
          wt;
  g.m_to_litr_cel_fire(c, j) =
      g.m_to_litr_cel_fire(c, j) +
      (v.m_leaf_to_litter_fire(p) * pp.lf_fcel * lp + v.m_froot_to_litter_fire(p) * pp.fr_fcel * fp) * wt;
  g.m_to_litr_lig_fire(c, j) =
      g.m_to_litr_lig_fire(c, j) +
      (v.m_leaf_to_litter_fire(p) * pp.lf_flig * lp + v.m_froot_to_litter_fire(p) * pp.fr_flig * fp) * wt;
}

// ELM: FireMod :: FireFluxes (the body of the litter loop, patch p on level j)
KOKKOS_INLINE_FUNCTION
void FireLitterToColumnPatch(int c, int j, int p, const FirePftParams &pp, double wt, const BgcPatchData &pat,
                             const BgcColumnData &col) {
  const CNStatePatch &cn = pat.cnstate;
  const double lp = cn.leaf_prof(p, j), fp = cn.froot_prof(p, j), crp = cn.croot_prof(p, j),
               sp = cn.stem_prof(p, j);
  const VegElementFlux &vc = pat.cf.base;
  const double cmet = vc.m_leaf_to_litter_fire(p) * pp.lf_flab + vc.m_leaf_storage_to_litter_fire(p) +
                      vc.m_leaf_xfer_to_litter_fire(p) + vc.m_pool_to_litter_fire(p) +
                      pat.cf.m_gresp_storage_to_litter_fire(p) + pat.cf.m_gresp_xfer_to_litter_fire(p);
  FireLitterElement(c, j, p, pp, wt, lp, fp, sp, crp, cmet, vc, col.cf.base);
  auto nmet = [&](const VegElementFlux &v, const VegNutrientFlux &vn) {
    return v.m_leaf_to_litter_fire(p) * pp.lf_flab + v.m_leaf_storage_to_litter_fire(p) +
           v.m_pool_to_litter_fire(p) + v.m_leaf_xfer_to_litter_fire(p) + vn.m_retrans_to_litter_fire(p);
  };
  FireLitterElement(c, j, p, pp, wt, lp, fp, sp, crp, nmet(pat.nf.base, pat.nf.nutrient), pat.nf.base,
                    col.nf.base);
  FireLitterElement(c, j, p, pp, wt, lp, fp, sp, crp, nmet(pat.pf.base, pat.pf.nutrient), pat.pf.base,
                    col.pf.base);
}

/// Burned litter and CWD of one element. Litter is pools 1-3 (0-based
/// 0..2) and CWD is_cwd under CTC. C and N scale CWD by the AD spinup
/// factor (and 1/scalaravg from year 40); ELM does not for P.
// kELM-only: the per-element pool loops of ELM's FireFluxes column loop
KOKKOS_INLINE_FUNCTION
void FireDecompElement(int c, int nlevdecomp, double f, double baf_crop_sc, bool spinup_scaled, int spinup_state,
                       int kyr, const DecompCascadeCon &con, const DecompRateParamsCN &dec,
                       const CNStateColumn &cn, const ColElementState &s, const ColElementFlux &g) {
  for (int j = 0; j < nlevdecomp; ++j)
    for (int l = 0; l < DECOMP_CN_NPOOLS; ++l) {
      double &m = g.m_decomp_pools_to_fire_vr(c, j, l);
      m = 0.0;
      if (l <= I_LIG_LIT) m = s.decomp_pools_vr(c, j, l) * f * 0.5;
      if (con.is_cwd[l + 1]) {
        m = s.decomp_pools_vr(c, j, l) * (f - baf_crop_sc) * 0.25;
        if (spinup_scaled && spinup_state == 1) {
          m = m * dec.spinup_factor[l];
          if (kyr >= 40) m = m / cn.scalaravg(c, j);
        }
      }
    }
}

// ELM: FireMod :: FireFluxes (the column loop)
KOKKOS_INLINE_FUNCTION
void FireFluxesColumn(int c, int nlevdecomp, double latdeg, int spinup_state, int kyr, const DecompCascadeCon &con,
                      const DecompRateParamsCN &dec, const BgcColumnData &col) {
  const CNStateColumn &cn = col.cnstate;
  const double baf_crop_sc = cn.baf_crop(c);
  const double f = cn.farea_burned(c);
  FireDecompElement(c, nlevdecomp, f, baf_crop_sc, true, spinup_state, kyr, con, dec, cn, col.cs.base, col.cf.base);
  FireDecompElement(c, nlevdecomp, f, baf_crop_sc, true, spinup_state, kyr, con, dec, cn, col.ns.base, col.nf.base);
  FireDecompElement(c, nlevdecomp, f, baf_crop_sc, false, spinup_state, kyr, con, dec, cn, col.ps.base,
                    col.pf.base);
  if (latdeg < FIRE_BOREALAT) {
    col.cf.somc_fire(c) = col.cs.base.totsom(c) * cn.baf_peatf(c) * 6.0 / 33.9;
  } else {
    col.cf.somc_fire(c) = cn.baf_peatf(c) * 2.2e3;
  }
}

/// The converted trees burned this step (lfc2), taken off the year's lfc.
// ELM: FireMod :: FireFluxes (the transient_landcover column loop)
KOKKOS_INLINE_FUNCTION
void FireDeforestationColumn(int c, const FireClock &clk, const CNStateColumn &cn, const Array1DReal &lfc2) {
  lfc2(c) = 0.0;
  if (clk.newYear()) return;
  if (cn.trotr1(c) + cn.trotr2(c) > 0.6 && cn.dtrotr(c) > 0.0 && cn.lfc(c) > 0.0 && cn.fbac1(c) == 0.0) {
    const double burned = cn.farea_burned(c) - cn.baf_crop(c) - cn.baf_peatf(c);
    lfc2(c) = Kokkos::max(0.0, Kokkos::min(cn.lfc(c), burned / 2.0 * clk.dt)) /
              (cn.dtrotr(c) * clk.dayspyr * FIRE_SECSPDAY / clk.dt) / clk.dt;
    cn.lfc(c) = cn.lfc(c) - Kokkos::max(0.0, Kokkos::min(cn.lfc(c), burned * clk.dt / 2.0));
  }
}

}  // namespace KELM

#endif
