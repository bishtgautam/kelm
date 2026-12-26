/// @file kELMBgc.cpp
/// The BGC stages of one step (kELMBgc.h) and the host's view of their
/// endrun conditions.

#include "main/kELMBgc.h"
#include "main/ELMImpl.h"
#include "main/AccumulImpl.h"
#include "biogeochem/BgcInputsGather.h"
#include "biogeochem/BgcParamsByName.h"
#include "biogeochem/EcosystemDyn.h"
#include "biogeophys/ActiveLayerImpl.h"
#include "biogeophys/DaylengthImpl.h"
#include "biogeophys/HydrologyNoDrainageCNImpl.h"
#include "dyn_subgrid/dynColumnStateUpdaterImpl.h"
#include "dyn_subgrid/dynConsBiogeochemImpl.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

// Complete the opaque handle type (same bridge as kELM.cpp / kELMDriver.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

BgcClock BgcClockOf(const kELMStepInputs &in) {
  BgcClock clk;
  clk.dt = in.dtime;
  clk.dayspyr = in.dayspyr;
  clk.year = in.cal_year;
  clk.month = in.cal_month;
  clk.day = in.cal_day;
  clk.secs = in.cal_tod;
  clk.nstep = in.nstep;
  // ELM: jday_mod = get_curr_calday(), truncated: the no-leap day of year
  // of the step's end, 1 on 1 January.
  static const int cumdays[12] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334};
  clk.jday = (in.cal_month >= 1 && in.cal_month <= 12) ? cumdays[in.cal_month - 1] + in.cal_day : 0;
  clk.doalb = in.doalb != 0;
  return clk;
}

BgcSurfaceRef NaturalBgcSurface(_p_kELM &e) {
  BgcSurfaceRef s;
  s.col = e.naturalCol;
  s.patch = e.naturalPatch;
  s.nc = e.numNaturalColumns;
  s.np = e.numNaturalPatches;
  s.bgcPatch = &e.bgcPatch;
  s.bgcColumn = &e.bgcColumn;
  s.bgcIn = &e.bgcIn;
  s.bgcLoc = &e.bgcLoc;
  s.work = &e.bgcWork;
  // The crop surface is swapped into the natural members (SwapSoilSurface);
  // its crop-only containers are never swapped.
  if (e.soilSurface == 1 && e.cropAllocated) {
    s.crop.on = true;
    s.crop.patch = e.crop;
    s.crop.column = e.cropColumn;
  }
  return s;
}

void BgcStepErrorsReset(_p_kELM &e) {
  for (int &n : e.bgcStepErrors) n = 0;
}

namespace {

/// Each surface column's cell latitude, and zsoi from the node depths of
/// the first natural column (ELM's zsoi; every natural column has it).
void RefreshBgcWork(_p_kELM &e, const BgcSurfaceRef &s) {
  const auto gcell = s.col.col_gridcell;
  const auto lat = e.cell.lat_rad;
  const auto latc = s.work->latc;
  Kokkos::parallel_for("BgcWork:latc", s.nc, KOKKOS_LAMBDA(const int c) {
    latc(c) = lat(gcell(c));
  });
  const auto zc = s.col.thermal.zc_soi;
  const auto zsoi = s.work->zsoi;
  Kokkos::parallel_for("BgcWork:zsoi", NLEVGRND, KOKKOS_LAMBDA(const int j) { zsoi(j) = zc(0, j); });
  Kokkos::fence();
}

/// Active layer thickness of every column. Not idempotent on the step that
/// rolls the year's maximum: once per step.
// ELM: ActiveLayerMod :: alt_calc
void AltCalc(_p_kELM &e, const BgcSurfaceRef &s, const BgcClock &clk) {
  const BgcBiophysColumn &bp = s.bgcColumn->biophys;
  // On the soil temperature the previous step left. ELM rolls the
  // year's maximum at the first step of 1 January (north) or 1 July (south):
  // the step whose end is one step past midnight.
  AltCalcData a;
  a.spinup_state = e.bgcPar.spinup_state;
  const bool first = clk.dt > 0.0 && clk.secs / static_cast<int>(clk.dt) == 1;
  a.reset_north = first && clk.month == 1 && clk.day == 1;
  a.reset_south = first && clk.month == 7 && clk.day == 1;
  a.t_soisno = s.col.thermal.t_soisno_soi;
  a.zsoi = s.work->zsoi;
  a.lat = s.work->latc;
  a.alt = bp.alt;
  a.altmax = bp.altmax;
  a.altmax_lastyear = bp.altmax_lastyear;
  a.altmax_ever = bp.altmax_ever;
  a.alt_indx = bp.alt_indx;
  a.altmax_indx = bp.altmax_indx;
  a.altmax_lastyear_indx = bp.altmax_lastyear_indx;
  a.altmax_ever_indx = bp.altmax_ever_indx;
  // ELM's filter holds the columns active before the step's change of areas.
  const bool dynCrop = s.crop.on && e.dynCropWork.weightsSet;
  const Array1DReal wt = e.dynCrop.wt_crop;
  Kokkos::parallel_for("AltCalc", s.nc, KOKKOS_LAMBDA(const int c) {
    if (dynCrop && !(wt(c) > 0.0)) return;
    AltCalcColumn(c, a);
  });
  Kokkos::fence();
}

/// The C, N and P the step's weight change moves, onto patches and columns.
/// Needs the old weights in dynPftBgcPatch.prior_wtcol (and dynCropWork) and
/// the profiles of BgcDynSubgridInit; bgcIn holds the new weights.
// ELM: dynSubgridDriverMod :: dynSubgrid_driver (dyn_cnbal_patch, CarbonStateUpdateDynPatch, NitrogenStateUpdateDynPatch, PhosphorusStateUpdateDynPatch)
void BgcDynCnbalPatch(_p_kELM &e, const BgcSurfaceRef &s, double dt) {
  const bool crop = s.crop.on, areas = e.dynCropWork.weightsSet;
  const DynPftBgcColumnData dc = crop ? e.dynCropWork.bgcColumn : e.dynPftBgcColumn;
  // The columns' weights on the gridcell, and the patches' old ones on the
  // column: a crop patch always fills its column.
  const Array1DReal cwt_new = crop ? e.dynCrop.wt_crop : e.dynPftBgcColumn.wtgcell;
  const Array1DReal cwt_old = !areas ? cwt_new : crop ? e.dynCropWork.wt_crop_old : e.dynCropWork.wt_nat_old;
  DynCropPatchRef cr;
  if (crop) {
    cr.on = true;
    cr.c = s.crop.patch.cs.base;
    cr.n = s.crop.patch.ns.base;
    cr.p = s.crop.patch.ps.base;
    cr.prod1_gain_c = e.dynCropWork.prod1_gain_c;
    cr.prod1_gain_n = e.dynCropWork.prod1_gain_n;
    cr.prod1_gain_p = e.dynCropWork.prod1_gain_p;
  }
  const BgcPatchData P = *s.bgcPatch;
  const BgcColumnData C = *s.bgcColumn;
  const auto itype = s.bgcIn->itype, pfirst = s.bgcIn->col_pfirst, npatch = s.bgcIn->col_npatches;
  const Array1DReal wtcol = s.bgcIn->wtcol;
  const Array1DReal prior_wtcol = crop ? wtcol : e.dynPftBgcPatch.prior_wtcol;
  const auto pft = e.bgcPar.pft;
  const auto phen_pft = e.bgcPar.phen_pft;
  const int nlevdecomp = s.bgcColumn->dims.nlevdecomp;
  // ELM: CanopyStateVarsInit and the psnsun, psnsha lines of dyn_cnbal_patch
  const auto laisun = s.patch.laisun, laisha = s.patch.laisha;
  const auto psnsun = s.patch.photoCN.psnsun, psnsha = s.patch.photoCN.psnsha;
  Kokkos::parallel_for("DynCnbalPatchInit", s.np, KOKKOS_LAMBDA(const int p) {
    if (wtcol(p) > 0.0 && prior_wtcol(p) == 0.0) {
      laisun(p) = 0.0;
      laisha(p) = 0.0;
      psnsun(p) = 0.0;
      psnsha(p) = 0.0;
    }
  });
  Kokkos::parallel_for("DynCnbalPatch", s.nc, KOKKOS_LAMBDA(const int c) {
    ZeroDwtColumn(c, nlevdecomp, dc.c, C.cf.base);
    ZeroDwtColumn(c, nlevdecomp, dc.n, C.nf.base);
    ZeroDwtColumn(c, nlevdecomp, dc.p, C.pf.base);
    if (cr.on) {
      cr.prod1_gain_c(c) = 0.0;
      cr.prod1_gain_n(c) = 0.0;
      cr.prod1_gain_p(c) = 0.0;
    }
    for (int p = pfirst(c); p < pfirst(c) + npatch(c); ++p)
      DynCnbalPatch(c, p, itype(p), prior_wtcol(p), wtcol(p), cwt_old(c), cwt_new(c), nlevdecomp, dt, pft(itype(p)),
                    phen_pft(itype(p)), P, C, dc, cr);
    StateUpdateDynPatchColumn(c, nlevdecomp, dt, dc.c, C.cs.base);
    StateUpdateDynPatchColumn(c, nlevdecomp, dt, dc.n, C.ns.base);
    StateUpdateDynPatchColumn(c, nlevdecomp, dt, dc.p, C.ps.base);
    if (cr.on) {
      C.cs.base.prod1(c) = C.cs.base.prod1(c) + cr.prod1_gain_c(c) * dt;
      C.ns.base.prod1(c) = C.ns.base.prod1(c) + cr.prod1_gain_n(c) * dt;
      C.ps.base.prod1(c) = C.ps.base.prod1(c) + cr.prod1_gain_p(c) * dt;
    }
  });
  Kokkos::fence();
}

} // namespace

void BgcDynCnbalPatchStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
  BgcDynCnbalPatch(e, s, in.dtime);
}

// ELM: dynConsBiogeochemMod :: dyn_cnbal_column; dynSubgridAdjustmentsMod :: dyn_col_cs_Adjustments, dyn_col_ns_Adjustments, dyn_col_ps_Adjustments
void BgcDynCnbalColumn(_p_kELM &e, double dt) {
  const DynCropWork &w = e.dynCropWork;
  const Array1DI4 ptr = w.crop_ptr, idx = w.crop_idx;
  // What the crop columns add to the gridcell's seed and conversion fluxes.
  struct Grc {
    Array1DReal seed, conv, nat_conv, crop_conv, to_leaf, to_deadstem;
  };
  const DynPftBgcColumnData &nd = e.dynPftBgcColumn, &cd = w.bgcColumn;
  const BgcColumnData &N = e.bgcColumn, &C = e.cropBgcColumn;
  const Kokkos::Array<Grc, 3> grc = {
      Grc{nd.c.seed, w.conv_c, N.cf.base.dwt_conv_flux, C.cf.base.dwt_conv_flux, cd.c.dwt_seed_to_leaf, cd.c.dwt_seed_to_deadstem},
      Grc{nd.n.seed, w.conv_n, N.nf.base.dwt_conv_flux, C.nf.base.dwt_conv_flux, cd.n.dwt_seed_to_leaf, cd.n.dwt_seed_to_deadstem},
      Grc{nd.p.seed, w.conv_p, N.pf.base.dwt_conv_flux, C.pf.base.dwt_conv_flux, cd.p.dwt_seed_to_leaf, cd.p.dwt_seed_to_deadstem}};
  const int nc = e.numNaturalColumns;
  Kokkos::parallel_for("DynCropGridcellFluxes", nc, KOKKOS_LAMBDA(const int c) {
    for (int k = 0; k < 3; ++k) {
      const Grc &g = grc[k];
      double conv = g.nat_conv(c), leaf = 0.0, deadstem = 0.0;
      for (int i = ptr(c); i < ptr(c + 1); ++i) {
        conv = conv + g.crop_conv(idx(i));
        leaf = leaf + g.to_leaf(idx(i));
        deadstem = deadstem + g.to_deadstem(idx(i));
      }
      g.conv(c) = conv;
      g.seed(c) = g.seed(c) - leaf * dt - deadstem * dt;
    }
  });

  // The column states, natural (n) and crop (c) views in pairs.
  struct Pools { Array3DReal n, c; };
  struct Vr { Array2DReal n, c; };
  struct Prod { Array1DReal n, c; };
  const auto &ncs = N.cs.base, &nns = N.ns.base, &nps = N.ps.base;
  const auto &ccs = C.cs.base, &cns = C.ns.base, &cps = C.ps.base;
  const Kokkos::Array<Pools, 3> pools = {Pools{ncs.decomp_pools_vr, ccs.decomp_pools_vr},
                                         Pools{nns.decomp_pools_vr, cns.decomp_pools_vr},
                                         Pools{nps.decomp_pools_vr, cps.decomp_pools_vr}};
  const Kokkos::Array<Vr, 11> vr = {
      Vr{ncs.trunc_vr, ccs.trunc_vr},           Vr{nns.trunc_vr, cns.trunc_vr},
      Vr{N.ns.sminn_vr, C.ns.sminn_vr},         Vr{N.ns.smin_nh4_vr, C.ns.smin_nh4_vr},
      Vr{N.ns.smin_no3_vr, C.ns.smin_no3_vr},   Vr{nps.trunc_vr, cps.trunc_vr},
      Vr{N.ps.solutionp_vr, C.ps.solutionp_vr}, Vr{N.ps.labilep_vr, C.ps.labilep_vr},
      Vr{N.ps.secondp_vr, C.ps.secondp_vr},     Vr{N.ps.occlp_vr, C.ps.occlp_vr},
      Vr{N.ps.primp_vr, C.ps.primp_vr}};
  const Kokkos::Array<Prod, 9> prod = {Prod{ncs.prod1, ccs.prod1},   Prod{ncs.prod10, ccs.prod10},
                                       Prod{ncs.prod100, ccs.prod100}, Prod{nns.prod1, cns.prod1},
                                       Prod{nns.prod10, cns.prod10}, Prod{nns.prod100, cns.prod100},
                                       Prod{nps.prod1, cps.prod1},   Prod{nps.prod10, cps.prod10},
                                       Prod{nps.prod100, cps.prod100}};
  const Array1DReal n_old = w.wt_nat_old, c_old = w.wt_crop_old, n_new = e.dynCrop.wt_nat, c_new = e.dynCrop.wt_crop;
  const int nlevdecomp = N.dims.nlevdecomp, npools = N.dims.ndecomp_pools;
  Kokkos::parallel_for("DynCnbalColumn", nc, KOKKOS_LAMBDA(const int c) {
    // Column 0 is the natural one, column k > 0 the cell's k-th crop column.
    const int ncol = 1 + ptr(c + 1) - ptr(c);
    auto crop = [&](int k) { return idx(ptr(c) + k - 1); };
    auto wo = [&](int k) { return k == 0 ? n_old(c) : c_old(crop(k)); };
    auto wn = [&](int k) { return k == 0 ? n_new(c) : c_new(crop(k)); };
    bool changes = false;  // ELM: column_state_updater%any_changes
    for (int k = 0; k < ncol; ++k)
      if (wn(k) != wo(k)) changes = true;
    if (!changes) return;
    for (int m = 0; m < 3; ++m)
      for (int l = 0; l < npools; ++l)
        for (int j = 0; j < nlevdecomp; ++j)
          UpdateColumnState(ncol, wo, wn,
                            [&](int k) -> Real & { return k == 0 ? pools[m].n(c, j, l) : pools[m].c(crop(k), j, l); });
    for (int m = 0; m < 11; ++m)
      for (int j = 0; j < nlevdecomp; ++j)
        UpdateColumnState(ncol, wo, wn, [&](int k) -> Real & { return k == 0 ? vr[m].n(c, j) : vr[m].c(crop(k), j); });
    for (int m = 0; m < 9; ++m)
      UpdateColumnState(ncol, wo, wn, [&](int k) -> Real & { return k == 0 ? prod[m].n(c) : prod[m].c(crop(k)); });
  });
  Kokkos::fence();
}

void BgcDynSubgridInit(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  RefreshBgcWork(e, s);
  AltCalc(e, s, BgcClockOf(in));
  GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
  DecompVertProfiles(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar);
  Kokkos::fence();
}

// ELM: elm_driver :: elm_drv (alt_calc, BeginColCBalance, UpdateDaylength)
void BgcStepBegin(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  const BgcClock clk = BgcClockOf(in);
  const BgcBiophysColumn &bp = s.bgcColumn->biophys;
  const int nc = s.nc;
  if (!e.dynPftOn) {  // else BgcDynSubgridInit did both, before the weights changed
    RefreshBgcWork(e, s);
    AltCalc(e, s, clk);
  }

  // ELM's top-of-step state summaries (veg, p2c, column), then the balance.
  // The p2c reads the patch weights and topology from bgcIn.
  GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
  BgcStateSummary(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar, s.crop);
  BeginColBalance(*s.bgcColumn);

  // UpdateDaylength: ELM per gridcell, kELM per natural column (BgcBiophysColumn).
  const auto latc = s.work->latc;
  const auto dayl = bp.dayl, prev = bp.prev_dayl;
  const double declin = in.declin;
  const bool skip = in.bgc_first_step != 0;
  const double dinit = in.declin_init, dinitm1 = in.declinm1_init;
  Kokkos::parallel_for("UpdateDaylength", nc, KOKKOS_LAMBDA(const int c) {
    // ELM's InitDaylength runs at every initialization (dayl is not on its
    // restart), and the first UpdateDaylength after it is skipped.
    if (skip) InitDaylengthCell(c, latc, dinit, dinitm1, dayl, prev);
    UpdateDaylengthCell(c, latc, declin, skip, dayl, prev);
  });
  Kokkos::fence();
}

// ELM: elm_driver :: elm_drv (HydrologyNoDrainage's use_cn tail, EcosystemDynNoLeaching1, EcosystemDynNoLeaching2, AnnualUpdate)
void BgcEcosystemDynNoLeachingStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  const BgcClock clk = BgcClockOf(in);
  // HydrologyNoDrainage's CN tail: t_soi17cm, soilpsi, wf, wf2, into bgcIn.
  HydrologyNoDrainageCNData h;
  h.t_soisno = s.col.thermal.t_soisno_soi;
  h.dz = s.col.thermal.dz_soi;
  h.zi = s.col.thermal.zi_soi;
  h.zc = s.col.thermal.zc_soi;
  h.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  h.h2osoi_vol = s.col.h2osoi_vol;
  h.watsat = s.col.watsat;
  h.sucsat = s.col.sucsat;
  h.bsw = s.col.bsw;
  h.nlevbed = s.col.nlevbed;
  h.t_soi17cm = s.bgcIn->t_soi17cm;
  h.soilpsi = s.bgcIn->soilpsi;
  h.wf = s.bgcIn->wf;
  h.wf2 = s.bgcIn->wf2;
  // ELM: HydrologyNoDrainageMod :: HydrologyNoDrainage (its tail) sets
  // h2osoi_vol from the solved liquid and ice on every level. kELM's natural
  // path sets it only at the top of the SoilWater solve and again in
  // HydrologyDrainage, which is enough for SP (nothing reads it in between),
  // but CH4 and the CN tail run in between: CH4's diffusivity and its
  // water-table search read the pre-solve value (top-layer CH4 1% off ELM).
  {
    const auto liq = s.col.snowsoil.h2osoi_liq_soi, ice = s.col.snowsoil.h2osoi_ice_soi;
    const auto dz = s.col.thermal.dz_soi;
    const auto vol = s.col.h2osoi_vol;
    const int nl = static_cast<int>(Kokkos::min(vol.extent(1), dz.extent(1)));
    Kokkos::parallel_for("HydrologyNoDrainageH2osoiVol", s.nc, KOKKOS_LAMBDA(const int c) {
      for (int j = 0; j < nl; ++j)
        vol(c, j) = liq(c, j) / (dz(c, j) * DENH2O) + ice(c, j) / (dz(c, j) * DENICE);
    });
  }
  Kokkos::parallel_for("HydrologyNoDrainageCN", s.nc,
                       KOKKOS_LAMBDA(const int c) { HydrologyNoDrainageCNColumn(c, h); });
  Kokkos::fence();

  GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
  // ELM: elm_drv calls CropIncrementYear at the top of ecosysdyn.
  CropIncrementYear(s.crop, clk);
  EcosystemDynNoLeaching1(*s.bgcPatch, *s.bgcColumn, *s.bgcLoc, *s.bgcIn, e.bgcPar, clk, s.crop);
  EcosystemDynNoLeaching2(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar, clk, s.crop);
  AnnualUpdate(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, clk);
}

// ELM: elm_driver :: elm_drv (CH4)
void BgcCH4Stage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  const CH4StepCounts n = CH4(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar, BgcClockOf(in), s.crop);
  e.bgcStepErrors[3] += n.ntran;
  e.bgcStepErrors[4] += n.nbal;
}

// ELM: elm_driver :: elm_drv (EcosystemDynLeaching)
void BgcLeachingStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
  EcosystemDynLeaching(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar, BgcClockOf(in), s.crop);
}

// ELM: elm_driver :: elm_drv (VegStructUpdate)
void BgcVegStructStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  VegStructUpdate(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, e.bgcPar, BgcClockOf(in), s.crop);
  CanopyBiophysicsViews v;
  v.elai = s.patch.elai;
  v.esai = s.patch.esai;
  v.tlai = s.patch.tlai;
  v.tsai = s.patch.tsai;
  v.htop = s.patch.htop;
  v.frac_veg_nosno = s.patch.frac_veg_nosno;
  v.active = s.patch.phen_active;
  CanopyStateToBiophysics(s.bgcPatch->canopy, v);
}

// ELM: elm_driver :: elm_drv (ColCBalanceCheck, ColNBalanceCheck, ColPBalanceCheck)
void BgcBalanceStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  const BgcBalanceErrors b = ColBalanceCheck(*s.bgcPatch, *s.bgcColumn, *s.bgcIn, BgcClockOf(in), s.crop);
  e.bgcStepErrors[0] += b.ncol_c;
  e.bgcStepErrors[1] += b.ncol_n;
  e.bgcStepErrors[2] += b.ncol_p;
}

// ELM: accumulMod :: update_accum_field via elm_driver UpdateAccVars (prec10d, prec60d)
void BgcStepEnd(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in) {
  const int nstep = in.nstep;
  if (nstep <= 0 || in.dtime <= 0.0) return;  // ELM: UpdateAccVars only when nstep > 0
  const int p10 = static_cast<int>(10.0 * 86400.0 / in.dtime);
  const int p60 = static_cast<int>(60.0 * 86400.0 / in.dtime);
  const auto gcell = s.col.col_gridcell;
  const auto rain = e.cell.forc_rain, snow = e.cell.forc_snow;
  const auto prec10d = s.bgcColumn->biophys.prec10d, prec60d = s.bgcColumn->biophys.prec60d;
  Kokkos::parallel_for("UpdateAccVars:prec", s.nc, KOKKOS_LAMBDA(const int c) {
    const int g = gcell(c);
    const double prec = rain(g) + snow(g);  // ELM: top_af%rain + top_af%snow
    prec10d(c) = RunMeanUpdate(prec10d(c), prec, nstep, p10);
    prec60d(c) = RunMeanUpdate(prec60d(c), prec, nstep, p60);
  });
  Kokkos::fence();
  // veg_es's crop accumulators and CropType's UpdateAccVars (crop plan C7),
  // on the step-end 2-m temperature and soil temperature.
  if (s.crop.on) {
    GatherBgcInputs(*s.bgcIn, s.col, s.patch, e.cell, *s.bgcColumn, in.co2_ppmv);
    CropUpdateAccVars(*s.bgcIn, s.crop, s.col.thermal.t_soisno_soi, s.col.thermal.dz_soi, e.bgcPar,
                      BgcClockOf(in));
    Kokkos::fence();
  }
}

} // namespace KELM

extern "C" {

void kELMGetBgcStepErrors(kELMType elm, int *errors, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, errors, status)) return;
  for (int i = 0; i < 5; ++i) errors[i] = elm->bgcStepErrors[i];
  *status = KELM_SUCCESS;
}

void kELMBgcSpinupTransition(kELMType elm, int restart_spinup_state, int *mode, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, mode, status)) return;
  if (!elm->bgcAllocated) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  // The exit reads the soil order and the surface file's P pools from
  // BgcInputs, which the step's GatherBgcInputs has not filled yet.
  const auto &bp = elm->bgcColumn.biophys;
  const auto &in = elm->bgcIn;
  Kokkos::deep_copy(in.isoilorder, bp.isoilorder);
  Kokkos::deep_copy(in.labp, bp.labp);
  Kokkos::deep_copy(in.secp, bp.secp);
  Kokkos::deep_copy(in.occp, bp.occp);
  Kokkos::deep_copy(in.prip, bp.prip);
  *mode = KELM::SpinupTransition(elm->bgcPatch, elm->bgcColumn, in, elm->bgcPar, restart_spinup_state);
  Kokkos::fence();
  *status = *mode < 0 ? KELM_ERR_INVALID_ARGUMENT : KELM_SUCCESS;
}

void kELMSetBgcParam(kELMType elm, const char *name, const double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  if (name == nullptr || !elm->bgcAllocated) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  switch (KELM::SetBgcParam(elm->bgcPar, name, values, n)) {
  case KELM::BGC_PARAM_OK: *status = KELM_SUCCESS; break;
  case KELM::BGC_PARAM_SIZE: *status = KELM_ERR_SIZE_MISMATCH; break;
  default: *status = KELM_ERR_INVALID_ARGUMENT; break;
  }
}

void kELMSetBgcCellForcing(kELMType elm, const double *ndep, const double *pdep, const double *hdm,
                           const double *lnfm, int ncell, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (!elm->bgcAllocated || ndep == nullptr || pdep == nullptr || hdm == nullptr || lnfm == nullptr) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (ncell != static_cast<int>(elm->cell.lat_rad.extent(0))) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  // The four per-cell values, then each natural column takes its cell's
  // (ELM's BGC reads the gridcell value through col_pp%gridcell).
  KELM::Array2DReal f("bgcCellForcing", ncell, 4);
  auto h = Kokkos::create_mirror_view(f);
  for (int g = 0; g < ncell; ++g) {
    h(g, 0) = ndep[g];
    h(g, 1) = pdep[g];
    h(g, 2) = hdm[g];
    h(g, 3) = lnfm[g];
  }
  Kokkos::deep_copy(f, h);
  // The crop surface's columns too (crop plan C5): its BgcInputs is its own.
  auto toColumns = [&f](const KELM::Array1DI4 &gcell, const KELM::BgcInputs &bi, int nc) {
    const auto in_ndep = bi.forc_ndep, in_pdep = bi.forc_pdep;
    const auto in_hdm = bi.forc_hdm, in_lnfm = bi.forc_lnfm;
    Kokkos::parallel_for("kELMSetBgcCellForcing", nc, KOKKOS_LAMBDA(const int c) {
      const int g = gcell(c);
      in_ndep(c) = f(g, 0);
      in_pdep(c) = f(g, 1);
      in_hdm(c) = f(g, 2);
      in_lnfm(c) = f(g, 3);
    });
  };
  toColumns(elm->naturalCol.col_gridcell, elm->bgcIn, elm->numNaturalColumns);
  if (elm->cropStepActive && elm->cropAllocated && elm->numCropColumns > 0)
    toColumns(elm->cropCol.col_gridcell, elm->cropAux.bgcIn, elm->numCropColumns);
  Kokkos::fence();
  *status = KELM_SUCCESS;
}

void kELMFinishBgcParams(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || !elm->bgcAllocated) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::FinishBgcParams(elm->bgcPar);
  *status = KELM_SUCCESS;
}

} // extern "C"
