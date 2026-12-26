/// @file kELMBgc.h
/// The BGC stages of one step (B7b), called by kELMRunStep at the points of
/// ELM's elm_driver where ELM calls them. Internal: the step reaches them
/// only through kELMRunStep, and only when kELMAllocateBgc ran and the
/// `bgc` kernel token is on (`ch4` for BgcCH4Stage).
///
/// kELM-only (R7): elm_driver's use_cn branches, grouped by where they sit
/// relative to kELM's biophysics.
#ifndef KELM_BGC_STAGES_H
#define KELM_BGC_STAGES_H

#include "kELM.h"
#include "biogeochem/EcosystemDynData.h"
#include "main/ELMImpl.h"

namespace KELM {

struct _p_kELM;

/// One surface as the BGC stages see it (crop plan C3): the biophysics
/// containers it reads, its BGC containers, inputs and scratch. Natural is
/// the only surface so far (NaturalBgcSurface); crop gets a second set.
// kELM-only: no ELM counterpart (ELM runs its BGC over one patch array, by filter)
struct BgcSurfaceRef {
  NaturalColumnData col;
  NaturalPatchData patch;
  int nc = 0, np = 0;
  BgcPatchData *bgcPatch = nullptr;
  BgcColumnData *bgcColumn = nullptr;
  BgcInputs *bgcIn = nullptr;
  SoilLittDecompAllocData *bgcLoc = nullptr;
  decltype(KELM::_p_kELM::bgcWork) *work = nullptr;
  CropBgcRef crop;  // the crop-only containers, on while the crop surface is swapped in (crop plan C7)
};

BgcSurfaceRef NaturalBgcSurface(_p_kELM &e);

/// Zero the endrun counts once per step, before any surface's stages run;
/// each surface's CH4 and balance stages add to them.
void BgcStepErrorsReset(_p_kELM &e);

/// ELM's clock during the step (the step's END: get_curr_date, get_nstep).
BgcClock BgcClockOf(const kELMStepInputs &in);

/// Transient land use, before the step's weights change: alt_calc, and the
/// vertical profiles of every patch on the old weights, which place the
/// litter of the area lost (BgcDynCnbalPatchStage moves it).
// ELM: elm_driver :: elm_drv (alt_calc, decomp_vertprofiles with inactive patches)
void BgcDynSubgridInit(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// Transient land use, after the weights changed: the C, N and P the patches
/// of one surface lose and gain.
// ELM: dynSubgridDriverMod :: dynSubgrid_driver (dyn_cnbal_patch, CarbonStateUpdateDynPatch, NitrogenStateUpdateDynPatch, PhosphorusStateUpdateDynPatch)
void BgcDynCnbalPatchStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// Transient crop areas, after both surfaces' patches: the column pools
/// between the cell's natural and crop columns, and the gridcell's sums.
void BgcDynCnbalColumn(_p_kELM &e, double dt);

/// Top of the step, before the biophysics: alt_calc, BeginColCBalance/N/P,
/// UpdateDaylength (skipped on the first step after initialization).
// ELM: elm_driver :: elm_drv (alt_calc, BeginColCBalance, UpdateDaylength)
void BgcStepBegin(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// After HydrologyNoDrainage (and LakeHydrology), before CH4: the CN tail of
/// HydrologyNoDrainage, the inputs gathered, then bgc_s0 -> bgc_s8
/// (EcosystemDynNoLeaching1/2, AnnualUpdate).
// ELM: elm_driver :: elm_drv (HydrologyNoDrainage's use_cn tail, EcosystemDynNoLeaching1, EcosystemDynNoLeaching2, AnnualUpdate)
void BgcEcosystemDynNoLeachingStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// bgc_s8 -> bgc_s9: the methane model.
// ELM: elm_driver :: elm_drv (CH4)
void BgcCH4Stage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// After HydrologyDrainage: the inputs gathered again (drainage moved the
/// soil water and qflx_drain), then bgc_s10 -> bgc_s11.
// ELM: elm_driver :: elm_drv (EcosystemDynLeaching)
void BgcLeachingStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// doalb steps, bgc_s11 -> bgc_s12: VegStructUpdate, and its canopy becomes
/// what the biophysics reads (replaces SatellitePhenology in BGC mode).
// ELM: elm_driver :: elm_drv (VegStructUpdate)
void BgcVegStructStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// bgc_s12 -> bgc_s13: the column C/N/P balance (counts kept for the host).
// ELM: elm_driver :: elm_drv (ColCBalanceCheck, ColNBalanceCheck, ColPBalanceCheck)
void BgcBalanceStage(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

/// After the step (ELM: elm_drv's caller, nstep > 0): the precipitation
/// running means BGC reads (PREC10, PREC60).
// ELM: accumulMod :: update_accum_field via elm_driver UpdateAccVars (prec10d, prec60d)
void BgcStepEnd(_p_kELM &e, const BgcSurfaceRef &s, const kELMStepInputs &in);

} // namespace KELM

#endif // KELM_BGC_STAGES_H
