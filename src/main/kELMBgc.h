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

namespace KELM {

struct _p_kELM;

/// ELM's clock during the step (the step's END: get_curr_date, get_nstep).
BgcClock BgcClockOf(const kELMStepInputs &in);

/// Top of the step, before the biophysics: alt_calc, BeginColCBalance/N/P,
/// UpdateDaylength (skipped on the first step after initialization).
// ELM: elm_driver :: elm_drv (alt_calc, BeginColCBalance, UpdateDaylength)
void BgcStepBegin(_p_kELM &e, const kELMStepInputs &in);

/// After HydrologyNoDrainage (and LakeHydrology), before CH4: the CN tail of
/// HydrologyNoDrainage, the inputs gathered, then bgc_s0 -> bgc_s8
/// (EcosystemDynNoLeaching1/2, AnnualUpdate).
// ELM: elm_driver :: elm_drv (HydrologyNoDrainage's use_cn tail, EcosystemDynNoLeaching1, EcosystemDynNoLeaching2, AnnualUpdate)
void BgcEcosystemDynNoLeachingStage(_p_kELM &e, const kELMStepInputs &in);

/// bgc_s8 -> bgc_s9: the methane model.
// ELM: elm_driver :: elm_drv (CH4)
void BgcCH4Stage(_p_kELM &e, const kELMStepInputs &in);

/// After HydrologyDrainage: the inputs gathered again (drainage moved the
/// soil water and qflx_drain), then bgc_s10 -> bgc_s11.
// ELM: elm_driver :: elm_drv (EcosystemDynLeaching)
void BgcLeachingStage(_p_kELM &e, const kELMStepInputs &in);

/// doalb steps, bgc_s11 -> bgc_s12: VegStructUpdate, and its canopy becomes
/// what the biophysics reads (replaces SatellitePhenology in BGC mode).
// ELM: elm_driver :: elm_drv (VegStructUpdate)
void BgcVegStructStage(_p_kELM &e, const kELMStepInputs &in);

/// bgc_s12 -> bgc_s13: the column C/N/P balance (counts kept for the host).
// ELM: elm_driver :: elm_drv (ColCBalanceCheck, ColNBalanceCheck, ColPBalanceCheck)
void BgcBalanceStage(_p_kELM &e, const kELMStepInputs &in);

/// After the step (ELM: elm_drv's caller, nstep > 0): the precipitation
/// running means BGC reads (PREC10, PREC60).
// ELM: accumulMod :: update_accum_field via elm_driver UpdateAccVars (prec10d, prec60d)
void BgcStepEnd(_p_kELM &e, const kELMStepInputs &in);

} // namespace KELM

#endif // KELM_BGC_STAGES_H
