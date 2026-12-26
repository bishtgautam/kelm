/// @file kELMDriver.cpp
/// One model step in one call: kELMRunStep.
///
/// kELM-only (R7): the physics part of ELM's elm_driver.F90 :: elm_drv that
/// kELM ports, in ELM's driver order. Every driver -- the coupled path
/// (kelm_run), the perf driver (through kelm_run) and the standalone
/// driver.cpp -- runs this sequence, so there is one ordering to keep right.
///
/// Each kernel runs through its own C API entry point, exactly as the
/// Fortran driver called them before (plan Stage 6.9, R2), so a step is the
/// same sequence of the same calls. What stays with the caller: forcing,
/// the one-time pushes and lazy builds, restart, history and the coupler
/// export.
///
/// Diagnostics between kernels (the KELM_DIAG trace, the KELM_WBAL budget
/// marks) and the per-phase timers go through a callback the caller
/// registers (kELMSetStepHook, owner decision D2). Without one, each hook
/// point costs one null-pointer test.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/BalanceStop.h"
#include "main/kELMBgc.h"
#include "dyn_subgrid/dynSubgridDriver.h"
#include "utils/Validation.h"

// Complete the opaque handle type (same bridge as kELM.cpp / History.cpp).
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// Monthly LAI/SAI interpolation weights for the satellite phenology.
/// month 1-12 and day 1-31 are the date the step's phenology is for; the
/// month indices returned are 0-based. 365-day calendar, as ELM's.
// ELM: SatellitePhenologyMod :: interpMonthlyVeg (time weights)
void PhenologyWeights(int month, int day, int &m1, int &m2, double &w1, double &w2) {
  static const int ndaypm[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  const double t = (static_cast<double>(day) - 0.5) / static_cast<double>(ndaypm[month - 1]);
  const int it1 = static_cast<int>(t + 0.5);
  m1 = month + it1 - 1;
  m2 = m1 + 1;
  if (m1 < 1) m1 = 12;
  if (m2 > 12) m2 = 1;
  w1 = (static_cast<double>(it1) + 0.5) - t;
  w2 = 1.0 - w1;
  m1 = m1 - 1;
  m2 = m2 - 1;
}

/// One step's state: the hook, and the first failing kernel.
struct Step {
  _p_kELM &e;
  kELMType h;
  const kELMStepInputs &in;
  kELMErrorCode st = KELM_SUCCESS;

  bool active(int k) const { return e.activeKernels[k - 1] != 0; }
  /// BGC mode (kELMAllocateBgc ran) with the `bgc` token on; `ch4` needs it.
  bool bgcOn() const { return e.bgcAllocated && e.numNaturalColumns > 0 && active(KELM_K_BGC); }
  bool ch4On() const { return bgcOn() && active(KELM_K_CH4); }
  /// Run a BGC stage (an internal C++ call, not a C API entry point).
  /// Run a natural (soil) stage, then -- in crop mode, once the host has
  /// seeded crop -- the same stage on the crop surface, with the crop
  /// containers swapped into the natural members (crop plan C5). The swap
  /// is undone whatever the stage returns.
  // kELM-only: ELM runs one soil+crop filter; kELM runs the soil kernels per surface
  bool cropOn() const { return e.cropStepActive && e.cropAllocated && e.numCropColumns > 0; }
  template <typename F> bool soil(int k, F &&f) {
    if (!run(k, f)) return false;
    if (!cropOn()) return true;
    e.SwapSoilSurface();
    const bool ok = run(k, f);
    e.SwapSoilSurface();
    return ok;
  }
  template <typename F> bool soilBgc(int k, F &&f) {
    if (!bgc(k, f)) return false;
    if (!cropOn()) return true;
    e.SwapSoilSurface();
    const bool ok = bgc(k, f);
    e.SwapSoilSurface();
    return ok;
  }
  template <typename F> bool bgc(int k, F &&f) {
    return run(k, [&](kELMErrorCode *s) {
      try {
        f();
        *s = KELM_SUCCESS;
      } catch (...) {
        *s = KELM_ERR_INTERNAL;
      }
    });
  }
  bool urbanOn() const {
    return in.urban_built && active(KELM_K_URBANRAD) && active(KELM_K_URBANFLUX);
  }
  /// The glacier surface runs a stage whenever the natural kernel at the same
  /// ELM driver position is active: ELM runs those kernels over its glacier
  /// columns in the same filter (filter_nolakec). Built when the driver
  /// allocated it (there are glacier columns).
  bool glacier(int k) const {
    return e.glacierSurfaceAllocated && e.numGlacierColumns > 0 && active(k);
  }
  void hook(int stage) const {
    if (e.stepHook) e.stepHook(stage, e.stepHookCtx);
  }
  void timerStart(int t) const { hook(KELM_STAGE_TIMER_START + t); }
  void timerStop(int t) const { hook(KELM_STAGE_TIMER_STOP + t); }
  void mark(int k) const { hook(KELM_STAGE_WBAL_MARK + k); }
  /// Run one entry point; on failure remember which kernel (the K_ index
  /// the Fortran driver's abort message names) and stop the step.
  template <typename F> bool run(int k, F &&f) {
    kELMErrorCode s = KELM_SUCCESS;
    f(&s);
    if (s != KELM_SUCCESS) {
      st = s;
      e.stepFailedKernel = k;
      return false;
    }
    return true;
  }
};

bool Phase1(Step &S) {
  const double dt = S.in.dtime;
  kELMType h = S.h;
  S.hook(KELM_STAGE_WBAL_BEGIN);

  // The lake's start of step: BeginColWaterBalance, its forcing gathered
  // from the cell's natural column, then SurfaceRadiation over lake patches
  // with the albedos from the end of the previous step.
  if (S.active(KELM_K_LAKEFLUX) && S.in.lake_built) {
    if (!S.run(KELM_K_LAKEFLUX, [&](kELMErrorCode *s) { kELMComputeBeginWaterBalanceLake(h, s); })) return false;
    if (!S.run(KELM_K_LAKEFLUX, [&](kELMErrorCode *s) { kELMLakeGatherForcing(h, s); })) return false;
    if (!S.run(KELM_K_LAKEFLUX, [&](kELMErrorCode *s) { kELMComputeSurfaceRadiationLake(h, s); })) return false;
  }

  S.timerStart(KELM_TIMER_BEGWBAL);
  if (S.active(KELM_K_BEGWATERBAL))
    if (!S.soil(KELM_K_BEGWATERBAL, [&](kELMErrorCode *s) { kELMComputeBeginWaterBalanceNatural(h, s); })) return false;
  if (S.glacier(KELM_K_BEGWATERBAL)) {
    if (!S.run(KELM_K_BEGWATERBAL, [&](kELMErrorCode *s) { kELMGlacierGatherForcing(h, s); })) return false;
    if (!S.run(KELM_K_BEGWATERBAL, [&](kELMErrorCode *s) { kELMComputeBeginWaterBalanceGlacier(h, s); })) return false;
  }
  if (S.urbanOn()) {
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMUrbanGatherForcing(h, s); })) return false;
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeBeginWaterBalanceUrban(h, s); })) return false;
  }
  S.mark(KELM_K_BEGWATERBAL);
  S.timerStop(KELM_TIMER_BEGWBAL);

  S.hook(KELM_STAGE_SNOW_PRE);

  S.timerStart(KELM_TIMER_CANHYDRO);
  if (S.active(KELM_K_CANHYDRO)) {
    if (!S.soil(KELM_K_CANHYDRO, [&](kELMErrorCode *s) { kELMComputeCanopyHydrology(h, dt, s); })) return false;
    if (S.glacier(KELM_K_CANHYDRO))
      if (!S.run(KELM_K_CANHYDRO, [&](kELMErrorCode *s) { kELMComputeCanopyHydrologyGlacier(h, dt, s); })) return false;
    if (S.urbanOn())
      if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeCanopyHydrologyUrban(h, dt, s); })) return false;
    S.hook(KELM_STAGE_POST_CANHYDRO);
    S.hook(KELM_STAGE_SNOW_POST);
  }
  S.mark(KELM_K_CANHYDRO);
  S.timerStop(KELM_TIMER_CANHYDRO);

  S.timerStart(KELM_TIMER_SURFRAD);
  if (S.active(KELM_K_CANSUNSHADE))
    if (!S.soil(KELM_K_CANSUNSHADE, [&](kELMErrorCode *s) { kELMComputeCanopySunShadeFractions(h, s); })) return false;
  S.mark(KELM_K_CANSUNSHADE);
  if (S.active(KELM_K_SURFRAD))
    if (!S.soil(KELM_K_SURFRAD, [&](kELMErrorCode *s) { kELMComputeSurfaceRadiation(h, s); })) return false;
  if (S.glacier(KELM_K_SURFRAD))
    if (!S.run(KELM_K_SURFRAD, [&](kELMErrorCode *s) { kELMComputeSurfaceRadiationGlacier(h, s); })) return false;
  S.mark(KELM_K_SURFRAD);
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeUrbanRadiationUrban(h, s); })) return false;
  S.mark(KELM_K_URBANRAD);
  S.timerStop(KELM_TIMER_SURFRAD);

  S.timerStart(KELM_TIMER_BGP1);
  if (S.active(KELM_K_CANTEMP))
    if (!S.soil(KELM_K_CANTEMP, [&](kELMErrorCode *s) { kELMComputeCanopyTemperature(h, s); })) return false;
  if (S.glacier(KELM_K_CANTEMP))
    if (!S.run(KELM_K_CANTEMP, [&](kELMErrorCode *s) { kELMComputeCanopyTemperatureGlacier(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeCanopyTemperatureUrban(h, s); })) return false;
  S.mark(KELM_K_CANTEMP);
  S.timerStop(KELM_TIMER_BGP1);

  S.timerStart(KELM_TIMER_BGFLUX);
  if (S.active(KELM_K_BAREGRND))
    if (!S.soil(KELM_K_BAREGRND, [&](kELMErrorCode *s) { kELMComputeBareGroundFluxes(h, s); })) return false;
  if (S.glacier(KELM_K_BAREGRND))
    if (!S.run(KELM_K_BAREGRND, [&](kELMErrorCode *s) { kELMComputeBareGroundFluxesGlacier(h, s); })) return false;
  S.mark(KELM_K_BAREGRND);
  S.timerStop(KELM_TIMER_BGFLUX);

  S.timerStart(KELM_TIMER_CANFLUX);
  if (S.active(KELM_K_CANFLUX)) {
    if (!S.soil(KELM_K_CANFLUX, [&](kELMErrorCode *s) { kELMComputeCanopyFluxes(h, dt, s); })) return false;
    S.hook(KELM_STAGE_POST_CANFLUX);
  }
  S.mark(KELM_K_CANFLUX);
  S.timerStop(KELM_TIMER_CANFLUX);

  S.timerStart(KELM_TIMER_UFLUX);
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANFLUX, [&](kELMErrorCode *s) { kELMComputeUrbanFluxesUrban(h, s); })) return false;
  S.mark(KELM_K_URBANFLUX);
  S.timerStop(KELM_TIMER_UFLUX);

  S.timerStart(KELM_TIMER_BGPLAKE);
  if (S.active(KELM_K_LAKEFLUX) && S.in.lake_built)
    if (!S.run(KELM_K_LAKEFLUX, [&](kELMErrorCode *s) { kELMComputeLakeFluxesLake(h, s); })) return false;
  S.mark(KELM_K_LAKEFLUX);
  // ELM: DustEmission and DustDryDep, after LakeFluxes and before
  // LakeTemperature (elm_driver.F90, "DUST and VOC emissions").
  if (S.active(KELM_K_DUST))
    if (!S.run(KELM_K_DUST, [&](kELMErrorCode *s) { kELMComputeDust(h, s); })) return false;
  if (S.active(KELM_K_LAKETEMP) && S.in.lake_built)
    if (!S.run(KELM_K_LAKETEMP, [&](kELMErrorCode *s) { kELMComputeLakeTemperatureLake(h, dt, s); })) return false;
  S.mark(KELM_K_LAKETEMP);
  S.timerStop(KELM_TIMER_BGPLAKE);
  return true;
}

bool Phase2(Step &S) {
  const double dt = S.in.dtime;
  kELMType h = S.h;

  S.hook(KELM_STAGE_PRE_SOILTEMP);
  S.timerStart(KELM_TIMER_SOILTEMPERATURE);
  if (S.active(KELM_K_SOILTEMP))
    if (!S.soil(KELM_K_SOILTEMP, [&](kELMErrorCode *s) { kELMComputeSoilTemperatureNatural(h, s); })) return false;
  if (S.glacier(KELM_K_SOILTEMP))
    if (!S.run(KELM_K_SOILTEMP, [&](kELMErrorCode *s) { kELMComputeSoilTemperatureGlacier(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSoilTemperatureUrban(h, s); })) return false;
  S.mark(KELM_K_SOILTEMP);
  S.timerStop(KELM_TIMER_SOILTEMPERATURE);

  S.hook(KELM_STAGE_PRE_SOILFLUX);
  S.timerStart(KELM_TIMER_BGP2);
  if (S.active(KELM_K_SOILFLUX))
    if (!S.soil(KELM_K_SOILFLUX, [&](kELMErrorCode *s) { kELMComputeSoilFluxesNatural(h, s); })) return false;
  if (S.glacier(KELM_K_SOILFLUX))
    if (!S.run(KELM_K_SOILFLUX, [&](kELMErrorCode *s) { kELMComputeSoilFluxesGlacier(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSoilFluxesUrban(h, s); })) return false;
  S.mark(KELM_K_SOILFLUX);
  S.timerStop(KELM_TIMER_BGP2);

  S.timerStart(KELM_TIMER_HYDRO_NODRAIN);
  if (S.active(KELM_K_SNOWWATER))
    if (!S.soil(KELM_K_SNOWWATER, [&](kELMErrorCode *s) { kELMComputeSnowWater(h, dt, s); })) return false;
  if (S.glacier(KELM_K_SNOWWATER))
    if (!S.run(KELM_K_SNOWWATER, [&](kELMErrorCode *s) { kELMComputeSnowWaterGlacier(h, dt, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSnowWaterUrban(h, dt, s); })) return false;
  S.mark(KELM_K_SNOWWATER);

  S.hook(KELM_STAGE_PRE_INFIL);
  if (S.active(KELM_K_SURFRUNOFF))
    if (!S.soil(KELM_K_SURFRUNOFF, [&](kELMErrorCode *s) { kELMComputeSurfaceRunoffInfiltration(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSurfaceRunoffInfiltrationUrban(h, s); })) return false;
  S.mark(KELM_K_SURFRUNOFF);

  if (S.active(KELM_K_ROOTWATER))
    if (!S.soil(KELM_K_ROOTWATER, [&](kELMErrorCode *s) { kELMComputeRootWaterUpdateNatural(h, s); })) return false;
  S.mark(KELM_K_ROOTWATER);

  if (S.active(KELM_K_SOILWATER))
    if (!S.soil(KELM_K_SOILWATER, [&](kELMErrorCode *s) { kELMComputeSoilWaterNatural(h, dt, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSoilWaterUrban(h, dt, s); })) return false;
  S.mark(KELM_K_SOILWATER);

  if (S.active(KELM_K_WATERTABLE))
    if (!S.soil(KELM_K_WATERTABLE, [&](kELMErrorCode *s) { kELMComputeWaterTableNatural(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeWaterTableUrban(h, s); })) return false;
  S.mark(KELM_K_WATERTABLE);

  S.hook(KELM_STAGE_SOILWATER);

  if (S.active(KELM_K_SNOWLAYERS)) {
    if (!S.soil(KELM_K_SNOWLAYERS, [&](kELMErrorCode *s) { kELMComputeSnowCompaction(h, dt, s); })) return false;
    if (!S.soil(KELM_K_SNOWLAYERS, [&](kELMErrorCode *s) { kELMComputeSnowLayers(h, dt, s); })) return false;
  }
  if (S.glacier(KELM_K_SNOWLAYERS))
    if (!S.run(KELM_K_SNOWLAYERS, [&](kELMErrorCode *s) { kELMComputeSnowLayersGlacier(h, dt, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeSnowLayersUrban(h, dt, s); })) return false;
  S.mark(KELM_K_SNOWLAYERS);

  // ELM re-weights t_grnd at the end of HydrologyNoDrainage from the
  // post-hydrology snow top, soil top and standing water (the TG history
  // samples).
  if (S.active(KELM_K_SOILTEMP))
    if (!S.soil(KELM_K_SOILTEMP, [&](kELMErrorCode *s) { kELMUpdateGroundTemperatureNatural(h, s); })) return false;
  // ELM: HydrologyNoDrainage's top-10-cm soil diagnostics, before drainage.
  HistoryTopSoil(S.e);
  S.timerStop(KELM_TIMER_HYDRO_NODRAIN);

  S.timerStart(KELM_TIMER_HYLAKE);
  if (S.active(KELM_K_LAKEHYDRO) && S.in.lake_built) {
    if (!S.run(KELM_K_LAKEHYDRO, [&](kELMErrorCode *s) { kELMComputeLakeHydrologyLake(h, dt, s); })) return false;
    if (!S.run(KELM_K_LAKEHYDRO, [&](kELMErrorCode *s) { kELMComputeWaterBalanceCheckLake(h, dt, s); })) return false;
    // ELM ages lake snow right after LakeHydrology, on its filters.
    if (S.active(KELM_K_SNOWAGE))
      if (!S.run(KELM_K_SNOWAGE, [&](kELMErrorCode *s) { kELMSnowAgeGrainLake(h, s); })) return false;
  }
  S.mark(KELM_K_LAKEHYDRO);
  S.timerStop(KELM_TIMER_HYLAKE);

  // BGC, bgc_s0 -> bgc_s9: after HydrologyNoDrainage and LakeHydrology,
  // before HydrologyDrainage (elm_driver: ecosysdyn, then CH4).
  if (S.bgcOn()) {
    S.timerStart(KELM_TIMER_ECOSYSDYN);
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcEcosystemDynNoLeachingStage(S.e, NaturalBgcSurface(S.e), S.in); })) return false;
    S.timerStop(KELM_TIMER_ECOSYSDYN);
  }
  if (S.ch4On())
    if (!S.soilBgc(KELM_K_CH4, [&] { BgcCH4Stage(S.e, NaturalBgcSurface(S.e), S.in); })) return false;

  S.timerStart(KELM_TIMER_HYDRO_DRAIN);
  if (S.active(KELM_K_HYDRODRAIN))
    if (!S.soil(KELM_K_HYDRODRAIN, [&](kELMErrorCode *s) { kELMComputeHydrologyDrainageNatural(h, s); })) return false;
  if (S.glacier(KELM_K_HYDRODRAIN))
    if (!S.run(KELM_K_HYDRODRAIN, [&](kELMErrorCode *s) { kELMComputeHydrologyDrainageGlacier(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeHydrologyDrainageUrban(h, s); })) return false;
  S.mark(KELM_K_HYDRODRAIN);
  // Grain aging last among the snow kernels: SurfaceAlbedo reads it.
  if (S.active(KELM_K_SNOWAGE))
    if (!S.soil(KELM_K_SNOWAGE, [&](kELMErrorCode *s) { kELMSnowAgeGrainNatural(h, s); })) return false;
  if (S.glacier(KELM_K_SNOWAGE))
    if (!S.run(KELM_K_SNOWAGE, [&](kELMErrorCode *s) { kELMSnowAgeGrainGlacier(h, s); })) return false;
  S.mark(KELM_K_SNOWAGE);
  S.timerStop(KELM_TIMER_HYDRO_DRAIN);

  // BGC, bgc_s10 -> bgc_s11: EcosystemDynLeaching after HydrologyDrainage.
  if (S.bgcOn())
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcLeachingStage(S.e, NaturalBgcSurface(S.e), S.in); })) return false;

  // ELM checks the balance once hydrology has finished (elm_driver.F90).
  S.timerStart(KELM_TIMER_BALCHK);
  if (S.active(KELM_K_BALANCECHK))
    if (!S.soil(KELM_K_BALANCECHK, [&](kELMErrorCode *s) { kELMComputeWaterBalanceCheckNatural(h, s); })) return false;
  if (S.glacier(KELM_K_BALANCECHK))
    if (!S.run(KELM_K_BALANCECHK, [&](kELMErrorCode *s) { kELMComputeWaterBalanceCheckGlacier(h, s); })) return false;
  if (S.urbanOn())
    if (!S.run(KELM_K_URBANRAD, [&](kELMErrorCode *s) { kELMComputeWaterBalanceCheckUrban(h, s); })) return false;
  S.mark(KELM_K_BALANCECHK);
  // ELM's endrun on a balance error over its limit: the host stops the run.
  const bool over = BalanceStop(S.e, S.in);
  S.timerStop(KELM_TIMER_BALCHK);
  if (over) {
    S.st = KELM_ERR_BALANCE;
    S.e.stepFailedKernel = KELM_K_BALANCECHK;
    return false;
  }
  return true;
}

} // namespace

/// The step. Order and gating are the coupled driver's (kelm_run, before
/// Stage 6.9 R2) call for call.
kELMErrorCode RunStep(_p_kELM &e, kELMType h, const kELMStepInputs &in) {
  Step S{e, h, in};
  e.stepFailedKernel = 0;
  // ELM's secs_curr, the irrigation clock: cal_tod, the clock as it reads
  // during the step (C6 probe: the 06:00-local start falls on ELM's step).
  e.stepTod = in.cal_tod;

  // Transient land use: the step's patch weights, before anything reads them.
  // ELM: dynSubgridDriverMod :: dynSubgrid_driver
  const bool dynPft = e.dynPftOn && e.anyKernelActive;
  if (dynPft && S.bgcOn())
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcDynSubgridInit(e, NaturalBgcSurface(e), in); })) return S.st;
  if (dynPft) DynSubgridBegin(e, in.cal_month, in.cal_day, in.cal_tod, in.dtime);
  if (dynPft && S.bgcOn()) {
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcDynCnbalPatchStage(e, NaturalBgcSurface(e), in); })) return S.st;
    if (e.dynCropWork.weightsSet)
      if (!S.bgc(KELM_K_BGC, [&] { BgcDynCnbalColumn(e, in.dtime); })) return S.st;
  }
  if (dynPft && e.dynCropWork.weightsSet) DynCropKeepInactive(e, true);

  // Root water stress: btran from this step's soil state, before any kernel.
  if (in.root_stress)
    if (!S.soil(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeSoilMoistStressNatural(h, s); })) return S.st;

  if (!e.anyKernelActive) return KELM_SUCCESS;

  // BGC: alt_calc, the column C/N/P balance's start, UpdateDaylength, before
  // the biophysics (elm_driver's order).
  if (S.bgcOn()) {
    BgcStepErrorsReset(e);
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcStepBegin(e, NaturalBgcSurface(e), in); })) return S.st;
  }

  // Photosynthesis inputs before the first kernel block: CanopyFluxes, in
  // it, consumes them.
  if (in.do_photosynthesis)
    if (!S.soil(KELM_K_NONE, [&](kELMErrorCode *s) {
          kELMComputePhotosynForcingNatural(h, in.nstep, in.t10_period, in.declin, in.co2_ppmv, s);
        })) return S.st;

  S.hook(KELM_STAGE_STATE_IN);
  S.hook(KELM_STAGE_URBAN_IN);
  if (!Phase1(S)) return S.st;
  S.hook(KELM_STAGE_URBAN_FLUX);

  // The ground surface energy balance: formed after the canopy and
  // radiation kernels, consumed by SoilTemperature.
  if (in.soil_built)
    if (!S.soil(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeGroundHeatFluxAndDerivNatural(h, s); })) return S.st;
  if (S.glacier(KELM_K_SOILTEMP))
    if (!S.run(KELM_K_SOILTEMP, [&](kELMErrorCode *s) { kELMComputeGroundHeatFluxGlacier(h, s); })) return S.st;

  if (!Phase2(S)) return S.st;
  S.hook(KELM_STAGE_URBAN_OUT);
  S.hook(KELM_STAGE_FLUXES_OUT);

  // BGC mode, bgc_s11 -> bgc_s13: VegStructUpdate on doalb steps (in place
  // of SatellitePhenology), then the column C/N/P balance.
  if (S.bgcOn()) {
    if (in.doalb)
      if (!S.soilBgc(KELM_K_BGC, [&] { BgcVegStructStage(e, NaturalBgcSurface(e), in); })) return S.st;
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcBalanceStage(e, NaturalBgcSurface(e), in); })) return S.st;
  }

  // Phenology then SurfaceAlbedo, at the end of the step and gated on doalb,
  // where ELM runs them (elm_driver.F90, the non-CN non-FATES branch).
  if (in.subgrid_built && in.doalb && !S.bgcOn()) {
    S.timerStart(KELM_TIMER_ECOSYSDYN);
    int m1, m2;
    double w1, w2;
    PhenologyWeights(in.month, in.day, m1, m2, w1, w2);
    if (!S.soil(KELM_K_NONE, [&](kELMErrorCode *s) {
          kELMComputeSatellitePhenologyNatural(h, m1, m2, w1, w2, s);
        })) return S.st;
    S.timerStop(KELM_TIMER_ECOSYSDYN);
  }
  if (dynPft) DynSubgridRestoreInactive(e);
  if (in.do_albedo) {
    S.timerStart(KELM_TIMER_SURFALB);
    if (!S.soil(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeSurfaceAlbedoNatural(h, s); })) return S.st;
    if (in.lake_built)
      if (!S.run(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeSurfaceAlbedoLake(h, s); })) return S.st;
    if (e.glacierSurfaceAllocated && e.numGlacierColumns > 0)
      if (!S.run(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeSurfaceAlbedoGlacier(h, s); })) return S.st;
    S.timerStop(KELM_TIMER_SURFALB);
    if (in.urban_built) {
      S.timerStart(KELM_TIMER_URBSURFALB);
      if (!S.run(KELM_K_NONE, [&](kELMErrorCode *s) { kELMComputeSurfaceAlbedoUrban(h, s); })) return S.st;
      S.timerStop(KELM_TIMER_URBSURFALB);
    }
  }

  // BGC: the precipitation running means, after the step (ELM's
  // UpdateAccVars, called after elm_drv when nstep > 0).
  if (S.bgcOn())
    if (!S.soilBgc(KELM_K_BGC, [&] { BgcStepEnd(e, NaturalBgcSurface(e), in); })) return S.st;
  return KELM_SUCCESS;
}

} // namespace KELM

extern "C" {

void kELMSetActiveKernels(kELMType elm, const int *active, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, active, status)) return;
  if (n != KELM_NKERNEL) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  auto on = [&](int k) { return active[k - 1] != 0; };
  // The lake kernels share one state; stepping a subset would leave the rest
  // at its cold start. They and the urban step read the per-cell
  // precipitation the soil kernels' shared metadata carries.
  const bool anyLake = on(KELM_K_LAKEFLUX) || on(KELM_K_LAKETEMP) || on(KELM_K_LAKEHYDRO);
  const bool allLake = on(KELM_K_LAKEFLUX) && on(KELM_K_LAKETEMP) && on(KELM_K_LAKEHYDRO);
  const bool anyUrb = on(KELM_K_URBANRAD) || on(KELM_K_URBANFLUX);
  const bool allUrb = on(KELM_K_URBANRAD) && on(KELM_K_URBANFLUX);
  elm->activeKernelsError = 0;
  if (anyLake && !allLake) elm->activeKernelsError = 1;
  else if (anyLake && !on(KELM_K_SOILTEMP)) elm->activeKernelsError = 2;
  else if (anyUrb && !allUrb) elm->activeKernelsError = 3;
  else if (anyUrb && !on(KELM_K_SOILTEMP)) elm->activeKernelsError = 4;
  else if (on(KELM_K_CH4) && !on(KELM_K_BGC)) elm->activeKernelsError = 5;
  if (elm->activeKernelsError != 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  bool any = false;
  for (int k = 0; k < n; ++k) {
    elm->activeKernels[k] = active[k] != 0 ? 1 : 0;
    any = any || active[k] != 0;
  }
  elm->anyKernelActive = any;
  *status = KELM_SUCCESS;
}

int kELMActiveKernelsError(kELMType elm) { return elm ? elm->activeKernelsError : 0; }

void kELMSetStepHook(kELMType elm, kELMStepHook hook, void *ctx) {
  if (elm == nullptr) return;
  elm->stepHook = hook;
  elm->stepHookCtx = ctx;
}

void kELMRunStep(kELMType elm, const kELMStepInputs *in, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, in, status)) return;
  try {
    *status = KELM::RunStep(*elm, elm, *in);
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

int kELMRunStepFailedKernel(kELMType elm) { return elm ? elm->stepFailedKernel : 0; }

void kELMPhenologyWeights(int month, int day, int *m1, int *m2, double *w1, double *w2) {
  KELM::PhenologyWeights(month, day, *m1, *m2, *w1, *w2);
}

} // extern "C"
