#ifndef KELM_H
#define KELM_H

/// @file kELM.h
/// Public C API for the kELM library.
///
/// All functions use an opaque handle (kELMType) and return an error code.
/// The handle represents the entire ELM model — state, parameters, scratch
/// memory, and configuration — not just the state data.
/// This header is safe to include from both C and C++ translation units and
/// from Fortran via iso_c_binding (see kelm_mod.F90).

#include <stddef.h>

#ifdef __cplusplus
#define KELM_EXTERN extern "C"
#else
#define KELM_EXTERN
#endif

/// Opaque handle to the kELM model object.
typedef struct _p_kELM *kELMType;

/// Error codes returned by all kELM functions.
typedef enum {
  KELM_SUCCESS              = 0,
  KELM_ERR_INVALID_ARGUMENT = 1,
  KELM_ERR_NOT_INITIALIZED  = 2,
  KELM_ERR_INTERNAL         = 3,
  KELM_ERR_SIZE_MISMATCH    = 4,
  KELM_ERR_BALANCE          = 5   /* kELMRunStep: a balance error over ELM's stop limit */
} kELMErrorCode;

/* ===================================================================
 *  One model step (src/main/kELMDriver.cpp; plan Stage 6.9, R2)
 * =================================================================== */

/// Kernel indices: the Fortran driver's K_* (kelmKernelMod), 1-based, in
/// the order its kernel_name list gives. KELM_K_NONE marks a call that is
/// not one of the switchable kernels (root stress, photosynthesis forcing,
/// ground heat flux, phenology, albedo).
enum {
  KELM_K_NONE = 0, KELM_K_CANHYDRO = 1, KELM_K_CANSUNSHADE = 2, KELM_K_SURFRAD = 3,
  KELM_K_URBANRAD = 4, KELM_K_CANTEMP = 5, KELM_K_BAREGRND = 6, KELM_K_CANFLUX = 7,
  KELM_K_URBANFLUX = 8, KELM_K_LAKEFLUX = 9, KELM_K_LAKETEMP = 10, KELM_K_SOILTEMP = 11,
  KELM_K_SOILFLUX = 12, KELM_K_SURFRUNOFF = 13, KELM_K_ROOTWATER = 14, KELM_K_SOILWATER = 15,
  KELM_K_LAKEHYDRO = 16, KELM_K_HYDRODRAIN = 17, KELM_K_SNOWWATER = 18, KELM_K_SNOWLAYERS = 19,
  KELM_K_WATERTABLE = 20, KELM_K_SNOWAGE = 21, KELM_K_BEGWATERBAL = 22, KELM_K_BALANCECHK = 23,
  KELM_K_DUST = 24, KELM_K_BGC = 25, KELM_K_CH4 = 26,
  KELM_NKERNEL = 26
};

/// Points in the step where kELMRunStep calls the step hook. The hook gets
/// one of the stage values, KELM_STAGE_WBAL_MARK + k after kernel k's water
/// budget mark, or KELM_STAGE_TIMER_START/STOP + t around timed phase t.
enum {
  KELM_STAGE_STATE_IN = 1,       ///< top of the kernels (ELM's canhydro_in)
  KELM_STAGE_URBAN_IN = 2,
  KELM_STAGE_SNOW_PRE = 3,
  KELM_STAGE_POST_CANHYDRO = 4,
  KELM_STAGE_SNOW_POST = 5,
  KELM_STAGE_POST_CANFLUX = 6,
  KELM_STAGE_URBAN_FLUX = 7,     ///< after the canopy and surface-flux kernels
  KELM_STAGE_PRE_SOILTEMP = 8,
  KELM_STAGE_PRE_SOILFLUX = 9,
  KELM_STAGE_PRE_INFIL = 10,
  KELM_STAGE_SOILWATER = 11,
  KELM_STAGE_URBAN_OUT = 12,     ///< after hydrology
  KELM_STAGE_FLUXES_OUT = 13,
  KELM_STAGE_WBAL_BEGIN = 14,
  KELM_STAGE_WBAL_MARK = 100,
  KELM_STAGE_TIMER_START = 200,
  KELM_STAGE_TIMER_STOP = 300
};

/// Timed phases, named as ELM's own timers (begwbal, canhydro, ...) so the
/// two models' timing files line up; the caller owns the names.
enum {
  KELM_TIMER_BEGWBAL = 0, KELM_TIMER_CANHYDRO = 1, KELM_TIMER_SURFRAD = 2, KELM_TIMER_BGP1 = 3,
  KELM_TIMER_BGFLUX = 4, KELM_TIMER_CANFLUX = 5, KELM_TIMER_UFLUX = 6, KELM_TIMER_BGPLAKE = 7,
  KELM_TIMER_SOILTEMPERATURE = 8, KELM_TIMER_BGP2 = 9, KELM_TIMER_HYDRO_NODRAIN = 10,
  KELM_TIMER_HYLAKE = 11, KELM_TIMER_HYDRO_DRAIN = 12, KELM_TIMER_BALCHK = 13,
  KELM_TIMER_ECOSYSDYN = 14, KELM_TIMER_SURFALB = 15, KELM_TIMER_URBSURFALB = 16,
  KELM_NTIMER = 17
};

/// What one step needs from its driver. Flags are 0/1. Doubles first, so
/// the layout is the same as a Fortran bind(C) type with the same order.
typedef struct {
  double dtime;           ///< step length [s]
  double declinp1;        ///< solar declination of the next radiation step [rad]
  double declin;          ///< solar declination of this step [rad]: ELM's declin, at get_curr_calday() (day length)
  double co2_ppmv;        ///< atmospheric CO2 for photosynthesis [ppmv]; unused after kELMSetCellCO2
  double dayspyr;         ///< days in the current year (BGC; ELM get_days_per_year)
  /// ELM's InitDaylength declinations (elm_initialize: the clock at init and
  /// one step before it), read on bgc_first_step only.
  double declin_init, declinm1_init;
  int nstep;              ///< step counter (photosynthesis t10 running mean)
  int month, day;         ///< date the step's satellite phenology is for
  int t10_period;         ///< steps in the 10-day running mean
  int doalb;              ///< ELM's doalb: phenology this step
  int do_albedo;          ///< doalb and albedo enabled: SurfaceAlbedo this step
  int do_photosynthesis;  ///< photosynthesis forcing this step
  int root_stress;        ///< root water stress (btran) is set up
  int soil_built;         ///< soil kernels' surface is built (ground heat flux)
  int subgrid_built;      ///< subgrid exists (phenology)
  int lake_built;         ///< lake surface is built
  int urban_built;        ///< urban surface is built
  /// ELM's clock as it reads during the step, i.e. the step's END (the
  /// date history stamps the step with): the BGC clock (BgcClock).
  int cal_year, cal_month, cal_day, cal_tod;
  int bgc_first_step;     ///< first step after initialization: ELM's UpdateDaylength skips it
} kELMStepInputs;

/// The step hook: called at each KELM_STAGE_* point with the context the
/// caller registered. NULL (the default) skips every hook point.
typedef void (*kELMStepHook)(int stage, void *ctx);

/// Switch kernels on (active[k-1] != 0 for kernel k, n == KELM_NKERNEL).
/// Refuses a set that cannot run (KELM_ERR_INVALID_ARGUMENT; the reason from
/// kELMActiveKernelsError): 1 lake kernels not all three, 2 lake without
/// soiltemp, 3 urbanrad/urbanflux not both, 4 urban without soiltemp,
/// 5 ch4 without bgc.
KELM_EXTERN void kELMSetActiveKernels(kELMType elm, const int *active, int n,
                                      kELMErrorCode *status);
KELM_EXTERN int kELMActiveKernelsError(kELMType elm);

/// Register (or, with NULL, remove) the step hook.
KELM_EXTERN void kELMSetStepHook(kELMType elm, kELMStepHook hook, void *ctx);

/// Run one model step: root stress, photosynthesis forcing, the kernels in
/// ELM's driver order, ground heat flux between the two kernel blocks,
/// then phenology and SurfaceAlbedo. On failure, kELMRunStepFailedKernel
/// says which kernel (KELM_K_*; KELM_K_NONE for the calls outside the
/// switchable set).
KELM_EXTERN void kELMRunStep(kELMType elm, const kELMStepInputs *in, kELMErrorCode *status);
KELM_EXTERN int kELMRunStepFailedKernel(kELMType elm);

/// ELM's balance checks (ColWaterBalanceCheck) in the last step, over the
/// active columns or patches of every surface. `check`: 0 errh2o, 1 errh2osno
/// [mm], 2 errsol, 3 errlon, 4 errseb, 5 errsoi_col [W/m2]. `largest`: the
/// largest |error|; `count`: how many exceed ELM's warning limit; `stop`: 1
/// when it exceeds the stop limit and nstep > 2, and then kELMRunStep has
/// returned KELM_ERR_BALANCE; `cell`: its 0-based cell and `text`: where it is and the terms ELM prints,
/// empty with no warning.
#define KELM_NBALANCE 6
KELM_EXTERN void kELMGetBalanceError(kELMType elm, int check, double *largest, int *count,
                                     int *stop, int *cell, char *text, int length,
                                     kELMErrorCode *status);

/// ELM's endrun conditions met in the last step's BGC stages (B7b), for the
/// host to abort on as ELM does: errors[0..2] natural columns whose C, N, P
/// balance error exceeds ELM's tolerance; errors[3] CH4 transport (sink over
/// source) and errors[4] CH4 conservation counts. All 0 in SP mode.
KELM_EXTERN void kELMGetBgcStepErrors(kELMType elm, int *errors, kELMErrorCode *status);

/// ELM's AD spinup enter/exit change of the pools, after a restart or finidat
/// written with `restart_spinup_state` has been set (and the surface file's
/// soil order and P pools pushed) and before the first step. The run's own
/// state is the `spinup_state` parameter. `mode`: 0 states equal, nothing
/// done; 1 left AD; 2 entered AD. KELM_ERR_INVALID_ARGUMENT for any other
/// pair (ELM endruns) and outside BGC mode.
KELM_EXTERN void kELMBgcSpinupTransition(kELMType elm, int restart_spinup_state, int *mode,
                                         kELMErrorCode *status);

/// BGC parameters, one at a time, by ELM's in-memory name (B7c; after
/// kELMAllocateBgc): `phen%crit_dayl`, `vp%leafcn` (by PFT, 0:mxpft),
/// `soc%smax` (by soil order, 0:nsoilorder), `share%Q10_hr`, ... The list is
/// biogeochem/BgcParamsByName.cpp. Logicals and integers pass as doubles.
/// KELM_ERR_INVALID_ARGUMENT for an unknown name, KELM_ERR_SIZE_MISMATCH for
/// a wrong count.
KELM_EXTERN void kELMSetBgcParam(kELMType elm, const char *name, const double *values, int n,
                                 kELMErrorCode *status);
/// After the last kELMSetBgcParam: the settings ELM derives (decomp cascade flags).
KELM_EXTERN void kELMFinishBgcParams(kELMType elm, kELMErrorCode *status);
/// The BGC host streams of the step, per owned cell (kELMAllocateCells
/// order), before kELMRunStep (B7d): N and P deposition [g/m2/s] (ELM's
/// forc_ndep_grc/forc_pdep_grc, the stream's yearly value over the year's
/// seconds), population density [counts/km2] and lightning
/// [flashes/km2/hr] (FireMod forc_hdm/forc_lnfm). Each natural column takes
/// its cell's. Kept until the next call.
KELM_EXTERN void kELMSetBgcCellForcing(kELMType elm, const double *ndep, const double *pdep,
                                       const double *hdm, const double *lnfm, int ncell,
                                       kELMErrorCode *status);

/// Atmospheric CO2 per owned cell [ppmv] (kELMAllocateCells order), as ELM's
/// co2_type = 'diagnostic' takes it from the coupler. The first call makes
/// photosynthesis read these values instead of kELMStepInputs.co2_ppmv; kept
/// until the next call. Not restarted: call it before every kELMRunStep.
KELM_EXTERN void kELMSetCellCO2(kELMType elm, const double *co2_ppmv, int ncell,
                                kELMErrorCode *status);

/// Transient land use (ELM flanduse_timeseries, dynpftFileMod): the natural
/// patches' weights on their column in the two years bracketing the date, as
/// fractions, by natural patch. The first call turns the feature on: every
/// kELMRunStep then starts by interpolating the weights to its cal_* clock.
/// Call it again when the bracketing years change. The weights in force
/// before the first step (kELMSetWtcol) must be those of the clock at init
/// (kELMInterpDynPftWeights). With BGC, call it after
/// kELMAllocateBgc and follow it with kELMSetDynPftBgcForcing. With crop, call it
/// after kELMAllocateCrop too and see kELMSetDynCropWeights.
KELM_EXTERN void kELMSetDynPftSlices(kELMType elm, const double *lower, const double *upper,
                                     int np, kELMErrorCode *status);

/// BGC with transient land use, by natural column: the column's weight on its
/// gridcell, and the year's wood harvest, the sum of ELM's five harvest types
/// [1/yr] (0 where ELM has do_cn_harvest false). Call it before the first
/// step and when the harvest year changes; not restarted.
KELM_EXTERN void kELMSetDynPftBgcForcing(kELMType elm, const double *wtgcell, const double *harvest_rate,
                                         int nc, kELMErrorCode *status);

/// Transient crop areas (ELM dyncropFileMod), with prognostic crop and after
/// kELMSetDynPftSlices: the natural and crop columns' weights on their
/// gridcell, by packed column. The first call, once both surfaces and the
/// history landunit weights are seeded, sets the weights in force; after a
/// later one the next kELMRunStep moves to the new weights and conserves
/// water, heat, C, N and P. The caller refreshes what else depends on them
/// (kELMHistorySetCropWeights, kELMSetCropLandunits, kELMSetCropPhenologyInputs).
KELM_EXTERN void kELMSetDynCropWeights(kELMType elm, const double *wt_nat, int nnat,
                                       const double *wt_crop, int ncrop, kELMErrorCode *status);

/// The natural columns' weights in force. After a restart read they are the
/// file's, and kELMSetDynCropWeights must repeat them.
KELM_EXTERN void kELMGetDynCropNaturalWeight(kELMType elm, double *wt_nat, int nnat,
                                             kELMErrorCode *status);

/// The mean weights over the open history record: the natural and the crop
/// columns' on the gridcell, and the crop columns' on their landunit.
KELM_EXTERN void kELMGetDynCropHistWeights(kELMType elm, double *wt_nat, int nnat, double *wt_crop,
                                           double *wtlunit, int ncrop, kELMErrorCode *status);

/// The weights kELMRunStep would form from two slices for a clock reading
/// (365-day calendar), on host arrays; needs no model handle.
KELM_EXTERN void kELMInterpDynPftWeights(const double *lower, const double *upper, int n,
                                         int month, int day, int tod, double *wt,
                                         kELMErrorCode *status);

/// The natural patches' weights now (mean == 0), or their mean over the
/// history interval so far (mean != 0; the current ones before its first step).
KELM_EXTERN void kELMGetDynPftWeights(kELMType elm, int mean, double *wt, int np,
                                      kELMErrorCode *status);

/// Satellite phenology's monthly weights for a date (0-based months), as
/// kELMRunStep forms them. For checks and drivers that need them alone.
KELM_EXTERN void kELMPhenologyWeights(int month, int day, int *m1, int *m2, double *w1,
                                      double *w2);

/* ===================================================================
 *  Lifecycle
 * =================================================================== */

/// Create an kELM model object.
///
/// @param[in]  numNaturalColumns  Number of natural soil/crop columns (>0)
/// @param[in]  numNaturalPatches  Number of natural patches (>0)
/// @param[in]  numUrbanLandunits  Number of urban landunits (>=0)
/// @param[out] elm                Opaque handle (allocated on success)
/// @param[out] status             Error code
KELM_EXTERN void kELMCreate(int numNaturalColumns, int numNaturalPatches,
                              int numUrbanLandunits,
                              kELMType *elm, kELMErrorCode *status);

/// Destroy an kELM model object and release all memory.
///
/// @param[in,out] elm     Opaque handle (set to NULL on success)
/// @param[out]    status  Error code
KELM_EXTERN void kELMDestroy(kELMType *elm, kELMErrorCode *status);

/* ===================================================================
 *  Kokkos utilities
 * =================================================================== */

/// Initialize the Kokkos runtime.  Must be called before kELMCreate.
KELM_EXTERN void kELMKokkosInitialize(void);

/// Finalize the Kokkos runtime.  Must be called after kELMDestroy.
KELM_EXTERN void kELMKokkosFinalize(void);

/// Print the Kokkos configuration to stdout.
KELM_EXTERN void kELMKokkosPrintConfiguration(void);

/// Wait for all outstanding Kokkos work. Kernels launch asynchronously on a
/// GPU, so a host timer around a C API call measures only the launch unless
/// it is fenced on both sides (perf driver, plan Stage 6.8).
KELM_EXTERN void kELMKokkosFence(void);

/// Turn on the C++ timers (src/utils/Timers.h) at `level`; 0 leaves them
/// off. `fcomm` is a Fortran MPI communicator handle. GPTL must already be
/// initialised (the E3SM driver does it). Returns 1 if the timers are on,
/// 0 if they stay off (level 0, no Pacer in this build, or GPTL not up).
KELM_EXTERN int kELMTimersInitialize(int fcomm, int level);

/// Turn the C++ timers off.
KELM_EXTERN void kELMTimersFinalize(void);

/// Query whether the library was compiled with LayoutRight.
KELM_EXTERN int kELMKokkosIsLayoutRight(void);

/// Query whether the library was compiled with LayoutLeft.
KELM_EXTERN int kELMKokkosIsLayoutLeft(void);

/* ===================================================================
 *  Setters — Column-level inputs (natural vegetation)
 *
 *  1-D setters: kELMSet<Field>(elm, values, length, &status)
 *     values = double* or int* array of length numNaturalColumns
 *  2-D setters: kELMSet<Field>(elm, values, size, &status)
 *     values = double* array of size[0]*size[1] in configured layout
 *     size   = int[2] = {numNaturalColumns, numBands_or_numLayers}
 * =================================================================== */

/// Set negative snow layer count (C,) int.
KELM_EXTERN void kELMSetSnl(kELMType elm, const int *values, int length,
                              kELMErrorCode *status);

/// Set snow depth [m] (C,).
KELM_EXTERN void kELMSetSnowDepth(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status);

/// Set snow cover fraction [0–1] (C,).
KELM_EXTERN void kELMSetFracSno(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set aerosol deposition from the atmosphere (C,14), ELM's forc_aer_grc
/// order: BC phidry/phodry/phiwet, OC phidry/phodry/phiwet, then dust
/// wet1/dry1..wet4/dry4. Consumed by AerosolFluxes inside SnowWater.
KELM_EXTERN void kELMSetForcAer(kELMType elm, const double *values,
                                  const int size[2], kELMErrorCode *status);

/// Set ground albedo, direct (C,2).
KELM_EXTERN void kELMSetAlbgrd(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set ground albedo, diffuse (C,2).
KELM_EXTERN void kELMSetAlbgri(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set soil albedo, direct (C,2).
KELM_EXTERN void kELMSetAlbsod(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set soil albedo, diffuse (C,2).
KELM_EXTERN void kELMSetAlbsoi(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set snow albedo (direct) for history (C,2).
KELM_EXTERN void kELMSetAlbsndHst(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set snow albedo (diffuse) for history (C,2).
KELM_EXTERN void kELMSetAlbsniHst(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set SNICAR direct VIS absorption (C, NLEVSNO+1).
/// Push the pure-snow SNICAR Mie tables. Each array is
/// (NUMRAD_SNW=5, IDX_MIE_SNW_MX=1471) in C order.
/// Snow-dimensioned state, (C, NLEVSNO), ELM-ordered input (slot NLEVSNO-1
/// soil-adjacent); flipped to the H7 convention internally.
/// Snow-dimensioned state read back in ELM order (slot NLEVSNO-1
/// soil-adjacent), the inverse of the matching setters.
KELM_EXTERN void kELMGetTSoisnoSno(kELMType elm, double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetH2osoiLiqSno(kELMType elm, double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetH2osoiIceSno(kELMType elm, double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetDzSno(kELMType elm, double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetSnwRds(kELMType elm, double *values,
    const int size[2], kELMErrorCode *status);

KELM_EXTERN void kELMSetTSoisnoSno(kELMType elm, const double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiLiqSno(kELMType elm, const double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiIceSno(kELMType elm, const double *values,
    const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetDzSno(kELMType elm, const double *values,
    const int size[2], kELMErrorCode *status);
/// ELM-ordered and NOT flipped -- see the note at the implementation.
KELM_EXTERN void kELMSetQflxSnofrzLyr(kELMType elm, const double *values,
    const int size[2], kELMErrorCode *status);

/// Push the eight aerosol species' Mie tables, each (NAER_SNW, NUMRAD_SNW).
/// Must follow kELMSetSnicarOptics, which allocates the table struct.
KELM_EXTERN void kELMSetSnicarAerosolOptics(kELMType elm,
                                              const double *ss_alb_aer,
                                              const double *asm_prm_aer,
                                              const double *ext_cff_aer,
                                              kELMErrorCode *status);

/// ELM's MODAL_AER treatment of BC and OC in snow: 0 off (default), 1 on.
KELM_EXTERN void kELMSetModalAer(kELMType elm, int on, kELMErrorCode *status);

/// MODAL_AER: absorption enhancement of BC inside ice grains, (8 grain sizes,
/// 5 bands) in C order. Must follow kELMSetSnicarOptics.
KELM_EXTERN void kELMSetSnicarBcEnhancement(kELMType elm, const double *bcint_enh,
                                             kELMErrorCode *status);

KELM_EXTERN void kELMSetSnicarOptics(kELMType elm,
    const double *ss_alb_drc, const double *asm_prm_drc,
    const double *ext_cff_drc, const double *ss_alb_dfs,
    const double *asm_prm_dfs, const double *ext_cff_dfs,
    kELMErrorCode *status);

/// Push the snow grain-aging best-fit tables. Each array is
/// (IDX_T_MAX=11, IDX_TGRD_MAX=31, IDX_RHOS_MAX=8) in C order.
KELM_EXTERN void kELMSetSnowAgeTables(kELMType elm, const double *tau,
    const double *kappa, const double *drdt0, kELMErrorCode *status);

/// Advance snow grain radius. A no-op until both SNICAR tables are pushed.
KELM_EXTERN void kELMSnowAgeGrainNatural(kELMType elm,
                                           kELMErrorCode *status);

KELM_EXTERN void kELMSetFlxAbsdv(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status);

/// Set SNICAR direct NIR absorption (C, NLEVSNO+1).
KELM_EXTERN void kELMSetFlxAbsdn(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status);

/// Set SNICAR diffuse VIS absorption (C, NLEVSNO+1).
KELM_EXTERN void kELMSetFlxAbsiv(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status);

/// Set SNICAR diffuse NIR absorption (C, NLEVSNO+1).
KELM_EXTERN void kELMSetFlxAbsin(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status);

/* ===================================================================
 *  Setters — Patch-level inputs (natural vegetation)
 * =================================================================== */

/// Set patch→column mapping (P,) int (0-based).
KELM_EXTERN void kELMSetPatchColumn(kELMType elm, const int *values,
                                      int length, kELMErrorCode *status);

/// Set direct beam radiation [W/m²] (P,2).
KELM_EXTERN void kELMSetForcSolad(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set diffuse radiation [W/m²] (P,2).
KELM_EXTERN void kELMSetForcSolai(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set surface albedo, direct (P,2).
KELM_EXTERN void kELMSetAlbd(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set surface albedo, diffuse (P,2).
KELM_EXTERN void kELMSetAlbi(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set canopy absorbed fraction, direct (P,2).
KELM_EXTERN void kELMSetFabd(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set canopy absorbed fraction, diffuse (P,2).
KELM_EXTERN void kELMSetFabi(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set below-canopy direct/direct transmission (P,2).
KELM_EXTERN void kELMSetFtdd(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set below-canopy diffuse/direct transmission (P,2).
KELM_EXTERN void kELMSetFtid(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set below-canopy diffuse/diffuse transmission (P,2).
KELM_EXTERN void kELMSetFtii(kELMType elm, const double *values,
                               const int size[2], kELMErrorCode *status);

/// Set effective leaf area index (P,).
KELM_EXTERN void kELMSetElai(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set sunlit canopy fraction [0–1] (P,).
KELM_EXTERN void kELMSetFsun(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — Patch-level outputs (natural vegetation)
 *
 *  1-D getters: kELMGet<Field>(elm, values, length, &status)
 *     values = double* buffer of length numNaturalPatches
 *  2-D getters: kELMGet<Field>(elm, values, size, &status)
 *     values = double* buffer of size[0]*size[1]
 *     size   = int[2] = {numNaturalPatches, numLayers}
 * =================================================================== */

/// Get total absorbed solar [W/m²] (P,).
KELM_EXTERN void kELMGetFsa(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get reflected solar [W/m²] (P,).
KELM_EXTERN void kELMGetFsr(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get absorbed by vegetation [W/m²] (P,).
KELM_EXTERN void kELMGetSabv(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/// Get absorbed by ground [W/m²] (P,).
KELM_EXTERN void kELMGetSabg(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/// Get absorbed by soil [W/m²] (P,).
KELM_EXTERN void kELMGetSabgSoil(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/// Get absorbed by snow [W/m²] (P,).
KELM_EXTERN void kELMGetSabgSnow(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/// Get penetrating top soisno layer [W/m²] (P,).
KELM_EXTERN void kELMGetSabgPen(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get rural absorbed solar [W/m²] (P,).
KELM_EXTERN void kELMGetFsaR(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/// Get sunlit canopy fraction [0–1] (P,).
KELM_EXTERN void kELMGetFsun(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/// Get per-layer absorption [W/m²] (P, NLEVSNO+1).
KELM_EXTERN void kELMGetSabgLyr(kELMType elm, double *values,
                                  const int size[2], kELMErrorCode *status);

/// Get PAR absorbed by vegetation [W/m²] (P,).
KELM_EXTERN void kELMGetParveg(kELMType elm, double *values, int length,
                                 kELMErrorCode *status);

/// Get reflected direct VIS [W/m²] (P,).
KELM_EXTERN void kELMGetFsrVisD(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get reflected diffuse VIS [W/m²] (P,).
KELM_EXTERN void kELMGetFsrVisI(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get reflected direct NIR [W/m²] (P,).
KELM_EXTERN void kELMGetFsrNirD(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get reflected diffuse NIR [W/m²] (P,).
KELM_EXTERN void kELMGetFsrNirI(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get incident direct VIS [W/m²] (P,).
KELM_EXTERN void kELMGetFsdsVisD(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/// Get incident diffuse VIS [W/m²] (P,).
KELM_EXTERN void kELMGetFsdsVisI(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/// Get incident direct NIR [W/m²] (P,).
KELM_EXTERN void kELMGetFsdsNirD(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/// Get incident diffuse NIR [W/m²] (P,).
KELM_EXTERN void kELMGetFsdsNirI(kELMType elm, double *values, int length,
                                   kELMErrorCode *status);

/* ===================================================================
 *  Getters — Column-level outputs (natural vegetation)
 * =================================================================== */

/// Get sub-surface absorbed SW fraction (C,).
KELM_EXTERN void kELMGetSubSurfAbsSW(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — Urban landunit inputs
 *
 *  All urban setters use numUrbanLandunits as the leading dimension.
 *  1-D setters: kELMSetUrban<Field>(elm, values, length, &status)
 *     values = double* array of length numUrbanLandunits
 *  2-D setters: kELMSetUrban<Field>(elm, values, size, &status)
 *     values = double* array of size[0]*size[1] in configured layout
 *     size   = int[2] = {numUrbanLandunits, NUMRAD}
 * =================================================================== */

// --- Canyon geometry ---

/// Set canyon height-to-width ratio (L,).
KELM_EXTERN void kELMSetUrbanCanyonHWR(kELMType elm, const double *values,
                                         int length, kELMErrorCode *status);

/// Set fraction of road that is pervious [0–1] (L,).
KELM_EXTERN void kELMSetUrbanWtRoadPerv(kELMType elm, const double *values,
                                          int length, kELMErrorCode *status);

// --- View factors ---

/// Set view factor: sky from road (L,).
KELM_EXTERN void kELMSetUrbanViewFactorSR(kELMType elm,
                                            const double *values, int length,
                                            kELMErrorCode *status);

/// Set view factor: sky from wall (L,).
KELM_EXTERN void kELMSetUrbanViewFactorSW(kELMType elm,
                                            const double *values, int length,
                                            kELMErrorCode *status);

/// Set view factor: wall from road (L,).
KELM_EXTERN void kELMSetUrbanViewFactorWR(kELMType elm,
                                            const double *values, int length,
                                            kELMErrorCode *status);

/// Set view factor: road from wall (L,).
KELM_EXTERN void kELMSetUrbanViewFactorRW(kELMType elm,
                                            const double *values, int length,
                                            kELMErrorCode *status);

/// Set view factor: other wall from wall (L,).
KELM_EXTERN void kELMSetUrbanViewFactorWW(kELMType elm,
                                            const double *values, int length,
                                            kELMErrorCode *status);

// --- Emissivities ---

/// Set roof emissivity (L,).
KELM_EXTERN void kELMSetUrbanEmissivityRoof(kELMType elm,
                                              const double *values, int length,
                                              kELMErrorCode *status);

/// Set wall emissivity (sets both sunlit and shaded walls) (L,).
KELM_EXTERN void kELMSetUrbanEmissivityWall(kELMType elm,
                                              const double *values, int length,
                                              kELMErrorCode *status);

/// Set impervious road emissivity (L,).
KELM_EXTERN void kELMSetUrbanEmissivityImpRoad(kELMType elm,
                                                 const double *values,
                                                 int length,
                                                 kELMErrorCode *status);

/// Set pervious road emissivity (L,).
KELM_EXTERN void kELMSetUrbanEmissivityPerRoad(kELMType elm,
                                                 const double *values,
                                                 int length,
                                                 kELMErrorCode *status);

// --- Surface temperatures ---

/// Set roof surface temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTempRoof(kELMType elm, const double *values,
                                        int length, kELMErrorCode *status);

/// Set sunlit wall surface temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTempSunWall(kELMType elm, const double *values,
                                           int length, kELMErrorCode *status);

/// Set shaded wall surface temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTempShadeWall(kELMType elm,
                                             const double *values, int length,
                                             kELMErrorCode *status);

/// Set impervious road surface temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTempImpRoad(kELMType elm, const double *values,
                                           int length, kELMErrorCode *status);

/// Set pervious road surface temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTempPerRoad(kELMType elm, const double *values,
                                           int length, kELMErrorCode *status);

// --- Atmospheric forcing ---

/// Set downwelling longwave [W/m²] (L,).
KELM_EXTERN void kELMSetUrbanForcLwDown(kELMType elm, const double *values,
                                          int length, kELMErrorCode *status);

/// Set direct beam solar [W/m²] (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanForcSolad(kELMType elm, const double *values,
                                         const int size[2],
                                         kELMErrorCode *status);

/// Set diffuse solar [W/m²] (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanForcSolai(kELMType elm, const double *values,
                                         const int size[2],
                                         kELMErrorCode *status);

// --- SW absorption: roof ---

/// Set roof direct SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDirRoof(kELMType elm, const double *values,
                                           const int size[2],
                                           kELMErrorCode *status);

/// Set roof diffuse SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDifRoof(kELMType elm, const double *values,
                                           const int size[2],
                                           kELMErrorCode *status);

// --- SW absorption: sunlit wall ---

/// Set sunlit wall direct SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDirSunWall(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

/// Set sunlit wall diffuse SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDifSunWall(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

// --- SW absorption: shaded wall ---

/// Set shaded wall direct SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDirShadeWall(kELMType elm,
                                                const double *values,
                                                const int size[2],
                                                kELMErrorCode *status);

/// Set shaded wall diffuse SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDifShadeWall(kELMType elm,
                                                const double *values,
                                                const int size[2],
                                                kELMErrorCode *status);

// --- SW absorption: impervious road ---

/// Set impervious road direct SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDirImpRoad(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

/// Set impervious road diffuse SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDifImpRoad(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

// --- SW absorption: pervious road ---

/// Set pervious road direct SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDirPerRoad(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

/// Set pervious road diffuse SW absorption (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanSabsDifPerRoad(kELMType elm,
                                              const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

// --- Snow fractions ---

/// Set roof snow fraction [0–1] (L,).
KELM_EXTERN void kELMSetUrbanFracSnoRoof(kELMType elm, const double *values,
                                           int length, kELMErrorCode *status);

/// Set impervious road snow fraction [0–1] (L,).
KELM_EXTERN void kELMSetUrbanFracSnoImpRoad(kELMType elm,
                                              const double *values, int length,
                                              kELMErrorCode *status);

/// Set pervious road snow fraction [0–1] (L,).
KELM_EXTERN void kELMSetUrbanFracSnoPerRoad(kELMType elm,
                                              const double *values, int length,
                                              kELMErrorCode *status);

/* ===================================================================
 *  Getters — Urban landunit outputs
 *
 *  All urban getters use numUrbanLandunits as the leading dimension.
 *  1-D getters: kELMGetUrban<Field>(elm, values, length, &status)
 *     values = double* buffer of length numUrbanLandunits
 * =================================================================== */

// --- Net longwave per surface ---

/// Get roof net longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanNetLwRoof(kELMType elm, double *values,
                                         int length, kELMErrorCode *status);

/// Get sunlit wall net longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanNetLwSunWall(kELMType elm, double *values,
                                            int length, kELMErrorCode *status);

/// Get shaded wall net longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanNetLwShadeWall(kELMType elm, double *values,
                                              int length,
                                              kELMErrorCode *status);

/// Get impervious road net longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanNetLwImpRoad(kELMType elm, double *values,
                                            int length, kELMErrorCode *status);

/// Get pervious road net longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanNetLwPerRoad(kELMType elm, double *values,
                                            int length, kELMErrorCode *status);

// --- Upward longwave per surface ---

/// Get roof upward longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanUpLwRoof(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get sunlit wall upward longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanUpLwSunWall(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get shaded wall upward longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanUpLwShadeWall(kELMType elm, double *values,
                                             int length,
                                             kELMErrorCode *status);

/// Get impervious road upward longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanUpLwImpRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get pervious road upward longwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanUpLwPerRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

// --- Absorbed shortwave per surface ---

/// Get roof absorbed shortwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanSabgRoof(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get sunlit wall absorbed shortwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanSabgSunWall(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get shaded wall absorbed shortwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanSabgShadeWall(kELMType elm, double *values,
                                             int length,
                                             kELMErrorCode *status);

/// Get impervious road absorbed shortwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanSabgImpRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get pervious road absorbed shortwave [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanSabgPerRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

// --- Total absorbed solar per surface ---

/// Get roof total absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaRoof(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get sunlit wall total absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaSunWall(kELMType elm, double *values,
                                          int length, kELMErrorCode *status);

/// Get shaded wall total absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaShadeWall(kELMType elm, double *values,
                                            int length,
                                            kELMErrorCode *status);

/// Get impervious road total absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaImpRoad(kELMType elm, double *values,
                                          int length, kELMErrorCode *status);

/// Get pervious road total absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaPerRoad(kELMType elm, double *values,
                                          int length, kELMErrorCode *status);

// --- Urban-specific absorbed solar per surface ---

/// Get roof urban-specific absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaURoof(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get sunlit wall urban-specific absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaUSunWall(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get shaded wall urban-specific absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaUShadeWall(kELMType elm, double *values,
                                             int length,
                                             kELMErrorCode *status);

/// Get impervious road urban-specific absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaUImpRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/// Get pervious road urban-specific absorbed solar [W/m²] (L,).
KELM_EXTERN void kELMGetUrbanFsaUPerRoad(kELMType elm, double *values,
                                           int length, kELMErrorCode *status);

/* ===================================================================
 *  Physics (added incrementally per phase)
 * =================================================================== */

/// Run the SurfaceRadiation kernel over all natural-vegetation patches.
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
KELM_EXTERN void kELMComputeSurfaceRadiation(kELMType elm,
                                               kELMErrorCode *status);

/// Run the UrbanRadiation kernel (LW + SW) over all urban landunits.
/// Inputs must be set via the urban setter API before calling this function.
/// Results are retrieved via the urban getter API after this function returns.
KELM_EXTERN void kELMComputeUrbanRadiation(kELMType elm,
                                              kELMErrorCode *status);

/// Run the UrbanFluxes kernel over all urban landunits.
KELM_EXTERN void kELMComputeUrbanFluxes(kELMType elm,
                                           kELMErrorCode *status);

/* ===================================================================
 *  UrbanAlbedo (plan Stage 6.7, U3)
 *
 *  Surface-indexed: `surf` is 0 roof, 1 sunlit wall, 2 shaded wall,
 *  3 impervious road, 4 pervious road (Topology.h SURF_*); `beam` is
 *  0 direct, 1 diffuse. 2-D arrays are (numUrbanLandunits, NUMRAD),
 *  column-major, as the other urban 2-D setters.
 * =================================================================== */

/// Run UrbanAlbedo over all urban landunits. Writes the per-surface
/// absorption factors UrbanRadiation reads (sabsDir/sabsDif).
KELM_EXTERN void kELMComputeUrbanAlbedo(kELMType elm,
                                          kELMErrorCode *status);

/// Set the next-step cosine of the solar zenith angle per landunit (L,).
KELM_EXTERN void kELMSetUrbanCoszen(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set a surface's ground humidity qg [kg/kg] (L,), UrbanFluxes' input.
KELM_EXTERN void kELMSetUrbanQg(kELMType elm, int surf,
                                  const double *values, int length,
                                  kELMErrorCode *status);

/// Set a surface's dqg/dT [1/K] (L,), UrbanFluxes' input.
KELM_EXTERN void kELMSetUrbanDqgdT(kELMType elm, int surf,
                                     const double *values, int length,
                                     kELMErrorCode *status);

/// Set the pervious road's soilalpha_u [-] (L,), UrbanFluxes' input.
KELM_EXTERN void kELMSetUrbanSoilalphaU(kELMType elm, const double *values,
                                          int length, kELMErrorCode *status);

/// Set a surface's snow mass [mm] (L,). Roof and roads only.
KELM_EXTERN void kELMSetUrbanH2osno(kELMType elm, int surf,
                                      const double *values, int length,
                                      kELMErrorCode *status);

/// Set a surface's snow-free albedo (L, NUMRAD).
KELM_EXTERN void kELMSetUrbanBaseAlbedo(kELMType elm, int surf, int beam,
                                          const double *values,
                                          const int size[2],
                                          kELMErrorCode *status);

/// Get a surface's absorbed solar per unit incident flux (L, NUMRAD).
KELM_EXTERN void kELMGetUrbanSabs(kELMType elm, int surf, int beam,
                                    double *values, const int size[2],
                                    kELMErrorCode *status);

/// Get a surface's column ground albedo, ELM albgrd/albgri (L, NUMRAD).
KELM_EXTERN void kELMGetUrbanGrndAlbedo(kELMType elm, int surf, int beam,
                                          double *values, const int size[2],
                                          kELMErrorCode *status);

/// Get a surface's patch albedo, ELM albd/albi (L, NUMRAD).
KELM_EXTERN void kELMGetUrbanSurfAlbedo(kELMType elm, int surf, int beam,
                                          double *values, const int size[2],
                                          kELMErrorCode *status);

/* ===================================================================
 *  Setters — UrbanFluxes inputs (landunit-level)
 * =================================================================== */

/// Set urban air temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanForcT(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set urban potential temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanForcTh(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set urban specific humidity [kg/kg] (L,).
KELM_EXTERN void kELMSetUrbanForcQ(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set urban surface pressure [Pa] (L,).
KELM_EXTERN void kELMSetUrbanForcPbot(kELMType elm, const double *values,
                                        int length, kELMErrorCode *status);

/// Set urban air density [kg/m^3] (L,).
KELM_EXTERN void kELMSetUrbanForcRho(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Set urban zonal wind [m/s] (L,).
KELM_EXTERN void kELMSetUrbanForcU(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set urban meridional wind [m/s] (L,).
KELM_EXTERN void kELMSetUrbanForcV(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set urban wind measurement height [m] (L,).
KELM_EXTERN void kELMSetUrbanForcHgtU(kELMType elm, const double *values,
                                        int length, kELMErrorCode *status);

/// Set urban temperature measurement height [m] (L,).
KELM_EXTERN void kELMSetUrbanForcHgtT(kELMType elm, const double *values,
                                        int length, kELMErrorCode *status);

/// Set urban roughness length [m] (L,).
KELM_EXTERN void kELMSetUrbanZ0Town(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set urban displacement height [m] (L,).
KELM_EXTERN void kELMSetUrbanZDTown(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set roof height [m] (L,).
KELM_EXTERN void kELMSetUrbanHtRoof(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set roof area fraction [-] (L,).
KELM_EXTERN void kELMSetUrbanWtRoof(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set canyon wind measurement height [m] (L,).
KELM_EXTERN void kELMSetUrbanWindHgtCanyon(kELMType elm, const double *values,
                                             int length, kELMErrorCode *status);

/// Set roof wet fraction [-] (L,).
KELM_EXTERN void kELMSetUrbanFwetRoof(kELMType elm, const double *values,
                                        int length, kELMErrorCode *status);

/// Set impervious road wet fraction [-] (L,).
KELM_EXTERN void kELMSetUrbanFwetImproad(kELMType elm, const double *values,
                                           int length, kELMErrorCode *status);

/// Set canyon air temperature [K] (L,).
KELM_EXTERN void kELMSetUrbanTaf(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set canyon air specific humidity [kg/kg] (L,).
KELM_EXTERN void kELMSetUrbanQaf(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — UrbanFluxes outputs (landunit-level)
 * =================================================================== */

/// Get canyon air temperature [K] (L,).
KELM_EXTERN void kELMGetUrbanTaf(kELMType elm, double *values,
                                   int length, kELMErrorCode *status);

/// Get canyon air specific humidity [kg/kg] (L,).
KELM_EXTERN void kELMGetUrbanQaf(kELMType elm, double *values,
                                   int length, kELMErrorCode *status);

/// Get urban friction velocity [m/s] (L,).
KELM_EXTERN void kELMGetUrbanUstar(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

// --- Per-surface flux derivatives ---

/// Get roof cgrnds [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndsRoof(kELMType elm, double *values,
                                          int length, kELMErrorCode *status);

/// Get roof cgrndl [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndlRoof(kELMType elm, double *values,
                                          int length, kELMErrorCode *status);

/// Get sunlit wall cgrnds [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndsSunWall(kELMType elm, double *values,
                                             int length, kELMErrorCode *status);

/// Get shaded wall cgrnds [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndsShadeWall(kELMType elm, double *values,
                                               int length, kELMErrorCode *status);

/// Get impervious road cgrnds [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndsImpRoad(kELMType elm, double *values,
                                             int length, kELMErrorCode *status);

/// Get pervious road cgrnds [W/m^2/K] (L,).
KELM_EXTERN void kELMGetUrbanCgrndsPerRoad(kELMType elm, double *values,
                                             int length, kELMErrorCode *status);

// --- Per-surface sensible heat flux ---

/// Get roof sensible heat [W/m^2] (L,).
KELM_EXTERN void kELMGetUrbanEflxShGrndRoof(kELMType elm, double *values,
                                              int length, kELMErrorCode *status);

/// Get sunlit wall sensible heat [W/m^2] (L,).
KELM_EXTERN void kELMGetUrbanEflxShGrndSunWall(kELMType elm, double *values,
                                                 int length, kELMErrorCode *status);

/// Get shaded wall sensible heat [W/m^2] (L,).
KELM_EXTERN void kELMGetUrbanEflxShGrndShadeWall(kELMType elm, double *values,
                                                   int length, kELMErrorCode *status);

/// Get impervious road sensible heat [W/m^2] (L,).
KELM_EXTERN void kELMGetUrbanEflxShGrndImpRoad(kELMType elm, double *values,
                                                 int length, kELMErrorCode *status);

/// Get pervious road sensible heat [W/m^2] (L,).
KELM_EXTERN void kELMGetUrbanEflxShGrndPerRoad(kELMType elm, double *values,
                                                 int length, kELMErrorCode *status);

// --- Per-surface evaporation ---

/// Get roof soil evaporation [mm/s] (L,).
KELM_EXTERN void kELMGetUrbanQflxEvapSoilRoof(kELMType elm, double *values,
                                                int length, kELMErrorCode *status);

/// Get pervious road soil evaporation [mm/s] (L,).
KELM_EXTERN void kELMGetUrbanQflxEvapSoilPerRoad(kELMType elm, double *values,
                                                   int length, kELMErrorCode *status);

/// Get pervious road transpiration [mm/s] (L,).
KELM_EXTERN void kELMGetUrbanQflxTranEvapPerRoad(kELMType elm, double *values,
                                                   int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyHydrology column-level inputs (natural vegetation)
 * =================================================================== */

/// Set snow water equivalent [mm] (C,).
KELM_EXTERN void kELMSetH2osno(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set integrated snowfall [mm] (C,).
KELM_EXTERN void kELMSetIntSnow(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set effective snow cover fraction [0–1] (C,).
KELM_EXTERN void kELMSetFracSnoEff(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set surface water depth [mm] (C,).
KELM_EXTERN void kELMSetH2osfc(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set microtopography standard deviation [m] (C,).
KELM_EXTERN void kELMSetMicroSigma(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set SCA shape parameter n_melt (C,).
KELM_EXTERN void kELMSetNMelt(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set ground temperature [K] (C,).
KELM_EXTERN void kELMSetTGrnd(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set cap-snow flag (0/1) (C,) int.
KELM_EXTERN void kELMSetDoCapsnow(kELMType elm, const int *values,
                                    int length, kELMErrorCode *status);

/// Set snowmelt flux [mm/s] (C,).
KELM_EXTERN void kELMSetQflxSnowMelt(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Set thermal snowmelt from the phase-change calculation [mm/s] (C,).
KELM_EXTERN void kELMSetQflxSnomelt(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set rain reaching the ground after canopy interception [mm/s] (C,).
KELM_EXTERN void kELMSetQflxRainGrnd(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Set column-level atmospheric forcing temperature [K] (C,).
KELM_EXTERN void kELMSetForcTCol(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyHydrology patch-level inputs (natural vegetation)
 * =================================================================== */

/// Set effective stem area index (P,).
KELM_EXTERN void kELMSetEsai(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set maximum dew on leaves [mm/m²] (P,).
KELM_EXTERN void kELMSetDewmx(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set vegetation/no-vegetation flag (0/1) (P,) int.
KELM_EXTERN void kELMSetFracVegNosno(kELMType elm, const int *values,
                                       int length, kELMErrorCode *status);

/// Set canopy water [mm] (P,).
KELM_EXTERN void kELMSetH2ocan(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set rain rate [mm/s] (P,).
KELM_EXTERN void kELMSetForcRain(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set snow rate [mm/s] (P,).
KELM_EXTERN void kELMSetForcSnow(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set atmospheric temperature [K] (P,).
KELM_EXTERN void kELMSetForcT(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set patch weight within column [0–1] (P,).
KELM_EXTERN void kELMSetWtcol(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set vegetation transpiration [mm/s] (P,).
KELM_EXTERN void kELMSetQflxTranVeg(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set PFT type index (P,) int.
KELM_EXTERN void kELMSetPatchItype(kELMType elm, const int *values,
                                     int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopyHydrology column-level outputs (natural vegetation)
 * =================================================================== */

/// Get snow water equivalent [mm] (C,).
KELM_EXTERN void kELMGetH2osno(kELMType elm, double *values, int length,
                                 kELMErrorCode *status);

/// Get snow depth [m] (C,).
KELM_EXTERN void kELMGetSnowDepth(kELMType elm, double *values, int length,
                                    kELMErrorCode *status);

/// Get integrated snowfall [mm] (C,).
KELM_EXTERN void kELMGetIntSnow(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get snow cover fraction [0–1] (C,).
KELM_EXTERN void kELMGetFracSno(kELMType elm, double *values, int length,
                                  kELMErrorCode *status);

/// Get effective snow cover fraction [0–1] (C,).
KELM_EXTERN void kELMGetFracSnoEff(kELMType elm, double *values, int length,
                                     kELMErrorCode *status);

/// Get surface water fraction [0–1] (C,).
KELM_EXTERN void kELMGetFracH2osfc(kELMType elm, double *values, int length,
                                     kELMErrorCode *status);

/// Get surface water depth [mm] (C,).
KELM_EXTERN void kELMGetH2osfc(kELMType elm, double *values, int length,
                                 kELMErrorCode *status);

/// Get column-average rain on ground [mm/s] (C,).
KELM_EXTERN void kELMGetQflxRainGrnd(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get column-average snow on ground [mm/s] (C,).
KELM_EXTERN void kELMGetQflxSnowGrnd(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get negative snow layer count (C,) int.
KELM_EXTERN void kELMGetSnl(kELMType elm, int *values, int length,
                              kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopyHydrology patch-level outputs (natural vegetation)
 * =================================================================== */

/// Get canopy water [mm] (P,).
KELM_EXTERN void kELMGetH2ocan(kELMType elm, double *values, int length,
                                 kELMErrorCode *status);

/// Get intercepted precipitation [mm/s] (P,).
KELM_EXTERN void kELMGetQflxPrecIntr(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get total precipitation reaching ground [mm/s] (P,).
KELM_EXTERN void kELMGetQflxPrecGrnd(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get rain reaching ground per-patch [mm/s] (P,).
KELM_EXTERN void kELMGetQflxRainGrndPatch(kELMType elm, double *values,
                                            int length,
                                            kELMErrorCode *status);

/// Get snow reaching ground per-patch [mm/s] (P,).
KELM_EXTERN void kELMGetQflxSnowGrndPatch(kELMType elm, double *values,
                                            int length,
                                            kELMErrorCode *status);

/// Get wet fraction of canopy [0–1] (P,).
KELM_EXTERN void kELMGetFwet(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/// Get dry (transpiring) fraction of canopy [0–1] (P,).
KELM_EXTERN void kELMGetFdry(kELMType elm, double *values, int length,
                               kELMErrorCode *status);

/* ===================================================================
 *  Physics — CanopyHydrology
 * =================================================================== */

/// Run the CanopyHydrology kernel sequence over all natural-vegetation
/// columns and patches.
///
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
///
/// @param elm    Opaque handle
/// @param dtime  Timestep length [s] (must be > 0)
/// @param status Error code
KELM_EXTERN void kELMComputeCanopyHydrology(kELMType elm, double dtime,
                                               kELMErrorCode *status);

/// Run SnowWater: phase-change flux routing and liquid percolation in snow.
KELM_EXTERN void kELMComputeSnowWater(kELMType elm, double dtime,
                                        kELMErrorCode *status);

/// Run destructive, overburden, and melt snow compaction.
KELM_EXTERN void kELMComputeSnowCompaction(kELMType elm, double dtime,
                                             kELMErrorCode *status);

/// Combine thin and divide thick snow layers (CombineSnowLayers +
/// DivideSnowLayers).  Natural, non-lake columns only.
KELM_EXTERN void kELMComputeSnowLayers(kELMType elm, double dtime,
                                             kELMErrorCode *status);

/// Re-weight t_grnd from the post-hydrology state, as ELM does at the end of
/// HydrologyNoDrainage. Diagnostic in effect: CanopyTemperature recomputes
/// t_grnd before anything physical reads it. Natural columns.
KELM_EXTERN void kELMUpdateGroundTemperatureNatural(kELMType elm,
                                                      kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopySunShadeFractions patch-level inputs (natural veg)
 * =================================================================== */

/// Set LAI per canopy layer (nlevcan=1) (P,).
KELM_EXTERN void kELMSetTlaiZ(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set sunlit fraction per canopy layer (P,).
KELM_EXTERN void kELMSetFsunZ(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set absorbed sunlit leaf direct PAR fraction (P,).
KELM_EXTERN void kELMSetFabdSunZ(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set absorbed shaded leaf direct PAR fraction (P,).
KELM_EXTERN void kELMSetFabdShaZ(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set absorbed sunlit leaf diffuse PAR fraction (P,).
KELM_EXTERN void kELMSetFabiSunZ(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set absorbed shaded leaf diffuse PAR fraction (P,).
KELM_EXTERN void kELMSetFabiShaZ(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set number of canopy radiation layers (0 or 1) (P,).
KELM_EXTERN void kELMSetNrad(kELMType elm, const int *values,
                               int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopySunShadeFractions patch-level outputs (natural veg)
 * =================================================================== */

/// Get absorbed PAR for sunlit leaves [W/m²] (P,).
KELM_EXTERN void kELMGetParsunZ(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get absorbed PAR for shaded leaves [W/m²] (P,).
KELM_EXTERN void kELMGetParshaZ(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get sunlit LAI per canopy layer (P,).
KELM_EXTERN void kELMGetLaisunZ(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get shaded LAI per canopy layer (P,).
KELM_EXTERN void kELMGetLaishaZ(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get total sunlit LAI (P,).
KELM_EXTERN void kELMGetLaisun(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get total shaded LAI (P,).
KELM_EXTERN void kELMGetLaisha(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/* ===================================================================
 *  Physics — CanopySunShadeFractions
 * =================================================================== */

/// Run the CanopySunShadeFractions kernel over all natural-vegetation patches.
///
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
/// Note: fsun is also written by this kernel (use kELMGetFsun to retrieve).
///
/// @param elm    Opaque handle
/// @param status Error code
KELM_EXTERN void kELMComputeCanopySunShadeFractions(kELMType elm,
                                                      kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature column-level inputs (natural veg)
 * =================================================================== */

/// Set surface water temperature [K] (C,).
KELM_EXTERN void kELMSetTH2osfc(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set saved surface water temperature [K] (C,).
KELM_EXTERN void kELMSetTH2osfcBef(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set soil/snow temperature [K] (C, NLEVTOT=20).
KELM_EXTERN void kELMSetTSoisno(kELMType elm, const double *values,
                                  const int size[2], kELMErrorCode *status);

/// Set soil liquid water [kg/m²] (C, NLEVTOT=20).
KELM_EXTERN void kELMSetH2osoiLiq(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set soil-only liquid water for shared hydrology kernels (C, NLEVGRND=15).
KELM_EXTERN void kELMSetH2osoiLiqSoi(kELMType elm, const double *values,
                                       const int size[2], kELMErrorCode *status);

/// Set soil ice water [kg/m²] (C, NLEVTOT=20).
KELM_EXTERN void kELMSetH2osoiIce(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set soil-only ice water for shared hydrology kernels (C, NLEVGRND=15).
/// Read back soil-layer liquid/ice on the naturalCol path (C, NLEVGRND).
KELM_EXTERN void kELMGetH2osoiLiqSoi(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetH2osoiIceSoi(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
/// Soil-layer temperature in the canonical _soi layout. Since the H9 expand,
/// _soi is what SoilTemperature reads: seeding _p1 alone no longer works.
KELM_EXTERN void kELMSetTSoisnoSoi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

KELM_EXTERN void kELMSetH2osoiIceSoi(kELMType elm, const double *values,
                                       const int size[2], kELMErrorCode *status);

/// Set layer thickness [m] (C, NLEVTOT=20).
KELM_EXTERN void kELMSetDz(kELMType elm, const double *values,
                             const int size[2], kELMErrorCode *status);

/// Set pre-phase-change ice fraction (C, NLEVTOT=20).
KELM_EXTERN void kELMSetFracIceold(kELMType elm, const double *values,
                                     const int size[2], kELMErrorCode *status);

/// Set start-of-timestep layer snow water equivalent (C, NLEVTOT=20).
KELM_EXTERN void kELMSetSweOld(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set snow/soil melt flags (C, NLEVTOT=20).
KELM_EXTERN void kELMSetImelt(kELMType elm, const int *values,
                                 const int size[2], kELMErrorCode *status);

/// Set snow effective grain radius [µm] (C, NLEVSNO=5).
KELM_EXTERN void kELMSetSnwRds(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set/get hydrophilic BC mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssBcphi(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssBcphi(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get hydrophobic BC mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssBcpho(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssBcpho(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get hydrophilic OC mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssOcphi(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssOcphi(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get hydrophobic OC mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssOcpho(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssOcpho(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get dust species 1 mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssDst1(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssDst1(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get dust species 2 mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssDst2(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssDst2(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get dust species 3 mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssDst3(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssDst3(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Set/get dust species 4 mass in snow (C, NLEVSNO=5) [kg].
KELM_EXTERN void kELMSetMssDst4(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetMssDst4(kELMType elm, double *values,
                              const int size[2], kELMErrorCode *status);

/// Get combined snow/soil liquid water [kg/m²] (C, NLEVTOT=20).
KELM_EXTERN void kELMGetH2osoiLiq(kELMType elm, double *values,
                                    const int size[2], kELMErrorCode *status);

/// Get combined snow/soil ice water [kg/m²] (C, NLEVTOT=20).
KELM_EXTERN void kELMGetH2osoiIce(kELMType elm, double *values,
                                    const int size[2], kELMErrorCode *status);

/// Get combined snow/soil layer thickness [m] (C, NLEVTOT=20).
KELM_EXTERN void kELMGetDz(kELMType elm, double *values,
                             const int size[2], kELMErrorCode *status);

/// Get total snow drainage [mm/s] (C,).
KELM_EXTERN void kELMGetQflxSnowMelt(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get column qflx_infl from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
KELM_EXTERN void kELMGetQflxInflCol(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column qflx_top_soil (SurfaceRunoffInfiltration partition diagnostics).
KELM_EXTERN void kELMGetQflxTopSoilCol(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column fsat (SurfaceRunoffInfiltration partition diagnostics).
KELM_EXTERN void kELMGetFsat(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column fcov (SurfaceRunoffInfiltration partition diagnostics).
KELM_EXTERN void kELMGetFcov(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column zwt (SurfaceRunoffInfiltration partition diagnostics).
KELM_EXTERN void kELMGetZwt(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column wtfact (SurfaceRunoffInfiltration partition diagnostics).
KELM_EXTERN void kELMGetWtfact(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column eff_porosity (C, NLEVGRND).
KELM_EXTERN void kELMGetEffPorosity(kELMType elm, double *values, const int size[2],
                              kELMErrorCode *status);

/// Get column fracice (C, NLEVGRND).
KELM_EXTERN void kELMGetFracice(kELMType elm, double *values, const int size[2],
                              kELMErrorCode *status);

/// Get column qflx_surf from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
KELM_EXTERN void kELMGetQflxSurfCol(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get column qflx_drain from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
KELM_EXTERN void kELMGetQflxDrainCol(kELMType elm, double *values, int length,
                              kELMErrorCode *status);

/// Get water input to the soil [mm/s] (C,).
KELM_EXTERN void kELMGetQflxTopSoil(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Set soil-only layer thickness for shared hydrology kernels (C, NLEVGRND=15).
KELM_EXTERN void kELMSetDzSoi(kELMType elm, const double *values,
                                const int size[2], kELMErrorCode *status);

/// Set saturated volumetric water content (C, NLEVGRND=15).
KELM_EXTERN void kELMSetWatsat(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set soil-only saturated volumetric water content for shared hydrology kernels.
KELM_EXTERN void kELMSetWatsatSoi(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set field capacity water content (C, NLEVGRND=15).
KELM_EXTERN void kELMSetWatfc(kELMType elm, const double *values,
                                const int size[2], kELMErrorCode *status);

/// Set saturated matric potential [mm] (C, NLEVGRND=15).
KELM_EXTERN void kELMSetSucsat(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status);

/// Set Clapp-Hornberger "b" parameter (C, NLEVGRND=15).
KELM_EXTERN void kELMSetBsw(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status);

/// Set minimum allowed matric potential [mm] (C,).
KELM_EXTERN void kELMSetSmpmin(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set per-column atmospheric pressure [Pa] (C,).
KELM_EXTERN void kELMSetForcPbotCol(kELMType elm, const double *values,
                                      int length, kELMErrorCode *status);

/// Set per-column specific humidity [kg/kg] (C,).
KELM_EXTERN void kELMSetForcQCol(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set per-column potential temperature [K] (C,).
KELM_EXTERN void kELMSetForcThCol(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status);

/// Set surface water fraction [0–1] (C,).  Also an output of CanopyHydrology.
KELM_EXTERN void kELMSetFracH2osfc(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature patch-level inputs (natural veg)
 * =================================================================== */

/// Set canopy top height [m] (P,).
KELM_EXTERN void kELMSetHtop(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set per-patch forcing height [m] (P,).
KELM_EXTERN void kELMSetForcHgtPatch(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — PFT parameters (used by CanopyTemperature)
 * =================================================================== */

/// Set PFT roughness/htop ratio, one value per paramfile PFT (0:mxpft).
KELM_EXTERN void kELMSetZ0mrPft(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set PFT displacement/htop ratio, one value per paramfile PFT (0:mxpft).
KELM_EXTERN void kELMSetDisplarPft(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopyTemperature column-level outputs (natural veg)
 * =================================================================== */

/// Get ground temperature [K] (C,).
KELM_EXTERN void kELMGetTGrnd(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get surface water temperature [K] (C,).
KELM_EXTERN void kELMGetTH2osfc(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get phase-change heat flux [W/m^2] (C,).
KELM_EXTERN void kELMGetXmf(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get soil/snow temperature (C, NLEVTOT=20).
KELM_EXTERN void kELMGetTSoisno(kELMType elm, double *values,
                                  const int size[2], kELMErrorCode *status);

/// Get dt/cv factor (C, NLEVTOT=20).
KELM_EXTERN void kELMGetFact(kELMType elm, double *values,
                               const int size[2], kELMErrorCode *status);

/// Get ground emissivity [-] (C,).
KELM_EXTERN void kELMGetEmg(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get latent heat vap/sub [J/kg] (C,).
KELM_EXTERN void kELMGetHtvp(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get convective boundary height [m] (C,).
KELM_EXTERN void kELMGetZii(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get ground roughness, momentum [m] (C,).
KELM_EXTERN void kELMGetZ0mg(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get ground roughness, sensible heat [m] (C,).
KELM_EXTERN void kELMGetZ0hg(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get ground roughness, latent heat [m] (C,).
KELM_EXTERN void kELMGetZ0qg(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get ground specific humidity [kg/kg] (C,).
KELM_EXTERN void kELMGetQg(kELMType elm, double *values,
                             int length, kELMErrorCode *status);

/// Get snow surface specific humidity [kg/kg] (C,).
KELM_EXTERN void kELMGetQgSnow(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get soil surface specific humidity [kg/kg] (C,).
KELM_EXTERN void kELMGetQgSoil(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get h2osfc surface specific humidity [kg/kg] (C,).
KELM_EXTERN void kELMGetQgH2osfc(kELMType elm, double *values,
                                   int length, kELMErrorCode *status);

/// Get d(qg)/dT [1/K] (C,).
KELM_EXTERN void kELMGetDqgdT(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get humidity reduction factor [-] (C,).
KELM_EXTERN void kELMGetSoilalpha(kELMType elm, double *values,
                                    int length, kELMErrorCode *status);

/// Get evap beta factor [-] (C,).
KELM_EXTERN void kELMGetSoilbeta(kELMType elm, double *values,
                                   int length, kELMErrorCode *status);

/// Get saved soil/snow temperatures (C, NLEVTOT=20).
KELM_EXTERN void kELMGetTSsbef(kELMType elm, double *values,
                                 const int size[2], kELMErrorCode *status);

/// Get saved h2osfc temperature [K] (C,).
KELM_EXTERN void kELMGetTH2osfcBef(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get virtual potential temperature [K] (C,).
KELM_EXTERN void kELMGetThv(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopyTemperature patch-level outputs (natural veg)
 * =================================================================== */

/// Get vegetation emissivity [-] (P,).
KELM_EXTERN void kELMGetEmv(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get intermediate potential temperature [K] (P,).
KELM_EXTERN void kELMGetThm(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get roughness length, momentum [m] (P,).
KELM_EXTERN void kELMGetZ0m(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get veg roughness, momentum [m] (P,).
KELM_EXTERN void kELMGetZ0mv(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get veg roughness, sensible heat [m] (P,).
KELM_EXTERN void kELMGetZ0hv(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get veg roughness, latent heat [m] (P,).
KELM_EXTERN void kELMGetZ0qv(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get displacement height [m] (P,).
KELM_EXTERN void kELMGetDispla(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get forcing height for wind [m] (P,).
KELM_EXTERN void kELMGetForcHgtUPatch(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get forcing height for temperature [m] (P,).
KELM_EXTERN void kELMGetForcHgtTPatch(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get forcing height for humidity [m] (P,).
KELM_EXTERN void kELMGetForcHgtQPatch(kELMType elm, double *values,
                                        int length, kELMErrorCode *status);

/// Get total sensible heat flux [W/m²] (P,) — init 0 by CanopyTemperature.
KELM_EXTERN void kELMGetEflxShTot(kELMType elm, double *values,
                                    int length, kELMErrorCode *status);

/// Get total latent heat flux [W/m²] (P,) — init 0 by CanopyTemperature.
KELM_EXTERN void kELMGetEflxLhTot(kELMType elm, double *values,
                                    int length, kELMErrorCode *status);

/// Get derivative of soil energy flux [W/m²/K] (P,) — init 0.
KELM_EXTERN void kELMGetCgrnd(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get derivative of soil SH flux [W/m²/K] (P,) — init 0.
KELM_EXTERN void kELMGetCgrnds(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get derivative of soil LH flux [W/m²/K] (P,) — init 0.
KELM_EXTERN void kELMGetCgrndl(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get total evaporation [mm/s] (P,) — init 0.
KELM_EXTERN void kELMGetQflxEvapTot(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Get veg evaporation [mm/s] (P,) — init 0.
KELM_EXTERN void kELMGetQflxEvapVeg(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Get veg transpiration [mm/s] (P,) — init 0.
KELM_EXTERN void kELMGetQflxTranVeg(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Get leaf sensible heat flux [W/m²] (P,) — init 0.
KELM_EXTERN void kELMGetEflxShVeg(kELMType elm, double *values,
                                    int length, kELMErrorCode *status);

/* ===================================================================
 *  Physics — CanopyTemperature
 * =================================================================== */

/// Run the CanopyTemperature kernel sequence over all natural-vegetation
/// columns and patches.
///
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
/// No dtime parameter — this kernel is time-independent.
///
/// @param elm    Opaque handle
/// @param status Error code
KELM_EXTERN void kELMComputeCanopyTemperature(kELMType elm,
                                                kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature outputs as BareGroundFluxes inputs
 *
 *  These allow the driver to set CanopyTemperature output fields
 *  directly from the diagnostic binary without running CanopyTemp.
 * =================================================================== */

/// Set thv [K] (C,).
KELM_EXTERN void kELMSetThv(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);
/// Set zii [m] (C,).
KELM_EXTERN void kELMSetZii(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);
/// Set emg [-] (C,).
KELM_EXTERN void kELMSetEmg(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);
/// Set htvp [J/kg] (C,).
KELM_EXTERN void kELMSetHtvp(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);
/// Set z0mg [m] (C,).
KELM_EXTERN void kELMSetZ0mg(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);
/// Set z0hg [m] (C,).
KELM_EXTERN void kELMSetZ0hg(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);
/// Set z0qg [m] (C,).
KELM_EXTERN void kELMSetZ0qg(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);
/// Set qg [kg/kg] (C,).
KELM_EXTERN void kELMSetQg(kELMType elm, const double *values,
                              int length, kELMErrorCode *status);
/// Set qg_snow [kg/kg] (C,).
KELM_EXTERN void kELMSetQgSnow(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);
/// Set qg_soil [kg/kg] (C,).
KELM_EXTERN void kELMSetQgSoil(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);
/// Set qg_h2osfc [kg/kg] (C,).
KELM_EXTERN void kELMSetQgH2osfc(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status);
/// Set dqgdT [kg/kg/K] (C,).
KELM_EXTERN void kELMSetDqgdT(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);
/// Set soilbeta [-] (C,).
KELM_EXTERN void kELMSetSoilbeta(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status);

/// Set thm [K] (P,).
KELM_EXTERN void kELMSetThm(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);
/// Set forc_hgt_u_patch [m] (P,).
KELM_EXTERN void kELMSetForcHgtUPatch(kELMType elm, const double *values,
                                         int length, kELMErrorCode *status);
/// Set forc_hgt_t_patch [m] (P,).
KELM_EXTERN void kELMSetForcHgtTPatch(kELMType elm, const double *values,
                                         int length, kELMErrorCode *status);
/// Set forc_hgt_q_patch [m] (P,).
KELM_EXTERN void kELMSetForcHgtQPatch(kELMType elm, const double *values,
                                         int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — BareGroundFluxes column-level inputs (natural veg)
 * =================================================================== */

/// Set per-column zonal wind [m/s] (C,).
KELM_EXTERN void kELMSetForcUCol(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set per-column meridional wind [m/s] (C,).
KELM_EXTERN void kELMSetForcVCol(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/// Set per-column air density [kg/m³] (C,).
KELM_EXTERN void kELMSetForcRhoCol(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set per-column gustiness [m/s] (C,).
KELM_EXTERN void kELMSetUgustCol(kELMType elm, const double *values,
                                   int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

/// Get aerodynamic resistance [s/m] (P,).
KELM_EXTERN void kELMGetRam1(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get the dust model's 10-m wind, ELM's u10_patch [m/s] (P,), set by
/// BareGroundFluxes and CanopyFluxes.
KELM_EXTERN void kELMGetU10Dust(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/* ===================================================================
 *  Dust (ELM DUSTMod; src/biogeochem/DUST.cpp)
 * =================================================================== */

/// Choose the dust emission scheme (ELM's shr_dust_mod dust_emis_scheme:
/// 1 Zender, 2 Kok et al. 2014) and recompute InitDustVars' constants.
/// The default, before any call, is 1. KELM_ERR_INVALID_ARGUMENT otherwise.
KELM_EXTERN void kELMSetDustEmisScheme(kELMType elm, int scheme,
                                       kELMErrorCode *status);

/// The natural columns' dust soil statics (ELM SoilStateType InitTimeConst):
/// gwc_thr = 0.17 + 0.14*clay/100 and mss_frc_cly_vld = min(clay/100, 0.2),
/// clay the surface dataset's top-layer PCT_CLAY (C,).
KELM_EXTERN void kELMSetDustSoilStatics(kELMType elm, const double *gwc_thr,
                                        const double *mss_frc_cly_vld, int n,
                                        kELMErrorCode *status);

/// DustEmission and DustDryDep for one step (natural patches; dry deposition
/// also on glacier, lake and urban when those surfaces are allocated).
KELM_EXTERN void kELMComputeDust(kELMType elm, kELMErrorCode *status);

/// Get zonal wind stress [kg/m/s²] (P,).
KELM_EXTERN void kELMGetTaux(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get meridional wind stress [kg/m/s²] (P,).
KELM_EXTERN void kELMGetTauy(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get ground sensible heat flux [W/m²] (P,).
KELM_EXTERN void kELMGetEflxShGrnd(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get snow sensible heat flux [W/m²] (P,).
KELM_EXTERN void kELMGetEflxShSnow(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get soil sensible heat flux [W/m²] (P,).
KELM_EXTERN void kELMGetEflxShSoil(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get h2osfc sensible heat flux [W/m²] (P,).
KELM_EXTERN void kELMGetEflxShH2osfc(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get soil evaporation [mm/s] (P,).
KELM_EXTERN void kELMGetQflxEvapSoi(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Get snow evaporation [mm/s] (P,).
KELM_EXTERN void kELMGetQflxEvSnow(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get the ground-flux partition of qflx_ev_snow into sublimation [mm/s]
/// (P,). ELM's SoilFluxesMod computes this right after the heat solve;
/// SoilTemperature_GroundHeatFluxImpl.h, kELM's port of that routine, does not -- these
/// getters exist to check that directly against ELM's soilflx_out record.
KELM_EXTERN void kELMGetQflxSubSnow(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Get the ground-flux partition of qflx_ev_snow into frost/dew [mm/s] (P,).
/// See kELMGetQflxSubSnow.
KELM_EXTERN void kELMGetQflxDewSnow(kELMType elm, double *values,
                                      int length, kELMErrorCode *status);

/// Column-level (post p2c-reduction) sibling of kELMGetQflxDewSnow (C,).
KELM_EXTERN void kELMGetQflxDewSnowCol(kELMType elm, double *values,
                                         int length, kELMErrorCode *status);

/// Get soil evaporation component [mm/s] (P,).
KELM_EXTERN void kELMGetQflxEvSoil(kELMType elm, double *values,
                                     int length, kELMErrorCode *status);

/// Get h2osfc evaporation [mm/s] (P,).
KELM_EXTERN void kELMGetQflxEvH2osfc(kELMType elm, double *values,
                                       int length, kELMErrorCode *status);

/// Get downward LW below canopy [W/m²] (P,).
KELM_EXTERN void kELMGetDlrad(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get upward LW above surface [W/m²] (P,).
KELM_EXTERN void kELMGetUlrad(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get 2-m air temperature [K] (P,).
KELM_EXTERN void kELMGetTRef2m(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get rural 2-m air temperature [K] (P,).
KELM_EXTERN void kELMGetTRef2mR(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get 2-m specific humidity [kg/kg] (P,).
KELM_EXTERN void kELMGetQRef2m(kELMType elm, double *values,
                                 int length, kELMErrorCode *status);

/// Get 2-m relative humidity [%] (P,).
KELM_EXTERN void kELMGetRhRef2m(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// Get rural 2-m relative humidity [%] (P,).
KELM_EXTERN void kELMGetRhRef2mR(kELMType elm, double *values,
                                   int length, kELMErrorCode *status);

/* ===================================================================
 *  Physics — BareGroundFluxes
 * =================================================================== */

/// Run BareGroundFluxes over all natural-vegetation patches.
///
/// Only patches with frac_veg_nosno == 0 are processed.
/// Inputs must be set via the setter API before calling.
/// Results are retrieved via the getter API after this function returns.
///
/// @param elm    Opaque handle
/// @param status Error code
KELM_EXTERN void kELMComputeBareGroundFluxes(kELMType elm,
                                               kELMErrorCode *status);

/* ===================================================================
 *  Setters — CanopyFluxes inputs
 * =================================================================== */

/// Set sunlit leaf area index [m²/m²] (P,).
KELM_EXTERN void kELMSetLaisun(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set shaded leaf area index [m²/m²] (P,).
KELM_EXTERN void kELMSetLaisha(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status);

/// Set fraction of canopy that is wet [-] (P,).
KELM_EXTERN void kELMSetFwet(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set fraction of canopy that is green and dry [-] (P,).
KELM_EXTERN void kELMSetFdry(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set vegetation absorbed solar radiation [W/m²] (P,).
KELM_EXTERN void kELMSetSabv(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set vegetation emissivity [-] (P,).
KELM_EXTERN void kELMSetEmv(kELMType elm, const double *values,
                              int length, kELMErrorCode *status);

/// Set leaf temperature [K] (P,).
KELM_EXTERN void kELMSetTVeg(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set transpiration wetness factor [-] (P,).
KELM_EXTERN void kELMSetBtran(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set leaf characteristic dimension [m] (P,).
KELM_EXTERN void kELMSetDleaf(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Set the woody lifeform flag (P,): 0 non-woody, 1 tree, 2 shrub.
/// SatellitePhenology's snow-burial branch tests `>= 1`.
KELM_EXTERN void kELMSetWoody(kELMType elm, const double *values,
                                int length, kELMErrorCode *status);

/// Enable the ported Photosynthesis model inside the CanopyFluxes iteration.
///
/// OFF by default. While off, CanopyFluxes reads the caller-supplied
/// rssun_iter/rssha_iter exactly as before, so a caller that has not supplied
/// photosynthesis parameters is unaffected. While on, those views are ignored
/// and the stomatal resistances are computed each Newton iteration.
KELM_EXTERN void kELMSetUsePhotosynthesis(kELMType elm, int enable,
                                            kELMErrorCode *status);

/// Turn on plant hydraulics (ELM: use_hydrstress), for good: CanopyFluxes then
/// solves stomata and plant water potential together, btran and transpiration
/// are its results, and roots take up water by potential difference. Call it
/// once, after kELMAllocateCrop if there is crop, and before the history
/// fields are activated or a restart is read. It needs photosynthesis on.
KELM_EXTERN void kELMSetUseHydrStress(kELMType elm, kELMErrorCode *status);

/// Set the plant hydraulics parameters per patch (P, 14), in order: kmax,
/// psi50 and ck, each for sunlit leaf, shaded leaf, xylem and root; krmax;
/// froot_leaf.
KELM_EXTERN void kELMSetHydrStressPftParams(kELMType elm, const double *values,
                                              const int size[2],
                                              kELMErrorCode *status);

/// Set the fourteen PFT parameters that are uniform across all PFTs, in order:
/// fnr, act25, kcha, koha, cpha, vcmaxha, jmaxha, tpuha, lmrha, vcmaxhd,
/// jmaxhd, tpuhd, lmrhd, lmrse.
KELM_EXTERN void kELMSetPhotoUniform(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Select Photosynthesis' CN branch (BGC mode, nu_com 'RD'): vcmax25top
/// without the fnitr factor, lmr25top from leaf N with Q10_mr. use_cn 0 is
/// the SP branch (the default).
KELM_EXTERN void kELMSetPhotoUseCN(kELMType elm, int use_cn, double q10_mr,
                                     kELMErrorCode *status);
/// Set ELM's rsub_top_globalmax [mm/s] (pftvarcon; default 10 when the
/// paramfile does not carry it).
KELM_EXTERN void kELMSetRsubTopGlobalmax(kELMType elm, double value, kELMErrorCode *status);

/// Set the nine PFT-varying photosynthesis parameters, broadcast per patch
/// (P, 9), in order: c3psn, leafcn, flnr, fnitr, slatop, qe, theta_cj,
/// bbbopt, mbbopt.
KELM_EXTERN void kELMSetPhotoPftParams(kELMType elm, const double *values,
                                         const int size[2],
                                         kELMErrorCode *status);

/// Set absorbed PAR for the sunlit canopy layer [W/m2] (P,).
///
/// Normally produced by CanopySunShadeFractions; a setter exists so a
/// standalone driver or validation test can supply it directly, as it can for
/// the other kernel-produced inputs.
KELM_EXTERN void kELMSetParsunZ(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set absorbed PAR for the shaded canopy layer [W/m2] (P,).
KELM_EXTERN void kELMSetParshaZ(kELMType elm, const double *values,
                                  int length, kELMErrorCode *status);

/// Set daylength scaling factor [0-1] (P,).
KELM_EXTERN void kELMSetDaylFactor(kELMType elm, const double *values,
                                     int length, kELMErrorCode *status);

/// Set 10-day running mean 2 m air temperature [K] (P,).
KELM_EXTERN void kELMSetT10(kELMType elm, const double *values,
                              int length, kELMErrorCode *status);

/// Set atmospheric O2 partial pressure [Pa] (P,).
KELM_EXTERN void kELMSetOair(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set atmospheric CO2 partial pressure [Pa] (P,).
KELM_EXTERN void kELMSetCair(kELMType elm, const double *values,
                               int length, kELMErrorCode *status);

/// Set sunlit leaf-to-canopy vcmax scaling coefficient [-] (P,).
KELM_EXTERN void kELMSetVcmaxcintSun(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Set shaded leaf-to-canopy vcmax scaling coefficient [-] (P,).
KELM_EXTERN void kELMSetVcmaxcintSha(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/// Set per-iteration sunlit stomatal resistance [s/m] (P, ITMAX).
KELM_EXTERN void kELMSetRssunIter(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set per-iteration shaded stomatal resistance [s/m] (P, ITMAX).
KELM_EXTERN void kELMSetRsshaIter(kELMType elm, const double *values,
                                    const int size[2], kELMErrorCode *status);

/// Set downward longwave radiation at column [W/m²] (C,).
KELM_EXTERN void kELMSetForcLwradCol(kELMType elm, const double *values,
                                       int length, kELMErrorCode *status);

/* ===================================================================
 *  Getters — CanopyFluxes outputs
 * =================================================================== */

/// Get leaf temperature [K] (P,).
KELM_EXTERN void kELMGetTVeg(kELMType elm, double *values,
                               int length, kELMErrorCode *status);

/// Get transpiration wetness factor [-] (P,).
KELM_EXTERN void kELMGetBtran(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get leaf boundary layer resistance [s/m] (P,).
KELM_EXTERN void kELMGetRb1(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get friction velocity [m/s] (P,).
KELM_EXTERN void kELMGetUstar(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get Obukhov length [m] (P,).
KELM_EXTERN void kELMGetObu(kELMType elm, double *values,
                              int length, kELMErrorCode *status);

/// Get wind speed incl gustiness [m/s] (P,).
KELM_EXTERN void kELMGetUmPatch(kELMType elm, double *values,
                                  int length, kELMErrorCode *status);

/// BGC mode (kELMAllocateBgc) only: CanopyFluxes' converged sunlit/shaded
/// leaf photosynthesis and maintenance respiration [umol CO2/m2/s] (P,).
/// ELM: photosyns_vars%{psnsun,psnsha,lmrsun,lmrsha}_patch.
KELM_EXTERN void kELMGetPsnsun(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetPsnsha(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLmrsun(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLmrsha(kELMType elm, double *values, int length, kELMErrorCode *status);

/// BGC mode only: the CH4 model's ground-to-air tracer conductance [m/s]
/// (P,), from BareGroundFluxes or CanopyFluxes. ELM: ch4_vars%grnd_ch4_cond_patch.
KELM_EXTERN void kELMGetGrndCH4Cond(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Get converged sunlit stomatal resistance [s/m] (P,).
KELM_EXTERN void kELMGetRssun(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/// Get converged shaded stomatal resistance [s/m] (P,).
KELM_EXTERN void kELMGetRssha(kELMType elm, double *values,
                                int length, kELMErrorCode *status);

/* ===================================================================
 *  Physics — CanopyFluxes
 * =================================================================== */

/// Run CanopyFluxes over all natural-vegetation patches.
///
/// Only patches with frac_veg_nosno != 0 are processed.
/// Inputs must be set via the setter API before calling.
/// Results are retrieved via the getter API after this function returns.
///
/// @param elm    Opaque handle
/// @param dtime  Timestep [s]
/// @param status Error code
KELM_EXTERN void kELMComputeCanopyFluxes(kELMType elm, double dtime,
                                           kELMErrorCode *status);

/* ===================================================================
 *  Persistent-state setup
 *
 *  These functions set fields in the shared naturalCol / naturalPatch
 *  workspace so that shared-kernel Compute functions can read from them.
 * =================================================================== */

/* ===================================================================
 *  Setters — column-level metadata (int 1D)
 * =================================================================== */

KELM_EXTERN void kELMSetColItype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColIsSoil(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColIsCrop(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColActive(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLunItype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColTopounit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColGridcell(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColNpfts(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetColPfti(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetNlevbed(kELMType elm, const int *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — column geometry (2D)
 * =================================================================== */

KELM_EXTERN void kELMSetZ(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetZi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetZP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetZiP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetDzP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetDzH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — soil thermal properties (2D)
 * =================================================================== */

KELM_EXTERN void kELMSetTkmg(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTkdry(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTksatu(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetCsol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

/* ===================================================================
 *  Setters — soil hydraulic properties
 * =================================================================== */

KELM_EXTERN void kELMSetHksat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetWtfact(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetZwt(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetZwtPerched(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFrostTable(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osfcThresh(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetTopoSlope(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFracH2osfcAct(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — surface boundary conditions
 * =================================================================== */

KELM_EXTERN void kELMSetHsSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHsTopSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHsH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetDhsdT(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSabgLyrCol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxBot(kELMType elm, const double *values, int length, kELMErrorCode *status);


/* ===================================================================
 *  Setters — SoilTemperature outputs (intermediate)
 * =================================================================== */

KELM_EXTERN void kELMSetXmf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFact(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTssbef(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTSoisnoP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiLiqP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiIceP1(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

/* ===================================================================
 *  Setters — SoilFluxes column-level
 * =================================================================== */

KELM_EXTERN void kELMSetXmfH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetCH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxH2osfcToSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetErrseiCol(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — SurfaceRunoffInfiltration inputs
 * =================================================================== */

KELM_EXTERN void kELMSetQflxTopSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvapGrndCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxFloodc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSnowH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvSoilCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvH2osfcCol(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — SurfaceRunoffInfiltration outputs (also intermediate)
 * =================================================================== */

KELM_EXTERN void kELMSetQflxSurf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFsat(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFcov(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFracice(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetIcefrac(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetEffPorosity(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxInfl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxH2osfcSurf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxGrossInflSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxGrossEvapSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — RootWaterUpdate
 * =================================================================== */

KELM_EXTERN void kELMSetQflxTranVegCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRootrCol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxRootsoi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

/* ===================================================================
 *  Setters — HydrologyDrainage inputs
 * =================================================================== */

KELM_EXTERN void kELMSetH2ocanCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetWa(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetBegwb(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetTotalPlantStoredH2o(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiLiqDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiIceDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDrainIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDrainPerchedIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSurfIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxH2osfcSurfIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxInflIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxRsubSatIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxLnd2ocnIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxQrgwlIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvapTotCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSnwcpIceCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxIrrig(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetFSurfCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetH2osoiVol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

/* ===================================================================
 *  Setters — HydrologyDrainage outputs (intermediate)
 * =================================================================== */

KELM_EXTERN void kELMSetEndwb(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDrain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDrainPerched(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxRsubSat(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxLnd2ocn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxQrgwl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxRunoff(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSnwcpIceOut(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxGlciceFrz(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxIrrDemand(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — patch metadata (int 1D)
 * =================================================================== */

KELM_EXTERN void kELMSetPatchLandunit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetPatchActive(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetIsOnSoilCol(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetIsOnCropCol(kELMType elm, const int *values, int length, kELMErrorCode *status);

/* ===================================================================
 *  Setters — patch SoilFluxes in/out and outputs
 * =================================================================== */

KELM_EXTERN void kELMSetSabgSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSabgSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSabg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetDlrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetUlrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetCgrnds(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetCgrndl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxShVeg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvapVeg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxShGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvapSoi(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvapGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSubSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDewSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxDewGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxEvH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxLwradOut(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetEflxLwradNet(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSnwcpLiq(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetQflxSnwcpIce(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetQflxSnwcpLiq(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetQflxSnwcpIce(kELMType elm, double *values, int length, kELMErrorCode *status);
/// Root fraction by layer (P, NLEVGRND). Static after init.
KELM_EXTERN void kELMSetRootfr(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
/// Per-patch pftcon smpsc / smpso [mm], resolved from the PFT type.
KELM_EXTERN void kELMSetSmpsc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSmpso(kELMType elm, const double *values, int length, kELMErrorCode *status);
/// pftcon tc_stress [C].
KELM_EXTERN void kELMSetRootStressTcStress(kELMType elm, double value, kELMErrorCode *status);
/// Get per-patch rootr (P, NLEVGRND).
KELM_EXTERN void kELMGetRootrPatch(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

KELM_EXTERN void kELMGetElai(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetEsai(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Satellite phenology: interpolate monthly LAI/SAI/height on the device.
KELM_EXTERN void kELMComputeSatellitePhenologyNatural(kELMType elm, int first_month, int second_month,
                                               double wt_first, double wt_second,
                                               kELMErrorCode *status);
/// Monthly boundary fields (P, 12), pushed once from the surface dataset.
KELM_EXTERN void kELMSetMonthlyLai(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetMonthlySai(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetMonthlyHtop(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetMonthlyHbot(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetPhenActive(kELMType elm, const int *values, int length, kELMErrorCode *status);

/// Photosynthesis forcing: t10 running mean, daylength factor, oair/cair.
KELM_EXTERN void kELMComputePhotosynForcingNatural(kELMType elm, int nstep, int t10_period,
                                                     double declin, double co2_ppmv,
                                                     kELMErrorCode *status);
/// Gridcell latitude [rad] and maximum daylength [s], per patch. Static.
KELM_EXTERN void kELMSetLatRad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetMaxDayl(kELMType elm, const double *values, int length, kELMErrorCode *status);

/// Albedo getters, for comparing either albedo path against ELM's records.
KELM_EXTERN void kELMGetAlbgrd(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetAlbgri(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetAlbsod(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetAlbsoi(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetAlbd(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetAlbi(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

/// SurfaceAlbedo: SoilAlbedo plus the Sellers two-stream canopy solution.
KELM_EXTERN void kELMComputeSurfaceAlbedoNatural(kELMType elm, kELMErrorCode *status);
/// Cos solar zenith angle, per column.
KELM_EXTERN void kELMSetCoszen(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSweOld(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetImeltReal(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetForcRhoCol(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetQflxEvapGrndCol(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetQflxEvapGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHsSoil(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHsTopSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHsH2osfc(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetDhsdT(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetCellLatRad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetCellLonRad(kELMType elm, const double *values, int length, kELMErrorCode *status);

/// Derive air density and cosine solar zenith on the device. compute_rho of 0
/// skips air density, for the init-albedo call that runs before forcing.
KELM_EXTERN void kELMComputeForcingDerived(kELMType elm, double jday, double declin,
                                             int compute_rho, kELMErrorCode *status);
/// fineTOP grid-scale topographic radiation (ELM: use_finetop_rad), 0 or 1.
/// Off by default. Call once, after the cell's terrain (cell:slope_deg,
/// aspect_deg, sky_view_factor, terrain_config_factor, horizon_angle_deg) is set.
KELM_EXTERN void kELMSetUseFinetopRad(kELMType elm, int on, kELMErrorCode *status);
/// Modified infiltration (ELM: use_modified_infil), 0 or 1. Off by default.
/// Infiltration capacity is not scaled by (1 - fsat), and the infiltration
/// excess assumes surface water sits on the saturated fraction. Call before
/// the first step.
KELM_EXTERN void kELMSetUseModifiedInfil(kELMType elm, int on, kELMErrorCode *status);
/// Cold start: every patch's outgoing longwave = sb * t_grnd^4, as ELM's
/// veg_ef_init sets it, so the first lnd2atm (the init export, and fineTOP's
/// first terrain longwave) sees ELM's value. Call before that export on a
/// startup; a restart carries the real value.
KELM_EXTERN void kELMSeedEflxLwradOutColdStart(kELMType elm, double sb, kELMErrorCode *status);
/// fineTOP: adjust each cell's radiation forcing for its terrain, keeping the
/// plane-parallel values. Every step, after the forcing push and before the
/// surfaces gather it (jday, declin: ELM's nextsw_cday, declinp1). A no-op
/// with fineTOP off.
KELM_EXTERN void kELMTopographicEffectsOnRadiation(kELMType elm, double jday, double declin,
                                                   kELMErrorCode *status);
/// The cell-level container (forcing, derived quantities, statics), one entry
/// per rank-local gridcell; call once after kELMCreate.
KELM_EXTERN void kELMAllocateCells(kELMType elm, int numCells, kELMErrorCode *status);
/// BGC mode (BGC plan §3a): allocate the BGC patch and column containers over
/// the natural patches and columns, with ELM's decomposition extents
/// (elm_varpar nlevdecomp, nlevdecomp_full, ndecomp_pools,
/// ndecomp_cascade_transitions). Views start at SPVAL, as ELM allocates them.
/// Call once after kELMCreate, in BGC mode only: SP runs leave the
/// containers empty, so their restart files are unchanged. It also registers
/// the BGC history fields (B10), so call it before kELMHistoryActivateDefaults.
/// The number of PFTs on the paramfile (ELM: pftvarcon npft = mxpft + 1),
/// which sizes the BGC parameter tables. Call before kELMAllocateBgc.
KELM_EXTERN void kELMSetNumPft(kELMType elm, int npft, kELMErrorCode *status);
KELM_EXTERN void kELMAllocateBgc(kELMType elm, int nlevdecomp, int nlevdecomp_full,
                                 int ndecomp_pools, int ndecomp_cascade_transitions,
                                 kELMErrorCode *status);
/// Crop mode (crop plan C4): allocate the crop surface -- cropCol/cropPatch
/// (the natural types) and cropBgcPatch/cropBgcColumn (the BGC types) over
/// numCropColumns columns and numCropPatches patches, one per CFT per crop
/// landunit. Needs kELMAllocateBgc first (ELM's use_crop needs use_cn).
/// Other modes never call it, so their restart files are unchanged.
KELM_EXTERN void kELMAllocateCrop(kELMType elm, int numCropColumns, int numCropPatches,
                                  kELMErrorCode *status);
/// Crop mode (crop plan C5): which soil surface the natural setters, getters
/// and registry names ("natcol:...") act on -- KELM_SOIL_SURFACE_NATURAL (0)
/// or KELM_SOIL_SURFACE_CROP (1). The host seeds crop by selecting it,
/// rerunning its natural seeding with the crop maps, and selecting natural
/// again. Leave NATURAL selected outside such a block: the step, history,
/// restart and export assume it. CROP needs kELMAllocateCrop.
#define KELM_SOIL_SURFACE_NATURAL 0
#define KELM_SOIL_SURFACE_CROP 1
KELM_EXTERN void kELMSelectSoilSurface(kELMType elm, int surface, kELMErrorCode *status);
/// Crop mode: run every soil stage of kELMRunStep on the crop surface too,
/// after natural's (on = 1). Off by default. Needs kELMAllocateCrop.
KELM_EXTERN void kELMSetCropStepActive(kELMType elm, int on, kELMErrorCode *status);

/// Each crop column's landunit (packed, 0-based, columns of one landunit
/// together) and its weight on that landunit. ELM's dust emission takes the
/// mean leaf and stem area over the whole landunit, not the column's own.
/// Needed before a step runs dust on crop.
KELM_EXTERN void kELMSetCropLandunits(kELMType elm, const int *col_landunit,
                                      const double *wtlunit, int length,
                                      kELMErrorCode *status);
/// Crop irrigation inputs (crop plan C6), per crop patch: pftvarcon's
/// irrigated(itype) (0/1) and the local-time offset nint(londeg/degpsec)
/// [s], plus lnd_in's irrigate (water is added only when 1). Needs
/// kELMAllocateCrop.
KELM_EXTERN void kELMSetCropIrrigation(kELMType elm, const int *irrigated, const int *tz_offset,
                                       int length, int irrigate, kELMErrorCode *status);
/// Crop phenology inputs (crop plan C7), per crop patch: ELM's pcropp
/// and ppercropp filters (1 on an active prognostic annual / perennial crop
/// patch) and the season's fertilizer, fert_cft and fert_p_cft of the patch's cell and type [g/m2].
/// Needs kELMAllocateCrop.
KELM_EXTERN void kELMSetCropPhenologyInputs(kELMType elm, const int *pcrop, const int *ppercrop,
                                            const double *fertnitro, const double *fertphosp, int length, kELMErrorCode *status);
/// Natural columns' and patches' forcing / static parameters from their cell.
KELM_EXTERN void kELMGatherNaturalForcing(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMGatherNaturalStatics(kELMType elm, kELMErrorCode *status);
/// ELM soil colour class (1..20), per column.
KELM_EXTERN void kELMSetSoilColor(kELMType elm, const int *values, int length, kELMErrorCode *status);
/// Per-column saturated and dry soil albedo (C, NUMRAD), ELM's
/// use_surfdata_soil_albedo. Switches SoilAlbedo from the colour-class table
/// to these values for the rest of the run. Call after the subgrid is built.
KELM_EXTERN void kELMSetSoilAlbedo(kELMType elm, const double *albsat, const double *albdry,
                                   const int size[2], kELMErrorCode *status);
/// Leaf/stem optics per patch (P, NUMRAD), resolved from the PFT.
KELM_EXTERN void kELMSetRhol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetRhos(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTaul(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetTaus(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetXl(kELMType elm, const double *values, int length, kELMErrorCode *status);

/// Ground surface energy balance: hs_soil/hs_top_snow/hs_h2osfc/dhsdT and the
/// patch-to-column sabg_lyr reduction.
KELM_EXTERN void kELMComputeGroundHeatFluxAndDerivNatural(kELMType elm, kELMErrorCode *status);
/// Stefan-Boltzmann constant [W/m2/K4].
KELM_EXTERN void kELMSetGroundHeatFluxSb(kELMType elm, double value, kELMErrorCode *status);
/// TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad), 0 or 1.
/// Off by default. With it on, SurfaceAlbedo adjusts natural and lake patch
/// albedo and transmission from the cell's stdev_elev, sky_view,
/// terrain_config and sinsl_cosas/sinsl_sinas, which must be set first.
KELM_EXTERN void kELMSetUseTopSolarRad(kELMType elm, int on, kELMErrorCode *status);

/// Root water stress: btran and rootr, replacing the Fortran kelmRootMod path.
KELM_EXTERN void kELMComputeSoilMoistStressNatural(kELMType elm, kELMErrorCode *status);

KELM_EXTERN void kELMSetRootrPatch(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// ── Shared-kernel metadata setters ─────────────────────────────────
//
// These write to elm->shared (SharedKernelMetadata).  Call
// kELMInitSharedMetadata once during setup to allocate the views,
// then use these setters each timestep to populate filter / forcing data.

/// Allocate shared-kernel metadata views (filters, forcing, temporaries).
/// Must be called before the shared-metadata setters below.
KELM_EXTERN void kELMInitSharedMetadata(kELMType elm,
    int numTopounits, int numGridcells,
    int numFilterNoLakeC, int numFilterNoLakeP,
    int numFilterHydrologyC,
    double dtime, kELMErrorCode *status);

KELM_EXTERN void kELMSetSharedFilterNolakec(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedFilterNolakep(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedFilterHydrologyc(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedFover(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedForcRain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedForcSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSharedQflxFloodg(kELMType elm, const double *values, int length, kELMErrorCode *status);

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  Shared-Kernel C API                       ║
 * ║                                                                   ║
 * ║  Each kernel has:                                                 ║
 * ║    kELMInit<K>     — allocate the kernel data struct             ║
 * ║    kELMSet<K>_<F>  — set an input field                         ║
 * ║    kELMGet<K>_<F>  — get an output field                        ║
 * ║    kELMCompute<K>  — run the kernel                             ║
 * ║                                                                   ║
 * ║  Prefixes: ST=SoilTemperature, SF=SoilFluxes,                    ║
 * ║    SRI=SurfaceRunoffInfiltration, RWU=RootWaterUpdate,                        ║
 * ║    HD=HydrologyDrainage, LF=LakeFluxes,                          ║
 * ║    LT=LakeTemperature, LH=LakeHydrology                          ║
 * ╚═══════════════════════════════════════════════════════════════════╝ */

/* ===================================================================
 *  SoilTemperature (ST)
 * =================================================================== */

/// Initialize SoilTemperature data for nc columns, dtime seconds.
KELM_EXTERN void kELMInitST(kELMType elm, int numCols, double dtime,
                               kELMErrorCode *status);

// --- ST setters (column-level 1D) ---
KELM_EXTERN void kELMSetST_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_T_h2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_H2osno(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_FracSnoEff(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_FracH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_H2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_DzH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Nlevbed(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_HsSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_HsTopSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_HsH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_DhsdT(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_EflxBot(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_ColItype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_ColIsSoil(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_ColIsCrop(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetST_LunItype(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- ST setters (column-level 2D) ---
KELM_EXTERN void kELMSetST_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Z(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Zi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_TSoisno(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Watsat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Tkmg(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Tkdry(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Tksatu(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Csol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Sucsat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_Bsw(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetST_SabgLyr(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- ST getters ---
KELM_EXTERN void kELMGetST_TSoisnoOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetST_TH2osfcOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetST_H2osoiLiqOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetST_H2osoiIceOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetST_Xmf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetST_TGrndOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetST_EflxBuildingHeat(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetST_FactOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetST_FnOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

/// Run SoilTemperature (non-urban) over all initialized columns.
KELM_EXTERN void kELMComputeSoilTemperature(kELMType elm, kELMErrorCode *status);
/// Run SoilTemperature for natural columns only.
/// Soil water transport (Richards) on natural columns.
/// Must run after SurfaceRunoffInfiltration (supplies qflx_infl) and RootWaterUpdate
/// (supplies qflx_rootsoi), which is where ELM places SoilWater inside
/// HydrologyNoDrainage.
KELM_EXTERN void kELMComputeSoilWaterNatural(kELMType elm, double dtime, kELMErrorCode *status);

/// Soil-only node and interface depths for the Richards solve.
/// NOT the _p1 views: those carry a standing-water slot between snow and soil.
KELM_EXTERN void kELMSetZcSoi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetZiSoi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

KELM_EXTERN void kELMComputeSoilTemperatureNatural(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  SoilFluxes (SF)
 * =================================================================== */

/// Initialize SoilFluxes data.
KELM_EXTERN void kELMInitSF(kELMType elm, int numCols, int numPatches,
                               int numLandunits, int numFilterC, int numFilterP,
                               double dtime, kELMErrorCode *status);

// --- SF setters (column-level 1D) ---
KELM_EXTERN void kELMSetSF_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_ColItype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FracSnoEff(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FracSno(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FracH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_H2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_TGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_TH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_TH2osfcBef(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Emg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Htvp(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Xmf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_XmfH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_CH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxBuildingHeat(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxH2osfcToSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_ForcLwrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_DoCapsnow(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_ColNpfts(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_ColPfti(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- SF setters (column-level 2D) ---
KELM_EXTERN void kELMSetSF_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Tssbef(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_TSoisno(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Fact(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- SF setters (patch-level 1D) ---
KELM_EXTERN void kELMSetSF_PatchColumn(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_PatchLandunit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FracVegNosno(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_PatchActive(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_IsOnSoilCol(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_IsOnCropCol(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Wtcol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_SabgSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_SabgSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Sabg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Dlrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Ulrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Cgrnds(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_Cgrndl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxShVeg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxEvapVeg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxTranVeg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxWasteheat(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxHeatFromAc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxTraffic(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- SF setters (landunit, filter) ---
KELM_EXTERN void kELMSetSF_Urbpoi(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FilterNolakec(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_FilterNolakep(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- SF setters (patch in/out) ---
KELM_EXTERN void kELMSetSF_EflxShGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxEvapSoi(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxEvSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxEvSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxEvH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxLwradOut(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxLwradNet(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_EflxLwradNetU(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxSnwcpLiq(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSF_QflxSnwcpIce(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- SF getters (patch outputs) ---
KELM_EXTERN void kELMGetSF_EflxShTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxShTotR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxShTotU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhTotR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhTotU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhVege(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhVegt(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLhGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxSoilGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxSoilGrndR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxSoilGrndU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradNetR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradOutR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradOutU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvapTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvapCan(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvapGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxSubSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxDewSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxDewGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_ErrseiPatch(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_ErrseiCol(kELMType elm, double *values, int length, kELMErrorCode *status);

// --- SF getters (patch in/out — updated values) ---
KELM_EXTERN void kELMGetSF_EflxShGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvapSoi(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvSoil(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxEvH2osfc(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradNet(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_EflxLwradNetU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxSnwcpLiq(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSF_QflxSnwcpIce(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run SoilFluxes.
KELM_EXTERN void kELMComputeSoilFluxes(kELMType elm, kELMErrorCode *status);
/// Run SoilFluxes for natural columns only.
KELM_EXTERN void kELMComputeSoilFluxesNatural(kELMType elm, kELMErrorCode *status);
/// Run SoilFluxes for urban columns only.
KELM_EXTERN void kELMComputeSoilFluxesUrban(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  SurfaceRunoffInfiltration (SRI)
 * =================================================================== */

/// Initialize SurfaceRunoffInfiltration data.
KELM_EXTERN void kELMInitSRI(kELMType elm, int numCols, int numGridcells,
                                int numFilterHydro, int numFilterUrban,
                                double dtime, kELMErrorCode *status);

// --- SRI setters (column metadata, int 1D) ---
KELM_EXTERN void kELMSetSRI_Ctype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_ColGridcell(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_Nlevbed(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_ColIsSoil(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_ColIsCrop(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- SRI setters (column 2D) ---
KELM_EXTERN void kELMSetSRI_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_Watsat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_Hksat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- SRI setters (column 1D state) ---
KELM_EXTERN void kELMSetSRI_Wtfact(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_Zwt(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_ZwtPerched(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FrostTable(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_H2osfcThresh(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_TopoSlope(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_H2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FracH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FracH2osfcAct(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FracSnoEff(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- SRI setters (flux inputs) ---
KELM_EXTERN void kELMSetSRI_QflxTopSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_QflxEvapGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_QflxFloodc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_QflxSnowH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_QflxEvSoil(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_QflxEvH2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- SRI setters (gridcell, filter) ---
KELM_EXTERN void kELMSetSRI_Fover(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FilterHydrologyc(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetSRI_FilterUrbanc(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- SRI getters ---
KELM_EXTERN void kELMGetSRI_QflxSurf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_Fsat(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_Fcov(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_Fracice(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_Icefrac(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_EffPorosity(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_QflxInfl(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_QflxH2osfcSurf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_QflxGrossInflSoil(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetSRI_QflxGrossEvapSoil(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run SurfaceRunoffInfiltration.
KELM_EXTERN void kELMComputeSurfaceRunoffInfiltrationMixed(kELMType elm, kELMErrorCode *status);
/// Run SurfaceRunoffInfiltration for natural columns only.
KELM_EXTERN void kELMComputeSurfaceRunoffInfiltration(kELMType elm, kELMErrorCode *status);
/// Run SurfaceRunoffInfiltration for urban columns only.
KELM_EXTERN void kELMComputeSurfaceRunoffInfiltrationUrban(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  RootWaterUpdate (RWU)
 * =================================================================== */

/// Initialize RootWaterUpdate data.
KELM_EXTERN void kELMInitRWU(kELMType elm, int numCols, int numPatches,
                                int numFilterC, kELMErrorCode *status);

// --- RWU setters ---
KELM_EXTERN void kELMSetRWU_Nlevbed(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_Npfts(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_Pfti(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_RootrPatch(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_QflxTranVegPatch(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_PatchWtcol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_PatchActive(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_QflxTranVegCol(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetRWU_FilterHydrologyc(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- RWU getters ---
KELM_EXTERN void kELMGetRWU_RootrCol(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetRWU_QflxRootsoi(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

/// Run RootWaterUpdate.
KELM_EXTERN void kELMComputeRootWaterUpdate(kELMType elm, kELMErrorCode *status);
/// Run RootWaterUpdate for natural columns only.
KELM_EXTERN void kELMComputeRootWaterUpdateNatural(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  HydrologyDrainage (HD)
 * =================================================================== */

/// Initialize HydrologyDrainage data.
KELM_EXTERN void kELMInitHD(kELMType elm, int numCols, int numTopounits,
                               int numGridcells, int numFilterC,
                               double dtime, kELMErrorCode *status);

// --- HD setters (column metadata, int 1D) ---
KELM_EXTERN void kELMSetHD_Ctype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_LunItype(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_LunUrbpoi(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ColIsSoil(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ColIsCrop(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ColActive(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ColTopounit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ColGridcell(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- HD setters (column state, double 1D) ---
KELM_EXTERN void kELMSetHD_H2ocan(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osno(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osfc(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_Wa(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_Begwb(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_TotalPlantStoredH2o(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osoiLiqDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osoiIceDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- HD setters (column 2D) ---
KELM_EXTERN void kELMSetHD_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- HD setters (flux inputs, double 1D) ---
KELM_EXTERN void kELMSetHD_QflxDrain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxDrainPerched(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxSurf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxH2osfcSurf(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxInfl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxRsubSat(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxLnd2ocn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxQrgwl(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxEvapTot(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxSnwcpIce(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxIrrig(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_FSurfCol(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- HD setters (topounit, gridcell, filter) ---
KELM_EXTERN void kELMSetHD_ForcRain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_ForcSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_QflxFloodg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetHD_FilterNolakec(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- HD getters ---
KELM_EXTERN void kELMGetHD_H2osoiVol(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_Endwb(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_H2osoiLiqDepthIntg(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_H2osoiIceDepthIntg(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxDrain(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxDrainPerched(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxSurf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxH2osfcSurf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxInfl(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxRsubSat(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxLnd2ocn(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxQrgwl(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxRunoff(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxRunoffU(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxRunoffR(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxSnwcpIce(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxGlciceFrz(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetHD_QflxIrrDemand(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run HydrologyDrainage.
KELM_EXTERN void kELMComputeHydrologyDrainage(kELMType elm, kELMErrorCode *status);
/// Run HydrologyDrainage for natural columns only.
/// BeginColWaterBalance (ELM BalanceCheckMod.F90:46). Run first in the step,
/// where ELM calls it (elm_driver.F90:559): it snapshots the column water
/// inventory into `begwb` before anything moves, and fills `h2ocan_col` by
/// p2c from the patch canopy water. That second job also repairs `endwb`,
/// which reads the same column view.
KELM_EXTERN void kELMComputeBeginWaterBalanceNatural(kELMType elm,
                                                      kELMErrorCode *status);

/// Compute and return the column water inventory as it stands right now --
/// the same quantity begwb and endwb hold, from the same code, so a budget
/// built on it cannot disagree with the balance check by construction.
///
/// Intended to be called between kernels: differencing consecutive calls
/// gives each kernel's effect on total column water, which localizes a
/// non-closure to the routine that causes it. Most kernels should move
/// water between reservoirs without changing the total; one that changes
/// the total without reporting a matching flux is the leak.
KELM_EXTERN void kELMGetWaterInventoryNatural(kELMType elm, double *values,
                                               int length,
                                               kELMErrorCode *status);

/// ColWaterBalanceCheck (ELM BalanceCheckMod.F90:148). Run last in the step,
/// where ELM calls it (elm_driver.F90:1333). Differences the inventory
/// BeginColWaterBalance took against the step's fluxes and writes errh2o/dwb
/// per column and errsol/errlon/errseb/netrad per patch. Records the errors
/// rather than aborting on them: a run that does not conserve still finishes
/// and writes a tape showing where and by how much.
KELM_EXTERN void kELMComputeWaterBalanceCheckNatural(kELMType elm,
                                                      kELMErrorCode *status);

/// WaterTable (ELM SoilHydrologyMod.F90:746). Run after SoilWater and
/// before the snow kernels, matching ELM's call from
/// HydrologyNoDrainageMod.F90:290. Updates zwt/wa from aquifer recharge and
/// locates the frost and perched water tables.
///
/// Its companion, Drainage, is not a separate entry point: it runs at the
/// top of kELMComputeHydrologyDrainageNatural, where ELM calls it.
KELM_EXTERN void kELMComputeWaterTableNatural(kELMType elm,
                                               kELMErrorCode *status);

KELM_EXTERN void kELMComputeHydrologyDrainageNatural(kELMType elm, kELMErrorCode *status);
/// Run HydrologyDrainage for urban columns only.
KELM_EXTERN void kELMComputeHydrologyDrainageUrban(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  Lake persistent state
 * =================================================================== */

/// Allocate persistent lake state and wire all prognostic / inter-kernel
/// flow Views into LakeFluxes, LakeTemperature, and LakeHydrology data
/// structs.
///
/// Call AFTER kELMInitLF, kELMInitLT, and kELMInitLH.  Once called,
/// the existing per-kernel setters (kELMSetLF_*, kELMSetLT_*,
/// kELMSetLH_*) that target prognostic or flow fields write directly
/// into persistent storage, so their values carry over across timesteps
/// without any host capture/re-set roundtrip.
///
/// Static geometry and soil-property fields (dz, lakedepth, watsat, …)
/// are NOT aliased and must still be set once via the per-kernel setters.
KELM_EXTERN void kELMAllocateLakeState(kELMType elm,
                                         int numCols, int numPatches,
                                         kELMErrorCode *status);

/* ===================================================================
 *  Lake surface (coupled path, plan Stage 6.5)
 *
 *  lakeCol: the lake landunit's own container, a peer of the natural and
 *  urban ones. ELM puts one patch, of weight 1, on each lake column, so the
 *  patch-level lake fields are lakeCol's, indexed by lake column. Fields are
 *  seeded and read by name through the restart registry ("lakecol:<field>";
 *  kELMRestartFieldFind + Get/Set).
 * =================================================================== */
KELM_EXTERN void kELMAllocateLakeSurface(kELMType elm, int numCols,
                                           kELMErrorCode *status);
/// Per-step forcing for lake columns, gathered from the natural column of the
/// same cell (lakecol:col_natcol) and the shared per-cell precipitation; the
/// driver pushes lakecol:forc_hgt, forc_solad and forc_solai itself.
/// KELM_ERR_INVALID_ARGUMENT if the shared precipitation is not allocated.
KELM_EXTERN void kELMLakeGatherForcing(kELMType elm, kELMErrorCode *status);
/// Lake ground and surface albedo, and SNICAR's per-layer absorption factors
/// for lake snow (frac_sno = 0 over lake, as ELM's).
KELM_EXTERN void kELMComputeSurfaceAlbedoLake(kELMType elm, kELMErrorCode *status);
/// Absorbed and reflected shortwave on lake columns.
KELM_EXTERN void kELMComputeSurfaceRadiationLake(kELMType elm, kELMErrorCode *status);
/// Snow grain aging on lake snow (ELM SnowAge_grain on the lake filters);
/// a no-op without the SNICAR aging tables.
KELM_EXTERN void kELMSnowAgeGrainLake(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeLakeFluxesLake(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeLakeTemperatureLake(kELMType elm, double dtime,
                                                  kELMErrorCode *status);
KELM_EXTERN void kELMComputeLakeHydrologyLake(kELMType elm, double dtime,
                                                kELMErrorCode *status);
KELM_EXTERN void kELMComputeBeginWaterBalanceLake(kELMType elm, kELMErrorCode *status);
/// lakecol:errh2o = endwb - begwb - net water input * dtime.
KELM_EXTERN void kELMComputeWaterBalanceCheckLake(kELMType elm, double dtime,
                                                    kELMErrorCode *status);

/* ── The glacier surface (glacier plan; kELMGlacier.cpp) ──────────────
 * ELM's plain istice landunit: one column and its bare-ice patch per
 * glacier landunit, packed by column. Allocate once the glacier column
 * count is known, then seed by name through the restart registry
 * ("glccol:..."). The step entry points run in ELM's driver order from
 * kELMRunStep when the surface is built. */
KELM_EXTERN void kELMAllocateGlacierSurface(kELMType elm, int numCols, kELMErrorCode *status);
KELM_EXTERN int  kELMNumGlacierColumns(kELMType elm);
/* ELM: SurfaceAlbedoType albice, the bare land-ice albedo (lnd_in albice). */
KELM_EXTERN void kELMSetAlbice(kELMType elm, double vis, double nir, kELMErrorCode *status);
KELM_EXTERN void kELMGlacierGatherForcing(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeBeginWaterBalanceGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeCanopyHydrologyGlacier(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSurfaceRadiationGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeCanopyTemperatureGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeBareGroundFluxesGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeGroundHeatFluxGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSoilTemperatureGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSoilFluxesGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSnowWaterGlacier(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSnowLayersGlacier(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeHydrologyDrainageGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeWaterBalanceCheckGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMSnowAgeGrainGlacier(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSurfaceAlbedoGlacier(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  LakeFluxes (LF)
 * =================================================================== */

/// Initialize LakeFluxes data.
KELM_EXTERN void kELMInitLF(kELMType elm, int numCols, int numPatches,
                               int numTopounits, int numGridcells,
                               kELMErrorCode *status);

// --- LF setters (mapping, int 1D) ---
KELM_EXTERN void kELMSetLF_PatchColumn(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_PatchTopounit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ColGridcell(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- LF setters (column 1D) ---
KELM_EXTERN void kELMSetLF_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_TGrndIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_Lakedepth(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_Lakefetch(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_Savedtke1(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_UstLakeIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_Z0mgColIn(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LF setters (column 2D) ---
KELM_EXTERN void kELMSetLF_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_DzLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_TLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_TSoisno(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- LF setters (patch 1D) ---
KELM_EXTERN void kELMSetLF_Sabg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcHgtUPatch(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcHgtTPatch(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcHgtQPatch(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_FsdsNirD(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_FsdsNirI(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_FsrNirD(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_FsrNirI(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LF setters (patch 2D) ---
KELM_EXTERN void kELMSetLF_SabgLyr(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- LF setters (topounit forcing) ---
KELM_EXTERN void kELMSetLF_ForcT(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcTh(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcQ(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcPbot(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcRho(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcU(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcV(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcLwrad(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcRain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLF_ForcSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LF setters (gridcell) ---
KELM_EXTERN void kELMSetLF_Lat(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LF getters (column outputs) ---
KELM_EXTERN void kELMGetLF_TGrndOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Z0mgColOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Z0hgCol(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Z0qgCol(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_UstLakeOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Betaprime(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Ks(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Ws(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_LakeRaw(kELMType elm, double *values, int length, kELMErrorCode *status);

// --- LF getters (patch outputs) ---
KELM_EXTERN void kELMGetLF_EflxShGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxShTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxLhGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxLhTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxLwradOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxLwradNet(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxGnet(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_EflxSoilGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Taux(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Tauy(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_QflxEvapSoi(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_QflxEvapTot(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_QflxPrecGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Ram1(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_Ram1Lake(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_TRef2m(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_QRef2m(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_RhRef2m(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_TVeg(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLF_SabgChk(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run LakeFluxes over all lake patches.
KELM_EXTERN void kELMComputeLakeFluxes(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  LakeTemperature (LT)
 * =================================================================== */

/// Initialize LakeTemperature data.
KELM_EXTERN void kELMInitLT(kELMType elm, int numCols, int numPatches,
                               double dtime, kELMErrorCode *status);

// --- LT setters (mapping) ---
KELM_EXTERN void kELMSetLT_PatchColumn(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- LT setters (column 1D) ---
KELM_EXTERN void kELMSetLT_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Lakedepth(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Etal(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Ks(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Ws(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_LakeRaw(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_TGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_H2osnoIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_SnowDepthIn(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LT setters (column 2D) ---
KELM_EXTERN void kELMSetLT_DzLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_ZLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Z(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Zi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_TLakeIn(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_TSoisnoIn(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_LakeIcefracIn(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_H2osoiLiqIn(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_H2osoiIceIn(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Watsat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Tksatu(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Tkmg(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Tkdry(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_Csol(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- LT setters (patch 1D) ---
KELM_EXTERN void kELMSetLT_Sabg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_FsdsNirD(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_FsdsNirI(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_FsrNirD(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_FsrNirI(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_EflxGnetIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_EflxShTotIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_EflxShGrndIn(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLT_EflxSoilGrndIn(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LT setters (patch 2D) ---
KELM_EXTERN void kELMSetLT_SabgLyr(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- LT getters (column 1D outputs) ---
KELM_EXTERN void kELMGetLT_LakeIcethick(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_Savedtke1(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_Betaprime(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_Lakeresist(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_HcSoi(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_HcSoisno(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_Errsoi(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_H2osnoOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_SnowDepthOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_QflxSnofrzCol(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_QflxSnomelt(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_QflxSnowMelt(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_EflxSnomelt(kELMType elm, double *values, int length, kELMErrorCode *status);

// --- LT getters (column 2D outputs) ---
KELM_EXTERN void kELMGetLT_TLakeOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_TSoisnoOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_LakeIcefracOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_H2osoiLiqOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_H2osoiIceOut(kELMType elm, double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_FracIceold(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

// --- LT getters (patch outputs) ---
KELM_EXTERN void kELMGetLT_EflxShTotOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_EflxShGrndOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_EflxSoilGrndOut(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLT_EflxGnetOut(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run LakeTemperature.
KELM_EXTERN void kELMComputeLakeTemperature(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  LakeHydrology (LH)
 * =================================================================== */

/// Initialize LakeHydrology data.
KELM_EXTERN void kELMInitLH(kELMType elm, int numCols, int numPatches,
                               int numTopounits, int numGridcells,
                               double dtime, kELMErrorCode *status);

// --- LH setters (mapping) ---
KELM_EXTERN void kELMSetLH_PatchColumn(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_PatchTopounit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_ColTopounit(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_ColGridcell(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- LH setters (topounit forcing) ---
KELM_EXTERN void kELMSetLH_ForcRain(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_ForcSnow(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_ForcT(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LH setters (gridcell) ---
KELM_EXTERN void kELMSetLH_QflxFloodg(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LH setters (column 1D int) ---
KELM_EXTERN void kELMSetLH_Snl(kELMType elm, const int *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_DoCapsnow(kELMType elm, const int *values, int length, kELMErrorCode *status);

// --- LH setters (column 1D double) ---
KELM_EXTERN void kELMSetLH_H2osno(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_SnowDepth(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_TGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_Begwb(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_H2osoiLiqDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_H2osoiIceDepthIntg(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_QflxSnomelt(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_QflxSnowMelt(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_EflxSnomelt(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LH setters (column 2D double) ---
KELM_EXTERN void kELMSetLH_Dz(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_Z(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_Zi(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_H2osoiLiq(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_H2osoiIce(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_TSoisno(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_FracIceold(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_SnwRds(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_Watsat(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_DzLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_TLake(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_LakeIcefrac(kELMType elm, const double *values, const int size[2], kELMErrorCode *status);

// --- LH setters (column 2D int) ---
KELM_EXTERN void kELMSetLH_Imelt(kELMType elm, const int *values, const int size[2], kELMErrorCode *status);

// --- LH setters (patch 1D) ---
KELM_EXTERN void kELMSetLH_QflxEvapSoi(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_QflxEvapTot(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_EflxShTot(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_EflxShGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_EflxSoilGrnd(kELMType elm, const double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMSetLH_EflxGnet(kELMType elm, const double *values, int length, kELMErrorCode *status);

// --- LH getters (column 1D outputs) ---
KELM_EXTERN void kELMGetLH_Endwb(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxQrgwl(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxRunoff(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSurf(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxDrain(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxTopSoil(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSlTopSoil(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxFloodc(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxInfl(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_Snowice(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_Snowliq(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_H2osnoTop(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_FracSnoEff(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_SnotTop(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_DTdzTop(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_SnwRdsTop(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_SnoLiqTop(kELMType elm, double *values, int length, kELMErrorCode *status);

// --- LH getters (column 2D output) ---
KELM_EXTERN void kELMGetLH_H2osoiVol(kELMType elm, double *values, const int size[2], kELMErrorCode *status);

// --- LH getters (patch outputs) ---
KELM_EXTERN void kELMGetLH_QflxPrecGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSnowGrndPatch(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxRainGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxEvapGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSubSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxDewSnow(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxDewGrnd(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSnwcpIce(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_QflxSnwcpLiq(kELMType elm, double *values, int length, kELMErrorCode *status);
KELM_EXTERN void kELMGetLH_EflxGrndLake(kELMType elm, double *values, int length, kELMErrorCode *status);

/// Run LakeHydrology.
KELM_EXTERN void kELMComputeLakeHydrology(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  History output — minimal monthly (h0-equivalent) registry
 *
 *  A masterlist of natural-vegetation-column fields is registered
 *  unconditionally inside kELMCreate (RegisterAllHistoryFields,
 *  History.cpp) -- registering a NEW field needs a rebuild, the same as
 *  ELM's hist_addfld1d would. Which already-registered fields end up
 *  accumulating is runtime-selectable via the functions below -- ELM's
 *  hist_fincl equivalent, no rebuild needed.
 * =================================================================== */

/// Activate every masterlist field registered with default_active=true.
/// Call once, before any kELMHistoryActivate calls for namelist additions.
KELM_EXTERN void kELMHistoryActivateDefaults(kELMType elm,
                                               kELMErrorCode *status);

/// Activate one masterlist field by exact name. KELM_ERR_INVALID_ARGUMENT
/// if the name is unknown or already active. KELM_ERR_INTERNAL if the
/// field is PATCH_TO_COL and the sum(wtcol)==1 per-column invariant its
/// reduction assumes does not hold.
KELM_EXTERN void kELMHistoryActivate(kELMType elm, const char *name,
                                       kELMErrorCode *status);

/// Lake blending for history (plan Stage 6.5, L5): per natural column (one
/// per cell), the packed lake column of the same cell (-1 for none) and the
/// natural and lake landunit weights on the cell. Each field's lake value
/// follows its LakeRule (HistData.h); without this call a cell's value is its
/// natural column's.
/// Per natural column (= per cell): the cell's packed glacier column (-1 for
/// none) and the glacier landunit's weight on the cell. The glacier joins
/// the h0 cell mean by its GlacierRule (HistData.h). Call after
/// kELMHistorySetLandunitWeights.
KELM_EXTERN void kELMHistorySetGlacierWeights(kELMType elm, const int *glc_of_natcol,
                                                const double *wt_glc, int length,
                                                kELMErrorCode *status);
KELM_EXTERN void kELMHistorySetLandunitWeights(kELMType elm,
                                                 const int *lake_of_natcol,
                                                 const double *wt_nat,
                                                 const double *wt_lake,
                                                 int length,
                                                 kELMErrorCode *status);

/// Urban blending for history (plan Stage 6.7, U6). Per natural column (one
/// per cell, `length` of them) the cell's packed urban landunits as a CSR
/// list: lun_idx[lun_ptr[c] .. lun_ptr[c+1]-1], nidx entries in all. Per
/// packed urban landunit (nurb) its weight on the cell; per urban column
/// (5*nurb, landunit k owning columns 5k..5k+4: roof, sunlit wall, shaded
/// wall, impervious road, pervious road) its weight on the landunit and
/// ELM's urbanf/urbans c2l scale factors. Each field's urban value follows
/// its UrbanRule (HistData.h). Call after kELMHistorySetLandunitWeights.
KELM_EXTERN void kELMHistorySetUrbanWeights(kELMType elm, const int *lun_ptr,
                                              const int *lun_idx, int nidx,
                                              const double *wt_urb_lun,
                                              const double *col_wt,
                                              const double *col_sf,
                                              const double *col_ss, int nurb,
                                              int length,
                                              kELMErrorCode *status);
/// The crop landunit's place in every history and lnd2atm cell mean (crop
/// plan C5), per natural column (= per cell) as two CSR lists: the cell's
/// active crop columns (packed, 0-based) with their weight on the cell, and
/// likewise its active crop patches. Needs kELMAllocateCrop and the
/// landunit weights (kELMHistorySetLandunitWeights) first.
KELM_EXTERN void kELMHistorySetCropWeights(kELMType elm, const int *col_ptr, const int *col_idx,
                               const double *col_wt, int ncidx, const int *pch_ptr,
                               const int *pch_idx, const double *pch_wt, int npidx,
                               int length, kELMErrorCode *status);

/// Adds ELM's crop_prog history fields (yield, planting and harvest days,
/// fertilizer, seed deficits, grain; crop plan C10) to the masterlist. BGC
/// mode, once, on every rank of a crop run, after kELMAllocateCrop and before
/// any field is activated.
KELM_EXTERN void kELMHistoryRegisterCropFields(kELMType elm, kELMErrorCode *status);

/* ===================================================================
 *  The urban surface on the coupled path (plan Stage 6.7)
 *
 *  kELMAllocateUrbanSurface: urbanCol/urbanPatch, five columns per urban
 *  landunit (5k+s, ELM column order), one patch per column; then seed by
 *  name through the restart registry ("urbcol:...", "urbpatch:...",
 *  "urban:...") and call kELMUrbanBuildFilters. Each step, in ELM's driver
 *  order, the Compute*Urban entry points run the urban branch of each
 *  module on the active urban landunits; all are no-ops without an urban
 *  surface. kELMComputeSoilFluxesUrban, ...SurfaceRunoffInfiltrationUrban
 *  and ...HydrologyDrainageUrban are declared with the shared kernels.
 * =================================================================== */
KELM_EXTERN void kELMAllocateUrbanSurface(kELMType elm, int numCols, int numPatches,
                                            kELMErrorCode *status);
KELM_EXTERN void kELMUrbanBuildFilters(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMUrbanGatherForcing(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeBeginWaterBalanceUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeUrbanRadiationUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeCanopyTemperatureUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeUrbanFluxesUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSoilTemperatureUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeWaterTableUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeWaterBalanceCheckUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSurfaceAlbedoUrban(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMComputeCanopyHydrologyUrban(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSnowWaterUrban(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSoilWaterUrban(kELMType elm, double dtime, kELMErrorCode *status);
KELM_EXTERN void kELMComputeSnowLayersUrban(kELMType elm, double dtime, kELMErrorCode *status);


/// Number of currently-active history fields, in activation order.
KELM_EXTERN int kELMHistoryActiveCount(kELMType elm, kELMErrorCode *status);

/// Name of the i-th active field (0-based). `buf` must hold at least
/// `buflen` bytes; the copy is NUL-terminated and truncated if it doesn't
/// fit.
KELM_EXTERN void kELMHistoryActiveName(kELMType elm, int i, char *buf,
                                         int buflen, kELMErrorCode *status);

/* ── Restart field registry (Stage 6) ───────────────────────────────────
 * Every piece of persistent state by name: the device views of the state
 * containers (generated list, src/main/RestartRegistry.inc) followed by one
 * "hist:<NAME>" accumulator per active history field. Index i is 0-based and
 * stable for a given configuration; match fields across files by NAME.
 * Data crosses as a flat row-major host double buffer of n1*max(n2,1)
 * values (integers exactly). n1 = n2 = 0 means the view is not allocated in
 * this configuration -- skip it. */
KELM_EXTERN void kELMRestartFieldCount(kELMType elm, int *count,
                                         kELMErrorCode *status);
/// What a restart field's leading index runs over. Rank-local packed order is
/// mapped to a layout-independent global order per kind (kelmRestMod.F90);
/// TOPO fields hold rank-local indices and are not restarted.
enum kELMRestartKind {
  KELM_RESTART_KIND_TOPO = 0,
  KELM_RESTART_KIND_CELL = 1,
  KELM_RESTART_KIND_NATCOL = 2,
  KELM_RESTART_KIND_NATPATCH = 3,
  KELM_RESTART_KIND_URBLUN = 4,
  KELM_RESTART_KIND_URBCOL = 5,
  KELM_RESTART_KIND_URBPATCH = 6,
  KELM_RESTART_KIND_LAKECOL = 7,
  /* 8 was KELM_RESTART_KIND_LAKEPATCH, merged into LAKECOL; kept unused
     so the later kinds keep their numbers. */
  KELM_RESTART_KIND_LANDUNIT = 9,
  KELM_RESTART_KIND_GLCCOL = 10,    /* glacier column (its one patch merged in) */
  KELM_RESTART_KIND_CROPCOL = 11,   /* crop column (crop plan C4), one per CFT per crop landunit */
  KELM_RESTART_KIND_CROPPATCH = 12, /* crop patch, one per crop column */
  KELM_RESTART_KIND_SUBCOL = 13,    /* every ELM column (the h1 tape) */
  KELM_RESTART_KIND_SUBPATCH = 14   /* every ELM patch (the h1 tape) */
};
KELM_EXTERN void kELMRestartFieldInfo(kELMType elm, int i, char *name,
                                        int namelen, int *n1, int *n2, int *kind,
                                        kELMErrorCode *status);
/// Index of the field named `name` ("lakecol:t_lake", ...), or -1 and
/// KELM_ERR_INVALID_ARGUMENT if there is none. Lets the driver seed and read
/// a container field by name through Get/Set, with no per-field setter.
KELM_EXTERN void kELMRestartFieldFind(kELMType elm, const char *name,
                                        int *index, kELMErrorCode *status);
KELM_EXTERN void kELMRestartFieldGet(kELMType elm, int i, double *buf,
                                       int length, kELMErrorCode *status);
KELM_EXTERN void kELMRestartFieldSet(kELMType elm, int i, const double *buf,
                                       int length, kELMErrorCode *status);
/// Whether a field is restarted (tools/restart_classes.txt). Only STATE
/// fields are written and read; INIT fields are set at initialisation on
/// every run and SCRATCH fields are recomputed every step. History
/// accumulators are STATE. KELM_RESTART_STATE_EXTRA (comma-separated fnmatch
/// patterns) promotes fields to STATE, as a testing aid.
enum kELMRestartClass {
  KELM_RESTART_CLASS_STATE = 1,
  KELM_RESTART_CLASS_INIT = 2,
  KELM_RESTART_CLASS_SCRATCH = 3
};
KELM_EXTERN void kELMRestartFieldClass(kELMType elm, int i, int *cls,
                                         kELMErrorCode *status);
/// Testing aid for the class list: fill every SCRATCH real field with
/// signaling NaN (count = fields filled). With trap == 1, also trap invalid
/// floating-point operations and report the Kokkos kernel that raised one,
/// so a SCRATCH field that is really read before it is written is named.
/// Call right after a restart read; never in production. With trap == 2,
/// poison nothing: print each SCRATCH field that still holds the poison
/// bits somewhere (count = such fields), i.e. one no kernel has stored to.
KELM_EXTERN void kELMRestartPoisonScratch(kELMType elm, int trap, int *count,
                                            kELMErrorCode *status);
/// Rebuild the natural columns' h2osoi_vol from the restored liquid and ice,
/// as ELM does on a restart read. It is not on the restart file, and the first
/// step reads it (root stress, dust) before any kernel stores it. Call after a
/// restart read, and after kELMRestartPoisonScratch.
KELM_EXTERN void kELMRestartRebuildH2osoiVol(kELMType elm, kELMErrorCode *status);
/// History steps accumulated since the last month-end reset (restart carries it).
KELM_EXTERN int kELMHistoryGetNacs(kELMType elm, kELMErrorCode *status);
KELM_EXTERN void kELMHistorySetNacs(kELMType elm, int nacs,
                                      kELMErrorCode *status);

/// The subgrid tape h1: masterlist fields accumulated per column or per patch,
/// ELM's hist_dov2xy = .false. (HistorySubgrid.cpp). It shares h0's interval:
/// kELMHistoryAccumulate steps it and kELMHistoryReset clears it.
///
/// kELMHistorySubgridSetLayout gives ELM's columns and patches in ELM's order,
/// zero-weight ones included, once, before any field is activated: the surface
/// holding each entry (kELMHistSurface), its 0-based index on that surface
/// (urban: the packed urban landunit), a column's cell, a patch's position in
/// this column list, and ELM's active flag.
enum kELMHistSurface {
  KELM_HIST_SURF_NATURAL = 0,
  KELM_HIST_SURF_CROP = 1,
  KELM_HIST_SURF_LAKE = 2,
  KELM_HIST_SURF_GLACIER = 3,
  KELM_HIST_SURF_URBAN = 4  /* + 0..4: roof, sunlit wall, shaded wall, impervious road, pervious road */
};
KELM_EXTERN void kELMHistorySubgridSetLayout(kELMType elm, int ncol, const int *col_surf,
                                               const int *col_idx, const int *col_cell,
                                               const int *col_active, int npatch,
                                               const int *pch_surf, const int *pch_idx,
                                               const int *pch_col, const int *pch_active,
                                               kELMErrorCode *status);
/// Add a masterlist field; unknown or repeated names are invalid.
KELM_EXTERN void kELMHistorySubgridActivate(kELMType elm, const char *name,
                                              kELMErrorCode *status);
KELM_EXTERN int kELMHistorySubgridCount(kELMType elm, kELMErrorCode *status);
/// Field i: strings NUL-terminated; is_patch 1 on patches, 0 on columns; nlev
/// 0 for a single level; avgflag 0 mean, 1 instantaneous, 2 maximum, 3 minimum.
KELM_EXTERN void kELMHistorySubgridInfo(kELMType elm, int i, char *name, int name_len,
                                          char *units, int units_len, char *long_name,
                                          int long_name_len, char *levdim, int levdim_len,
                                          int *is_patch, int *nlev, int *avgflag,
                                          kELMErrorCode *status);
/// Field i's interval value per entry (spval where never sampled), level-major:
/// values[l*n + entry]. The accumulators are left as they are.
KELM_EXTERN void kELMHistorySubgridGet(kELMType elm, int i, double *values, int length,
                                         kELMErrorCode *status);

/// Units string of the i-th active field. Same buffer contract as
/// kELMHistoryActiveName.
KELM_EXTERN void kELMHistoryActiveUnits(kELMType elm, int i, char *buf,
                                          int buflen, kELMErrorCode *status);

/// Long-name string of the i-th active field. Same buffer contract as
/// kELMHistoryActiveName.
KELM_EXTERN void kELMHistoryActiveLongName(kELMType elm, int i, char *buf,
                                             int buflen,
                                             kELMErrorCode *status);

/// 1 if the i-th active field's avgflag is AVG (needs month-end
/// normalize-by-nacs and a "time: mean" cell_methods attribute); 0 for
/// INST/MAX/MIN fields, whose hbuf is already the month-end answer.
KELM_EXTERN int kELMHistoryActiveIsAvg(kELMType elm, int i,
                                         kELMErrorCode *status);

/// Level count of the i-th active field: 0 for a single-level field, the
/// levgrnd extent for a multi-level (column, level) one.
KELM_EXTERN int kELMHistoryActiveNlev(kELMType elm, int i,
                                        kELMErrorCode *status);

/// Level dimension name of the i-th active multi-level field ("levgrnd",
/// "levlak"); empty for a single-level field.
KELM_EXTERN void kELMHistoryActiveLevDim(kELMType elm, int i, char *buf,
                                           int buflen, kELMErrorCode *status);

/// Accumulate one step into every active field's hbuf. Pure device work --
/// call once per internal step, after phenology/SurfaceAlbedo (see the
/// plan for why: those update ELAI/ESAI/LAISUN/LAISHA after this step's
/// other state is otherwise final).
KELM_EXTERN void kELMHistoryAccumulate(kELMType elm, kELMErrorCode *status);

/// Divide every active AVG field's hbuf by the accumulated step count, in
/// place. Call once at month-end, before kELMHistoryGetField.
KELM_EXTERN void kELMHistoryNormalize(kELMType elm, kELMErrorCode *status);

/// Copy an active field's (normalized) hbuf out to a host buffer of
/// numNaturalColumns values, by name. A multi-level field fills
/// numNaturalColumns*nlev values, level-major: values[l*ncol + c].
KELM_EXTERN void kELMHistoryGetField(kELMType elm, const char *name,
                                       double *values, int length,
                                       kELMErrorCode *status);

/// Coupler export (ELM: lnd2atmMod :: lnd2atm). Number of fields in the
/// table kELMGetLnd2Atm returns; the Fortran side checks it against its own.
KELM_EXTERN int kELMLnd2AtmFieldCount(void);

/// Give the export its own natural patch map: per natural column its patch
/// count and first patch (0-based), per natural patch its weight on the
/// column. Call once at init, before the first kELMComputeLnd2Atm.
KELM_EXTERN void kELMLnd2AtmSetPatchMap(kELMType elm, const int *col_npfts,
                                         const int *col_pfti, int ncol,
                                         const double *wtcol, int npatch,
                                         kELMErrorCode *status);

/// Form the gridcell means of the coupler export on the device, from the
/// current state: landunit-weighted over natural, lake and urban, in
/// lnd2atm's sign (positive up for the turbulent and longwave fluxes).
KELM_EXTERN void kELMComputeLnd2Atm(kELMType elm, kELMErrorCode *status);

/// Copy the table to the host: values[f*ncell + c], a Fortran (ncell, nfield)
/// array. ncell = number of natural columns (one per cell).
KELM_EXTERN void kELMGetLnd2Atm(kELMType elm, double *values, int ncell, int nfield,
                                kELMErrorCode *status);

/// Zero every active field's hbuf and reset the step counter to 0. Call
/// once at month-end, after kELMHistoryGetField has pulled every active
/// field.
KELM_EXTERN void kELMHistoryReset(kELMType elm, kELMErrorCode *status);

#endif /* KELM_H */
