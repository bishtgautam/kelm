#ifndef ELMXX_H
#define ELMXX_H

/// @file ELMxx.h
/// Public C API for the ELMxx library.
///
/// All functions use an opaque handle (ELMxxType) and return an error code.
/// The handle represents the entire ELM model — state, parameters, scratch
/// memory, and configuration — not just the state data.
/// This header is safe to include from both C and C++ translation units and
/// from Fortran via iso_c_binding (see elmxx_mod.F90).

#include <stddef.h>

#ifdef __cplusplus
#define ELMXX_EXTERN extern "C"
#else
#define ELMXX_EXTERN
#endif

/// Opaque handle to the ELMxx model object.
typedef struct _p_ELMxx *ELMxxType;

/// Error codes returned by all ELMxx functions.
typedef enum {
  ELMXX_SUCCESS              = 0,
  ELMXX_ERR_INVALID_ARGUMENT = 1,
  ELMXX_ERR_NOT_INITIALIZED  = 2,
  ELMXX_ERR_INTERNAL         = 3,
  ELMXX_ERR_SIZE_MISMATCH    = 4
} ELMxxErrorCode;

/* ===================================================================
 *  Lifecycle
 * =================================================================== */

/// Create an ELMxx model object.
///
/// @param[in]  numNaturalColumns  Number of natural soil/crop columns (>0)
/// @param[in]  numNaturalPatches  Number of natural patches (>0)
/// @param[in]  numUrbanLandunits  Number of urban landunits (>=0)
/// @param[out] elm                Opaque handle (allocated on success)
/// @param[out] status             Error code
ELMXX_EXTERN void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
                              int numUrbanLandunits,
                              ELMxxType *elm, ELMxxErrorCode *status);

/// Destroy an ELMxx model object and release all memory.
///
/// @param[in,out] elm     Opaque handle (set to NULL on success)
/// @param[out]    status  Error code
ELMXX_EXTERN void ELMxxDestroy(ELMxxType *elm, ELMxxErrorCode *status);

/* ===================================================================
 *  Kokkos utilities
 * =================================================================== */

/// Initialize the Kokkos runtime.  Must be called before ELMxxCreate.
ELMXX_EXTERN void ELMxxKokkosInitialize(void);

/// Finalize the Kokkos runtime.  Must be called after ELMxxDestroy.
ELMXX_EXTERN void ELMxxKokkosFinalize(void);

/// Print the Kokkos configuration to stdout.
ELMXX_EXTERN void ELMxxKokkosPrintConfiguration(void);

/// Wait for all outstanding Kokkos work. Kernels launch asynchronously on a
/// GPU, so a host timer around a C API call measures only the launch unless
/// it is fenced on both sides (perf driver, plan Stage 6.8).
ELMXX_EXTERN void ELMxxKokkosFence(void);

/// Turn on the C++ timers (src/utils/Timers.h) at `level`; 0 leaves them
/// off. `fcomm` is a Fortran MPI communicator handle. GPTL must already be
/// initialised (the E3SM driver does it). Returns 1 if the timers are on,
/// 0 if they stay off (level 0, no Pacer in this build, or GPTL not up).
ELMXX_EXTERN int ELMxxTimersInitialize(int fcomm, int level);

/// Turn the C++ timers off.
ELMXX_EXTERN void ELMxxTimersFinalize(void);

/// Query whether the library was compiled with LayoutRight.
ELMXX_EXTERN int ELMxxKokkosIsLayoutRight(void);

/// Query whether the library was compiled with LayoutLeft.
ELMXX_EXTERN int ELMxxKokkosIsLayoutLeft(void);

/* ===================================================================
 *  Setters — Column-level inputs (natural vegetation)
 *
 *  1-D setters: ELMxxSet<Field>(elm, values, length, &status)
 *     values = double* or int* array of length numNaturalColumns
 *  2-D setters: ELMxxSet<Field>(elm, values, size, &status)
 *     values = double* array of size[0]*size[1] in configured layout
 *     size   = int[2] = {numNaturalColumns, numBands_or_numLayers}
 * =================================================================== */

/// Set negative snow layer count (C,) int.
ELMXX_EXTERN void ELMxxSetSnl(ELMxxType elm, const int *values, int length,
                              ELMxxErrorCode *status);

/// Set snow depth [m] (C,).
ELMXX_EXTERN void ELMxxSetSnowDepth(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status);

/// Set snow cover fraction [0–1] (C,).
ELMXX_EXTERN void ELMxxSetFracSno(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set aerosol deposition from the atmosphere (C,14), ELM's forc_aer_grc
/// order: BC phidry/phodry/phiwet, OC phidry/phodry/phiwet, then dust
/// wet1/dry1..wet4/dry4. Consumed by AerosolFluxes inside SnowWater.
ELMXX_EXTERN void ELMxxSetForcAer(ELMxxType elm, const double *values,
                                  const int size[2], ELMxxErrorCode *status);

/// Set ground albedo, direct (C,2).
ELMXX_EXTERN void ELMxxSetAlbgrd(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set ground albedo, diffuse (C,2).
ELMXX_EXTERN void ELMxxSetAlbgri(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set soil albedo, direct (C,2).
ELMXX_EXTERN void ELMxxSetAlbsod(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set soil albedo, diffuse (C,2).
ELMXX_EXTERN void ELMxxSetAlbsoi(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set snow albedo (direct) for history (C,2).
ELMXX_EXTERN void ELMxxSetAlbsndHst(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set snow albedo (diffuse) for history (C,2).
ELMXX_EXTERN void ELMxxSetAlbsniHst(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set SNICAR direct VIS absorption (C, NLEVSNO+1).
/// Push the pure-snow SNICAR Mie tables. Each array is
/// (NUMRAD_SNW=5, IDX_MIE_SNW_MX=1471) in C order.
/// Snow-dimensioned state, (C, NLEVSNO), ELM-ordered input (slot NLEVSNO-1
/// soil-adjacent); flipped to the H7 convention internally.
/// Snow-dimensioned state read back in ELM order (slot NLEVSNO-1
/// soil-adjacent), the inverse of the matching setters.
ELMXX_EXTERN void ELMxxGetTSoisnoSno(ELMxxType elm, double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetH2osoiLiqSno(ELMxxType elm, double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetH2osoiIceSno(ELMxxType elm, double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetDzSno(ELMxxType elm, double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSnwRds(ELMxxType elm, double *values,
    const int size[2], ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetTSoisnoSno(ELMxxType elm, const double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiLiqSno(ELMxxType elm, const double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiIceSno(ELMxxType elm, const double *values,
    const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetDzSno(ELMxxType elm, const double *values,
    const int size[2], ELMxxErrorCode *status);
/// ELM-ordered and NOT flipped -- see the note at the implementation.
ELMXX_EXTERN void ELMxxSetQflxSnofrzLyr(ELMxxType elm, const double *values,
    const int size[2], ELMxxErrorCode *status);

/// Push the eight aerosol species' Mie tables, each (NAER_SNW, NUMRAD_SNW).
/// Must follow ELMxxSetSnicarOptics, which allocates the table struct.
ELMXX_EXTERN void ELMxxSetSnicarAerosolOptics(ELMxxType elm,
                                              const double *ss_alb_aer,
                                              const double *asm_prm_aer,
                                              const double *ext_cff_aer,
                                              ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetSnicarOptics(ELMxxType elm,
    const double *ss_alb_drc, const double *asm_prm_drc,
    const double *ext_cff_drc, const double *ss_alb_dfs,
    const double *asm_prm_dfs, const double *ext_cff_dfs,
    ELMxxErrorCode *status);

/// Push the snow grain-aging best-fit tables. Each array is
/// (IDX_T_MAX=11, IDX_TGRD_MAX=31, IDX_RHOS_MAX=8) in C order.
ELMXX_EXTERN void ELMxxSetSnowAgeTables(ELMxxType elm, const double *tau,
    const double *kappa, const double *drdt0, ELMxxErrorCode *status);

/// Advance snow grain radius. A no-op until both SNICAR tables are pushed.
ELMXX_EXTERN void ELMxxSnowAgeGrainNatural(ELMxxType elm,
                                           ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetFlxAbsdv(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status);

/// Set SNICAR direct NIR absorption (C, NLEVSNO+1).
ELMXX_EXTERN void ELMxxSetFlxAbsdn(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status);

/// Set SNICAR diffuse VIS absorption (C, NLEVSNO+1).
ELMXX_EXTERN void ELMxxSetFlxAbsiv(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status);

/// Set SNICAR diffuse NIR absorption (C, NLEVSNO+1).
ELMXX_EXTERN void ELMxxSetFlxAbsin(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — Patch-level inputs (natural vegetation)
 * =================================================================== */

/// Set patch→column mapping (P,) int (0-based).
ELMXX_EXTERN void ELMxxSetPatchColumn(ELMxxType elm, const int *values,
                                      int length, ELMxxErrorCode *status);

/// Set direct beam radiation [W/m²] (P,2).
ELMXX_EXTERN void ELMxxSetForcSolad(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set diffuse radiation [W/m²] (P,2).
ELMXX_EXTERN void ELMxxSetForcSolai(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set surface albedo, direct (P,2).
ELMXX_EXTERN void ELMxxSetAlbd(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set surface albedo, diffuse (P,2).
ELMXX_EXTERN void ELMxxSetAlbi(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set canopy absorbed fraction, direct (P,2).
ELMXX_EXTERN void ELMxxSetFabd(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set canopy absorbed fraction, diffuse (P,2).
ELMXX_EXTERN void ELMxxSetFabi(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set below-canopy direct/direct transmission (P,2).
ELMXX_EXTERN void ELMxxSetFtdd(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set below-canopy diffuse/direct transmission (P,2).
ELMXX_EXTERN void ELMxxSetFtid(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set below-canopy diffuse/diffuse transmission (P,2).
ELMXX_EXTERN void ELMxxSetFtii(ELMxxType elm, const double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Set effective leaf area index (P,).
ELMXX_EXTERN void ELMxxSetElai(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set sunlit canopy fraction [0–1] (P,).
ELMXX_EXTERN void ELMxxSetFsun(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — Patch-level outputs (natural vegetation)
 *
 *  1-D getters: ELMxxGet<Field>(elm, values, length, &status)
 *     values = double* buffer of length numNaturalPatches
 *  2-D getters: ELMxxGet<Field>(elm, values, size, &status)
 *     values = double* buffer of size[0]*size[1]
 *     size   = int[2] = {numNaturalPatches, numLayers}
 * =================================================================== */

/// Get total absorbed solar [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsa(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get reflected solar [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsr(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get absorbed by vegetation [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetSabv(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

/// Get absorbed by ground [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetSabg(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

/// Get absorbed by soil [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetSabgSoil(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/// Get absorbed by snow [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetSabgSnow(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/// Get penetrating top soisno layer [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetSabgPen(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get rural absorbed solar [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsaR(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

/// Get sunlit canopy fraction [0–1] (P,).
ELMXX_EXTERN void ELMxxGetFsun(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

/// Get per-layer absorption [W/m²] (P, NLEVSNO+1).
ELMXX_EXTERN void ELMxxGetSabgLyr(ELMxxType elm, double *values,
                                  const int size[2], ELMxxErrorCode *status);

/// Get PAR absorbed by vegetation [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetParveg(ELMxxType elm, double *values, int length,
                                 ELMxxErrorCode *status);

/// Get reflected direct VIS [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsrVisD(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get reflected diffuse VIS [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsrVisI(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get reflected direct NIR [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsrNirD(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get reflected diffuse NIR [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsrNirI(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get incident direct VIS [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsdsVisD(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/// Get incident diffuse VIS [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsdsVisI(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/// Get incident direct NIR [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsdsNirD(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/// Get incident diffuse NIR [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetFsdsNirI(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — Column-level outputs (natural vegetation)
 * =================================================================== */

/// Get sub-surface absorbed SW fraction (C,).
ELMXX_EXTERN void ELMxxGetSubSurfAbsSW(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — Urban landunit inputs
 *
 *  All urban setters use numUrbanLandunits as the leading dimension.
 *  1-D setters: ELMxxSetUrban<Field>(elm, values, length, &status)
 *     values = double* array of length numUrbanLandunits
 *  2-D setters: ELMxxSetUrban<Field>(elm, values, size, &status)
 *     values = double* array of size[0]*size[1] in configured layout
 *     size   = int[2] = {numUrbanLandunits, NUMRAD}
 * =================================================================== */

// --- Canyon geometry ---

/// Set canyon height-to-width ratio (L,).
ELMXX_EXTERN void ELMxxSetUrbanCanyonHWR(ELMxxType elm, const double *values,
                                         int length, ELMxxErrorCode *status);

/// Set fraction of road that is pervious [0–1] (L,).
ELMXX_EXTERN void ELMxxSetUrbanWtRoadPerv(ELMxxType elm, const double *values,
                                          int length, ELMxxErrorCode *status);

// --- View factors ---

/// Set view factor: sky from road (L,).
ELMXX_EXTERN void ELMxxSetUrbanViewFactorSR(ELMxxType elm,
                                            const double *values, int length,
                                            ELMxxErrorCode *status);

/// Set view factor: sky from wall (L,).
ELMXX_EXTERN void ELMxxSetUrbanViewFactorSW(ELMxxType elm,
                                            const double *values, int length,
                                            ELMxxErrorCode *status);

/// Set view factor: wall from road (L,).
ELMXX_EXTERN void ELMxxSetUrbanViewFactorWR(ELMxxType elm,
                                            const double *values, int length,
                                            ELMxxErrorCode *status);

/// Set view factor: road from wall (L,).
ELMXX_EXTERN void ELMxxSetUrbanViewFactorRW(ELMxxType elm,
                                            const double *values, int length,
                                            ELMxxErrorCode *status);

/// Set view factor: other wall from wall (L,).
ELMXX_EXTERN void ELMxxSetUrbanViewFactorWW(ELMxxType elm,
                                            const double *values, int length,
                                            ELMxxErrorCode *status);

// --- Emissivities ---

/// Set roof emissivity (L,).
ELMXX_EXTERN void ELMxxSetUrbanEmissivityRoof(ELMxxType elm,
                                              const double *values, int length,
                                              ELMxxErrorCode *status);

/// Set wall emissivity (sets both sunlit and shaded walls) (L,).
ELMXX_EXTERN void ELMxxSetUrbanEmissivityWall(ELMxxType elm,
                                              const double *values, int length,
                                              ELMxxErrorCode *status);

/// Set impervious road emissivity (L,).
ELMXX_EXTERN void ELMxxSetUrbanEmissivityImpRoad(ELMxxType elm,
                                                 const double *values,
                                                 int length,
                                                 ELMxxErrorCode *status);

/// Set pervious road emissivity (L,).
ELMXX_EXTERN void ELMxxSetUrbanEmissivityPerRoad(ELMxxType elm,
                                                 const double *values,
                                                 int length,
                                                 ELMxxErrorCode *status);

// --- Surface temperatures ---

/// Set roof surface temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTempRoof(ELMxxType elm, const double *values,
                                        int length, ELMxxErrorCode *status);

/// Set sunlit wall surface temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTempSunWall(ELMxxType elm, const double *values,
                                           int length, ELMxxErrorCode *status);

/// Set shaded wall surface temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTempShadeWall(ELMxxType elm,
                                             const double *values, int length,
                                             ELMxxErrorCode *status);

/// Set impervious road surface temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTempImpRoad(ELMxxType elm, const double *values,
                                           int length, ELMxxErrorCode *status);

/// Set pervious road surface temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTempPerRoad(ELMxxType elm, const double *values,
                                           int length, ELMxxErrorCode *status);

// --- Atmospheric forcing ---

/// Set downwelling longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcLwDown(ELMxxType elm, const double *values,
                                          int length, ELMxxErrorCode *status);

/// Set direct beam solar [W/m²] (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanForcSolad(ELMxxType elm, const double *values,
                                         const int size[2],
                                         ELMxxErrorCode *status);

/// Set diffuse solar [W/m²] (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanForcSolai(ELMxxType elm, const double *values,
                                         const int size[2],
                                         ELMxxErrorCode *status);

// --- SW absorption: roof ---

/// Set roof direct SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDirRoof(ELMxxType elm, const double *values,
                                           const int size[2],
                                           ELMxxErrorCode *status);

/// Set roof diffuse SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDifRoof(ELMxxType elm, const double *values,
                                           const int size[2],
                                           ELMxxErrorCode *status);

// --- SW absorption: sunlit wall ---

/// Set sunlit wall direct SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDirSunWall(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

/// Set sunlit wall diffuse SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDifSunWall(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

// --- SW absorption: shaded wall ---

/// Set shaded wall direct SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDirShadeWall(ELMxxType elm,
                                                const double *values,
                                                const int size[2],
                                                ELMxxErrorCode *status);

/// Set shaded wall diffuse SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDifShadeWall(ELMxxType elm,
                                                const double *values,
                                                const int size[2],
                                                ELMxxErrorCode *status);

// --- SW absorption: impervious road ---

/// Set impervious road direct SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDirImpRoad(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

/// Set impervious road diffuse SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDifImpRoad(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

// --- SW absorption: pervious road ---

/// Set pervious road direct SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDirPerRoad(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

/// Set pervious road diffuse SW absorption (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanSabsDifPerRoad(ELMxxType elm,
                                              const double *values,
                                              const int size[2],
                                              ELMxxErrorCode *status);

// --- Snow fractions ---

/// Set roof snow fraction [0–1] (L,).
ELMXX_EXTERN void ELMxxSetUrbanFracSnoRoof(ELMxxType elm, const double *values,
                                           int length, ELMxxErrorCode *status);

/// Set impervious road snow fraction [0–1] (L,).
ELMXX_EXTERN void ELMxxSetUrbanFracSnoImpRoad(ELMxxType elm,
                                              const double *values, int length,
                                              ELMxxErrorCode *status);

/// Set pervious road snow fraction [0–1] (L,).
ELMXX_EXTERN void ELMxxSetUrbanFracSnoPerRoad(ELMxxType elm,
                                              const double *values, int length,
                                              ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — Urban landunit outputs
 *
 *  All urban getters use numUrbanLandunits as the leading dimension.
 *  1-D getters: ELMxxGetUrban<Field>(elm, values, length, &status)
 *     values = double* buffer of length numUrbanLandunits
 * =================================================================== */

// --- Net longwave per surface ---

/// Get roof net longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanNetLwRoof(ELMxxType elm, double *values,
                                         int length, ELMxxErrorCode *status);

/// Get sunlit wall net longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanNetLwSunWall(ELMxxType elm, double *values,
                                            int length, ELMxxErrorCode *status);

/// Get shaded wall net longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanNetLwShadeWall(ELMxxType elm, double *values,
                                              int length,
                                              ELMxxErrorCode *status);

/// Get impervious road net longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanNetLwImpRoad(ELMxxType elm, double *values,
                                            int length, ELMxxErrorCode *status);

/// Get pervious road net longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanNetLwPerRoad(ELMxxType elm, double *values,
                                            int length, ELMxxErrorCode *status);

// --- Upward longwave per surface ---

/// Get roof upward longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUpLwRoof(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get sunlit wall upward longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUpLwSunWall(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get shaded wall upward longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUpLwShadeWall(ELMxxType elm, double *values,
                                             int length,
                                             ELMxxErrorCode *status);

/// Get impervious road upward longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUpLwImpRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get pervious road upward longwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUpLwPerRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

// --- Absorbed shortwave per surface ---

/// Get roof absorbed shortwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanSabgRoof(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get sunlit wall absorbed shortwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanSabgSunWall(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get shaded wall absorbed shortwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanSabgShadeWall(ELMxxType elm, double *values,
                                             int length,
                                             ELMxxErrorCode *status);

/// Get impervious road absorbed shortwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanSabgImpRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get pervious road absorbed shortwave [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanSabgPerRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

// --- Total absorbed solar per surface ---

/// Get roof total absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaRoof(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get sunlit wall total absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaSunWall(ELMxxType elm, double *values,
                                          int length, ELMxxErrorCode *status);

/// Get shaded wall total absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaShadeWall(ELMxxType elm, double *values,
                                            int length,
                                            ELMxxErrorCode *status);

/// Get impervious road total absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaImpRoad(ELMxxType elm, double *values,
                                          int length, ELMxxErrorCode *status);

/// Get pervious road total absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaPerRoad(ELMxxType elm, double *values,
                                          int length, ELMxxErrorCode *status);

// --- Urban-specific absorbed solar per surface ---

/// Get roof urban-specific absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaURoof(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get sunlit wall urban-specific absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaUSunWall(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get shaded wall urban-specific absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaUShadeWall(ELMxxType elm, double *values,
                                             int length,
                                             ELMxxErrorCode *status);

/// Get impervious road urban-specific absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaUImpRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/// Get pervious road urban-specific absorbed solar [W/m²] (L,).
ELMXX_EXTERN void ELMxxGetUrbanFsaUPerRoad(ELMxxType elm, double *values,
                                           int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Physics (added incrementally per phase)
 * =================================================================== */

/// Run the SurfaceRadiation kernel over all natural-vegetation patches.
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
ELMXX_EXTERN void ELMxxComputeSurfaceRadiation(ELMxxType elm,
                                               ELMxxErrorCode *status);

/// Run the UrbanRadiation kernel (LW + SW) over all urban landunits.
/// Inputs must be set via the urban setter API before calling this function.
/// Results are retrieved via the urban getter API after this function returns.
ELMXX_EXTERN void ELMxxComputeUrbanRadiation(ELMxxType elm,
                                              ELMxxErrorCode *status);

/// Run the UrbanFluxes kernel over all urban landunits.
ELMXX_EXTERN void ELMxxComputeUrbanFluxes(ELMxxType elm,
                                           ELMxxErrorCode *status);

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
ELMXX_EXTERN void ELMxxComputeUrbanAlbedo(ELMxxType elm,
                                          ELMxxErrorCode *status);

/// Set the next-step cosine of the solar zenith angle per landunit (L,).
ELMXX_EXTERN void ELMxxSetUrbanCoszen(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set a surface's ground humidity qg [kg/kg] (L,), UrbanFluxes' input.
ELMXX_EXTERN void ELMxxSetUrbanQg(ELMxxType elm, int surf,
                                  const double *values, int length,
                                  ELMxxErrorCode *status);

/// Set a surface's dqg/dT [1/K] (L,), UrbanFluxes' input.
ELMXX_EXTERN void ELMxxSetUrbanDqgdT(ELMxxType elm, int surf,
                                     const double *values, int length,
                                     ELMxxErrorCode *status);

/// Set the pervious road's soilalpha_u [-] (L,), UrbanFluxes' input.
ELMXX_EXTERN void ELMxxSetUrbanSoilalphaU(ELMxxType elm, const double *values,
                                          int length, ELMxxErrorCode *status);

/// Set a surface's snow mass [mm] (L,). Roof and roads only.
ELMXX_EXTERN void ELMxxSetUrbanH2osno(ELMxxType elm, int surf,
                                      const double *values, int length,
                                      ELMxxErrorCode *status);

/// Set a surface's snow-free albedo (L, NUMRAD).
ELMXX_EXTERN void ELMxxSetUrbanBaseAlbedo(ELMxxType elm, int surf, int beam,
                                          const double *values,
                                          const int size[2],
                                          ELMxxErrorCode *status);

/// Get a surface's absorbed solar per unit incident flux (L, NUMRAD).
ELMXX_EXTERN void ELMxxGetUrbanSabs(ELMxxType elm, int surf, int beam,
                                    double *values, const int size[2],
                                    ELMxxErrorCode *status);

/// Get a surface's column ground albedo, ELM albgrd/albgri (L, NUMRAD).
ELMXX_EXTERN void ELMxxGetUrbanGrndAlbedo(ELMxxType elm, int surf, int beam,
                                          double *values, const int size[2],
                                          ELMxxErrorCode *status);

/// Get a surface's patch albedo, ELM albd/albi (L, NUMRAD).
ELMXX_EXTERN void ELMxxGetUrbanSurfAlbedo(ELMxxType elm, int surf, int beam,
                                          double *values, const int size[2],
                                          ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — UrbanFluxes inputs (landunit-level)
 * =================================================================== */

/// Set urban air temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcT(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set urban potential temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcTh(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set urban specific humidity [kg/kg] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcQ(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set urban surface pressure [Pa] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcPbot(ELMxxType elm, const double *values,
                                        int length, ELMxxErrorCode *status);

/// Set urban air density [kg/m^3] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcRho(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set urban zonal wind [m/s] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcU(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set urban meridional wind [m/s] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcV(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set urban wind measurement height [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcHgtU(ELMxxType elm, const double *values,
                                        int length, ELMxxErrorCode *status);

/// Set urban temperature measurement height [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanForcHgtT(ELMxxType elm, const double *values,
                                        int length, ELMxxErrorCode *status);

/// Set urban roughness length [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanZ0Town(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set urban displacement height [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanZDTown(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set roof height [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanHtRoof(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set roof area fraction [-] (L,).
ELMXX_EXTERN void ELMxxSetUrbanWtRoof(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set canyon wind measurement height [m] (L,).
ELMXX_EXTERN void ELMxxSetUrbanWindHgtCanyon(ELMxxType elm, const double *values,
                                             int length, ELMxxErrorCode *status);

/// Set roof wet fraction [-] (L,).
ELMXX_EXTERN void ELMxxSetUrbanFwetRoof(ELMxxType elm, const double *values,
                                        int length, ELMxxErrorCode *status);

/// Set impervious road wet fraction [-] (L,).
ELMXX_EXTERN void ELMxxSetUrbanFwetImproad(ELMxxType elm, const double *values,
                                           int length, ELMxxErrorCode *status);

/// Set canyon air temperature [K] (L,).
ELMXX_EXTERN void ELMxxSetUrbanTaf(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set canyon air specific humidity [kg/kg] (L,).
ELMXX_EXTERN void ELMxxSetUrbanQaf(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — UrbanFluxes outputs (landunit-level)
 * =================================================================== */

/// Get canyon air temperature [K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanTaf(ELMxxType elm, double *values,
                                   int length, ELMxxErrorCode *status);

/// Get canyon air specific humidity [kg/kg] (L,).
ELMXX_EXTERN void ELMxxGetUrbanQaf(ELMxxType elm, double *values,
                                   int length, ELMxxErrorCode *status);

/// Get urban friction velocity [m/s] (L,).
ELMXX_EXTERN void ELMxxGetUrbanUstar(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

// --- Per-surface flux derivatives ---

/// Get roof cgrnds [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndsRoof(ELMxxType elm, double *values,
                                          int length, ELMxxErrorCode *status);

/// Get roof cgrndl [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndlRoof(ELMxxType elm, double *values,
                                          int length, ELMxxErrorCode *status);

/// Get sunlit wall cgrnds [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndsSunWall(ELMxxType elm, double *values,
                                             int length, ELMxxErrorCode *status);

/// Get shaded wall cgrnds [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndsShadeWall(ELMxxType elm, double *values,
                                               int length, ELMxxErrorCode *status);

/// Get impervious road cgrnds [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndsImpRoad(ELMxxType elm, double *values,
                                             int length, ELMxxErrorCode *status);

/// Get pervious road cgrnds [W/m^2/K] (L,).
ELMXX_EXTERN void ELMxxGetUrbanCgrndsPerRoad(ELMxxType elm, double *values,
                                             int length, ELMxxErrorCode *status);

// --- Per-surface sensible heat flux ---

/// Get roof sensible heat [W/m^2] (L,).
ELMXX_EXTERN void ELMxxGetUrbanEflxShGrndRoof(ELMxxType elm, double *values,
                                              int length, ELMxxErrorCode *status);

/// Get sunlit wall sensible heat [W/m^2] (L,).
ELMXX_EXTERN void ELMxxGetUrbanEflxShGrndSunWall(ELMxxType elm, double *values,
                                                 int length, ELMxxErrorCode *status);

/// Get shaded wall sensible heat [W/m^2] (L,).
ELMXX_EXTERN void ELMxxGetUrbanEflxShGrndShadeWall(ELMxxType elm, double *values,
                                                   int length, ELMxxErrorCode *status);

/// Get impervious road sensible heat [W/m^2] (L,).
ELMXX_EXTERN void ELMxxGetUrbanEflxShGrndImpRoad(ELMxxType elm, double *values,
                                                 int length, ELMxxErrorCode *status);

/// Get pervious road sensible heat [W/m^2] (L,).
ELMXX_EXTERN void ELMxxGetUrbanEflxShGrndPerRoad(ELMxxType elm, double *values,
                                                 int length, ELMxxErrorCode *status);

// --- Per-surface evaporation ---

/// Get roof soil evaporation [mm/s] (L,).
ELMXX_EXTERN void ELMxxGetUrbanQflxEvapSoilRoof(ELMxxType elm, double *values,
                                                int length, ELMxxErrorCode *status);

/// Get pervious road soil evaporation [mm/s] (L,).
ELMXX_EXTERN void ELMxxGetUrbanQflxEvapSoilPerRoad(ELMxxType elm, double *values,
                                                   int length, ELMxxErrorCode *status);

/// Get pervious road transpiration [mm/s] (L,).
ELMXX_EXTERN void ELMxxGetUrbanQflxTranEvapPerRoad(ELMxxType elm, double *values,
                                                   int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyHydrology column-level inputs (natural vegetation)
 * =================================================================== */

/// Set snow water equivalent [mm] (C,).
ELMXX_EXTERN void ELMxxSetH2osno(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set integrated snowfall [mm] (C,).
ELMXX_EXTERN void ELMxxSetIntSnow(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set effective snow cover fraction [0–1] (C,).
ELMXX_EXTERN void ELMxxSetFracSnoEff(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set surface water depth [mm] (C,).
ELMXX_EXTERN void ELMxxSetH2osfc(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set microtopography standard deviation [m] (C,).
ELMXX_EXTERN void ELMxxSetMicroSigma(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set SCA shape parameter n_melt (C,).
ELMXX_EXTERN void ELMxxSetNMelt(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set ground temperature [K] (C,).
ELMXX_EXTERN void ELMxxSetTGrnd(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set cap-snow flag (0/1) (C,) int.
ELMXX_EXTERN void ELMxxSetDoCapsnow(ELMxxType elm, const int *values,
                                    int length, ELMxxErrorCode *status);

/// Set snowmelt flux [mm/s] (C,).
ELMXX_EXTERN void ELMxxSetQflxSnowMelt(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set thermal snowmelt from the phase-change calculation [mm/s] (C,).
ELMXX_EXTERN void ELMxxSetQflxSnomelt(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set rain reaching the ground after canopy interception [mm/s] (C,).
ELMXX_EXTERN void ELMxxSetQflxRainGrnd(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set column-level atmospheric forcing temperature [K] (C,).
ELMXX_EXTERN void ELMxxSetForcTCol(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyHydrology patch-level inputs (natural vegetation)
 * =================================================================== */

/// Set effective stem area index (P,).
ELMXX_EXTERN void ELMxxSetEsai(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set maximum dew on leaves [mm/m²] (P,).
ELMXX_EXTERN void ELMxxSetDewmx(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set vegetation/no-vegetation flag (0/1) (P,) int.
ELMXX_EXTERN void ELMxxSetFracVegNosno(ELMxxType elm, const int *values,
                                       int length, ELMxxErrorCode *status);

/// Set canopy water [mm] (P,).
ELMXX_EXTERN void ELMxxSetH2ocan(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set rain rate [mm/s] (P,).
ELMXX_EXTERN void ELMxxSetForcRain(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set snow rate [mm/s] (P,).
ELMXX_EXTERN void ELMxxSetForcSnow(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set atmospheric temperature [K] (P,).
ELMXX_EXTERN void ELMxxSetForcT(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set patch weight within column [0–1] (P,).
ELMXX_EXTERN void ELMxxSetWtcol(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set vegetation transpiration [mm/s] (P,).
ELMXX_EXTERN void ELMxxSetQflxTranVeg(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set PFT type index (P,) int.
ELMXX_EXTERN void ELMxxSetPatchItype(ELMxxType elm, const int *values,
                                     int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopyHydrology column-level outputs (natural vegetation)
 * =================================================================== */

/// Get snow water equivalent [mm] (C,).
ELMXX_EXTERN void ELMxxGetH2osno(ELMxxType elm, double *values, int length,
                                 ELMxxErrorCode *status);

/// Get snow depth [m] (C,).
ELMXX_EXTERN void ELMxxGetSnowDepth(ELMxxType elm, double *values, int length,
                                    ELMxxErrorCode *status);

/// Get integrated snowfall [mm] (C,).
ELMXX_EXTERN void ELMxxGetIntSnow(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get snow cover fraction [0–1] (C,).
ELMXX_EXTERN void ELMxxGetFracSno(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status);

/// Get effective snow cover fraction [0–1] (C,).
ELMXX_EXTERN void ELMxxGetFracSnoEff(ELMxxType elm, double *values, int length,
                                     ELMxxErrorCode *status);

/// Get surface water fraction [0–1] (C,).
ELMXX_EXTERN void ELMxxGetFracH2osfc(ELMxxType elm, double *values, int length,
                                     ELMxxErrorCode *status);

/// Get surface water depth [mm] (C,).
ELMXX_EXTERN void ELMxxGetH2osfc(ELMxxType elm, double *values, int length,
                                 ELMxxErrorCode *status);

/// Get column-average rain on ground [mm/s] (C,).
ELMXX_EXTERN void ELMxxGetQflxRainGrnd(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get column-average snow on ground [mm/s] (C,).
ELMXX_EXTERN void ELMxxGetQflxSnowGrnd(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get negative snow layer count (C,) int.
ELMXX_EXTERN void ELMxxGetSnl(ELMxxType elm, int *values, int length,
                              ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopyHydrology patch-level outputs (natural vegetation)
 * =================================================================== */

/// Get canopy water [mm] (P,).
ELMXX_EXTERN void ELMxxGetH2ocan(ELMxxType elm, double *values, int length,
                                 ELMxxErrorCode *status);

/// Get intercepted precipitation [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxPrecIntr(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get total precipitation reaching ground [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxPrecGrnd(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get rain reaching ground per-patch [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxRainGrndPatch(ELMxxType elm, double *values,
                                            int length,
                                            ELMxxErrorCode *status);

/// Get snow reaching ground per-patch [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxSnowGrndPatch(ELMxxType elm, double *values,
                                            int length,
                                            ELMxxErrorCode *status);

/// Get wet fraction of canopy [0–1] (P,).
ELMXX_EXTERN void ELMxxGetFwet(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

/// Get dry (transpiring) fraction of canopy [0–1] (P,).
ELMXX_EXTERN void ELMxxGetFdry(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status);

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
ELMXX_EXTERN void ELMxxComputeCanopyHydrology(ELMxxType elm, double dtime,
                                               ELMxxErrorCode *status);

/// Run SnowWater: phase-change flux routing and liquid percolation in snow.
ELMXX_EXTERN void ELMxxComputeSnowWater(ELMxxType elm, double dtime,
                                        ELMxxErrorCode *status);

/// Run destructive, overburden, and melt snow compaction.
ELMXX_EXTERN void ELMxxComputeSnowCompaction(ELMxxType elm, double dtime,
                                             ELMxxErrorCode *status);

/// Combine thin and divide thick snow layers (CombineSnowLayers +
/// DivideSnowLayers).  Natural, non-lake columns only.
ELMXX_EXTERN void ELMxxComputeSnowLayers(ELMxxType elm, double dtime,
                                             ELMxxErrorCode *status);

/// Re-weight t_grnd from the post-hydrology state, as ELM does at the end of
/// HydrologyNoDrainage. Diagnostic in effect: CanopyTemperature recomputes
/// t_grnd before anything physical reads it. Natural columns.
ELMXX_EXTERN void ELMxxUpdateGroundTemperatureNatural(ELMxxType elm,
                                                      ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopySunShadeFractions patch-level inputs (natural veg)
 * =================================================================== */

/// Set LAI per canopy layer (nlevcan=1) (P,).
ELMXX_EXTERN void ELMxxSetTlaiZ(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set sunlit fraction per canopy layer (P,).
ELMXX_EXTERN void ELMxxSetFsunZ(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set absorbed sunlit leaf direct PAR fraction (P,).
ELMXX_EXTERN void ELMxxSetFabdSunZ(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set absorbed shaded leaf direct PAR fraction (P,).
ELMXX_EXTERN void ELMxxSetFabdShaZ(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set absorbed sunlit leaf diffuse PAR fraction (P,).
ELMXX_EXTERN void ELMxxSetFabiSunZ(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set absorbed shaded leaf diffuse PAR fraction (P,).
ELMXX_EXTERN void ELMxxSetFabiShaZ(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set number of canopy radiation layers (0 or 1) (P,).
ELMXX_EXTERN void ELMxxSetNrad(ELMxxType elm, const int *values,
                               int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopySunShadeFractions patch-level outputs (natural veg)
 * =================================================================== */

/// Get absorbed PAR for sunlit leaves [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetParsunZ(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get absorbed PAR for shaded leaves [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetParshaZ(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get sunlit LAI per canopy layer (P,).
ELMXX_EXTERN void ELMxxGetLaisunZ(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get shaded LAI per canopy layer (P,).
ELMXX_EXTERN void ELMxxGetLaishaZ(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get total sunlit LAI (P,).
ELMXX_EXTERN void ELMxxGetLaisun(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get total shaded LAI (P,).
ELMXX_EXTERN void ELMxxGetLaisha(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Physics — CanopySunShadeFractions
 * =================================================================== */

/// Run the CanopySunShadeFractions kernel over all natural-vegetation patches.
///
/// Inputs must be set via the setter API before calling this function.
/// Results are retrieved via the getter API after this function returns.
/// Note: fsun is also written by this kernel (use ELMxxGetFsun to retrieve).
///
/// @param elm    Opaque handle
/// @param status Error code
ELMXX_EXTERN void ELMxxComputeCanopySunShadeFractions(ELMxxType elm,
                                                      ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature column-level inputs (natural veg)
 * =================================================================== */

/// Set surface water temperature [K] (C,).
ELMXX_EXTERN void ELMxxSetTH2osfc(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set saved surface water temperature [K] (C,).
ELMXX_EXTERN void ELMxxSetTH2osfcBef(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set soil/snow temperature [K] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetTSoisno(ELMxxType elm, const double *values,
                                  const int size[2], ELMxxErrorCode *status);

/// Set soil liquid water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetH2osoiLiq(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set soil-only liquid water for shared hydrology kernels (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetH2osoiLiqSoi(ELMxxType elm, const double *values,
                                       const int size[2], ELMxxErrorCode *status);

/// Set soil ice water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetH2osoiIce(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set soil-only ice water for shared hydrology kernels (C, NLEVGRND=15).
/// Read back soil-layer liquid/ice on the naturalCol path (C, NLEVGRND).
ELMXX_EXTERN void ELMxxGetH2osoiLiqSoi(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetH2osoiIceSoi(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
/// Soil-layer temperature in the canonical _soi layout. Since the H9 expand,
/// _soi is what SoilTemperature reads: seeding _p1 alone no longer works.
ELMXX_EXTERN void ELMxxSetTSoisnoSoi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetH2osoiIceSoi(ELMxxType elm, const double *values,
                                       const int size[2], ELMxxErrorCode *status);

/// Set layer thickness [m] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetDz(ELMxxType elm, const double *values,
                             const int size[2], ELMxxErrorCode *status);

/// Set pre-phase-change ice fraction (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetFracIceold(ELMxxType elm, const double *values,
                                     const int size[2], ELMxxErrorCode *status);

/// Set start-of-timestep layer snow water equivalent (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetSweOld(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set snow/soil melt flags (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetImelt(ELMxxType elm, const int *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set snow effective grain radius [µm] (C, NLEVSNO=5).
ELMXX_EXTERN void ELMxxSetSnwRds(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set/get hydrophilic BC mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssBcphi(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssBcphi(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get hydrophobic BC mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssBcpho(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssBcpho(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get hydrophilic OC mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssOcphi(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssOcphi(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get hydrophobic OC mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssOcpho(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssOcpho(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get dust species 1 mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssDst1(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssDst1(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get dust species 2 mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssDst2(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssDst2(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get dust species 3 mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssDst3(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssDst3(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set/get dust species 4 mass in snow (C, NLEVSNO=5) [kg].
ELMXX_EXTERN void ELMxxSetMssDst4(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetMssDst4(ELMxxType elm, double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Get combined snow/soil liquid water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetH2osoiLiq(ELMxxType elm, double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Get combined snow/soil ice water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetH2osoiIce(ELMxxType elm, double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Get combined snow/soil layer thickness [m] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetDz(ELMxxType elm, double *values,
                             const int size[2], ELMxxErrorCode *status);

/// Get total snow drainage [mm/s] (C,).
ELMXX_EXTERN void ELMxxGetQflxSnowMelt(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get column qflx_infl from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
ELMXX_EXTERN void ELMxxGetQflxInflCol(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column qflx_top_soil (SurfaceRunoffInfiltration partition diagnostics).
ELMXX_EXTERN void ELMxxGetQflxTopSoilCol(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column fsat (SurfaceRunoffInfiltration partition diagnostics).
ELMXX_EXTERN void ELMxxGetFsat(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column fcov (SurfaceRunoffInfiltration partition diagnostics).
ELMXX_EXTERN void ELMxxGetFcov(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column zwt (SurfaceRunoffInfiltration partition diagnostics).
ELMXX_EXTERN void ELMxxGetZwt(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column wtfact (SurfaceRunoffInfiltration partition diagnostics).
ELMXX_EXTERN void ELMxxGetWtfact(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column eff_porosity (C, NLEVGRND).
ELMXX_EXTERN void ELMxxGetEffPorosity(ELMxxType elm, double *values, const int size[2],
                              ELMxxErrorCode *status);

/// Get column fracice (C, NLEVGRND).
ELMXX_EXTERN void ELMxxGetFracice(ELMxxType elm, double *values, const int size[2],
                              ELMxxErrorCode *status);

/// Get column qflx_surf from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
ELMXX_EXTERN void ELMxxGetQflxSurfCol(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get column qflx_drain from the natural column [mm/s]. The HD_ getters read
/// elm->hydrologyDrainage, which is input-only and reads back as zero.
ELMXX_EXTERN void ELMxxGetQflxDrainCol(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status);

/// Get water input to the soil [mm/s] (C,).
ELMXX_EXTERN void ELMxxGetQflxTopSoil(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Set soil-only layer thickness for shared hydrology kernels (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetDzSoi(ELMxxType elm, const double *values,
                                const int size[2], ELMxxErrorCode *status);

/// Set saturated volumetric water content (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetWatsat(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set soil-only saturated volumetric water content for shared hydrology kernels.
ELMXX_EXTERN void ELMxxSetWatsatSoi(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set field capacity water content (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetWatfc(ELMxxType elm, const double *values,
                                const int size[2], ELMxxErrorCode *status);

/// Set saturated matric potential [mm] (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetSucsat(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set Clapp-Hornberger "b" parameter (C, NLEVGRND=15).
ELMXX_EXTERN void ELMxxSetBsw(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status);

/// Set minimum allowed matric potential [mm] (C,).
ELMXX_EXTERN void ELMxxSetSmpmin(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set per-column atmospheric pressure [Pa] (C,).
ELMXX_EXTERN void ELMxxSetForcPbotCol(ELMxxType elm, const double *values,
                                      int length, ELMxxErrorCode *status);

/// Set per-column specific humidity [kg/kg] (C,).
ELMXX_EXTERN void ELMxxSetForcQCol(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set per-column potential temperature [K] (C,).
ELMXX_EXTERN void ELMxxSetForcThCol(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status);

/// Set surface water fraction [0–1] (C,).  Also an output of CanopyHydrology.
ELMXX_EXTERN void ELMxxSetFracH2osfc(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature patch-level inputs (natural veg)
 * =================================================================== */

/// Set canopy top height [m] (P,).
ELMXX_EXTERN void ELMxxSetHtop(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set per-patch forcing height [m] (P,).
ELMXX_EXTERN void ELMxxSetForcHgtPatch(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — PFT parameters (used by CanopyTemperature)
 * =================================================================== */

/// Set PFT roughness/htop ratio (NUMPFT+1 = 17 values).
ELMXX_EXTERN void ELMxxSetZ0mrPft(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set PFT displacement/htop ratio (NUMPFT+1 = 17 values).
ELMXX_EXTERN void ELMxxSetDisplarPft(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopyTemperature column-level outputs (natural veg)
 * =================================================================== */

/// Get ground temperature [K] (C,).
ELMXX_EXTERN void ELMxxGetTGrnd(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get surface water temperature [K] (C,).
ELMXX_EXTERN void ELMxxGetTH2osfc(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get phase-change heat flux [W/m^2] (C,).
ELMXX_EXTERN void ELMxxGetXmf(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get soil/snow temperature (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetTSoisno(ELMxxType elm, double *values,
                                  const int size[2], ELMxxErrorCode *status);

/// Get dt/cv factor (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetFact(ELMxxType elm, double *values,
                               const int size[2], ELMxxErrorCode *status);

/// Get ground emissivity [-] (C,).
ELMXX_EXTERN void ELMxxGetEmg(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get latent heat vap/sub [J/kg] (C,).
ELMXX_EXTERN void ELMxxGetHtvp(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get convective boundary height [m] (C,).
ELMXX_EXTERN void ELMxxGetZii(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get ground roughness, momentum [m] (C,).
ELMXX_EXTERN void ELMxxGetZ0mg(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get ground roughness, sensible heat [m] (C,).
ELMXX_EXTERN void ELMxxGetZ0hg(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get ground roughness, latent heat [m] (C,).
ELMXX_EXTERN void ELMxxGetZ0qg(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get ground specific humidity [kg/kg] (C,).
ELMXX_EXTERN void ELMxxGetQg(ELMxxType elm, double *values,
                             int length, ELMxxErrorCode *status);

/// Get snow surface specific humidity [kg/kg] (C,).
ELMXX_EXTERN void ELMxxGetQgSnow(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get soil surface specific humidity [kg/kg] (C,).
ELMXX_EXTERN void ELMxxGetQgSoil(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get h2osfc surface specific humidity [kg/kg] (C,).
ELMXX_EXTERN void ELMxxGetQgH2osfc(ELMxxType elm, double *values,
                                   int length, ELMxxErrorCode *status);

/// Get d(qg)/dT [1/K] (C,).
ELMXX_EXTERN void ELMxxGetDqgdT(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get humidity reduction factor [-] (C,).
ELMXX_EXTERN void ELMxxGetSoilalpha(ELMxxType elm, double *values,
                                    int length, ELMxxErrorCode *status);

/// Get evap beta factor [-] (C,).
ELMXX_EXTERN void ELMxxGetSoilbeta(ELMxxType elm, double *values,
                                   int length, ELMxxErrorCode *status);

/// Get saved soil/snow temperatures (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxGetTSsbef(ELMxxType elm, double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Get saved h2osfc temperature [K] (C,).
ELMXX_EXTERN void ELMxxGetTH2osfcBef(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get virtual potential temperature [K] (C,).
ELMXX_EXTERN void ELMxxGetThv(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopyTemperature patch-level outputs (natural veg)
 * =================================================================== */

/// Get vegetation emissivity [-] (P,).
ELMXX_EXTERN void ELMxxGetEmv(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get intermediate potential temperature [K] (P,).
ELMXX_EXTERN void ELMxxGetThm(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get roughness length, momentum [m] (P,).
ELMXX_EXTERN void ELMxxGetZ0m(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get veg roughness, momentum [m] (P,).
ELMXX_EXTERN void ELMxxGetZ0mv(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get veg roughness, sensible heat [m] (P,).
ELMXX_EXTERN void ELMxxGetZ0hv(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get veg roughness, latent heat [m] (P,).
ELMXX_EXTERN void ELMxxGetZ0qv(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get displacement height [m] (P,).
ELMXX_EXTERN void ELMxxGetDispla(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get forcing height for wind [m] (P,).
ELMXX_EXTERN void ELMxxGetForcHgtUPatch(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get forcing height for temperature [m] (P,).
ELMXX_EXTERN void ELMxxGetForcHgtTPatch(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get forcing height for humidity [m] (P,).
ELMXX_EXTERN void ELMxxGetForcHgtQPatch(ELMxxType elm, double *values,
                                        int length, ELMxxErrorCode *status);

/// Get total sensible heat flux [W/m²] (P,) — init 0 by CanopyTemperature.
ELMXX_EXTERN void ELMxxGetEflxShTot(ELMxxType elm, double *values,
                                    int length, ELMxxErrorCode *status);

/// Get total latent heat flux [W/m²] (P,) — init 0 by CanopyTemperature.
ELMXX_EXTERN void ELMxxGetEflxLhTot(ELMxxType elm, double *values,
                                    int length, ELMxxErrorCode *status);

/// Get derivative of soil energy flux [W/m²/K] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetCgrnd(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get derivative of soil SH flux [W/m²/K] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetCgrnds(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get derivative of soil LH flux [W/m²/K] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetCgrndl(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get total evaporation [mm/s] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetQflxEvapTot(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Get veg evaporation [mm/s] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetQflxEvapVeg(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Get veg transpiration [mm/s] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetQflxTranVeg(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Get leaf sensible heat flux [W/m²] (P,) — init 0.
ELMXX_EXTERN void ELMxxGetEflxShVeg(ELMxxType elm, double *values,
                                    int length, ELMxxErrorCode *status);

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
ELMXX_EXTERN void ELMxxComputeCanopyTemperature(ELMxxType elm,
                                                ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyTemperature outputs as BareGroundFluxes inputs
 *
 *  These allow the driver to set CanopyTemperature output fields
 *  directly from the diagnostic binary without running CanopyTemp.
 * =================================================================== */

/// Set thv [K] (C,).
ELMXX_EXTERN void ELMxxSetThv(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);
/// Set zii [m] (C,).
ELMXX_EXTERN void ELMxxSetZii(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);
/// Set emg [-] (C,).
ELMXX_EXTERN void ELMxxSetEmg(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);
/// Set htvp [J/kg] (C,).
ELMXX_EXTERN void ELMxxSetHtvp(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);
/// Set z0mg [m] (C,).
ELMXX_EXTERN void ELMxxSetZ0mg(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);
/// Set z0hg [m] (C,).
ELMXX_EXTERN void ELMxxSetZ0hg(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);
/// Set z0qg [m] (C,).
ELMXX_EXTERN void ELMxxSetZ0qg(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);
/// Set qg [kg/kg] (C,).
ELMXX_EXTERN void ELMxxSetQg(ELMxxType elm, const double *values,
                              int length, ELMxxErrorCode *status);
/// Set qg_snow [kg/kg] (C,).
ELMXX_EXTERN void ELMxxSetQgSnow(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);
/// Set qg_soil [kg/kg] (C,).
ELMXX_EXTERN void ELMxxSetQgSoil(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);
/// Set qg_h2osfc [kg/kg] (C,).
ELMXX_EXTERN void ELMxxSetQgH2osfc(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status);
/// Set dqgdT [kg/kg/K] (C,).
ELMXX_EXTERN void ELMxxSetDqgdT(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);
/// Set soilbeta [-] (C,).
ELMXX_EXTERN void ELMxxSetSoilbeta(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status);

/// Set thm [K] (P,).
ELMXX_EXTERN void ELMxxSetThm(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);
/// Set forc_hgt_u_patch [m] (P,).
ELMXX_EXTERN void ELMxxSetForcHgtUPatch(ELMxxType elm, const double *values,
                                         int length, ELMxxErrorCode *status);
/// Set forc_hgt_t_patch [m] (P,).
ELMXX_EXTERN void ELMxxSetForcHgtTPatch(ELMxxType elm, const double *values,
                                         int length, ELMxxErrorCode *status);
/// Set forc_hgt_q_patch [m] (P,).
ELMXX_EXTERN void ELMxxSetForcHgtQPatch(ELMxxType elm, const double *values,
                                         int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — BareGroundFluxes column-level inputs (natural veg)
 * =================================================================== */

/// Set per-column zonal wind [m/s] (C,).
ELMXX_EXTERN void ELMxxSetForcUCol(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set per-column meridional wind [m/s] (C,).
ELMXX_EXTERN void ELMxxSetForcVCol(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/// Set per-column air density [kg/m³] (C,).
ELMXX_EXTERN void ELMxxSetForcRhoCol(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set per-column gustiness [m/s] (C,).
ELMXX_EXTERN void ELMxxSetUgustCol(ELMxxType elm, const double *values,
                                   int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

/// Get aerodynamic resistance [s/m] (P,).
ELMXX_EXTERN void ELMxxGetRam1(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get zonal wind stress [kg/m/s²] (P,).
ELMXX_EXTERN void ELMxxGetTaux(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get meridional wind stress [kg/m/s²] (P,).
ELMXX_EXTERN void ELMxxGetTauy(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get ground sensible heat flux [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetEflxShGrnd(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get snow sensible heat flux [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetEflxShSnow(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get soil sensible heat flux [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetEflxShSoil(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get h2osfc sensible heat flux [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetEflxShH2osfc(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get soil evaporation [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxEvapSoi(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Get snow evaporation [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxEvSnow(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get the ground-flux partition of qflx_ev_snow into sublimation [mm/s]
/// (P,). ELM's SoilFluxesMod computes this right after the heat solve;
/// SoilTemperature_GroundHeatFluxImpl.h, ELMxx's port of that routine, does not -- these
/// getters exist to check that directly against ELM's soilflx_out record.
ELMXX_EXTERN void ELMxxGetQflxSubSnow(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Get the ground-flux partition of qflx_ev_snow into frost/dew [mm/s] (P,).
/// See ELMxxGetQflxSubSnow.
ELMXX_EXTERN void ELMxxGetQflxDewSnow(ELMxxType elm, double *values,
                                      int length, ELMxxErrorCode *status);

/// Column-level (post p2c-reduction) sibling of ELMxxGetQflxDewSnow (C,).
ELMXX_EXTERN void ELMxxGetQflxDewSnowCol(ELMxxType elm, double *values,
                                         int length, ELMxxErrorCode *status);

/// Get soil evaporation component [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxEvSoil(ELMxxType elm, double *values,
                                     int length, ELMxxErrorCode *status);

/// Get h2osfc evaporation [mm/s] (P,).
ELMXX_EXTERN void ELMxxGetQflxEvH2osfc(ELMxxType elm, double *values,
                                       int length, ELMxxErrorCode *status);

/// Get downward LW below canopy [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetDlrad(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get upward LW above surface [W/m²] (P,).
ELMXX_EXTERN void ELMxxGetUlrad(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get 2-m air temperature [K] (P,).
ELMXX_EXTERN void ELMxxGetTRef2m(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get rural 2-m air temperature [K] (P,).
ELMXX_EXTERN void ELMxxGetTRef2mR(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get 2-m specific humidity [kg/kg] (P,).
ELMXX_EXTERN void ELMxxGetQRef2m(ELMxxType elm, double *values,
                                 int length, ELMxxErrorCode *status);

/// Get 2-m relative humidity [%] (P,).
ELMXX_EXTERN void ELMxxGetRhRef2m(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get rural 2-m relative humidity [%] (P,).
ELMXX_EXTERN void ELMxxGetRhRef2mR(ELMxxType elm, double *values,
                                   int length, ELMxxErrorCode *status);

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
ELMXX_EXTERN void ELMxxComputeBareGroundFluxes(ELMxxType elm,
                                               ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — CanopyFluxes inputs
 * =================================================================== */

/// Set sunlit leaf area index [m²/m²] (P,).
ELMXX_EXTERN void ELMxxSetLaisun(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set shaded leaf area index [m²/m²] (P,).
ELMXX_EXTERN void ELMxxSetLaisha(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status);

/// Set fraction of canopy that is wet [-] (P,).
ELMXX_EXTERN void ELMxxSetFwet(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set fraction of canopy that is green and dry [-] (P,).
ELMXX_EXTERN void ELMxxSetFdry(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set vegetation absorbed solar radiation [W/m²] (P,).
ELMXX_EXTERN void ELMxxSetSabv(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set vegetation emissivity [-] (P,).
ELMXX_EXTERN void ELMxxSetEmv(ELMxxType elm, const double *values,
                              int length, ELMxxErrorCode *status);

/// Set leaf temperature [K] (P,).
ELMXX_EXTERN void ELMxxSetTVeg(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set transpiration wetness factor [-] (P,).
ELMXX_EXTERN void ELMxxSetBtran(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set leaf characteristic dimension [m] (P,).
ELMXX_EXTERN void ELMxxSetDleaf(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Set the woody lifeform flag (P,): 0 non-woody, 1 tree, 2 shrub.
/// SatellitePhenology's snow-burial branch tests `>= 1`.
ELMXX_EXTERN void ELMxxSetWoody(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status);

/// Enable the ported Photosynthesis model inside the CanopyFluxes iteration.
///
/// OFF by default. While off, CanopyFluxes reads the caller-supplied
/// rssun_iter/rssha_iter exactly as before, so a caller that has not supplied
/// photosynthesis parameters is unaffected. While on, those views are ignored
/// and the stomatal resistances are computed each Newton iteration.
ELMXX_EXTERN void ELMxxSetUsePhotosynthesis(ELMxxType elm, int enable,
                                            ELMxxErrorCode *status);

/// Set the fourteen PFT parameters that are uniform across all PFTs, in order:
/// fnr, act25, kcha, koha, cpha, vcmaxha, jmaxha, tpuha, lmrha, vcmaxhd,
/// jmaxhd, tpuhd, lmrhd, lmrse.
ELMXX_EXTERN void ELMxxSetPhotoUniform(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set the nine PFT-varying photosynthesis parameters, broadcast per patch
/// (P, 9), in order: c3psn, leafcn, flnr, fnitr, slatop, qe, theta_cj,
/// bbbopt, mbbopt.
ELMXX_EXTERN void ELMxxSetPhotoPftParams(ELMxxType elm, const double *values,
                                         const int size[2],
                                         ELMxxErrorCode *status);

/// Set absorbed PAR for the sunlit canopy layer [W/m2] (P,).
///
/// Normally produced by CanopySunShadeFractions; a setter exists so a
/// standalone driver or validation test can supply it directly, as it can for
/// the other kernel-produced inputs.
ELMXX_EXTERN void ELMxxSetParsunZ(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set absorbed PAR for the shaded canopy layer [W/m2] (P,).
ELMXX_EXTERN void ELMxxSetParshaZ(ELMxxType elm, const double *values,
                                  int length, ELMxxErrorCode *status);

/// Set daylength scaling factor [0-1] (P,).
ELMXX_EXTERN void ELMxxSetDaylFactor(ELMxxType elm, const double *values,
                                     int length, ELMxxErrorCode *status);

/// Set 10-day running mean 2 m air temperature [K] (P,).
ELMXX_EXTERN void ELMxxSetT10(ELMxxType elm, const double *values,
                              int length, ELMxxErrorCode *status);

/// Set atmospheric O2 partial pressure [Pa] (P,).
ELMXX_EXTERN void ELMxxSetOair(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set atmospheric CO2 partial pressure [Pa] (P,).
ELMXX_EXTERN void ELMxxSetCair(ELMxxType elm, const double *values,
                               int length, ELMxxErrorCode *status);

/// Set sunlit leaf-to-canopy vcmax scaling coefficient [-] (P,).
ELMXX_EXTERN void ELMxxSetVcmaxcintSun(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set shaded leaf-to-canopy vcmax scaling coefficient [-] (P,).
ELMXX_EXTERN void ELMxxSetVcmaxcintSha(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/// Set per-iteration sunlit stomatal resistance [s/m] (P, ITMAX).
ELMXX_EXTERN void ELMxxSetRssunIter(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set per-iteration shaded stomatal resistance [s/m] (P, ITMAX).
ELMXX_EXTERN void ELMxxSetRsshaIter(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set downward longwave radiation at column [W/m²] (C,).
ELMXX_EXTERN void ELMxxSetForcLwradCol(ELMxxType elm, const double *values,
                                       int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Getters — CanopyFluxes outputs
 * =================================================================== */

/// Get leaf temperature [K] (P,).
ELMXX_EXTERN void ELMxxGetTVeg(ELMxxType elm, double *values,
                               int length, ELMxxErrorCode *status);

/// Get transpiration wetness factor [-] (P,).
ELMXX_EXTERN void ELMxxGetBtran(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get leaf boundary layer resistance [s/m] (P,).
ELMXX_EXTERN void ELMxxGetRb1(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get friction velocity [m/s] (P,).
ELMXX_EXTERN void ELMxxGetUstar(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get Obukhov length [m] (P,).
ELMXX_EXTERN void ELMxxGetObu(ELMxxType elm, double *values,
                              int length, ELMxxErrorCode *status);

/// Get wind speed incl gustiness [m/s] (P,).
ELMXX_EXTERN void ELMxxGetUmPatch(ELMxxType elm, double *values,
                                  int length, ELMxxErrorCode *status);

/// Get converged sunlit stomatal resistance [s/m] (P,).
ELMXX_EXTERN void ELMxxGetRssun(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

/// Get converged shaded stomatal resistance [s/m] (P,).
ELMXX_EXTERN void ELMxxGetRssha(ELMxxType elm, double *values,
                                int length, ELMxxErrorCode *status);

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
ELMXX_EXTERN void ELMxxComputeCanopyFluxes(ELMxxType elm, double dtime,
                                           ELMxxErrorCode *status);

/* ===================================================================
 *  Persistent-state setup
 *
 *  These functions set fields in the shared naturalCol / naturalPatch
 *  workspace so that shared-kernel Compute functions can read from them.
 * =================================================================== */

/* ===================================================================
 *  Setters — column-level metadata (int 1D)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetColItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColIsSoil(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColIsCrop(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLunItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColTopounit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColGridcell(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColNpfts(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetColPfti(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetNlevbed(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — column geometry (2D)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetZ(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZiP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetDzP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetDzH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — soil thermal properties (2D)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetTkmg(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTkdry(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTksatu(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCsol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — soil hydraulic properties
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetHksat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetWtfact(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZwt(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZwtPerched(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFrostTable(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osfcThresh(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTopoSlope(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFracH2osfcAct(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — surface boundary conditions
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetHsSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHsTopSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHsH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetDhsdT(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSabgLyrCol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxBot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);


/* ===================================================================
 *  Setters — SoilTemperature outputs (intermediate)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetXmf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFact(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTssbef(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTSoisnoP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiLiqP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiIceP1(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — SoilFluxes column-level
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetXmfH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxH2osfcToSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetErrseiCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — SurfaceRunoffInfiltration inputs
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetQflxTopSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvapGrndCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxFloodc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSnowH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvSoilCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvH2osfcCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — SurfaceRunoffInfiltration outputs (also intermediate)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetQflxSurf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFsat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFcov(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFracice(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetIcefrac(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEffPorosity(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxInfl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxH2osfcSurf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxGrossInflSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxGrossEvapSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — RootWaterUpdate
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetQflxTranVegCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRootrCol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxRootsoi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — HydrologyDrainage inputs
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetH2ocanCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetWa(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetBegwb(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTotalPlantStoredH2o(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiLiqDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiIceDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDrainIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDrainPerchedIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSurfIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxH2osfcSurfIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxInflIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxRsubSatIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxLnd2ocnIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxQrgwlIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvapTotCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSnwcpIceCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxIrrig(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetFSurfCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetH2osoiVol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — HydrologyDrainage outputs (intermediate)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetEndwb(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDrain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDrainPerched(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxRsubSat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxLnd2ocn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxQrgwl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxRunoff(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSnwcpIceOut(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxGlciceFrz(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxIrrDemand(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — patch metadata (int 1D)
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetPatchLandunit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetPatchActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetIsOnSoilCol(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetIsOnCropCol(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

/* ===================================================================
 *  Setters — patch SoilFluxes in/out and outputs
 * =================================================================== */

ELMXX_EXTERN void ELMxxSetSabgSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSabgSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSabg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetDlrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetUlrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCgrnds(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCgrndl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxShVeg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvapVeg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxShGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvapSoi(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvapGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSubSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDewSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxDewGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxEvH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxLwradOut(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetEflxLwradNet(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSnwcpLiq(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetQflxSnwcpIce(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
/// Root fraction by layer (P, NLEVGRND). Static after init.
ELMXX_EXTERN void ELMxxSetRootfr(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
/// Per-patch pftcon smpsc / smpso [mm], resolved from the PFT type.
ELMXX_EXTERN void ELMxxSetSmpsc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSmpso(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
/// pftcon tc_stress [C].
ELMXX_EXTERN void ELMxxSetRootStressTcStress(ELMxxType elm, double value, ELMxxErrorCode *status);
/// Get per-patch rootr (P, NLEVGRND).
ELMXX_EXTERN void ELMxxGetRootrPatch(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxGetElai(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetEsai(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Satellite phenology: interpolate monthly LAI/SAI/height on the device.
ELMXX_EXTERN void ELMxxComputeSatellitePhenologyNatural(ELMxxType elm, int first_month, int second_month,
                                               double wt_first, double wt_second,
                                               ELMxxErrorCode *status);
/// Monthly boundary fields (P, 12), pushed once from the surface dataset.
ELMXX_EXTERN void ELMxxSetMonthlyLai(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetMonthlySai(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetMonthlyHtop(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetMonthlyHbot(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetPhenActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

/// Photosynthesis forcing: t10 running mean, daylength factor, oair/cair.
ELMXX_EXTERN void ELMxxComputePhotosynForcingNatural(ELMxxType elm, int nstep, int t10_period,
                                                     double declin, double co2_ppmv,
                                                     ELMxxErrorCode *status);
/// Gridcell latitude [rad] and maximum daylength [s], per patch. Static.
ELMXX_EXTERN void ELMxxSetLatRad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetMaxDayl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/// Albedo getters, for comparing either albedo path against ELM's records.
ELMXX_EXTERN void ELMxxGetAlbgrd(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetAlbgri(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetAlbsod(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetAlbsoi(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetAlbd(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetAlbi(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

/// SurfaceAlbedo: SoilAlbedo plus the Sellers two-stream canopy solution.
ELMXX_EXTERN void ELMxxComputeSurfaceAlbedoNatural(ELMxxType elm, ELMxxErrorCode *status);
/// Cos solar zenith angle, per column.
ELMXX_EXTERN void ELMxxSetCoszen(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSweOld(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetImeltReal(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetForcRhoCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetQflxEvapGrndCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetQflxEvapGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHsSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHsTopSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHsH2osfc(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetDhsdT(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCellLatRad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetCellLonRad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/// Derive air density and cosine solar zenith on the device. compute_rho of 0
/// skips air density, for the init-albedo call that runs before forcing.
ELMXX_EXTERN void ELMxxComputeForcingDerived(ELMxxType elm, double jday, double declin,
                                             int compute_rho, ELMxxErrorCode *status);
/// The cell-level container (forcing, derived quantities, statics), one entry
/// per rank-local gridcell; call once after ELMxxCreate.
ELMXX_EXTERN void ELMxxAllocateCells(ELMxxType elm, int numCells, ELMxxErrorCode *status);
/// Natural columns' and patches' forcing / static parameters from their cell.
ELMXX_EXTERN void ELMxxGatherNaturalForcing(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGatherNaturalStatics(ELMxxType elm, ELMxxErrorCode *status);
/// ELM soil colour class (1..20), per column.
ELMXX_EXTERN void ELMxxSetSoilColor(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
/// Leaf/stem optics per patch (P, NUMRAD), resolved from the PFT.
ELMXX_EXTERN void ELMxxSetRhol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRhos(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTaul(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetTaus(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetXl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/// Ground surface energy balance: hs_soil/hs_top_snow/hs_h2osfc/dhsdT and the
/// patch-to-column sabg_lyr reduction.
ELMXX_EXTERN void ELMxxComputeGroundHeatFluxAndDerivNatural(ELMxxType elm, ELMxxErrorCode *status);
/// Stefan-Boltzmann constant [W/m2/K4].
ELMXX_EXTERN void ELMxxSetGroundHeatFluxSb(ELMxxType elm, double value, ELMxxErrorCode *status);

/// Root water stress: btran and rootr, replacing the Fortran elmxxRootMod path.
ELMXX_EXTERN void ELMxxComputeSoilMoistStressNatural(ELMxxType elm, ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetRootrPatch(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// ── Shared-kernel metadata setters ─────────────────────────────────
//
// These write to elm->shared (SharedKernelMetadata).  Call
// ELMxxInitSharedMetadata once during setup to allocate the views,
// then use these setters each timestep to populate filter / forcing data.

/// Allocate shared-kernel metadata views (filters, forcing, temporaries).
/// Must be called before the shared-metadata setters below.
ELMXX_EXTERN void ELMxxInitSharedMetadata(ELMxxType elm,
    int numTopounits, int numGridcells,
    int numFilterNoLakeC, int numFilterNoLakeP,
    int numFilterHydrologyC,
    double dtime, ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxSetSharedFilterNolakec(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedFilterNolakep(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedFilterHydrologyc(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedFover(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedForcRain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedForcSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSharedQflxFloodg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

/* ╔═══════════════════════════════════════════════════════════════════╗
 * ║  Shared-Kernel C API                       ║
 * ║                                                                   ║
 * ║  Each kernel has:                                                 ║
 * ║    ELMxxInit<K>     — allocate the kernel data struct             ║
 * ║    ELMxxSet<K>_<F>  — set an input field                         ║
 * ║    ELMxxGet<K>_<F>  — get an output field                        ║
 * ║    ELMxxCompute<K>  — run the kernel                             ║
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
ELMXX_EXTERN void ELMxxInitST(ELMxxType elm, int numCols, double dtime,
                               ELMxxErrorCode *status);

// --- ST setters (column-level 1D) ---
ELMXX_EXTERN void ELMxxSetST_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_T_h2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_H2osno(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_FracSnoEff(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_FracH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_H2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_DzH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Nlevbed(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_HsSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_HsTopSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_HsH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_DhsdT(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_EflxBot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_ColItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_ColIsSoil(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_ColIsCrop(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_LunItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- ST setters (column-level 2D) ---
ELMXX_EXTERN void ELMxxSetST_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Z(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Zi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_TSoisno(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Watsat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Tkmg(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Tkdry(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Tksatu(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Csol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Sucsat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_Bsw(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetST_SabgLyr(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- ST getters ---
ELMXX_EXTERN void ELMxxGetST_TSoisnoOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_TH2osfcOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_H2osoiLiqOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_H2osoiIceOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_Xmf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_TGrndOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_EflxBuildingHeat(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_FactOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetST_FnOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

/// Run SoilTemperature (non-urban) over all initialized columns.
ELMXX_EXTERN void ELMxxComputeSoilTemperature(ELMxxType elm, ELMxxErrorCode *status);
/// Run SoilTemperature for natural columns only.
/// Soil water transport (Richards) on natural columns.
/// Must run after SurfaceRunoffInfiltration (supplies qflx_infl) and RootWaterUpdate
/// (supplies qflx_rootsoi), which is where ELM places SoilWater inside
/// HydrologyNoDrainage.
ELMXX_EXTERN void ELMxxComputeSoilWaterNatural(ELMxxType elm, double dtime, ELMxxErrorCode *status);

/// Soil-only node and interface depths for the Richards solve.
/// NOT the _p1 views: those carry a standing-water slot between snow and soil.
ELMXX_EXTERN void ELMxxSetZcSoi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetZiSoi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxComputeSoilTemperatureNatural(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  SoilFluxes (SF)
 * =================================================================== */

/// Initialize SoilFluxes data.
ELMXX_EXTERN void ELMxxInitSF(ELMxxType elm, int numCols, int numPatches,
                               int numLandunits, int numFilterC, int numFilterP,
                               double dtime, ELMxxErrorCode *status);

// --- SF setters (column-level 1D) ---
ELMXX_EXTERN void ELMxxSetSF_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_ColItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FracSnoEff(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FracSno(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FracH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_H2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_TGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_TH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_TH2osfcBef(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Emg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Htvp(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Xmf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_XmfH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_CH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxBuildingHeat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxH2osfcToSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_ForcLwrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_DoCapsnow(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_ColNpfts(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_ColPfti(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- SF setters (column-level 2D) ---
ELMXX_EXTERN void ELMxxSetSF_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Tssbef(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_TSoisno(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Fact(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- SF setters (patch-level 1D) ---
ELMXX_EXTERN void ELMxxSetSF_PatchColumn(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_PatchLandunit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FracVegNosno(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_PatchActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_IsOnSoilCol(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_IsOnCropCol(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Wtcol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_SabgSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_SabgSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Sabg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Dlrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Ulrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Cgrnds(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_Cgrndl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxShVeg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxEvapVeg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxTranVeg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxWasteheat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxHeatFromAc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxTraffic(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- SF setters (landunit, filter) ---
ELMXX_EXTERN void ELMxxSetSF_Urbpoi(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FilterNolakec(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_FilterNolakep(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- SF setters (patch in/out) ---
ELMXX_EXTERN void ELMxxSetSF_EflxShGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxEvapSoi(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxEvSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxEvSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxEvH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxLwradOut(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxLwradNet(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_EflxLwradNetU(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxSnwcpLiq(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSF_QflxSnwcpIce(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- SF getters (patch outputs) ---
ELMXX_EXTERN void ELMxxGetSF_EflxShTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxShTotR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxShTotU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhTotR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhTotU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhVege(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhVegt(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLhGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxSoilGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxSoilGrndR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxSoilGrndU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradNetR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradOutR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradOutU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvapTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvapCan(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvapGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxSubSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxDewSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxDewGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_ErrseiPatch(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_ErrseiCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

// --- SF getters (patch in/out — updated values) ---
ELMXX_EXTERN void ELMxxGetSF_EflxShGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvapSoi(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxEvH2osfc(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradNet(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_EflxLwradNetU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxSnwcpLiq(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSF_QflxSnwcpIce(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run SoilFluxes.
ELMXX_EXTERN void ELMxxComputeSoilFluxes(ELMxxType elm, ELMxxErrorCode *status);
/// Run SoilFluxes for natural columns only.
ELMXX_EXTERN void ELMxxComputeSoilFluxesNatural(ELMxxType elm, ELMxxErrorCode *status);
/// Run SoilFluxes for urban columns only.
ELMXX_EXTERN void ELMxxComputeSoilFluxesUrban(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  SurfaceRunoffInfiltration (SRI)
 * =================================================================== */

/// Initialize SurfaceRunoffInfiltration data.
ELMXX_EXTERN void ELMxxInitSRI(ELMxxType elm, int numCols, int numGridcells,
                                int numFilterHydro, int numFilterUrban,
                                double dtime, ELMxxErrorCode *status);

// --- SRI setters (column metadata, int 1D) ---
ELMXX_EXTERN void ELMxxSetSRI_Ctype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_ColGridcell(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_Nlevbed(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_ColIsSoil(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_ColIsCrop(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- SRI setters (column 2D) ---
ELMXX_EXTERN void ELMxxSetSRI_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_Watsat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_Hksat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- SRI setters (column 1D state) ---
ELMXX_EXTERN void ELMxxSetSRI_Wtfact(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_Zwt(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_ZwtPerched(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FrostTable(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_H2osfcThresh(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_TopoSlope(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_H2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FracH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FracH2osfcAct(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FracSnoEff(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- SRI setters (flux inputs) ---
ELMXX_EXTERN void ELMxxSetSRI_QflxTopSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_QflxEvapGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_QflxFloodc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_QflxSnowH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_QflxEvSoil(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_QflxEvH2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- SRI setters (gridcell, filter) ---
ELMXX_EXTERN void ELMxxSetSRI_Fover(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FilterHydrologyc(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetSRI_FilterUrbanc(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- SRI getters ---
ELMXX_EXTERN void ELMxxGetSRI_QflxSurf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_Fsat(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_Fcov(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_Fracice(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_Icefrac(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_EffPorosity(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_QflxInfl(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_QflxH2osfcSurf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_QflxGrossInflSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetSRI_QflxGrossEvapSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run SurfaceRunoffInfiltration.
ELMXX_EXTERN void ELMxxComputeSurfaceRunoffInfiltrationMixed(ELMxxType elm, ELMxxErrorCode *status);
/// Run SurfaceRunoffInfiltration for natural columns only.
ELMXX_EXTERN void ELMxxComputeSurfaceRunoffInfiltration(ELMxxType elm, ELMxxErrorCode *status);
/// Run SurfaceRunoffInfiltration for urban columns only.
ELMXX_EXTERN void ELMxxComputeSurfaceRunoffInfiltrationUrban(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  RootWaterUpdate (RWU)
 * =================================================================== */

/// Initialize RootWaterUpdate data.
ELMXX_EXTERN void ELMxxInitRWU(ELMxxType elm, int numCols, int numPatches,
                                int numFilterC, ELMxxErrorCode *status);

// --- RWU setters ---
ELMXX_EXTERN void ELMxxSetRWU_Nlevbed(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_Npfts(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_Pfti(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_RootrPatch(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_QflxTranVegPatch(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_PatchWtcol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_PatchActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_QflxTranVegCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetRWU_FilterHydrologyc(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- RWU getters ---
ELMXX_EXTERN void ELMxxGetRWU_RootrCol(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetRWU_QflxRootsoi(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

/// Run RootWaterUpdate.
ELMXX_EXTERN void ELMxxComputeRootWaterUpdate(ELMxxType elm, ELMxxErrorCode *status);
/// Run RootWaterUpdate for natural columns only.
ELMXX_EXTERN void ELMxxComputeRootWaterUpdateNatural(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  HydrologyDrainage (HD)
 * =================================================================== */

/// Initialize HydrologyDrainage data.
ELMXX_EXTERN void ELMxxInitHD(ELMxxType elm, int numCols, int numTopounits,
                               int numGridcells, int numFilterC,
                               double dtime, ELMxxErrorCode *status);

// --- HD setters (column metadata, int 1D) ---
ELMXX_EXTERN void ELMxxSetHD_Ctype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_LunItype(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_LunUrbpoi(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ColIsSoil(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ColIsCrop(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ColActive(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ColTopounit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ColGridcell(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- HD setters (column state, double 1D) ---
ELMXX_EXTERN void ELMxxSetHD_H2ocan(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osno(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osfc(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_Wa(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_Begwb(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_TotalPlantStoredH2o(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osoiLiqDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osoiIceDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- HD setters (column 2D) ---
ELMXX_EXTERN void ELMxxSetHD_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- HD setters (flux inputs, double 1D) ---
ELMXX_EXTERN void ELMxxSetHD_QflxDrain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxDrainPerched(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxSurf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxH2osfcSurf(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxInfl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxRsubSat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxLnd2ocn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxQrgwl(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxEvapTot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxSnwcpIce(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxIrrig(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_FSurfCol(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- HD setters (topounit, gridcell, filter) ---
ELMXX_EXTERN void ELMxxSetHD_ForcRain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_ForcSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_QflxFloodg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetHD_FilterNolakec(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- HD getters ---
ELMXX_EXTERN void ELMxxGetHD_H2osoiVol(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_Endwb(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_H2osoiLiqDepthIntg(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_H2osoiIceDepthIntg(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxDrain(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxDrainPerched(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxSurf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxH2osfcSurf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxInfl(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxRsubSat(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxLnd2ocn(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxQrgwl(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxRunoff(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxRunoffU(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxRunoffR(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxSnwcpIce(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxGlciceFrz(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetHD_QflxIrrDemand(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run HydrologyDrainage.
ELMXX_EXTERN void ELMxxComputeHydrologyDrainage(ELMxxType elm, ELMxxErrorCode *status);
/// Run HydrologyDrainage for natural columns only.
/// BeginColWaterBalance (ELM BalanceCheckMod.F90:46). Run first in the step,
/// where ELM calls it (elm_driver.F90:559): it snapshots the column water
/// inventory into `begwb` before anything moves, and fills `h2ocan_col` by
/// p2c from the patch canopy water. That second job also repairs `endwb`,
/// which reads the same column view.
ELMXX_EXTERN void ELMxxComputeBeginWaterBalanceNatural(ELMxxType elm,
                                                      ELMxxErrorCode *status);

/// Compute and return the column water inventory as it stands right now --
/// the same quantity begwb and endwb hold, from the same code, so a budget
/// built on it cannot disagree with the balance check by construction.
///
/// Intended to be called between kernels: differencing consecutive calls
/// gives each kernel's effect on total column water, which localizes a
/// non-closure to the routine that causes it. Most kernels should move
/// water between reservoirs without changing the total; one that changes
/// the total without reporting a matching flux is the leak.
ELMXX_EXTERN void ELMxxGetWaterInventoryNatural(ELMxxType elm, double *values,
                                               int length,
                                               ELMxxErrorCode *status);

/// ColWaterBalanceCheck (ELM BalanceCheckMod.F90:148). Run last in the step,
/// where ELM calls it (elm_driver.F90:1333). Differences the inventory
/// BeginColWaterBalance took against the step's fluxes and writes errh2o/dwb
/// per column and errsol/errlon/errseb/netrad per patch. Records the errors
/// rather than aborting on them: a run that does not conserve still finishes
/// and writes a tape showing where and by how much.
ELMXX_EXTERN void ELMxxComputeWaterBalanceCheckNatural(ELMxxType elm,
                                                      ELMxxErrorCode *status);

/// WaterTable (ELM SoilHydrologyMod.F90:746). Run after SoilWater and
/// before the snow kernels, matching ELM's call from
/// HydrologyNoDrainageMod.F90:290. Updates zwt/wa from aquifer recharge and
/// locates the frost and perched water tables.
///
/// Its companion, Drainage, is not a separate entry point: it runs at the
/// top of ELMxxComputeHydrologyDrainageNatural, where ELM calls it.
ELMXX_EXTERN void ELMxxComputeWaterTableNatural(ELMxxType elm,
                                               ELMxxErrorCode *status);

ELMXX_EXTERN void ELMxxComputeHydrologyDrainageNatural(ELMxxType elm, ELMxxErrorCode *status);
/// Run HydrologyDrainage for urban columns only.
ELMXX_EXTERN void ELMxxComputeHydrologyDrainageUrban(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  Lake persistent state
 * =================================================================== */

/// Allocate persistent lake state and wire all prognostic / inter-kernel
/// flow Views into LakeFluxes, LakeTemperature, and LakeHydrology data
/// structs.
///
/// Call AFTER ELMxxInitLF, ELMxxInitLT, and ELMxxInitLH.  Once called,
/// the existing per-kernel setters (ELMxxSetLF_*, ELMxxSetLT_*,
/// ELMxxSetLH_*) that target prognostic or flow fields write directly
/// into persistent storage, so their values carry over across timesteps
/// without any host capture/re-set roundtrip.
///
/// Static geometry and soil-property fields (dz, lakedepth, watsat, …)
/// are NOT aliased and must still be set once via the per-kernel setters.
ELMXX_EXTERN void ELMxxAllocateLakeState(ELMxxType elm,
                                         int numCols, int numPatches,
                                         ELMxxErrorCode *status);

/* ===================================================================
 *  Lake surface (coupled path, plan Stage 6.5)
 *
 *  lakeCol/lakePatch: the lake landunit's own containers, peers of the
 *  natural and urban ones. Fields are seeded and read by name through the
 *  restart registry ("lakecol:<field>", "lakepatch:<field>";
 *  ELMxxRestartFieldFind + Get/Set). One patch per lake column, packed in
 *  the same order: numPatches must equal numCols.
 * =================================================================== */
ELMXX_EXTERN void ELMxxAllocateLakeSurface(ELMxxType elm, int numCols,
                                           int numPatches,
                                           ELMxxErrorCode *status);
/// Per-step forcing for lake columns, gathered from the natural column of the
/// same cell (lakecol:col_natcol) and the shared per-cell precipitation; the
/// driver pushes lakepatch:forc_hgt, forc_solad and forc_solai itself.
/// ELMXX_ERR_INVALID_ARGUMENT if the shared precipitation is not allocated.
ELMXX_EXTERN void ELMxxLakeGatherForcing(ELMxxType elm, ELMxxErrorCode *status);
/// Lake ground and patch albedo, and SNICAR's per-layer absorption factors
/// for lake snow (frac_sno = 0 over lake, as ELM's).
ELMXX_EXTERN void ELMxxComputeSurfaceAlbedoLake(ELMxxType elm, ELMxxErrorCode *status);
/// Absorbed and reflected shortwave on lake patches.
ELMXX_EXTERN void ELMxxComputeSurfaceRadiationLake(ELMxxType elm, ELMxxErrorCode *status);
/// Snow grain aging on lake snow (ELM SnowAge_grain on the lake filters);
/// a no-op without the SNICAR aging tables.
ELMXX_EXTERN void ELMxxSnowAgeGrainLake(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeLakeFluxesLake(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeLakeTemperatureLake(ELMxxType elm, double dtime,
                                                  ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeLakeHydrologyLake(ELMxxType elm, double dtime,
                                                ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeBeginWaterBalanceLake(ELMxxType elm, ELMxxErrorCode *status);
/// lakecol:errh2o = endwb - begwb - net water input * dtime.
ELMXX_EXTERN void ELMxxComputeWaterBalanceCheckLake(ELMxxType elm, double dtime,
                                                    ELMxxErrorCode *status);

/* ===================================================================
 *  LakeFluxes (LF)
 * =================================================================== */

/// Initialize LakeFluxes data.
ELMXX_EXTERN void ELMxxInitLF(ELMxxType elm, int numCols, int numPatches,
                               int numTopounits, int numGridcells,
                               ELMxxErrorCode *status);

// --- LF setters (mapping, int 1D) ---
ELMXX_EXTERN void ELMxxSetLF_PatchColumn(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_PatchTopounit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ColGridcell(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- LF setters (column 1D) ---
ELMXX_EXTERN void ELMxxSetLF_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_TGrndIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_Lakedepth(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_Lakefetch(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_Savedtke1(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_UstLakeIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_Z0mgColIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LF setters (column 2D) ---
ELMXX_EXTERN void ELMxxSetLF_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_DzLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_TLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_TSoisno(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- LF setters (patch 1D) ---
ELMXX_EXTERN void ELMxxSetLF_Sabg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcHgtUPatch(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcHgtTPatch(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcHgtQPatch(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_FsdsNirD(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_FsdsNirI(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_FsrNirD(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_FsrNirI(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LF setters (patch 2D) ---
ELMXX_EXTERN void ELMxxSetLF_SabgLyr(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- LF setters (topounit forcing) ---
ELMXX_EXTERN void ELMxxSetLF_ForcT(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcTh(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcQ(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcPbot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcRho(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcU(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcV(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcLwrad(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcRain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLF_ForcSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LF setters (gridcell) ---
ELMXX_EXTERN void ELMxxSetLF_Lat(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LF getters (column outputs) ---
ELMXX_EXTERN void ELMxxGetLF_TGrndOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Z0mgColOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Z0hgCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Z0qgCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_UstLakeOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Betaprime(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Ks(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Ws(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_LakeRaw(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

// --- LF getters (patch outputs) ---
ELMXX_EXTERN void ELMxxGetLF_EflxShGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxShTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxLhGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxLhTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxLwradOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxLwradNet(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxGnet(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_EflxSoilGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Taux(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Tauy(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_QflxEvapSoi(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_QflxEvapTot(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_QflxPrecGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Ram1(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_Ram1Lake(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_TRef2m(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_QRef2m(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_RhRef2m(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_TVeg(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLF_SabgChk(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run LakeFluxes over all lake patches.
ELMXX_EXTERN void ELMxxComputeLakeFluxes(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  LakeTemperature (LT)
 * =================================================================== */

/// Initialize LakeTemperature data.
ELMXX_EXTERN void ELMxxInitLT(ELMxxType elm, int numCols, int numPatches,
                               double dtime, ELMxxErrorCode *status);

// --- LT setters (mapping) ---
ELMXX_EXTERN void ELMxxSetLT_PatchColumn(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- LT setters (column 1D) ---
ELMXX_EXTERN void ELMxxSetLT_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Lakedepth(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Etal(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Ks(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Ws(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_LakeRaw(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_TGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_H2osnoIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_SnowDepthIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LT setters (column 2D) ---
ELMXX_EXTERN void ELMxxSetLT_DzLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_ZLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Z(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Zi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_TLakeIn(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_TSoisnoIn(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_LakeIcefracIn(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_H2osoiLiqIn(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_H2osoiIceIn(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Watsat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Tksatu(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Tkmg(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Tkdry(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_Csol(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- LT setters (patch 1D) ---
ELMXX_EXTERN void ELMxxSetLT_Sabg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_FsdsNirD(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_FsdsNirI(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_FsrNirD(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_FsrNirI(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_EflxGnetIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_EflxShTotIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_EflxShGrndIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLT_EflxSoilGrndIn(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LT setters (patch 2D) ---
ELMXX_EXTERN void ELMxxSetLT_SabgLyr(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- LT getters (column 1D outputs) ---
ELMXX_EXTERN void ELMxxGetLT_LakeIcethick(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_Savedtke1(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_Betaprime(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_Lakeresist(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_HcSoi(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_HcSoisno(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_Errsoi(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_H2osnoOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_SnowDepthOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_QflxSnofrzCol(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_QflxSnomelt(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_QflxSnowMelt(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_EflxSnomelt(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

// --- LT getters (column 2D outputs) ---
ELMXX_EXTERN void ELMxxGetLT_TLakeOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_TSoisnoOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_LakeIcefracOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_H2osoiLiqOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_H2osoiIceOut(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_FracIceold(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

// --- LT getters (patch outputs) ---
ELMXX_EXTERN void ELMxxGetLT_EflxShTotOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_EflxShGrndOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_EflxSoilGrndOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLT_EflxGnetOut(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run LakeTemperature.
ELMXX_EXTERN void ELMxxComputeLakeTemperature(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  LakeHydrology (LH)
 * =================================================================== */

/// Initialize LakeHydrology data.
ELMXX_EXTERN void ELMxxInitLH(ELMxxType elm, int numCols, int numPatches,
                               int numTopounits, int numGridcells,
                               double dtime, ELMxxErrorCode *status);

// --- LH setters (mapping) ---
ELMXX_EXTERN void ELMxxSetLH_PatchColumn(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_PatchTopounit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_ColTopounit(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_ColGridcell(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- LH setters (topounit forcing) ---
ELMXX_EXTERN void ELMxxSetLH_ForcRain(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_ForcSnow(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_ForcT(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LH setters (gridcell) ---
ELMXX_EXTERN void ELMxxSetLH_QflxFloodg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LH setters (column 1D int) ---
ELMXX_EXTERN void ELMxxSetLH_Snl(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_DoCapsnow(ELMxxType elm, const int *values, int length, ELMxxErrorCode *status);

// --- LH setters (column 1D double) ---
ELMXX_EXTERN void ELMxxSetLH_H2osno(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_SnowDepth(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_TGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_Begwb(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_H2osoiLiqDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_H2osoiIceDepthIntg(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_QflxSnomelt(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_QflxSnowMelt(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_EflxSnomelt(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LH setters (column 2D double) ---
ELMXX_EXTERN void ELMxxSetLH_Dz(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_Z(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_Zi(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_H2osoiLiq(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_H2osoiIce(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_TSoisno(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_FracIceold(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_SnwRds(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_Watsat(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_DzLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_TLake(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_LakeIcefrac(ELMxxType elm, const double *values, const int size[2], ELMxxErrorCode *status);

// --- LH setters (column 2D int) ---
ELMXX_EXTERN void ELMxxSetLH_Imelt(ELMxxType elm, const int *values, const int size[2], ELMxxErrorCode *status);

// --- LH setters (patch 1D) ---
ELMXX_EXTERN void ELMxxSetLH_QflxEvapSoi(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_QflxEvapTot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_EflxShTot(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_EflxShGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_EflxSoilGrnd(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxSetLH_EflxGnet(ELMxxType elm, const double *values, int length, ELMxxErrorCode *status);

// --- LH getters (column 1D outputs) ---
ELMXX_EXTERN void ELMxxGetLH_Endwb(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxQrgwl(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxRunoff(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSurf(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxDrain(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxTopSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSlTopSoil(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxFloodc(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxInfl(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_Snowice(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_Snowliq(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_H2osnoTop(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_FracSnoEff(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_SnotTop(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_DTdzTop(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_SnwRdsTop(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_SnoLiqTop(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

// --- LH getters (column 2D output) ---
ELMXX_EXTERN void ELMxxGetLH_H2osoiVol(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status);

// --- LH getters (patch outputs) ---
ELMXX_EXTERN void ELMxxGetLH_QflxPrecGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSnowGrndPatch(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxRainGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxEvapGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSubSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxDewSnow(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxDewGrnd(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSnwcpIce(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_QflxSnwcpLiq(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxGetLH_EflxGrndLake(ELMxxType elm, double *values, int length, ELMxxErrorCode *status);

/// Run LakeHydrology.
ELMXX_EXTERN void ELMxxComputeLakeHydrology(ELMxxType elm, ELMxxErrorCode *status);

/* ===================================================================
 *  History output — minimal monthly (h0-equivalent) registry
 *
 *  A masterlist of natural-vegetation-column fields is registered
 *  unconditionally inside ELMxxCreate (RegisterAllHistoryFields,
 *  History.cpp) -- registering a NEW field needs a rebuild, the same as
 *  ELM's hist_addfld1d would. Which already-registered fields end up
 *  accumulating is runtime-selectable via the functions below -- ELM's
 *  hist_fincl equivalent, no rebuild needed.
 * =================================================================== */

/// Activate every masterlist field registered with default_active=true.
/// Call once, before any ELMxxHistoryActivate calls for namelist additions.
ELMXX_EXTERN void ELMxxHistoryActivateDefaults(ELMxxType elm,
                                               ELMxxErrorCode *status);

/// Activate one masterlist field by exact name. ELMXX_ERR_INVALID_ARGUMENT
/// if the name is unknown or already active. ELMXX_ERR_INTERNAL if the
/// field is PATCH_TO_COL and the sum(wtcol)==1 per-column invariant its
/// reduction assumes does not hold.
ELMXX_EXTERN void ELMxxHistoryActivate(ELMxxType elm, const char *name,
                                       ELMxxErrorCode *status);

/// Lake blending for history (plan Stage 6.5, L5): per natural column (one
/// per cell), the packed lake column of the same cell (-1 for none) and the
/// natural and lake landunit weights on the cell. Each field's lake value
/// follows its LakeRule (HistData.h); without this call a cell's value is its
/// natural column's.
ELMXX_EXTERN void ELMxxHistorySetLandunitWeights(ELMxxType elm,
                                                 const int *lake_of_natcol,
                                                 const double *wt_nat,
                                                 const double *wt_lake,
                                                 int length,
                                                 ELMxxErrorCode *status);

/// Urban blending for history (plan Stage 6.7, U6). Per natural column (one
/// per cell, `length` of them) the cell's packed urban landunits as a CSR
/// list: lun_idx[lun_ptr[c] .. lun_ptr[c+1]-1], nidx entries in all. Per
/// packed urban landunit (nurb) its weight on the cell; per urban column
/// (5*nurb, landunit k owning columns 5k..5k+4: roof, sunlit wall, shaded
/// wall, impervious road, pervious road) its weight on the landunit and
/// ELM's urbanf/urbans c2l scale factors. Each field's urban value follows
/// its UrbanRule (HistData.h). Call after ELMxxHistorySetLandunitWeights.
ELMXX_EXTERN void ELMxxHistorySetUrbanWeights(ELMxxType elm, const int *lun_ptr,
                                              const int *lun_idx, int nidx,
                                              const double *wt_urb_lun,
                                              const double *col_wt,
                                              const double *col_sf,
                                              const double *col_ss, int nurb,
                                              int length,
                                              ELMxxErrorCode *status);

/* ===================================================================
 *  The urban surface on the coupled path (plan Stage 6.7)
 *
 *  ELMxxAllocateUrbanSurface: urbanCol/urbanPatch, five columns per urban
 *  landunit (5k+s, ELM column order), one patch per column; then seed by
 *  name through the restart registry ("urbcol:...", "urbpatch:...",
 *  "urban:...") and call ELMxxUrbanBuildFilters. Each step, in ELM's driver
 *  order, the Compute*Urban entry points run the urban branch of each
 *  module on the active urban landunits; all are no-ops without an urban
 *  surface. ELMxxComputeSoilFluxesUrban, ...SurfaceRunoffInfiltrationUrban
 *  and ...HydrologyDrainageUrban are declared with the shared kernels.
 * =================================================================== */
ELMXX_EXTERN void ELMxxAllocateUrbanSurface(ELMxxType elm, int numCols, int numPatches,
                                            ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxUrbanBuildFilters(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxUrbanGatherForcing(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeBeginWaterBalanceUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeUrbanRadiationUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeCanopyTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeUrbanFluxesUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeSoilTemperatureUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeWaterTableUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeWaterBalanceCheckUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeSurfaceAlbedoUrban(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeCanopyHydrologyUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeSnowWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeSoilWaterUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxComputeSnowLayersUrban(ELMxxType elm, double dtime, ELMxxErrorCode *status);


/// Number of currently-active history fields, in activation order.
ELMXX_EXTERN int ELMxxHistoryActiveCount(ELMxxType elm, ELMxxErrorCode *status);

/// Name of the i-th active field (0-based). `buf` must hold at least
/// `buflen` bytes; the copy is NUL-terminated and truncated if it doesn't
/// fit.
ELMXX_EXTERN void ELMxxHistoryActiveName(ELMxxType elm, int i, char *buf,
                                         int buflen, ELMxxErrorCode *status);

/* ── Restart field registry (Stage 6) ───────────────────────────────────
 * Every piece of persistent state by name: the device views of the state
 * containers (generated list, src/main/RestartRegistry.inc) followed by one
 * "hist:<NAME>" accumulator per active history field. Index i is 0-based and
 * stable for a given configuration; match fields across files by NAME.
 * Data crosses as a flat row-major host double buffer of n1*max(n2,1)
 * values (integers exactly). n1 = n2 = 0 means the view is not allocated in
 * this configuration -- skip it. */
ELMXX_EXTERN void ELMxxRestartFieldCount(ELMxxType elm, int *count,
                                         ELMxxErrorCode *status);
/// What a restart field's leading index runs over. Rank-local packed order is
/// mapped to a layout-independent global order per kind (elmxxRestMod.F90);
/// TOPO fields hold rank-local indices and are not restarted.
enum ELMxxRestartKind {
  ELMXX_RESTART_KIND_TOPO = 0,
  ELMXX_RESTART_KIND_CELL = 1,
  ELMXX_RESTART_KIND_NATCOL = 2,
  ELMXX_RESTART_KIND_NATPATCH = 3,
  ELMXX_RESTART_KIND_URBLUN = 4,
  ELMXX_RESTART_KIND_URBCOL = 5,
  ELMXX_RESTART_KIND_URBPATCH = 6,
  ELMXX_RESTART_KIND_LAKECOL = 7,
  ELMXX_RESTART_KIND_LAKEPATCH = 8,
  ELMXX_RESTART_KIND_LANDUNIT = 9
};
ELMXX_EXTERN void ELMxxRestartFieldInfo(ELMxxType elm, int i, char *name,
                                        int namelen, int *n1, int *n2, int *kind,
                                        ELMxxErrorCode *status);
/// Index of the field named `name` ("lakecol:t_lake", ...), or -1 and
/// ELMXX_ERR_INVALID_ARGUMENT if there is none. Lets the driver seed and read
/// a container field by name through Get/Set, with no per-field setter.
ELMXX_EXTERN void ELMxxRestartFieldFind(ELMxxType elm, const char *name,
                                        int *index, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxRestartFieldGet(ELMxxType elm, int i, double *buf,
                                       int length, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxRestartFieldSet(ELMxxType elm, int i, const double *buf,
                                       int length, ELMxxErrorCode *status);
/// History steps accumulated since the last month-end reset (restart carries it).
ELMXX_EXTERN int ELMxxHistoryGetNacs(ELMxxType elm, ELMxxErrorCode *status);
ELMXX_EXTERN void ELMxxHistorySetNacs(ELMxxType elm, int nacs,
                                      ELMxxErrorCode *status);

/// Units string of the i-th active field. Same buffer contract as
/// ELMxxHistoryActiveName.
ELMXX_EXTERN void ELMxxHistoryActiveUnits(ELMxxType elm, int i, char *buf,
                                          int buflen, ELMxxErrorCode *status);

/// Long-name string of the i-th active field. Same buffer contract as
/// ELMxxHistoryActiveName.
ELMXX_EXTERN void ELMxxHistoryActiveLongName(ELMxxType elm, int i, char *buf,
                                             int buflen,
                                             ELMxxErrorCode *status);

/// 1 if the i-th active field's avgflag is AVG (needs month-end
/// normalize-by-nacs and a "time: mean" cell_methods attribute); 0 for
/// INST/MAX/MIN fields, whose hbuf is already the month-end answer.
ELMXX_EXTERN int ELMxxHistoryActiveIsAvg(ELMxxType elm, int i,
                                         ELMxxErrorCode *status);

/// Level count of the i-th active field: 0 for a single-level field, the
/// levgrnd extent for a multi-level (column, level) one.
ELMXX_EXTERN int ELMxxHistoryActiveNlev(ELMxxType elm, int i,
                                        ELMxxErrorCode *status);

/// Level dimension name of the i-th active multi-level field ("levgrnd",
/// "levlak"); empty for a single-level field.
ELMXX_EXTERN void ELMxxHistoryActiveLevDim(ELMxxType elm, int i, char *buf,
                                           int buflen, ELMxxErrorCode *status);

/// Accumulate one step into every active field's hbuf. Pure device work --
/// call once per internal step, after phenology/SurfaceAlbedo (see the
/// plan for why: those update ELAI/ESAI/LAISUN/LAISHA after this step's
/// other state is otherwise final).
ELMXX_EXTERN void ELMxxHistoryAccumulate(ELMxxType elm, ELMxxErrorCode *status);

/// Divide every active AVG field's hbuf by the accumulated step count, in
/// place. Call once at month-end, before ELMxxHistoryGetField.
ELMXX_EXTERN void ELMxxHistoryNormalize(ELMxxType elm, ELMxxErrorCode *status);

/// Copy an active field's (normalized) hbuf out to a host buffer of
/// numNaturalColumns values, by name. A multi-level field fills
/// numNaturalColumns*nlev values, level-major: values[l*ncol + c].
ELMXX_EXTERN void ELMxxHistoryGetField(ELMxxType elm, const char *name,
                                       double *values, int length,
                                       ELMxxErrorCode *status);

/// Zero every active field's hbuf and reset the step counter to 0. Call
/// once at month-end, after ELMxxHistoryGetField has pulled every active
/// field.
ELMXX_EXTERN void ELMxxHistoryReset(ELMxxType elm, ELMxxErrorCode *status);

#endif /* ELMXX_H */
