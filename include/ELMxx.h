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

/// Set soil/snow temperature [K] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetTSoisno(ELMxxType elm, const double *values,
                                  const int size[2], ELMxxErrorCode *status);

/// Set soil liquid water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetH2osoiLiq(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set soil ice water [kg/m²] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetH2osoiIce(ELMxxType elm, const double *values,
                                    const int size[2], ELMxxErrorCode *status);

/// Set layer thickness [m] (C, NLEVTOT=20).
ELMXX_EXTERN void ELMxxSetDz(ELMxxType elm, const double *values,
                             const int size[2], ELMxxErrorCode *status);

/// Set saturated volumetric water content (C, NLEVSOI=10).
ELMXX_EXTERN void ELMxxSetWatsat(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set field capacity water content (C, NLEVSOI=10).
ELMXX_EXTERN void ELMxxSetWatfc(ELMxxType elm, const double *values,
                                const int size[2], ELMxxErrorCode *status);

/// Set saturated matric potential [mm] (C, NLEVSOI=10).
ELMXX_EXTERN void ELMxxSetSucsat(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status);

/// Set Clapp-Hornberger "b" parameter (C, NLEVSOI=10).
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

#endif /* ELMXX_H */
