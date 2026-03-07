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
/// @param[out] elm                Opaque handle (allocated on success)
/// @param[out] status             Error code
ELMXX_EXTERN void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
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
 *  Physics (added incrementally per phase)
 * =================================================================== */

/* Phase 1: SurfaceRadiation
 *   ELMXX_EXTERN void ELMxxComputeSurfaceRadiation(ELMxxType elm,
 *                                                   ELMxxErrorCode *status);
 */

/* Phase 2: UrbanRadiation
 *   ELMXX_EXTERN void ELMxxComputeUrbanRadiation(ELMxxType elm,
 *                                                 ELMxxErrorCode *status);
 */

#endif /* ELMXX_H */
