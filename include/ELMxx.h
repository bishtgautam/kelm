#ifndef ELMXX_H
#define ELMXX_H

/// @file ELMxx.h
/// Public C API for the ELMxx library.
///
/// All functions use an opaque handle (ELMxxState) and return an error code.
/// This header is safe to include from both C and C++ translation units and
/// from Fortran via iso_c_binding (see elmxx_mod.F90).

#include <stddef.h>

#ifdef __cplusplus
#define ELMXX_EXTERN extern "C"
#else
#define ELMXX_EXTERN
#endif

/// Opaque handle to the ELMxx state object.
typedef struct _p_ELMState *ELMxxState;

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

/// Create an ELMxx state object.
///
/// @param[in]  numNaturalColumns  Number of natural soil/crop columns (>0)
/// @param[in]  numNaturalPatches  Number of natural patches (>0)
/// @param[out] state              Opaque handle (allocated on success)
/// @param[out] status             Error code
ELMXX_EXTERN void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
                              ELMxxState *state, ELMxxErrorCode *status);

/// Destroy an ELMxx state object and release all memory.
///
/// @param[in,out] state   Opaque handle (set to NULL on success)
/// @param[out]    status  Error code
ELMXX_EXTERN void ELMxxDestroy(ELMxxState *state, ELMxxErrorCode *status);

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
 *   ELMXX_EXTERN void ELMxxComputeSurfaceRadiation(ELMxxState state,
 *                                                   ELMxxErrorCode *status);
 */

/* Phase 2: UrbanRadiation
 *   ELMXX_EXTERN void ELMxxComputeUrbanRadiation(ELMxxState state,
 *                                                 ELMxxErrorCode *status);
 */

#endif /* ELMXX_H */
