/// @file DiagReaderC.h
/// C API wrapper around the C++ DiagnosticReader with topology discovery.
///
/// Fortran and other C callers can use this to open an ELM ELMDIAG1 binary,
/// query the natural (non-urban) column/patch topology, and fetch
/// per-timestep variable arrays already subsetted to the natural grid.
///
/// Layout convention: all 2-D arrays use column-major (Fortran / Kokkos
/// LayoutLeft) order.  Element (i, j) is stored at index j*nrows + i.

#ifndef ELMXX_DIAGREADER_C_H
#define ELMXX_DIAGREADER_C_H

#ifdef __cplusplus
extern "C" {
#endif

/// Opaque handle to the C-accessible diagnostic reader.
typedef void *ELMxxDiagReader_t;

// ============================================================================
//  Lifecycle
// ============================================================================

/// Open a diagnostic binary file, perform topology discovery, and return an
/// opaque reader handle.
///
/// @param path        Null-terminated path to the binary file.
/// @param dr          Output: opaque reader handle. NULL on failure.
/// @param status      Output: 0 on success, non-zero on error.
void ELMxxDiagCreate(const char *path, ELMxxDiagReader_t *dr, int *status);

/// Destroy the reader and free all memory.
void ELMxxDiagDestroy(ELMxxDiagReader_t dr);

// ============================================================================
//  Metadata
// ============================================================================

/// Number of timesteps available in the file.
int  ELMxxDiagNumTimesteps(ELMxxDiagReader_t dr);

/// Fill buf[0..n-1] with the sorted list of timestep indices.
void ELMxxDiagGetTimesteps(ELMxxDiagReader_t dr, int *buf, int n);

/// Number of natural (non-urban) columns discovered during topology analysis.
int  ELMxxDiagNumNatCols(ELMxxDiagReader_t dr);

/// Number of natural (non-urban) patches.
int  ELMxxDiagNumNatPatches(ELMxxDiagReader_t dr);

/// Fill buf[0..n-1] with the dense 0-based patch->column index mapping
/// for the natural subset (suitable for ELMxxSetPatchColumn).
void ELMxxDiagGetPatchColumn(ELMxxDiagReader_t dr, int *buf, int n);

// ============================================================================
//  Per-timestep subset extractors
// ============================================================================
//
//  Each function retrieves a named variable from the file at the given
//  timestep, extracts the natural-column or natural-patch subset, and copies
//  the result into a caller-supplied buffer.
//
//  Parameters
//    dr        : reader handle (from ELMxxDiagCreate)
//    ts        : timestep index (a value returned by ELMxxDiagGetTimesteps)
//    routine   : routine name, e.g. "surfrad"  (null-terminated C string)
//    varname   : variable name, e.g. "snl"     (null-terminated C string)
//    direction : 0 = inputs ("_in"), 1 = outputs ("_out")
//    buf       : caller-allocated output buffer
//    n / nrows / ncols : dimension(s) of the buffer
//
//  Returns 0 on success, 1 if the variable was not found.

/// Integer 1-D column variable  (buf length = numNatCols).
int ELMxxDiagGetCol1DInt(ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, int *buf, int n);

/// Real 1-D column variable  (buf length = numNatCols).
int ELMxxDiagGetCol1D   (ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

/// Real 2-D column variable, column-major layout: buf[j*nrows + i].
///   nrows = numNatCols,  ncols = second dimension (e.g. NUMRAD or NLYR).
int ELMxxDiagGetCol2D   (ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int nrows, int ncols);

/// Real 1-D patch variable  (buf length = numNatPatches).
int ELMxxDiagGetPatch1D (ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

/// Real 2-D patch variable, column-major layout: buf[j*nrows + i].
///   nrows = numNatPatches,  ncols = second dimension (e.g. NUMRAD or NLYR).
int ELMxxDiagGetPatch2D (ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int nrows, int ncols);

#ifdef __cplusplus
}
#endif

#endif // ELMXX_DIAGREADER_C_H
