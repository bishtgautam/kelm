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

/// Integer 1-D patch variable (buf length = numNatPatches).
int ELMxxDiagGetPatch1DInt(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int *buf, int n);

// ============================================================================
//  Scatter-mapping query (natural-col/patch → topounit/gridcell)
// ============================================================================

/// Fill buf[0..n-1] with the 0-based full-grid topounit index for each
/// natural column.  n must equal numNatCols.
void ELMxxDiagGetColTopounit(ELMxxDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with the 0-based full-grid topounit index for each
/// natural patch.  n must equal numNatPatches.
void ELMxxDiagGetPatchTopounit(ELMxxDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with the 0-based full-grid gridcell index for each
/// natural column.  n must equal numNatCols.
void ELMxxDiagGetColGridcell(ELMxxDiagReader_t dr, int *buf, int n);

// Per-timestep scatter: topounit-indexed variable → natural-column buffer.
// buf[i] = data1d[ colTopo[i] ]  for i = 0..numNatCols-1
int ELMxxDiagGetTopo1D (ELMxxDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int n);

// Per-timestep scatter: topounit-indexed variable → natural-patch buffer.
// buf[i] = data1d[ patchTopo[i] ]  for i = 0..numNatPatches-1
int ELMxxDiagGetTopoP1D(ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

// Per-timestep scatter: gridcell-indexed variable → natural-column buffer.
// buf[i] = data1d[ colGC[i] ]  for i = 0..numNatCols-1
int ELMxxDiagGetGC1D   (ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

// Per-timestep scatter: col-level variable → patch buffer via patchColumn map.
// buf[i] = data1d[ natColFullIdx[ patchColumn[i] ] ]  for i = 0..numNatPatches-1
int ELMxxDiagGetPatchFromCol1D(ELMxxDiagReader_t dr, int ts,
                                const char *routine, const char *varname,
                                int direction, double *buf, int n);

// ============================================================================
//  Urban topology
// ============================================================================

/// Number of urban landunits discovered in the binary.
int  ELMxxDiagNumUrbanLuns(ELMxxDiagReader_t dr);

/// Fill buf[0..n-1] with 0-based gridcell index per urban landunit.
void ELMxxDiagGetUrbanLunGC(ELMxxDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with 0-based full-grid patch index of the roof
/// representative patch per urban landunit.
void ELMxxDiagGetUrbanLunRepPatch(ELMxxDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n*5-1] with 0-based full-grid column indices per urban
/// landunit per surface type.  buf[l*5 + surf] = col index for landunit l
/// and surface surf (SURF_ROOF=0 .. SURF_PERROAD=4).
void ELMxxDiagGetUrbanColBySurf(ELMxxDiagReader_t dr, int *buf, int n);

// Per-timestep urban getters (all n = numUrbanLuns):

/// By landunit index: buf[l] = data1d[ urbLunIdx[l] ]
int ELMxxDiagGetLun1D(ELMxxDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int n);

/// By landunit index (2-D): buf[j*n+l] = data2d[ urbLunIdx[l] * d2 + j ]
int ELMxxDiagGetLun2D(ELMxxDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int nrows, int ncols);

/// By gridcell scatter: buf[l] = data1d[ lunGC[l] ]
int ELMxxDiagGetGCUrban1D(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int n);

/// By roof representative patch: buf[l] = data1d[ lunRepPatch[l] ]
int ELMxxDiagGetRepPatch1D(ELMxxDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int n);

/// By roof representative patch (2-D): buf[j*n+l] = data2d[ lunRepPatch[l]*d2+j ]
int ELMxxDiagGetRepPatch2D(ELMxxDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int nrows, int ncols);

/// By per-surface column: buf[l] = data1d[ colBySurf[l*5 + surf] ]
int ELMxxDiagGetColSurf1D(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int surf, double *buf, int n);

// ============================================================================
//  Lake topology
// ============================================================================

int  ELMxxDiagNumLakeCols(ELMxxDiagReader_t dr);
int  ELMxxDiagNumLakePatches(ELMxxDiagReader_t dr);
int  ELMxxDiagNumLakeTopo(ELMxxDiagReader_t dr);
int  ELMxxDiagNumLakeGC(ELMxxDiagReader_t dr);

/// Dense 0-based lake patch → lake column mapping (length numLakePatches).
void ELMxxDiagGetLakePatchColumn(ELMxxDiagReader_t dr, int *buf, int n);

/// Dense 0-based lake patch → lake topounit mapping (length numLakePatches).
void ELMxxDiagGetLakePatchTopo(ELMxxDiagReader_t dr, int *buf, int n);

/// Dense 0-based lake column → lake gridcell mapping (length numLakeCols).
void ELMxxDiagGetLakeColGC(ELMxxDiagReader_t dr, int *buf, int n);

// Per-timestep lake getters (n = numLake{Cols,Patches,Topo,GC}):

int ELMxxDiagGetLakeCol1DInt(ELMxxDiagReader_t dr, int ts,
                               const char *routine, const char *varname,
                               int direction, int *buf, int n);

int ELMxxDiagGetLakeCol1D(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int n);

int ELMxxDiagGetLakeCol2D(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int nrows, int ncols);

/// Lake column 2-D variable cast to integer (for imelt etc.).
int ELMxxDiagGetLakeCol2DAsInt(ELMxxDiagReader_t dr, int ts,
                                 const char *routine, const char *varname,
                                 int direction, int *buf, int nrows, int ncols);

int ELMxxDiagGetLakePatch1D(ELMxxDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              int direction, double *buf, int n);

int ELMxxDiagGetLakePatch2D(ELMxxDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              int direction, double *buf, int nrows, int ncols);

/// Topounit scatter for lake: subset by lakeTopoFullIdx, n = numLakeTopo.
int ELMxxDiagGetLakeTopo1D(ELMxxDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int n);

/// Gridcell scatter for lake: subset by lakeGCFullIdx, n = numLakeGC.
int ELMxxDiagGetLakeGC1D(ELMxxDiagReader_t dr, int ts,
                           const char *routine, const char *varname,
                           int direction, double *buf, int n);

// ============================================================================
//  Full-domain getters (no subsetting)
// ============================================================================

/// Return n1 of the named variable (for dimension discovery). -1 if not found.
int ELMxxDiagGetFullDim1(ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction);

int ELMxxDiagGetFull1DInt(ELMxxDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int *buf, int n);

int ELMxxDiagGetFull1D(ELMxxDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int n);

/// Full-domain 2-D, column-major: buf[j*nrows + i].
int ELMxxDiagGetFull2D(ELMxxDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int nrows, int ncols);

/// Full-domain 2-D, skipping the first nskip elements of dim2 (soil subset).
/// Reads ncols elements starting at offset nskip.  buf[j*nrows+i] =
/// data2d[ i*(nskip+ncols) + nskip + j ].
int ELMxxDiagGetFull2DSkip(ELMxxDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, int nskip,
                             double *buf, int nrows, int ncols);

// ============================================================================
//  Snapshot getters (direction = "snapshot")
// ============================================================================

int ELMxxDiagGetSnapFull1DInt(ELMxxDiagReader_t dr, int ts,
                                const char *routine, const char *varname,
                                int *buf, int n);

int ELMxxDiagGetSnapFull1D(ELMxxDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             double *buf, int n);

/// Snapshot 2-D, natural-patch subset, column-major.
int ELMxxDiagGetSnapPatch2D(ELMxxDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              double *buf, int nrows, int ncols);

#ifdef __cplusplus
}
#endif

#endif // ELMXX_DIAGREADER_C_H
