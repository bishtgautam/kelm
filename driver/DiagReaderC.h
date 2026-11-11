/// @file DiagReaderC.h
/// C API wrapper around the C++ DiagnosticReader with topology discovery.
///
/// Fortran and other C callers can use this to open an ELM ELMDIAG1 binary,
/// query the natural (non-urban) column/patch topology, and fetch
/// per-timestep variable arrays already subsetted to the natural grid.
///
/// Layout convention: all 2-D arrays use column-major (Fortran / Kokkos
/// LayoutLeft) order.  Element (i, j) is stored at index j*nrows + i.

#ifndef KELM_DIAGREADER_C_H
#define KELM_DIAGREADER_C_H

#ifdef __cplusplus
extern "C" {
#endif

/// Opaque handle to the C-accessible diagnostic reader.
typedef void *kELMDiagReader_t;

// ============================================================================
//  Lifecycle
// ============================================================================

/// Open a diagnostic binary file, perform topology discovery, and return an
/// opaque reader handle.
///
/// @param path        Null-terminated path to the binary file.
/// @param dr          Output: opaque reader handle. NULL on failure.
/// @param status      Output: 0 on success, non-zero on error.
void kELMDiagCreate(const char *path, kELMDiagReader_t *dr, int *status);

/// Destroy the reader and free all memory.
void kELMDiagDestroy(kELMDiagReader_t dr);

// ============================================================================
//  Metadata
// ============================================================================

/// Number of timesteps available in the file.
int  kELMDiagNumTimesteps(kELMDiagReader_t dr);

/// Fill buf[0..n-1] with the sorted list of timestep indices.
void kELMDiagGetTimesteps(kELMDiagReader_t dr, int *buf, int n);

/// Number of natural (non-urban) columns discovered during topology analysis.
int  kELMDiagNumNatCols(kELMDiagReader_t dr);

/// Number of natural (non-urban) patches.
int  kELMDiagNumNatPatches(kELMDiagReader_t dr);

/// Fill buf[0..n-1] with the dense 0-based patch->column index mapping
/// for the natural subset (suitable for kELMSetPatchColumn).
void kELMDiagGetPatchColumn(kELMDiagReader_t dr, int *buf, int n);

// ============================================================================
//  Per-timestep subset extractors
// ============================================================================
//
//  Each function retrieves a named variable from the file at the given
//  timestep, extracts the natural-column or natural-patch subset, and copies
//  the result into a caller-supplied buffer.
//
//  Parameters
//    dr        : reader handle (from kELMDiagCreate)
//    ts        : timestep index (a value returned by kELMDiagGetTimesteps)
//    routine   : routine name, e.g. "surfrad"  (null-terminated C string)
//    varname   : variable name, e.g. "snl"     (null-terminated C string)
//    direction : 0 = inputs ("_in"), 1 = outputs ("_out")
//    buf       : caller-allocated output buffer
//    n / nrows / ncols : dimension(s) of the buffer
//
//  Returns 0 on success, 1 if the variable was not found.

/// Integer 1-D column variable  (buf length = numNatCols).
int kELMDiagGetCol1DInt(kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, int *buf, int n);

/// Real 1-D column variable  (buf length = numNatCols).
int kELMDiagGetCol1D   (kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

/// Real 2-D column variable, column-major layout: buf[j*nrows + i].
///   nrows = numNatCols,  ncols = second dimension (e.g. NUMRAD or NLYR).
int kELMDiagGetCol2D   (kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int nrows, int ncols);

/// Real 1-D patch variable  (buf length = numNatPatches).
int kELMDiagGetPatch1D (kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

/// Real 2-D patch variable, column-major layout: buf[j*nrows + i].
///   nrows = numNatPatches,  ncols = second dimension (e.g. NUMRAD or NLYR).
int kELMDiagGetPatch2D (kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int nrows, int ncols);

/// Integer 1-D patch variable (buf length = numNatPatches).
int kELMDiagGetPatch1DInt(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int *buf, int n);

// ============================================================================
//  Scatter-mapping query (natural-col/patch → topounit/gridcell)
// ============================================================================

/// Fill buf[0..n-1] with the 0-based full-grid topounit index for each
/// natural column.  n must equal numNatCols.
void kELMDiagGetColTopounit(kELMDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with the 0-based full-grid topounit index for each
/// natural patch.  n must equal numNatPatches.
void kELMDiagGetPatchTopounit(kELMDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with the 0-based full-grid gridcell index for each
/// natural column.  n must equal numNatCols.
void kELMDiagGetColGridcell(kELMDiagReader_t dr, int *buf, int n);

// Per-timestep scatter: topounit-indexed variable → natural-column buffer.
// buf[i] = data1d[ colTopo[i] ]  for i = 0..numNatCols-1
int kELMDiagGetTopo1D (kELMDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int n);

// Per-timestep scatter: topounit-indexed variable → natural-patch buffer.
// buf[i] = data1d[ patchTopo[i] ]  for i = 0..numNatPatches-1
int kELMDiagGetTopoP1D(kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

// Per-timestep scatter: gridcell-indexed variable → natural-column buffer.
// buf[i] = data1d[ colGC[i] ]  for i = 0..numNatCols-1
int kELMDiagGetGC1D   (kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, double *buf, int n);

// Per-timestep scatter: col-level variable → patch buffer via patchColumn map.
// buf[i] = data1d[ natColFullIdx[ patchColumn[i] ] ]  for i = 0..numNatPatches-1
int kELMDiagGetPatchFromCol1D(kELMDiagReader_t dr, int ts,
                                const char *routine, const char *varname,
                                int direction, double *buf, int n);

// ============================================================================
//  Urban topology
// ============================================================================

/// Number of urban landunits discovered in the binary.
int  kELMDiagNumUrbanLuns(kELMDiagReader_t dr);

/// Fill buf[0..n-1] with 0-based gridcell index per urban landunit.
void kELMDiagGetUrbanLunGC(kELMDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n-1] with 0-based full-grid patch index of the roof
/// representative patch per urban landunit.
void kELMDiagGetUrbanLunRepPatch(kELMDiagReader_t dr, int *buf, int n);

/// Fill buf[0..n*5-1] with 0-based full-grid column indices per urban
/// landunit per surface type.  buf[l*5 + surf] = col index for landunit l
/// and surface surf (SURF_ROOF=0 .. SURF_PERROAD=4).
void kELMDiagGetUrbanColBySurf(kELMDiagReader_t dr, int *buf, int n);

// Per-timestep urban getters (all n = numUrbanLuns):

/// By landunit index: buf[l] = data1d[ urbLunIdx[l] ]
int kELMDiagGetLun1D(kELMDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int n);

/// By landunit index (2-D): buf[j*n+l] = data2d[ urbLunIdx[l] * d2 + j ]
int kELMDiagGetLun2D(kELMDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int nrows, int ncols);

/// By gridcell scatter: buf[l] = data1d[ lunGC[l] ]
int kELMDiagGetGCUrban1D(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int n);

/// By roof representative patch: buf[l] = data1d[ lunRepPatch[l] ]
int kELMDiagGetRepPatch1D(kELMDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int n);

/// By roof representative patch (2-D): buf[j*n+l] = data2d[ lunRepPatch[l]*d2+j ]
int kELMDiagGetRepPatch2D(kELMDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int nrows, int ncols);

/// By per-surface column: buf[l] = data1d[ colBySurf[l*5 + surf] ]
int kELMDiagGetColSurf1D(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int surf, double *buf, int n);

// ============================================================================
//  Lake topology
// ============================================================================

int  kELMDiagNumLakeCols(kELMDiagReader_t dr);
int  kELMDiagNumLakePatches(kELMDiagReader_t dr);
int  kELMDiagNumLakeTopo(kELMDiagReader_t dr);
int  kELMDiagNumLakeGC(kELMDiagReader_t dr);

/// Dense 0-based lake patch → lake column mapping (length numLakePatches).
void kELMDiagGetLakePatchColumn(kELMDiagReader_t dr, int *buf, int n);

/// Dense 0-based lake patch → lake topounit mapping (length numLakePatches).
void kELMDiagGetLakePatchTopo(kELMDiagReader_t dr, int *buf, int n);

/// Dense 0-based lake column → lake gridcell mapping (length numLakeCols).
void kELMDiagGetLakeColGC(kELMDiagReader_t dr, int *buf, int n);

// Per-timestep lake getters (n = numLake{Cols,Patches,Topo,GC}):

int kELMDiagGetLakeCol1DInt(kELMDiagReader_t dr, int ts,
                               const char *routine, const char *varname,
                               int direction, int *buf, int n);

int kELMDiagGetLakeCol1D(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int n);

int kELMDiagGetLakeCol2D(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, double *buf, int nrows, int ncols);

/// Lake column 2-D variable cast to integer (for imelt etc.).
int kELMDiagGetLakeCol2DAsInt(kELMDiagReader_t dr, int ts,
                                 const char *routine, const char *varname,
                                 int direction, int *buf, int nrows, int ncols);

int kELMDiagGetLakePatch1D(kELMDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              int direction, double *buf, int n);

int kELMDiagGetLakePatch2D(kELMDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              int direction, double *buf, int nrows, int ncols);

/// Topounit scatter for lake: subset by lakeTopoFullIdx, n = numLakeTopo.
int kELMDiagGetLakeTopo1D(kELMDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, double *buf, int n);

/// Gridcell scatter for lake: subset by lakeGCFullIdx, n = numLakeGC.
int kELMDiagGetLakeGC1D(kELMDiagReader_t dr, int ts,
                           const char *routine, const char *varname,
                           int direction, double *buf, int n);

// ============================================================================
//  Full-domain getters (no subsetting)
// ============================================================================

/// Return n1 of the named variable (for dimension discovery). -1 if not found.
int kELMDiagGetFullDim1(kELMDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction);

int kELMDiagGetFull1DInt(kELMDiagReader_t dr, int ts,
                            const char *routine, const char *varname,
                            int direction, int *buf, int n);

int kELMDiagGetFull1D(kELMDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int n);

/// Full-domain 2-D, column-major: buf[j*nrows + i].
int kELMDiagGetFull2D(kELMDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int nrows, int ncols);

/// Full-domain 2-D, skipping the first nskip elements of dim2 (soil subset).
/// Reads ncols elements starting at offset nskip.  buf[j*nrows+i] =
/// data2d[ i*(nskip+ncols) + nskip + j ].
int kELMDiagGetFull2DSkip(kELMDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             int direction, int nskip,
                             double *buf, int nrows, int ncols);

// ============================================================================
//  Snapshot getters (direction = "snapshot")
// ============================================================================

int kELMDiagGetSnapFull1DInt(kELMDiagReader_t dr, int ts,
                                const char *routine, const char *varname,
                                int *buf, int n);

int kELMDiagGetSnapFull1D(kELMDiagReader_t dr, int ts,
                             const char *routine, const char *varname,
                             double *buf, int n);

/// Snapshot 2-D, natural-patch subset, column-major.
int kELMDiagGetSnapPatch2D(kELMDiagReader_t dr, int ts,
                              const char *routine, const char *varname,
                              double *buf, int nrows, int ncols);

#ifdef __cplusplus
}
#endif

#endif // KELM_DIAGREADER_C_H
