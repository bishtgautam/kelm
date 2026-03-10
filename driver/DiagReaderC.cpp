/// @file DiagReaderC.cpp
/// C API implementation for DiagnosticReader with natural-column topology
/// discovery.  Exposes per-timestep variable getters that return the
/// natural-column / natural-patch subset of full-grid arrays.

#include "DiagReaderC.h"
#include "DiagnosticReader.h"
#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

// ─────────────────────────────────────────────────────────────────────────────
//  Internal state struct
// ─────────────────────────────────────────────────────────────────────────────

struct DiagReaderState {
  ELMXX::DiagnosticReader    reader;       ///< owns all DiagnosticRecord data
  std::vector<int>           allTimesteps; ///< sorted timestep list
  int                        numNatCols    = 0;
  int                        numNatPatches = 0;
  std::vector<int>           natColFullIdx;    ///< 0-based full-grid col index
  std::vector<int>           natPatchFullIdx;  ///< 0-based full-grid patch index
  std::vector<int>           natPatchColumn;   ///< dense 0-based patch→col

  // ── construction = open file + topology discovery ──────────────────
  explicit DiagReaderState(const char *path) : reader(std::string(path)) {
    allTimesteps = reader.timesteps();

    // Read topology from the first timestep's "surfrad" inputs.
    auto inp0 = reader.getInputs(allTimesteps[0], "surfrad");

    // filter_nourbanp: 1-based indices of active non-urban patches
    const auto *filterRec = inp0.at("filter_nourbanp");
    numNatPatches = filterRec->dim1;
    natPatchFullIdx.resize(numNatPatches);
    for (int i = 0; i < numNatPatches; ++i)
      natPatchFullIdx[i] = filterRec->int1d[i] - 1; // 1-based → 0-based

    // patch_column: 1-based full-grid patch→column mapping
    const auto *pcRec = inp0.at("patch_column");

    // Unique natural columns (sorted, 0-based)
    {
      std::vector<int> colSet;
      colSet.reserve(numNatPatches);
      for (int i = 0; i < numNatPatches; ++i)
        colSet.push_back(pcRec->int1d[natPatchFullIdx[i]] - 1);
      std::sort(colSet.begin(), colSet.end());
      colSet.erase(std::unique(colSet.begin(), colSet.end()), colSet.end());
      natColFullIdx = colSet;
    }
    numNatCols = static_cast<int>(natColFullIdx.size());

    // Reverse map: full 0-based column → dense natural column
    int maxFullCol = *std::max_element(natColFullIdx.begin(), natColFullIdx.end());
    std::vector<int> fullColToNat(maxFullCol + 1, -1);
    for (int i = 0; i < numNatCols; ++i)
      fullColToNat[natColFullIdx[i]] = i;

    // Dense 0-based patch→column mapping
    natPatchColumn.resize(numNatPatches);
    for (int i = 0; i < numNatPatches; ++i) {
      int fullCol0 = pcRec->int1d[natPatchFullIdx[i]] - 1;
      natPatchColumn[i] = fullColToNat[fullCol0];
    }
  }

  // ── subset-extraction helpers ────────────────────────────────────────

  void extract1D(const std::vector<double> &src,
                 const std::vector<int>    &idx,
                 double                    *out) const {
    for (int i = 0, n = (int)idx.size(); i < n; ++i)
      out[i] = src[idx[i]];
  }

  void extractInt1D(const std::vector<int> &src,
                    const std::vector<int> &idx,
                    int                    *out) const {
    for (int i = 0, n = (int)idx.size(); i < n; ++i)
      out[i] = src[idx[i]];
  }

  /// Column-major 2-D extraction.
  /// Source layout: (fullDim1 × dim2) column-major, element at [j*fullDim1+i]
  /// Output layout: (n × dim2) column-major, element at [j*n+i]
  void extract2D(const std::vector<double> &src,
                 const std::vector<int>    &idx,
                 int fullDim1, int dim2,
                 double *out) const {
    const int n = (int)idx.size();
    for (int j = 0; j < dim2; ++j)
      for (int i = 0; i < n; ++i)
        out[j * n + i] = src[j * fullDim1 + idx[i]];
  }

  // ── record lookup ────────────────────────────────────────────────────

  /// Returns nullptr if variable not found.
  const ELMXX::DiagnosticRecord *findRecord(
      int ts,
      const std::string &routine,
      const std::string &varname,
      int direction) const {
    // direction 0 = inputs, 1 = outputs
    auto map = (direction == 0)
                   ? reader.getInputs(ts, routine)
                   : reader.getOutputs(ts, routine);
    auto it = map.find(varname);
    return (it == map.end()) ? nullptr : it->second;
  }
};

// ─────────────────────────────────────────────────────────────────────────────
//  C API implementation
// ─────────────────────────────────────────────────────────────────────────────

void ELMxxDiagCreate(const char *path, ELMxxDiagReader_t *dr, int *status) {
  *dr     = nullptr;
  *status = 0;
  try {
    auto *st = new DiagReaderState(path);
    *dr = static_cast<ELMxxDiagReader_t>(st);
  } catch (const std::exception &e) {
    *status = 1;
  }
}

void ELMxxDiagDestroy(ELMxxDiagReader_t dr) {
  if (dr) delete static_cast<DiagReaderState *>(dr);
}

int ELMxxDiagNumTimesteps(ELMxxDiagReader_t dr) {
  return static_cast<int>(
      static_cast<DiagReaderState *>(dr)->allTimesteps.size());
}

void ELMxxDiagGetTimesteps(ELMxxDiagReader_t dr, int *buf, int n) {
  auto *st = static_cast<DiagReaderState *>(dr);
  int   sz = std::min(n, (int)st->allTimesteps.size());
  for (int i = 0; i < sz; ++i) buf[i] = st->allTimesteps[i];
}

int ELMxxDiagNumNatCols(ELMxxDiagReader_t dr) {
  return static_cast<DiagReaderState *>(dr)->numNatCols;
}

int ELMxxDiagNumNatPatches(ELMxxDiagReader_t dr) {
  return static_cast<DiagReaderState *>(dr)->numNatPatches;
}

void ELMxxDiagGetPatchColumn(ELMxxDiagReader_t dr, int *buf, int n) {
  auto *st = static_cast<DiagReaderState *>(dr);
  int   sz = std::min(n, (int)st->natPatchColumn.size());
  for (int i = 0; i < sz; ++i) buf[i] = st->natPatchColumn[i];
}

// ── Per-timestep getters ──────────────────────────────────────────────────────

int ELMxxDiagGetCol1DInt(ELMxxDiagReader_t dr, int ts,
                          const char *routine, const char *varname,
                          int direction, int *buf, int n) {
  auto *st  = static_cast<DiagReaderState *>(dr);
  auto *rec = st->findRecord(ts, routine, varname, direction);
  if (!rec) return 1;
  st->extractInt1D(rec->int1d, st->natColFullIdx, buf);
  return 0;
}

int ELMxxDiagGetCol1D(ELMxxDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int n) {
  auto *st  = static_cast<DiagReaderState *>(dr);
  auto *rec = st->findRecord(ts, routine, varname, direction);
  if (!rec) return 1;
  st->extract1D(rec->real1d, st->natColFullIdx, buf);
  return 0;
}

int ELMxxDiagGetCol2D(ELMxxDiagReader_t dr, int ts,
                       const char *routine, const char *varname,
                       int direction, double *buf, int nrows, int ncols) {
  auto *st  = static_cast<DiagReaderState *>(dr);
  auto *rec = st->findRecord(ts, routine, varname, direction);
  if (!rec) return 1;
  st->extract2D(rec->real2d, st->natColFullIdx, rec->dim1, ncols, buf);
  return 0;
}

int ELMxxDiagGetPatch1D(ELMxxDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int n) {
  auto *st  = static_cast<DiagReaderState *>(dr);
  auto *rec = st->findRecord(ts, routine, varname, direction);
  if (!rec) return 1;
  st->extract1D(rec->real1d, st->natPatchFullIdx, buf);
  return 0;
}

int ELMxxDiagGetPatch2D(ELMxxDiagReader_t dr, int ts,
                         const char *routine, const char *varname,
                         int direction, double *buf, int nrows, int ncols) {
  auto *st  = static_cast<DiagReaderState *>(dr);
  auto *rec = st->findRecord(ts, routine, varname, direction);
  if (!rec) return 1;
  st->extract2D(rec->real2d, st->natPatchFullIdx, rec->dim1, ncols, buf);
  return 0;
}
