/// @file DiagReaderC.cpp
/// C API implementation for DiagnosticReader with full topology discovery.
/// Exposes per-timestep variable getters for natural-column/patch subsets,
/// urban landunit subsets, lake column/patch/topo/GC subsets, and
/// full-domain access.  All 2-D arrays use column-major (Fortran) layout.

#include "DiagReaderC.h"
#include "utils/DiagnosticReader.h"
#include "main/Topology.h"
#include <algorithm>
#include <cstring>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

// ─────────────────────────────────────────────────────────────────────────────
//  Internal state struct
// ─────────────────────────────────────────────────────────────────────────────

struct DiagReaderState {
  kelm::DiagnosticReader    reader;
  std::vector<int>           allTimesteps;

  // ── Natural topology ─────────────────────────────────────────────────
  int                        numNatCols    = 0;
  int                        numNatPatches = 0;
  std::vector<int>           natColFullIdx;    ///< 0-based full-grid col index
  std::vector<int>           natPatchFullIdx;  ///< 0-based full-grid patch index
  std::vector<int>           natPatchColumn;   ///< dense 0-based patch→col

  // Scatter mappings (col/patch → topounit/gridcell), 0-based full-grid
  std::vector<int>           colTopo;          ///< nC: natural col → full topo index
  std::vector<int>           patchTopo;        ///< nP: natural patch → full topo index
  std::vector<int>           colGC;            ///< nC: natural col → full GC index

  // ── Urban topology ───────────────────────────────────────────────────
  int                        numUrbanLuns = 0;
  std::vector<int>           urbLunIdx;        ///< 0-based full-grid lun index
  std::vector<int>           urbColBySurf;     ///< flat [nUL*5], 0-based full col
  std::vector<int>           urbPatchBySurf;   ///< flat [nUL*5], 0-based full patch
  std::vector<int>           lunRepPatch;      ///< nUL: roof patch index (0-based)
  std::vector<int>           lunGC;            ///< nUL: 0-based full-grid GC index

  // ── Lake topology ────────────────────────────────────────────────────
  int  lakeNC = 0, lakeNP = 0, lakeNT = 0, lakeNG = 0;
  std::vector<int>  lakeColFullIdx;    ///< 0-based full-grid lake col indices
  std::vector<int>  lakePatchFullIdx;  ///< 0-based full-grid lake patch indices
  std::vector<int>  lakeTopoFullIdx;   ///< unique full-grid topounit indices
  std::vector<int>  lakeGCFullIdx;     ///< unique full-grid gridcell indices
  std::vector<int>  lakePatchColumn;   ///< dense: lake patch → lake col
  std::vector<int>  lakePatchTopo;     ///< dense: lake patch → lake topo
  std::vector<int>  lakeColGC;         ///< dense: lake col  → lake GC

  // ── Construction: open file + full topology discovery ────────────────
  explicit DiagReaderState(const char *path) : reader(std::string(path)) {
    allTimesteps = reader.timesteps();
    if (allTimesteps.empty()) return;
    int ts0 = allTimesteps[0];

    // ── Natural topology ──────────────────────────────────────────────
    {
      auto inp0 = reader.get_inputs("surfrad", ts0);
      const auto *filterRec = inp0.at("filter_nourbanp");
      numNatPatches = static_cast<int>(filterRec->idata.size());
      natPatchFullIdx.resize(numNatPatches);
      for (int i = 0; i < numNatPatches; ++i)
        natPatchFullIdx[i] = filterRec->idata[i] - 1;

      const auto *pcRec = inp0.at("patch_column");
      {
        std::vector<int> colSet;
        colSet.reserve(numNatPatches);
        for (int i = 0; i < numNatPatches; ++i)
          colSet.push_back(pcRec->idata[natPatchFullIdx[i]] - 1);
        std::sort(colSet.begin(), colSet.end());
        colSet.erase(std::unique(colSet.begin(), colSet.end()), colSet.end());
        natColFullIdx = colSet;
      }
      numNatCols = static_cast<int>(natColFullIdx.size());

      int maxFullCol = *std::max_element(natColFullIdx.begin(), natColFullIdx.end());
      std::vector<int> fullColToNat(maxFullCol + 1, -1);
      for (int i = 0; i < numNatCols; ++i)
        fullColToNat[natColFullIdx[i]] = i;

      natPatchColumn.resize(numNatPatches);
      for (int i = 0; i < numNatPatches; ++i) {
        int fullCol0 = pcRec->idata[natPatchFullIdx[i]] - 1;
        natPatchColumn[i] = fullColToNat[fullCol0];
      }

      // Scatter mappings from cantemp/canflx
      auto ct = reader.get_inputs("cantemp", ts0);
      auto itCT = ct.find("col_topounit");
      if (itCT != ct.end()) {
        colTopo.resize(numNatCols);
        for (int i = 0; i < numNatCols; ++i)
          colTopo[i] = itCT->second->idata[natColFullIdx[i]] - 1;
      }
      auto itPT = ct.find("patch_topounit");
      if (itPT != ct.end()) {
        patchTopo.resize(numNatPatches);
        for (int i = 0; i < numNatPatches; ++i)
          patchTopo[i] = itPT->second->idata[natPatchFullIdx[i]] - 1;
      }
      auto cf = reader.get_inputs("canflx", ts0);
      auto itPC = cf.find("patch_column");
      auto itPG = cf.find("patch_gridcell");
      if (itPC != cf.end() && itPG != cf.end()) {
        colGC.assign(numNatCols, -1);
        for (int i = 0; i < numNatPatches; ++i) {
          int fp = natPatchFullIdx[i];
          int fullCol = itPC->second->idata[fp] - 1;
          int nc = (fullCol <= maxFullCol) ? fullColToNat[fullCol] : -1;
          if (nc >= 0 && colGC[nc] < 0)
            colGC[nc] = itPG->second->idata[fp] - 1;
        }
      }
    }

    // ── Urban topology ────────────────────────────────────────────────
    {
      auto urb = kelm::UrbanTopology::discover(reader, ts0);
      numUrbanLuns   = urb.numLandunits;
      urbLunIdx      = std::move(urb.lunIdx);
      urbColBySurf   = std::move(urb.colBySurf);
      urbPatchBySurf = std::move(urb.patchBySurf);
      lunRepPatch.resize(numUrbanLuns);
      for (int l = 0; l < numUrbanLuns; ++l)
        lunRepPatch[l] = urbPatchBySurf[l * kelm::NUM_URBAN_SURF + kelm::SURF_ROOF];

      if (numUrbanLuns > 0) {
        auto uf = reader.get_inputs("urbanflux", ts0);
        auto itLG = uf.find("lun_gridcell");
        if (itLG != uf.end()) {
          lunGC.resize(numUrbanLuns);
          for (int l = 0; l < numUrbanLuns; ++l)
            lunGC[l] = itLG->second->idata[urbLunIdx[l]] - 1;
        }
      }
    }

    // ── Lake topology ─────────────────────────────────────────────────
    {
      auto lake = kelm::LakeTopology::discover(reader, ts0);
      lakeNC = lake.numColumns;   lakeNP = lake.numPatches;
      lakeNT = lake.numTopounits; lakeNG = lake.numGridcells;
      lakeColFullIdx   = std::move(lake.colIdx);
      lakePatchFullIdx = std::move(lake.patchIdx);
      lakeTopoFullIdx  = std::move(lake.topoIdx);
      lakeGCFullIdx    = std::move(lake.gcIdx);
      lakePatchColumn  = std::move(lake.patchColumn);
      lakePatchTopo    = std::move(lake.patchTopo);
      lakeColGC        = std::move(lake.colGridcell);
    }
  }

  // ── Record lookup ────────────────────────────────────────────────────

  const kelm::DiagRecord *findRecord(int ts, const std::string &routine,
                                       const std::string &varname,
                                       int direction) const {
    std::map<std::string, const kelm::DiagRecord *> m;
    if (direction == 0)      m = reader.get_inputs(routine, ts);
    else if (direction == 1) m = reader.get_outputs(routine, ts);
    else                     m = reader.get_snapshots(routine, ts);
    auto it = m.find(varname);
    return (it == m.end()) ? nullptr : it->second;
  }

  // ── Subset-extraction helpers ─────────────────────────────────────────

  static void extr1D(const std::vector<double> &src,
                     const std::vector<int> &idx, double *out) {
    for (int i = 0, n = (int)idx.size(); i < n; ++i) out[i] = src[idx[i]];
  }
  static void extrI1D(const std::vector<int> &src,
                      const std::vector<int> &idx, int *out) {
    for (int i = 0, n = (int)idx.size(); i < n; ++i) out[i] = src[idx[i]];
  }
  static void extr2D(const std::vector<double> &src,
                     const std::vector<int> &idx, int d2, double *out) {
    const int n = (int)idx.size();
    for (int j = 0; j < d2; ++j)
      for (int i = 0; i < n; ++i)
        out[j * n + i] = src[idx[i] * d2 + j];
  }
  static void extrI2D_as_int(const std::vector<double> &src,
                              const std::vector<int> &idx, int d2, int *out) {
    const int n = (int)idx.size();
    for (int j = 0; j < d2; ++j)
      for (int i = 0; i < n; ++i)
        out[j * n + i] = static_cast<int>(src[idx[i] * d2 + j]);
  }
};

// ─────────────────────────────────────────────────────────────────────────────
//  C API implementation
// ─────────────────────────────────────────────────────────────────────────────

#define STATE static_cast<DiagReaderState *>(dr)

void kELMDiagCreate(const char *path, kELMDiagReader_t *dr, int *status) {
  *dr = nullptr; *status = 0;
  try { *dr = static_cast<kELMDiagReader_t>(new DiagReaderState(path)); }
  catch (const std::exception &e) { std::cerr << "[kELMDiagCreate] " << e.what() << "\n"; *status = 1; }
  catch (...) { std::cerr << "[kELMDiagCreate] unknown exception\n"; *status = 1; }
}
void kELMDiagDestroy(kELMDiagReader_t dr) {
  if (dr) delete STATE;
}
int  kELMDiagNumTimesteps(kELMDiagReader_t dr) {
  return (int)STATE->allTimesteps.size();
}
void kELMDiagGetTimesteps(kELMDiagReader_t dr, int *buf, int n) {
  auto *st = STATE; int sz = std::min(n,(int)st->allTimesteps.size());
  for (int i=0;i<sz;++i) buf[i]=st->allTimesteps[i];
}
int  kELMDiagNumNatCols(kELMDiagReader_t dr)    { return STATE->numNatCols; }
int  kELMDiagNumNatPatches(kELMDiagReader_t dr)  { return STATE->numNatPatches; }
void kELMDiagGetPatchColumn(kELMDiagReader_t dr, int *buf, int n) {
  auto *st = STATE; int sz=std::min(n,(int)st->natPatchColumn.size());
  for (int i=0;i<sz;++i) buf[i]=st->natPatchColumn[i];
}

// ── Original natural-subset getters ──────────────────────────────────────────

int kELMDiagGetCol1DInt(kELMDiagReader_t dr, int ts,
                          const char *r, const char *v, int dir, int *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extrI1D(rec->idata, st->natColFullIdx, buf); return 0;
}
int kELMDiagGetCol1D(kELMDiagReader_t dr, int ts,
                       const char *r, const char *v, int dir, double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extr1D(rec->data1d, st->natColFullIdx, buf); return 0;
}
int kELMDiagGetCol2D(kELMDiagReader_t dr, int ts,
                       const char *r, const char *v, int dir,
                       double *buf, int nrows, int ncols) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->natColFullIdx, ncols, buf); return 0;
}
int kELMDiagGetPatch1D(kELMDiagReader_t dr, int ts,
                         const char *r, const char *v, int dir, double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extr1D(rec->data1d, st->natPatchFullIdx, buf); return 0;
}
int kELMDiagGetPatch2D(kELMDiagReader_t dr, int ts,
                         const char *r, const char *v, int dir,
                         double *buf, int nrows, int ncols) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->natPatchFullIdx, ncols, buf); return 0;
}
int kELMDiagGetPatch1DInt(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir, int *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  DiagReaderState::extrI1D(rec->idata, st->natPatchFullIdx, buf); return 0;
}

// ── Scatter-mapping getters ───────────────────────────────────────────────────

void kELMDiagGetColTopounit(kELMDiagReader_t dr, int *buf, int n) {
  auto *st = STATE; int sz=std::min(n,(int)st->colTopo.size());
  for (int i=0;i<sz;++i) buf[i]=st->colTopo[i];
}
void kELMDiagGetPatchTopounit(kELMDiagReader_t dr, int *buf, int n) {
  auto *st = STATE; int sz=std::min(n,(int)st->patchTopo.size());
  for (int i=0;i<sz;++i) buf[i]=st->patchTopo[i];
}
void kELMDiagGetColGridcell(kELMDiagReader_t dr, int *buf, int n) {
  auto *st = STATE; int sz=std::min(n,(int)st->colGC.size());
  for (int i=0;i<sz;++i) buf[i]=st->colGC[i];
}

int kELMDiagGetTopo1D(kELMDiagReader_t dr, int ts,
                        const char *r, const char *v, int dir, double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec || st->colTopo.empty()) return 1;
  for (int i=0;i<n;++i) buf[i]=rec->data1d[st->colTopo[i]]; return 0;
}
int kELMDiagGetTopoP1D(kELMDiagReader_t dr, int ts,
                          const char *r, const char *v, int dir, double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec || st->patchTopo.empty()) return 1;
  for (int i=0;i<n;++i) buf[i]=rec->data1d[st->patchTopo[i]]; return 0;
}
int kELMDiagGetGC1D(kELMDiagReader_t dr, int ts,
                      const char *r, const char *v, int dir, double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec || st->colGC.empty()) return 1;
  for (int i=0;i<n;++i) buf[i]=rec->data1d[st->colGC[i]]; return 0;
}
int kELMDiagGetPatchFromCol1D(kELMDiagReader_t dr, int ts,
                                const char *r, const char *v, int dir,
                                double *buf, int n) {
  auto *st = STATE;
  auto *rec = st->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  for (int i=0;i<n;++i)
    buf[i]=rec->data1d[st->natColFullIdx[st->natPatchColumn[i]]];
  return 0;
}

// ── Urban topology getters ────────────────────────────────────────────────────

int  kELMDiagNumUrbanLuns(kELMDiagReader_t dr) { return STATE->numUrbanLuns; }
void kELMDiagGetUrbanLunGC(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->lunGC.size());
  for (int i=0;i<sz;++i) buf[i]=st->lunGC[i];
}
void kELMDiagGetUrbanLunRepPatch(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->lunRepPatch.size());
  for (int i=0;i<sz;++i) buf[i]=st->lunRepPatch[i];
}
void kELMDiagGetUrbanColBySurf(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->urbColBySurf.size());
  for (int i=0;i<sz;++i) buf[i]=st->urbColBySurf[i];
}
int kELMDiagGetLun1D(kELMDiagReader_t dr, int ts,
                       const char *r, const char *v, int dir, double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr1D(rec->data1d, st->urbLunIdx, buf); return 0;
}
int kELMDiagGetLun2D(kELMDiagReader_t dr, int ts,
                       const char *r, const char *v, int dir,
                       double *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->urbLunIdx, ncols, buf); return 0;
}
int kELMDiagGetGCUrban1D(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir,
                            double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->lunGC.empty()) return 1;
  for (int l=0;l<n;++l) buf[l]=rec->data1d[st->lunGC[l]]; return 0;
}
int kELMDiagGetRepPatch1D(kELMDiagReader_t dr, int ts,
                             const char *r, const char *v, int dir,
                             double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->lunRepPatch.empty()) return 1;
  for (int l=0;l<n;++l) buf[l]=rec->data1d[st->lunRepPatch[l]]; return 0;
}
int kELMDiagGetRepPatch2D(kELMDiagReader_t dr, int ts,
                             const char *r, const char *v, int dir,
                             double *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->lunRepPatch.empty()) return 1;
  DiagReaderState::extr2D(rec->data2d, st->lunRepPatch, ncols, buf); return 0;
}
int kELMDiagGetColSurf1D(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir,
                            int surf, double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->urbColBySurf.empty()) return 1;
  for (int l=0;l<n;++l)
    buf[l]=rec->data1d[st->urbColBySurf[l*kelm::NUM_URBAN_SURF + surf]];
  return 0;
}

// ── Lake topology getters ─────────────────────────────────────────────────────

int  kELMDiagNumLakeCols(kELMDiagReader_t dr)    { return STATE->lakeNC; }
int  kELMDiagNumLakePatches(kELMDiagReader_t dr)  { return STATE->lakeNP; }
int  kELMDiagNumLakeTopo(kELMDiagReader_t dr)     { return STATE->lakeNT; }
int  kELMDiagNumLakeGC(kELMDiagReader_t dr)       { return STATE->lakeNG; }

void kELMDiagGetLakePatchColumn(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->lakePatchColumn.size());
  for (int i=0;i<sz;++i) buf[i]=st->lakePatchColumn[i];
}
void kELMDiagGetLakePatchTopo(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->lakePatchTopo.size());
  for (int i=0;i<sz;++i) buf[i]=st->lakePatchTopo[i];
}
void kELMDiagGetLakeColGC(kELMDiagReader_t dr, int *buf, int n) {
  auto *st=STATE; int sz=std::min(n,(int)st->lakeColGC.size());
  for (int i=0;i<sz;++i) buf[i]=st->lakeColGC[i];
}

int kELMDiagGetLakeCol1DInt(kELMDiagReader_t dr, int ts,
                               const char *r, const char *v, int dir,
                               int *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extrI1D(rec->idata, st->lakeColFullIdx, buf); return 0;
}
int kELMDiagGetLakeCol1D(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir,
                            double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr1D(rec->data1d, st->lakeColFullIdx, buf); return 0;
}
int kELMDiagGetLakeCol2D(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir,
                            double *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->lakeColFullIdx, ncols, buf); return 0;
}
int kELMDiagGetLakeCol2DAsInt(kELMDiagReader_t dr, int ts,
                                 const char *r, const char *v, int dir,
                                 int *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extrI2D_as_int(rec->data2d, st->lakeColFullIdx, ncols, buf);
  return 0;
}
int kELMDiagGetLakePatch1D(kELMDiagReader_t dr, int ts,
                              const char *r, const char *v, int dir,
                              double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr1D(rec->data1d, st->lakePatchFullIdx, buf); return 0;
}
int kELMDiagGetLakePatch2D(kELMDiagReader_t dr, int ts,
                              const char *r, const char *v, int dir,
                              double *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->lakePatchFullIdx, ncols, buf); return 0;
}
int kELMDiagGetLakeTopo1D(kELMDiagReader_t dr, int ts,
                             const char *r, const char *v, int dir,
                             double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->lakeTopoFullIdx.empty()) return 1;
  for (int i=0;i<n;++i) buf[i]=rec->data1d[st->lakeTopoFullIdx[i]]; return 0;
}
int kELMDiagGetLakeGC1D(kELMDiagReader_t dr, int ts,
                           const char *r, const char *v, int dir,
                           double *buf, int n) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,dir);
  if (!rec || st->lakeGCFullIdx.empty()) return 1;
  for (int i=0;i<n;++i) buf[i]=rec->data1d[st->lakeGCFullIdx[i]]; return 0;
}

// ── Full-domain getters ───────────────────────────────────────────────────────

int kELMDiagGetFullDim1(kELMDiagReader_t dr, int ts,
                          const char *r, const char *v, int dir) {
  auto *rec = STATE->findRecord(ts, r, v, dir);
  return rec ? rec->n1 : -1;
}
int kELMDiagGetFull1DInt(kELMDiagReader_t dr, int ts,
                            const char *r, const char *v, int dir,
                            int *buf, int n) {
  auto *rec = STATE->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  int sz=std::min(n,rec->n1);
  for (int i=0;i<sz;++i) buf[i]=rec->idata[i]; return 0;
}
int kELMDiagGetFull1D(kELMDiagReader_t dr, int ts,
                         const char *r, const char *v, int dir,
                         double *buf, int n) {
  auto *rec = STATE->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  int sz=std::min(n,rec->n1);
  for (int i=0;i<sz;++i) buf[i]=rec->data1d[i]; return 0;
}
int kELMDiagGetFull2D(kELMDiagReader_t dr, int ts,
                         const char *r, const char *v, int dir,
                         double *buf, int nrows, int ncols) {
  auto *rec = STATE->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  int d2 = rec->n2 > 0 ? rec->n2 : ncols;
  for (int j=0;j<ncols;++j)
    for (int i=0;i<nrows;++i)
      buf[j*nrows+i]=rec->data2d[i*d2+j];
  return 0;
}
int kELMDiagGetFull2DSkip(kELMDiagReader_t dr, int ts,
                             const char *r, const char *v, int dir,
                             int nskip, double *buf, int nrows, int ncols) {
  auto *rec = STATE->findRecord(ts, r, v, dir);
  if (!rec) return 1;
  int d2full = rec->n2 > 0 ? rec->n2 : nskip + ncols;
  for (int j=0;j<ncols;++j)
    for (int i=0;i<nrows;++i)
      buf[j*nrows+i]=rec->data2d[i*d2full + nskip + j];
  return 0;
}

// ── Snapshot getters ──────────────────────────────────────────────────────────

int kELMDiagGetSnapFull1DInt(kELMDiagReader_t dr, int ts,
                                const char *r, const char *v,
                                int *buf, int n) {
  auto *rec = STATE->findRecord(ts, r, v, 2);
  if (!rec) return 1;
  int sz=std::min(n,rec->n1);
  for (int i=0;i<sz;++i) buf[i]=rec->idata[i]; return 0;
}
int kELMDiagGetSnapFull1D(kELMDiagReader_t dr, int ts,
                             const char *r, const char *v,
                             double *buf, int n) {
  auto *rec = STATE->findRecord(ts, r, v, 2);
  if (!rec) return 1;
  int sz=std::min(n,rec->n1);
  for (int i=0;i<sz;++i) buf[i]=rec->data1d[i]; return 0;
}
int kELMDiagGetSnapPatch2D(kELMDiagReader_t dr, int ts,
                              const char *r, const char *v,
                              double *buf, int nrows, int ncols) {
  auto *st=STATE; auto *rec=st->findRecord(ts,r,v,2);
  if (!rec) return 1;
  DiagReaderState::extr2D(rec->data2d, st->natPatchFullIdx, ncols, buf);
  return 0;
}

