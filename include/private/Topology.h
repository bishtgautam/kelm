/// @file Topology.h
/// Shared topology discovery for ELMxx: extracts natural-column/patch and
/// urban-landunit index mappings from an ELM diagnostic binary.

#ifndef ELMXX_TOPOLOGY_H
#define ELMXX_TOPOLOGY_H

#include "DiagnosticReader.h"
#include <algorithm>
#include <map>
#include <set>
#include <vector>

namespace elmxx {

// ── Urban surface constants ──────────────────────────────────────────

constexpr int NUM_URBAN_SURF  = 5;
constexpr int SURF_ROOF       = 0;
constexpr int SURF_SUNWALL    = 1;
constexpr int SURF_SHADEWALL  = 2;
constexpr int SURF_IMPROAD    = 3;
constexpr int SURF_PERROAD    = 4;
constexpr int CTYPE_ROOF      = 71;
constexpr int CTYPE_SUNWALL   = 72;
constexpr int CTYPE_SHADEWALL = 73;
constexpr int CTYPE_IMPROAD   = 74;
constexpr int CTYPE_PERROAD   = 75;

// ── NaturalTopology ──────────────────────────────────────────────────

/// Indices describing the natural (non-urban) column/patch subset.
struct NaturalTopology {
  int numPatches = 0;
  int numColumns = 0;

  std::vector<int> patchIdx;     ///< 0-based full-grid patch indices
  std::vector<int> colIdx;       ///< 0-based full-grid column indices (sorted)
  std::vector<int> patchColumn;  ///< dense: patch i → dense column index
  std::vector<int> fullColToNat; ///< full col → dense natural col (-1 if not natural)

  /// Discover natural topology from the diagnostic reader at a given timestep.
  /// Reads surfrad inputs: filter_nourbanp, patch_column.
  static NaturalTopology discover(const DiagnosticReader &reader, int timestep) {
    NaturalTopology t;
    auto inp = reader.get_inputs("surfrad", timestep);

    // filter_nourbanp: 1-based Fortran indices of active non-urban patches
    const auto *filterRec = inp.at("filter_nourbanp");
    t.numPatches = static_cast<int>(filterRec->idata.size());
    t.patchIdx.resize(t.numPatches);
    for (int i = 0; i < t.numPatches; ++i)
      t.patchIdx[i] = filterRec->idata[i] - 1;

    // patch_column: 1-based full-grid mapping
    const auto *pcRec = inp.at("patch_column");

    // Unique natural columns (0-based), sorted
    {
      std::set<int> colSet;
      for (int i = 0; i < t.numPatches; ++i)
        colSet.insert(pcRec->idata[t.patchIdx[i]] - 1);
      t.colIdx.assign(colSet.begin(), colSet.end());
    }
    t.numColumns = static_cast<int>(t.colIdx.size());

    // Reverse map: full col → dense index
    int maxCol = t.colIdx.empty() ? 0 : t.colIdx.back();
    t.fullColToNat.assign(maxCol + 1, -1);
    for (int i = 0; i < t.numColumns; ++i)
      t.fullColToNat[t.colIdx[i]] = i;

    // Dense patch→column mapping
    t.patchColumn.resize(t.numPatches);
    for (int i = 0; i < t.numPatches; ++i) {
      int fullCol = pcRec->idata[t.patchIdx[i]] - 1;
      t.patchColumn[i] = t.fullColToNat[fullCol];
    }

    return t;
  }
};

// ── UrbanTopology ────────────────────────────────────────────────────

/// Indices describing the urban landunit/column/patch subset.
struct UrbanTopology {
  int numLandunits = 0;

  std::vector<int> lunIdx;      ///< 0-based full-grid landunit indices
  std::vector<int> colBySurf;   ///< flat [l * 5 + s] → full col 0-based (-1 absent)
  std::vector<int> patchBySurf; ///< flat [l * 5 + s] → full patch 0-based (-1 absent)

  /// Column indices for a given surface type (size numLandunits).
  std::vector<int> colForSurf(int surf) const {
    std::vector<int> v(numLandunits);
    for (int l = 0; l < numLandunits; ++l)
      v[l] = colBySurf[l * NUM_URBAN_SURF + surf];
    return v;
  }

  /// Patch indices for a given surface type (size numLandunits).
  std::vector<int> patchForSurf(int surf) const {
    std::vector<int> v(numLandunits);
    for (int l = 0; l < numLandunits; ++l)
      v[l] = patchBySurf[l * NUM_URBAN_SURF + surf];
    return v;
  }

  /// Discover urban topology from the diagnostic reader at a given timestep.
  /// Reads urbanrad inputs: filter_urbanl, ctype, lun_coli, lun_colf, patch_column.
  static UrbanTopology discover(const DiagnosticReader &reader, int timestep) {
    UrbanTopology u;
    auto inp = reader.get_inputs("urbanrad", timestep);
    if (inp.empty()) return u;

    // filter_urbanl: 1-based landunit indices
    const auto *fulRec = inp.at("filter_urbanl");
    u.numLandunits = static_cast<int>(fulRec->idata.size());
    u.lunIdx.resize(u.numLandunits);
    for (int i = 0; i < u.numLandunits; ++i)
      u.lunIdx[i] = fulRec->idata[i] - 1;

    const auto *ctypeRec   = inp.at("ctype");
    const auto *lunColIRec = inp.at("lun_coli");
    const auto *lunColFRec = inp.at("lun_colf");
    const auto *pcRec      = inp.at("patch_column");

    const int nColsFull    = static_cast<int>(ctypeRec->idata.size());
    const int nPatchesFull = static_cast<int>(pcRec->idata.size());

    // col→patch reverse map (1:1 for urban)
    std::vector<int> colToPatch(nColsFull, -1);
    for (int p = 0; p < nPatchesFull; ++p) {
      int c0 = pcRec->idata[p] - 1;
      if (c0 >= 0 && c0 < nColsFull)
        colToPatch[c0] = p;
    }

    u.colBySurf.assign(u.numLandunits * NUM_URBAN_SURF, -1);
    u.patchBySurf.assign(u.numLandunits * NUM_URBAN_SURF, -1);

    for (int l = 0; l < u.numLandunits; ++l) {
      int fullLun  = u.lunIdx[l];
      int firstCol = lunColIRec->idata[fullLun] - 1;
      int lastCol  = lunColFRec->idata[fullLun] - 1;
      for (int c = firstCol; c <= lastCol; ++c) {
        int s = -1;
        switch (ctypeRec->idata[c]) {
          case CTYPE_ROOF:      s = SURF_ROOF;      break;
          case CTYPE_SUNWALL:   s = SURF_SUNWALL;    break;
          case CTYPE_SHADEWALL: s = SURF_SHADEWALL;  break;
          case CTYPE_IMPROAD:   s = SURF_IMPROAD;    break;
          case CTYPE_PERROAD:   s = SURF_PERROAD;    break;
          default: break;
        }
        if (s >= 0) {
          u.colBySurf  [l * NUM_URBAN_SURF + s] = c;
          u.patchBySurf[l * NUM_URBAN_SURF + s] = colToPatch[c];
        }
      }
    }

    return u;
  }
};

} // namespace elmxx

#endif // ELMXX_TOPOLOGY_H
