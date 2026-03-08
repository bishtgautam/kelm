#ifndef ELMXX_IMPL_H
#define ELMXX_IMPL_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"
#include "private/NaturalColumnData.h"
#include "private/NaturalPatchData.h"
#include "private/UrbanData.h"

namespace ELMXX {

/// Top-level ELMxx implementation struct.
///
/// This is the whole ELM model: state, parameters, scratch memory,
/// and configuration.  Each sub-struct owns its own Kokkos::View arrays
/// indexed 0:N for that surface type, rather than a single flat begc:endc
/// allocation spanning all column types.
struct _p_ELMxx {

  // --- Counts ---
  int numNaturalColumns;
  int numNaturalPatches;
  int numUrbanLandunits;
  // int numLakeColumns;     // Phase 4+

  // --- Per-surface-type data ---
  NaturalColumnData naturalCol;   // column-level views for natural vegetation
  NaturalPatchData  naturalPatch; // patch-level views for natural vegetation
  UrbanData         urban;        // urban landunit views (5 surface types)
  // LakeData           lake;     // Phase 4+

  // --- PFT parameters ---
  Array1DReal z0mr_pft;           // (NUMPFT+1,) ratio roughness / htop
  Array1DReal displar_pft;        // (NUMPFT+1,) ratio displacement / htop

  /// Constructor: stores dimensions and allocates per-surface-type views.
  _p_ELMxx(int numNatCols, int numNatPatches, int numUrbLandunits = 0)
      : numNaturalColumns(numNatCols),
        numNaturalPatches(numNatPatches),
        numUrbanLandunits(numUrbLandunits),
        naturalCol(numNatCols),
        naturalPatch(numNatPatches),
        urban(numUrbLandunits) {
    // Allocate PFT parameter views
    const int nPFT = NUMPFT + 1;
    ALLOCATE_DEVICE_VIEW(z0mr_pft,    Array1DReal, nPFT)
    ALLOCATE_DEVICE_VIEW(displar_pft, Array1DReal, nPFT)
  }
};

} // namespace ELMXX

#endif // ELMXX_IMPL_H
