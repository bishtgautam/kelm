#ifndef ELMXX_IMPL_H
#define ELMXX_IMPL_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"
#include "private/NaturalColumnData.h"
#include "private/NaturalPatchData.h"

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
  // int numUrbanLandunits;  // Phase 2
  // int numLakeColumns;     // Phase 4+

  // --- Per-surface-type data ---
  NaturalColumnData naturalCol;   // column-level views for natural vegetation
  NaturalPatchData  naturalPatch; // patch-level views for natural vegetation
  // UrbanData          urban;    // Phase 2
  // LakeData           lake;     // Phase 4+

  /// Constructor: stores dimensions and allocates per-surface-type views.
  _p_ELMxx(int numNatCols, int numNatPatches)
      : numNaturalColumns(numNatCols),
        numNaturalPatches(numNatPatches),
        naturalCol(numNatCols),
        naturalPatch(numNatPatches) {}
};

} // namespace ELMXX

#endif // ELMXX_IMPL_H
