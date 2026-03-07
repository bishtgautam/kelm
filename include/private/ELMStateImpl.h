#ifndef ELMXX_STATE_IMPL_H
#define ELMXX_STATE_IMPL_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// Top-level ELMxx state struct.
///
/// Contains per-surface-type data sub-structs.  Each sub-struct owns its
/// own Kokkos::View arrays indexed 0:N for that surface type, rather than
/// a single flat begc:endc allocation spanning all column types.
///
/// Phase 0: skeleton only — data sub-structs will be added in Phase 1+.
struct _p_ELMState {

  // --- Counts ---
  int numNaturalColumns;
  int numNaturalPatches;
  // int numUrbanLandunits;  // Phase 2
  // int numLakeColumns;     // Phase 4+

  // --- Per-surface-type data (added incrementally) ---
  // NaturalColumnData natural;   // Phase 1
  // UrbanData          urban;    // Phase 2
  // LakeData           lake;     // Phase 4+

  /// Constructor: stores dimensions (sub-struct allocation deferred to later phases)
  _p_ELMState(int numNatCols, int numNatPatches)
      : numNaturalColumns(numNatCols), numNaturalPatches(numNatPatches) {}
};

} // namespace ELMXX

#endif // ELMXX_STATE_IMPL_H
