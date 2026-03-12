#ifndef ELMXX_IMPL_H
#define ELMXX_IMPL_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"
#include "private/NaturalColumnData.h"
#include "private/NaturalPatchData.h"
#include "private/UrbanData.h"

// Standalone kernel data structs (Phase 4 Tier 2)
#include "private/SoilTemperatureData.h"
#include "private/SoilFluxesData.h"
#include "private/SurfRunInfilData.h"
#include "private/RootWaterUpdateData.h"
#include "private/HydrologyDrainageData.h"
#include "private/LakeData.h"
#include "private/LakeTemperatureData.h"
#include "private/LakeHydrologyData.h"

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
  int numLakeColumns   = 0;
  int numLakePatches   = 0;
  int numTopounits     = 0;
  int numGridcells     = 0;

  // --- Per-surface-type data ---
  NaturalColumnData naturalCol;   // column-level views for natural vegetation
  NaturalPatchData  naturalPatch; // patch-level views for natural vegetation
  UrbanData         urban;        // urban landunit views (5 surface types)

  // --- Standalone kernel data structs (Phase 4 Tier 2) ---
  // These are allocated lazily by ELMxxInit* functions.
  SoilTemperatureData  soilTemp;
  SoilFluxesData       soilFluxes;
  SurfRunInfilData     surfRunInfil;
  RootWaterUpdateData  rootWaterUpdate;
  HydrologyDrainageData hydrologyDrainage;
  LakeData             lakeFluxes;
  LakeTemperatureData  lakeTemperature;
  LakeHydrologyData    lakeHydrology;

  // --- PFT parameters ---
  Array1DReal z0mr_pft;           // (NUMPFT+1,) ratio roughness / htop
  Array1DReal displar_pft;        // (NUMPFT+1,) ratio displacement / htop

  // --- Config scalars (Tier-2 physics) ---
  int    origflag         = 1;    // SoilTemperature: phase-change algorithm
  int    h2osfcflag       = 1;    // SurfRunInfil: h2osfc scheme flag
  int    use_modified_infil = 1;  // SurfRunInfil: modified infiltration
  double e_ice            = 6.0;  // Ice impedance exponent
  double pc               = 0.5;  // SurfRunInfil: ponding threshold
  double mu               = 0.5;  // SurfRunInfil: h2osfc outflow exponent
  double pondmx_urban     = 10.0; // SurfRunInfil: urban max ponding [mm]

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
