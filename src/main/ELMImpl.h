#ifndef ELMXX_IMPL_H
#define ELMXX_IMPL_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "main/HistData.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/NaturalColumnData.h"
#include "biogeophys/SnowSnicarRTData.h"
#include "biogeophys/SnowSnicarAgeData.h"
#include "data_types/NaturalPatchData.h"
#include "biogeophys/PhotosynthesisImpl.h"
#include "data_types/SharedKernelMetadata.h"
#include "data_types/UrbanData.h"
#include "data_types/LakeColumnData.h"
#include "data_types/LakePatchData.h"

// Standalone kernel data structs kept for legacy standalone validation tests.
// Shared kernels now operate on persistent surface-specific storage via
// Build*NaturalView / Build*UrbanView functions.
#include "biogeophys/SoilTemperatureData.h"
#include "biogeophys/SoilFluxesData.h"
#include "biogeophys/SoilHydrologyData.h"
#include "biogeophys/RootWaterUpdateData.h"
#include "biogeophys/HydrologyDrainageData.h"
#include "biogeophys/LakeData.h"
#include "biogeophys/LakeTemperatureData.h"
#include "biogeophys/LakeHydrologyData.h"
#include "data_types/LakePersistentData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Top-level ELMxx implementation struct.
///
/// This is the whole ELM model: state, parameters, shared metadata,
/// and configuration. Each sub-struct owns its own Kokkos::View arrays
/// indexed 0:N for that surface type, rather than a single flat begc:endc
/// allocation spanning all column types.
struct _p_ELMxx {

  // --- Counts ---
  int numNaturalColumns;
  int numNaturalPatches;
  int numUrbanLandunits;
  int numUrbanColumns   = 0;
  int numUrbanPatches   = 0;
  int numLakeColumns   = 0;
  int numLakePatches   = 0;
  int numTopounits     = 0;
  int numGridcells     = 0;

  // --- Per-surface-type data ---
  NaturalColumnData naturalCol;   // column-level views for natural vegetation
  NaturalPatchData  naturalPatch; // patch-level views for natural vegetation
  UrbanData         urban;        // urban surface: landunit views (5 surface types)
  // The urban surface's columns and patches (plan Stage 6.7, U-D1): five
  // columns per packed urban landunit k, 5k..5k+4 in ELM's column order
  // (roof, sunlit wall, shaded wall, impervious road, pervious road), one
  // patch per column (p = c). They share the natural layout because ELM's
  // urban columns ARE soil/snow columns in ELM's own column types (col_es,
  // col_ws): the same layer stack, the same snow convention (separate snow
  // and soil, reversed snow index, SnowIndexing.h). So the validated column
  // kernels -- SoilTemperature, SnowWater/Compaction/Combine/Divide,
  // SoilWater/WaterTable/Drainage on the pervious road -- run on urban
  // columns unchanged, as U-D2(a) asks. Allocated by AllocateUrbanSurface.
  NaturalColumnData urbanCol;     // urban surface: column state (Stage 6.7)
  NaturalPatchData  urbanPatch;   // urban surface: patch state (Stage 6.7)
  bool urbanSurfaceAllocated = false;
  bool urbanPhysicsOn = false;   // the urban step has run (history reads urban values only then)
  /// The urban surface's active-only filters and per-call kernel scratch:
  /// rebuilt at init (ELMxxUrbanBuildFilters), never restarted, so it is
  /// not a registry container.
  struct UrbanAux {
    bool built = false;
    int numNoLakeC = 0;      // active urban columns (ELM filter_urbanc)
    int numNoLakeP = 0;      // their patches (p = c)
    int numHydrologyC = 0;   // active pervious roads (urban hydrologyc)
    Array1DI4 filter_nolakec, filter_nolakep, filter_hydrologyc;
    Array1DR8 t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
    Array2DR8 fact_out, fn_out;
  } urbanAux;
  LakeColumnData    lakeCol;      // lake surface: column state (Stage 6.5)
  LakePatchData     lakePatch;    // lake surface: patch state (Stage 6.5)
  bool lakeSurfaceAllocated = false;
  SharedKernelMetadata shared;    // filters and cross-level forcing for common kernels
  HistoryData       hist;         // history-output masterlist and accumulation state

  // --- Config scalars for shared kernels ---
  double dtime            = 1800.0; // model timestep [s]
  int    numLandunits     = 0;      // number of landunits (for urbpoi)

  // --- Photosynthesis ---
  // The fourteen PFT parameters that are uniform across every PFT on
  // clm_params; the nine that vary are per-patch views on naturalPatch. The
  // Fortran reader asserts the uniformity, so this is a checked simplification
  // rather than an assumption.
  PhotoUniform photoUniform{};
  /// pftcon tc_stress: critical soil temperature offset for water stress [C].
  double rootStressTcStress = 0.0;
  /// Stefan-Boltzmann constant, pushed from shr_const_mod.
  double groundHeatFluxSb = 0.0;
  // OFF by default. With it false CanopyFluxes reads rssun_iter as before, so
  // a run that has not been given photosynthesis parameters behaves exactly as
  // it did. Turning it on is a deliberate act, like elmxx_do_albedo.
  bool usePhotosynthesis = false;

  // --- SNICAR: snow radiative transfer and grain aging ---
  //
  // Both tables are pushed from Fortran at init, which is the only place that
  // can read the NetCDF. Until BOTH arrive, snicarReady() is false and the
  // albedo path falls back to the 0.6 constant -- so a run that was never
  // given the tables behaves exactly as it did before SNICAR existed.
  SnicarOptics  snicarOptics;
  SnowAgeTables snowAgeTables;
  bool snicarOpticsSet  = false;
  bool snowAgeTablesSet = false;
  bool snicarScratchAllocated = false;
  /// Scratch, allocated once. SNICAR and SnowAge were validated against ELM
  /// in ELM's snow ordering; NaturalColumnData's `_sno` arrays are H7. Rather
  /// than re-index validated kernels, inputs are reflected into these on the
  /// way in and results reflected back out.
  SnicarData  snicarDir;
  SnicarData  snicarDif;
  SnowAgeData snowAge;
  // The same scratch for the lake surface's columns (Stage 6.5, L3).
  SnicarData  lakeSnicarDir;
  SnicarData  lakeSnicarDif;
  SnowAgeData lakeSnowAge;
  bool lakeSnicarScratchAllocated = false;

  bool snicarReady() const { return snicarOpticsSet && snowAgeTablesSet; }

  // --- Legacy standalone kernel data structs (for standalone validation) ---
  SoilTemperatureData  soilTemp;
  SoilFluxesData       soilFluxes;
  SurfaceRunoffInfiltrationData     surfRunInfil;
  RootWaterUpdateData  rootWaterUpdate;
  HydrologyDrainageData hydrologyDrainage;
  LakeData             lakeFluxes;
  LakeTemperatureData  lakeTemperature;
  LakeHydrologyData    lakeHydrology;
  LakePersistentData   lakeState;  // persistent state aliased into each lake kernel

  // --- PFT parameters ---
  Array1DReal z0mr_pft;           // (NUMPFT+1,) ratio roughness / htop
  Array1DReal displar_pft;        // (NUMPFT+1,) ratio displacement / htop

  // --- Config scalars for the soil-hydrology kernels ---
  // origflag/h2osfcflag are ELM's elm_soilhydrology_inparm namelist pair
  // (SoilHydrologyType.F90:903). Both of this project's twins leave that
  // group empty, so ELM runs the presets: origflag 0, h2osfcflag 1.
  // This was 1 until 2026-09-01 and mislabelled "SoilTemperature:
  // phase-change algorithm" -- origflag appears nowhere near SoilTemperature
  // in ELM, only in SoilHydrologyMod/SoilWaterMovementMod. It was a no-op on
  // 1x1_brazil (every origflag branch it feeds is guarded by an ice fraction
  // that is identically zero there) but it is not a no-op on 1x1_glc, and
  // Drainage's baseflow formulation branches on it.
  int    origflag         = 0;    // ELM elm_soilhydrology_inparm preset
  int    h2osfcflag       = 1;    // ELM elm_soilhydrology_inparm preset
  // ELM's default (elm_varctl.F90:596), which no twin overrides. Was 1,
  // inherited from an older CNPRDCTCBCTOP config: it drains standing water
  // as (frac_h2osfc - fsat)*qinmax instead of frac_h2osfc*qinmax, so April
  // ponds on 1x1_glc drained ~6x too slowly (H2OSFC 8.4e-2). Inert whenever
  // frac_h2osfc == 0, which is every step any reference binary recorded.
  int    use_modified_infil = 0;  // SurfaceRunoffInfiltration: modified infiltration
  double e_ice            = 6.0;  // Ice impedance exponent (elm_varcon)
  double pc               = 0.5;  // SurfaceRunoffInfiltration: ponding threshold
  double mu               = 0.5;  // SurfaceRunoffInfiltration: h2osfc outflow exponent
  // ELM's elm_varcon value; it was 10.0 here, latent while urban hydrology
  // has never run coupled (no replay reaches an urban ponding branch).
  double pondmx_urban     = 1.0;  // ELM: elm_varcon pondmx_urban, urban max ponding [mm]
  // Drainage: read from the pft params file, absent there in this project's
  // cases, so ELM's fallback applies (pftvarcon.F90:1034).
  double rsub_top_globalmax = 10.0; // max topographic baseflow [mm/s]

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

  /// Allocate cross-level forcing and active filters for shared kernels.
  void AllocateSharedMetadata(int numTopos, int numGrid,
                              int numNoLakeC, int numNoLakeP,
                              int numHydrologyC, int numUrbanC) {
    numTopounits = numTopos;
    numGridcells = numGrid;
    shared = SharedKernelMetadata(numTopos, numGrid, numNoLakeC, numNoLakeP,
                                  numHydrologyC, numUrbanC);
  }

  /// Grow shared metadata storage as shared-kernel init routines discover
  /// filters and cross-level forcing dimensions.
  void EnsureSharedMetadata(int numTopos, int numGrid,
                            int numNoLakeC, int numNoLakeP,
                            int numHydrologyC, int numUrbanC) {
    const int newTopos = numTopos > numTopounits ? numTopos : numTopounits;
    const int newGrid = numGrid > numGridcells ? numGrid : numGridcells;
    const int newNoLakeC = numNoLakeC > shared.numFilterNoLakeC
                               ? numNoLakeC : shared.numFilterNoLakeC;
    const int newNoLakeP = numNoLakeP > shared.numFilterNoLakeP
                               ? numNoLakeP : shared.numFilterNoLakeP;
    const int newHydrologyC = numHydrologyC > shared.numFilterHydrologyC
                                  ? numHydrologyC : shared.numFilterHydrologyC;
    const int newUrbanC = numUrbanC > shared.numFilterUrbanC
                              ? numUrbanC : shared.numFilterUrbanC;

    const bool changed = newTopos != numTopounits ||
                         newGrid != numGridcells ||
                         newNoLakeC != shared.numFilterNoLakeC ||
                         newNoLakeP != shared.numFilterNoLakeP ||
                         newHydrologyC != shared.numFilterHydrologyC ||
                         newUrbanC != shared.numFilterUrbanC;
    if (!changed) return;

    AllocateSharedMetadata(newTopos, newGrid, newNoLakeC, newNoLakeP,
                           newHydrologyC, newUrbanC);
  }

  /// Allocate the urban surface's columns and patches (plan Stage 6.7,
  /// U-D1): five columns per urban landunit, one patch per column.
  void AllocateUrbanSurface(int nCols, int nPatches) {
    numUrbanColumns = nCols;
    numUrbanPatches = nPatches;
    urbanCol   = NaturalColumnData(nCols);
    urbanPatch = NaturalPatchData(nPatches);
    urbanSurfaceAllocated = true;
  }

  /// Allocate the lake surface: lakeCol/lakePatch, the coupled path's lake
  /// state (plan Stage 6.5, L-D1). Distinct from AllocateLakeState below,
  /// which serves the standalone replay tests only.
  void AllocateLakeSurface(int nCols, int nPatches) {
    numLakeColumns = nCols;
    numLakePatches = nPatches;
    lakeCol   = LakeColumnData(nCols);
    lakePatch = LakePatchData(nPatches);
    lakeSurfaceAllocated = true;
  }

  /// Allocate persistent lake column/patch state.
  /// Call once after the grid is known; initial values are written via
  /// ELMxxSetupLakeInitialState (Step 3 of the persistent-state refactor).
  void AllocateLakeState(int nCols, int nPatches) {
    numLakeColumns = nCols;
    numLakePatches = nPatches;
    lakeState = LakePersistentData(nCols, nPatches);
  }
};

} // namespace ELMXX

#endif // ELMXX_IMPL_H
