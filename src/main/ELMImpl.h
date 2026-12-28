#ifndef KELM_IMPL_H
#define KELM_IMPL_H

#include "kELM.h"
#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "main/HistData.h"
#include "utils/KokkosViewMacros.h"
#include "utils/DeviceStructCopy.h"
#include "data_types/NaturalColumnData.h"
#include "biogeophys/SnowSnicarRTData.h"
#include "biogeophys/SnowSnicarAgeData.h"
#include "data_types/NaturalPatchData.h"
#include "biogeophys/PhotosynthesisImpl.h"
#include "biogeophys/PhotosynthesisHydraulicStressImpl.h"
#include "data_types/SharedKernelMetadata.h"
#include "data_types/CellData.h"
#include "data_types/UrbanData.h"
#include "data_types/LakeColumnData.h"
#include "data_types/GlacierColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/BgcColumnData.h"
#include "data_types/CropPatchData.h"
#include "data_types/DynPftData.h"
#include "data_types/DynPftBgcData.h"
#include "data_types/DynCropData.h"
#include "dyn_subgrid/DynCropWork.h"
#include "biogeochem/EcosystemDynData.h"
#include "biogeochem/DUSTImpl.h"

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
#include <string>

#include <memory>
#include <utility>

namespace KELM {

/// Top-level kELM implementation struct.
///
/// This is the whole ELM model: state, parameters, shared metadata,
/// and configuration. Each sub-struct owns its own Kokkos::View arrays
/// indexed 0:N for that surface type, rather than a single flat begc:endc
/// allocation spanning all column types.
/// kELMGetBalanceError's answer, one entry per check.
struct BalanceStatus {
  double largest[KELM_NBALANCE] = {0.0};
  int count[KELM_NBALANCE] = {0};
  bool over[KELM_NBALANCE] = {false};
  int cell[KELM_NBALANCE] = {0};  // the largest's cell, with a warning
  std::string text[KELM_NBALANCE];
};

struct _p_kELM {

  // --- Counts ---
  int numNaturalColumns;
  int numNaturalPatches;
  int numUrbanLandunits;
  int numLakeColumns   = 0;
  int numGlacierColumns = 0;
  int numTopounits     = 0;
  int numGridcells     = 0;

  // --- Cell-level data: forcing, derived, statics (every surface reads it) ---
  CellData          cell;

  // --- Per-surface-type data ---
  NaturalColumnData naturalCol;   // column-level views for natural vegetation
  NaturalPatchData  naturalPatch; // patch-level views for natural vegetation
  // The urban surface (docs/data_structures.md §4): one record per
  // packed urban landunit, each of ELM's five urban columns (roof, sunlit
  // wall, shaded wall, impervious road, pervious road) and its single patch
  // a member of `urban` (urban.roof, ...), indexed by landunit k.
  UrbanData         urban;
  bool urbanSurfaceAllocated = false;
  bool urbanPhysicsOn = false;   // the urban step has run (history reads urban values only then)
  /// The urban surface's active-landunit filter, the constant topology the
  /// column kernels' builders read (inside one surface record the column,
  /// patch and landunit index are the same), and kernel scratch: per-call
  /// temporaries, and stand-ins for members a surface does not carry (a
  /// wall's snow and water, the roof's and walls' road soil), which the
  /// validated column kernels still read as zero water / spval soil. Rebuilt
  /// at init (kELMUrbanBuildFilters), never restarted, so it is not a
  /// registry container.
  struct UrbanAux {
    bool built = false;
    int numActive = 0;       // active urban landunits (ELM filter_urbanc, per surface)
    Array1DI4 filter_active; // their packed indices
    Array1DI4 ident;         // k -> k: column = patch = landunit inside a record
    Array1DI4 itype[5];      // ELM col_pp%itype per surface: 71..75
    Array1DI4 oneI, zeroI;   // constant 1 / 0 per landunit
    Array1DReal oneR;        // constant 1.0 per landunit (wtcol)
    SnowSoilColumnData    wallSnow[2];   // sunlit, shaded wall: no snow (snl 0, frac_sno_eff 1)
    UrbanSurfaceWaterData wallWater[2];  // sunlit, shaded wall: no water
    UrbanRoadSoilData     noRoadSoil[3]; // roof, sunlit, shaded wall: spval soil properties
    Array1DR8 t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
    Array2DR8 fact_out[5], fn_out[5];  // the solve's per-surface scratch (one launch solves all five)
  } urbanAux;
  /// Device copies of `urban`, `urbanAux` and `cell` that the urban kernels
  /// read through a pointer instead of capturing them (utils/DeviceStructCopy.h:
  /// `urban` alone is about a thousand views), and the urban drivers' cache of
  /// the surface references made from them (kELMUrban.cpp).
  DeviceStructCopy<UrbanData> urbanDevice{"urban_device"};
  DeviceStructCopy<UrbanAux> urbanAuxDevice{"urbanAux_device"};
  DeviceStructCopy<CellData> cellDevice{"cell_device"};
  std::shared_ptr<void> urbanRefCache;
  LakeColumnData    lakeCol;      // lake surface: column state, one patch each (Stage 6.5)
  /// Lake SNOWDP as ELM samples it: snow_depth * frac_sno_eff after
  /// LakeTemperature and before LakeHydrology (ELM computes snowdp in
  /// HydrologyNoDrainage, between the two). History only; never restarted
  /// (not a registry container), since it is rewritten every step.
  Array1DReal lakeSnowdp;
  bool lakeSurfaceAllocated = false;
  // The glacier surface (glacier plan, G-D1): ELM's plain istice landunit,
  // one column and its bare-ice patch per glacier landunit, packed by column.
  GlacierColumnData glacier;
  // BGC mode (BGC plan §3a): C/N/P state and fluxes on the natural patches
  // and columns, indexed as naturalPatch / naturalCol. Empty (every view
  // size 0, skipped by the restart) unless AllocateBgc ran.
  BgcPatchData  bgcPatch;
  BgcColumnData bgcColumn;
  // The BGC drivers' inputs (B7a): owned copies, filled by GatherBgcInputs
  // each step; not a registry container, never restarted (BgcInputsGather.h).
  BgcInputs bgcIn;
  // The BGC parameters (B7c: set by the host at init) and the step's
  // scratch (SoilLittDecompAlloc's locals, zsoi and each column's latitude
  // for alt_calc and UpdateDaylength). None restarted.
  BgcParams bgcPar;
  // ELM: pftvarcon npft (mxpft + 1) -- the paramfile's pft dimension, set
  // by the host (kELMSetNumPft) before AllocateBgc. 25 only for tests that
  // never set it (the c211124 paramfile's count).
  int numPft = 25;
  SoilLittDecompAllocData bgcLoc;
  struct BgcWork {
    Array1DReal zsoi;  // ELM: elm_varcon zsoi (NLEVGRND) [m], from naturalCol.thermal.zc_soi
    Array1DReal latc;  // ELM: grc_pp%lat of each natural column's cell [rad]
  } bgcWork;
  // ELM's endrun conditions in the last step's BGC stages, for the host to
  // act on (kELMGetBgcStepErrors): C, N, P balance columns; CH4 transport
  // and conservation counts.
  int bgcStepErrors[5] = {0, 0, 0, 0, 0};
  bool bgcAllocated = false;
  BgcDims bgcDims;  // the extents AllocateBgc used (the crop surface reuses them)
  // The crop surface (crop plan §2.1, C4): second instances of the natural
  // and BGC containers, one column and one patch per CFT per crop landunit,
  // packed in host subgrid order. Empty unless AllocateCrop ran (crop mode).
  // Crop-only members live in `crop` (CropPatchData, CP-9).
  int numCropColumns = 0;
  int numCropPatches = 0;
  NaturalColumnData cropCol;
  NaturalPatchData  cropPatch;
  BgcPatchData      cropBgcPatch;
  BgcColumnData     cropBgcColumn;
  CropPatchData     crop;   // crop-only patch members, by crop patch (never swapped)
  CropColumnData    cropColumn;  // crop-only column members, by crop column (never swapped)
  bool cropAllocated = false;
  // Irrigation (crop plan C6): ELM's one-way scheme. `irrigate` is lnd_in's
  // (ELM elm_varctl irrigate): demand is computed either way, water is added
  // only when it is on. firrig, f_surf, f_grd are ELM's defaults for
  // firrig_data = .false. (surfrdMod), the only configuration supported.
  bool irrigate = false;
  Real irrigFirrig = 0.7;   // ELM: elm_varsur firrig
  Real irrigFSurf  = 1.0;   // ELM: elm_varsur f_surf
  Real irrigFGrd   = 0.0;   // ELM: elm_varsur f_grd
  // ELM's secs_curr during the step [s] (kELMStepInputs::cal_tod), set by
  // RunStep: the irrigation demand's clock.
  int stepTod = 0;
  // The crop surface's per-step work, the twins of the natural-sized
  // members SwapSoilSurface exchanges (never restarted: not registry
  // containers). Allocated with the crop surface or lazily, as natural's.
  struct CropAux {
    BgcInputs bgcIn;
    SoilLittDecompAllocData bgcLoc;
    BgcWork bgcWork;
    DustNaturalData dust;
    SnicarData snicarDir, snicarDif;
    SnowAgeData snowAge;
    bool snicarScratchAllocated = false;
    SharedKernelMetadata shared;  // filters and per-call scratch over crop columns
    // The crop landunits (kELMSetCropLandunits): each crop column's landunit,
    // packed, and its weight on it; tlai_lu is DustEmission's landunit mean.
    int numLandunits = 0;
    Array1DI4 col_landunit;  // ELM: col_pp%landunit, packed over crop landunits
    Array1DReal wtlunit;     // ELM: col_pp%wtlunit
    Array1DReal tlai_lu;     // ELM: DustEmission local tlai_lu
  } cropAux;
  // Transient land use (kELMSetDynPftSlices was called): the natural patches'
  // weights change every step (dyn_subgrid/dynSubgridDriver.cpp).
  DynPftData dynPft;
  bool dynPftOn = false;
  // Its BGC part; the BGC drivers reach the same views through bgcIn.dynPft.
  DynPftBgcPatchData dynPftBgcPatch;
  DynPftBgcColumnData dynPftBgcColumn;
  DynPftBgcRef dynPftBgcRef;
  // Transient crop areas (kELMSetDynCropWeights, dyn_subgrid/dynCropDriver.cpp):
  // the column weights in force, and the step's work. Off without crop.
  DynCropData dynCrop;
  DynCropWork dynCropWork;
  // Which soil surface the natural members hold now (crop plan C5, owner
  // option (a)): 0 natural, 1 crop. Only SwapSoilSurface changes it; every
  // public entry outside a seeding block or a crop stage sees 0.
  int soilSurface = 0;
  // The step runs each soil stage on crop too, once the host has seeded it
  // (kELMSetCropStepActive).
  bool cropStepActive = false;
  // Dust (ELM DUSTMod): the one-time constants and the emission scheme, the
  // natural surface's emission and dry deposition, and the other surfaces'
  // dry deposition. Per-step diagnostics, never restarted (DUSTData.h).
  DustConstants   dustConst = InitDustVars(1);
  DustNaturalData dustNat;
  DustDryDepData  dustGlacier, dustLake, dustUrban;
  bool glacierSurfaceAllocated = false;
  /// What the glacier column kernels' builders read that a glacier column
  /// does not have -- ELM's spval soil properties, zero plant water, aquifer
  /// and irrigation -- and per-call scratch. Allocated with the surface,
  /// never restarted (not a registry container).
  struct GlacierAux {
    Array2DReal soilSpval;     // ELM soilstate_vars%watsat_col ... on istice: spval, (nc, NLEVGRND)
    Array2DReal soilSpval10;   // the same, (nc, NLEVSOI) for the views natural sizes so
    Array1DReal zeroR;         // constant 0 per column (wa, plant water, irrigation, ...)
    Array1DI4   zeroI;         // constant 0 per column (col_is_soil, col_is_crop, ...)
    Array1DI4   filter;        // every glacier column, 0..nc-1 (ELM filter_nolakec over glacier)
    Array1DR8   t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
    Array2DR8   fact_out, fn_out;
    Array1DReal cos_slope;     // fineTOP: cos(slope) of the column's cell (1 when off)
  } glacierAux;
  SnicarData  glacierSnicarDir;   // SNICAR/SnowAge scratch for glacier columns
  SnicarData  glacierSnicarDif;
  SnowAgeData glacierSnowAge;
  bool glacierSnicarScratchAllocated = false;
  /// ELM: SurfaceAlbedoType albice -- bare land-ice albedo (VIS, NIR). The
  /// namelist default, which every ELM case in this project runs with; the
  /// driver pushes lnd_in's value (kELMSetAlbice).
  double albice[2] = {0.60, 0.40};
  SharedKernelMetadata shared;    // filters and cross-level forcing for common kernels
  HistoryData       hist;         // history-output masterlist and accumulation state
  Lnd2AtmData       lnd2atm;      // coupler export: lnd2atm cell means (Lnd2Atm.cpp)

  // kELMRunStep (kELMDriver.cpp): the kernel switches (KELM_K_* - 1), the
  // step hook, and the kernel the last failed step stopped at.
  int  activeKernels[KELM_NKERNEL] = {0};
  bool anyKernelActive = false;
  int  activeKernelsError = 0;
  kELMStepHook stepHook = nullptr;
  void *stepHookCtx = nullptr;
  int  stepFailedKernel = 0;
  BalanceStatus balance;          // the last step's balance errors (BalanceStop.cpp)

  // --- Config scalars for shared kernels ---
  double dtime            = 1800.0; // model timestep [s]
  int    numLandunits     = 0;      // number of landunits (for urbpoi)

  // --- Solar geometry of the NEXT radiation step ---
  // kELMComputeForcingDerived records what it was called with (ELM's
  // nextsw_cday and declinp1), so the end-of-step SurfaceAlbedo sees the same
  // values ELM's SurfaceAlbedo is called with. Only TOP reads them; coszen
  // itself is already on the cell.
  double orbJday   = 0.0;   // ELM: nextsw_cday [calendar day]
  double orbDeclin = 0.0;   // ELM: declinp1 [radians]

  // --- TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad) ---
  // OFF by default. When on, SurfaceAlbedo adjusts the natural and lake
  // patches' albedo and transmission (ELM: SurfaceAlbedoMod ::
  // Albedo_TOP_Adjustment and the TOP blocks of TwoStream). Urban is excluded,
  // as in ELM. Needs cell.stdev_elev/sky_view/terrain_config/sinsl_* set.
  bool useTopSolarRad = false;

  // --- fineTOP grid-scale topographic radiation (ELM: use_finetop_rad) ---
  // OFF by default; exclusive with TOP. When on: the cell's radiation forcing
  // is adjusted each step (TopographicEffectsOnRadiation), albedo uses the
  // incidence angle on the slope, longwave emission is per unit slope area,
  // and the export carries the apparent albedo. Set by kELMSetUseFinetopRad,
  // after the cell's terrain (slope_deg, ...) is set.
  bool useFinetopRad = false;
  // kELMSetCellCO2 was called: photosynthesis reads cell.forc_co2 (ELM co2_type = diagnostic).
  bool co2PerCell = false;
  // Soil albedo from the surface dataset (ELM: use_surfdata_soil_albedo).
  // Set by kELMSetSoilAlbedo, which also fills naturalCol.albsat_col/albdry_col.
  bool useSurfdataSoilAlbedo = false;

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
  // it did. Turning it on is a deliberate act, like kelm_do_albedo.
  bool usePhotosynthesis = false;
  // ELM: use_hydrstress. Set by kELMSetUseHydrStress, which allocates the phs
  // members of the natural (and crop) patches and columns.
  bool useHydrStress = false;

  // --- SNICAR: snow radiative transfer and grain aging ---
  //
  // Both tables are pushed from Fortran at init, which is the only place that
  // can read the NetCDF. Until BOTH arrive, snicarReady() is false and the
  // albedo path falls back to the 0.6 constant -- so a run that was never
  // given the tables behaves exactly as it did before SNICAR existed.
  SnicarOptics  snicarOptics;
  SnowAgeTables snowAgeTables;
  bool snicarOpticsSet  = false;
  /// ELM's MODAL_AER treatment of BC and OC in snow (kELMSetModalAer).
  bool modalAer = false;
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
  Array1DReal z0mr_pft;           // ELM: pftcon%z0mr (0:mxpft) ratio roughness / htop; sized by its setter
  Array1DReal displar_pft;        // ELM: pftcon%displar (0:mxpft) ratio displacement / htop; sized by its setter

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
  // Infiltration's percolation threshold and connectivity exponent. ELM sets
  // pc = pc_grid(g) (SoilHydrologyMod.F90:451), read from surfdata 'pc' or
  // defaulted to 0.4 (SoilHydrologyType.F90:567-569) -- the same pc that
  // h2osfc_thresh is built from -- and takes mu from elm_varcon (:45). These
  // were 0.5/0.5, which only matters once h2osfc exceeds h2osfc_thresh: no
  // twin reached that until nhcell_urban's March melt (U-N1), where ELM
  // drains 45 mm in the step frac_h2osfc crosses 0.4 and kELM kept it.
  double pc               = 0.4;    // SurfaceRunoffInfiltration: percolation threshold
  double mu               = 0.13889; // SurfaceRunoffInfiltration: connectivity exponent (elm_varcon mu)
  // ELM's elm_varcon value; it was 10.0 here, latent while urban hydrology
  // has never run coupled (no replay reaches an urban ponding branch).
  double pondmx_urban     = 1.0;  // ELM: elm_varcon pondmx_urban, urban max ponding [mm]
  // Drainage: read from the pft params file, absent there in this project's
  // cases, so ELM's fallback applies (pftvarcon.F90:1034).
  double rsub_top_globalmax = 10.0; // max topographic baseflow [mm/s]

  /// Constructor: stores dimensions and allocates per-surface-type views.
  _p_kELM(int numNatCols, int numNatPatches, int numUrbLandunits = 0)
      : numNaturalColumns(numNatCols),
        numNaturalPatches(numNatPatches),
        numUrbanLandunits(numUrbLandunits),
        naturalCol(numNatCols),
        naturalPatch(numNatPatches),
        urban(numUrbLandunits),
        dustNat(numNatPatches, numNatCols),
        dustUrban(numUrbLandunits) {
    // Allocate PFT parameter views
    const int nPFT = NUMPFT + 1;
    ALLOCATE_DEVICE_VIEW(z0mr_pft,    Array1DReal, nPFT)
    ALLOCATE_DEVICE_VIEW(displar_pft, Array1DReal, nPFT)
  }

  /// Allocate the cell-level container (rank-local gridcells).
  void AllocateCells(int n) { cell = CellData(n); }

  /// Allocate the BGC containers over the natural patches and columns
  /// (BGC mode only; SP runs never call it, so their restarts are unchanged).
  /// B-13: BGC patch/column k IS natural patch/column k -- one index space,
  /// so the step passes natural indices straight through. A future crop
  /// surface gets its own BgcPatchData/BgcColumnData instances: the BGC
  /// drivers take containers, topology and filters as arguments.
  // kELM-only: container allocation
  void AllocateBgc(const BgcDims &d) {
    bgcPatch = BgcPatchData(numNaturalPatches, d);
    bgcColumn = BgcColumnData(numNaturalColumns, d);
    bgcIn = BgcInputs(numNaturalPatches, numNaturalColumns);
    bgcIn.btran2 = bgcPatch.biophys.btran2;  // one view: state, so it is restarted
    bgcLoc = SoilLittDecompAllocData(numNaturalColumns, d);
    bgcPar = BgcParams(d.nlevdecomp_full, numPft);  // set by name (kELMSetBgcParam)
    bgcWork.zsoi = Array1DReal("bgcWork.zsoi", NLEVGRND);
    bgcWork.latc = Array1DReal("bgcWork.latc", numNaturalColumns);
    naturalPatch.photoCN.Allocate(numNaturalPatches);  // B7a: CanopyFluxes stores psn/lmr
    naturalPatch.ch4cond.Allocate(numNaturalPatches);  // B7a: the flux kernels store grnd_ch4_cond
    bgcDims = d;
    bgcAllocated = true;
  }

  /// Allocate the crop surface (crop mode, after AllocateBgc): the natural
  /// and BGC container types over the crop columns and patches.
  // kELM-only: container allocation
  void AllocateCrop(int nc, int np) {
    numCropColumns = nc;
    numCropPatches = np;
    cropCol = NaturalColumnData(nc);
    cropPatch = NaturalPatchData(np);
    cropPatch.photoCN.Allocate(np);
    cropPatch.ch4cond.Allocate(np);
    cropBgcPatch = BgcPatchData(np, bgcDims);
    cropBgcColumn = BgcColumnData(nc, bgcDims);
    crop = CropPatchData(np);
    cropColumn = CropColumnData(nc);
    cropAux.bgcIn = BgcInputs(np, nc);
    cropAux.bgcIn.btran2 = cropBgcPatch.biophys.btran2;  // one view, as natural's
    cropAux.bgcLoc = SoilLittDecompAllocData(nc, bgcDims);
    cropAux.bgcWork.zsoi = Array1DReal("crop.bgcWork.zsoi", NLEVGRND);
    cropAux.bgcWork.latc = Array1DReal("crop.bgcWork.latc", nc);
    cropAux.dust = DustNaturalData(np, nc);
    cropCol.use_finetop = naturalCol.use_finetop;
    cropAllocated = true;
  }

  /// Turn plant hydraulics on: allocate its state on each soil surface, at
  /// ELM's cold start for vegwp. ELM gives smp_l and hk_l none; the first soil
  /// water solve sets them before a canopy is active, and CLM's fallback
  /// covers a start file that lacks them.
  // ELM: CanopyStateType :: InitCold (vegwp)
  void EnableHydrStress() {
    if (useHydrStress) return;
    auto on = [](NaturalColumnData &c, NaturalPatchData &q, int nc, int np) {
      q.phs.Allocate(np);
      c.phs.Allocate(nc);
      Kokkos::deep_copy(q.phs.vegwp, PhsCon::VEGWP_COLD);
      Kokkos::deep_copy(c.phs.smp_l, -1000.0);
    };
    on(naturalCol, naturalPatch, numNaturalColumns, numNaturalPatches);
    if (cropAllocated) on(cropCol, cropPatch, numCropColumns, numCropPatches);
    useHydrStress = true;
  }

  /// Exchange the natural soil surface's members with the crop surface's
  /// (crop plan C5, owner option (a)). Every builder, setter and kernel that
  /// reads naturalCol / naturalPatch / bgc* / the natural-sized scratch then
  /// acts on crop, unchanged; a second call swaps back. Views are handles,
  /// so this is O(members), no data moves. The surface-independent members
  /// (cell, parameters, urban, lake, glacier, history) are not touched.
  // kELM-only: ELM keeps all soil and crop columns in one array, by filter
  void SwapSoilSurface() {
    using std::swap;
    swap(numNaturalColumns, numCropColumns);
    swap(numNaturalPatches, numCropPatches);
    swap(naturalCol, cropCol);
    swap(naturalPatch, cropPatch);
    swap(bgcPatch, cropBgcPatch);
    swap(bgcColumn, cropBgcColumn);
    swap(bgcIn, cropAux.bgcIn);
    swap(bgcLoc, cropAux.bgcLoc);
    swap(bgcWork, cropAux.bgcWork);
    swap(dustNat, cropAux.dust);
    swap(snicarDir, cropAux.snicarDir);
    swap(snicarDif, cropAux.snicarDif);
    swap(snowAge, cropAux.snowAge);
    swap(snicarScratchAllocated, cropAux.snicarScratchAllocated);
    swap(shared.numFilterNoLakeC, cropAux.shared.numFilterNoLakeC);
    swap(shared.numFilterNoLakeP, cropAux.shared.numFilterNoLakeP);
    swap(shared.numFilterHydrologyC, cropAux.shared.numFilterHydrologyC);
    swap(shared.filter_nolakec, cropAux.shared.filter_nolakec);
    swap(shared.filter_nolakep, cropAux.shared.filter_nolakep);
    swap(shared.filter_hydrologyc, cropAux.shared.filter_hydrologyc);
    swap(shared.t_grnd0, cropAux.shared.t_grnd0);
    swap(shared.tinc, cropAux.shared.tinc);
    swap(shared.egsmax, cropAux.shared.egsmax);
    swap(shared.topsoil_evap_tot, cropAux.shared.topsoil_evap_tot);
    swap(shared.egirat, cropAux.shared.egirat);
    swap(shared.fact_out, cropAux.shared.fact_out);
    swap(shared.fn_out, cropAux.shared.fn_out);
    soilSurface = 1 - soilSurface;
  }

  /// Allocate cross-level forcing and active filters for shared kernels.
  void AllocateSharedMetadata(int numTopos, int numGrid,
                              int numNoLakeC, int numNoLakeP,
                              int numHydrologyC) {
    numTopounits = numTopos;
    numGridcells = numGrid;
    shared = SharedKernelMetadata(numTopos, numGrid, numNoLakeC, numNoLakeP,
                                  numHydrologyC);
  }

  /// Grow shared metadata storage as shared-kernel init routines discover
  /// filters and cross-level forcing dimensions.
  void EnsureSharedMetadata(int numTopos, int numGrid,
                            int numNoLakeC, int numNoLakeP,
                            int numHydrologyC) {
    const int newTopos = numTopos > numTopounits ? numTopos : numTopounits;
    const int newGrid = numGrid > numGridcells ? numGrid : numGridcells;
    const int newNoLakeC = numNoLakeC > shared.numFilterNoLakeC
                               ? numNoLakeC : shared.numFilterNoLakeC;
    const int newNoLakeP = numNoLakeP > shared.numFilterNoLakeP
                               ? numNoLakeP : shared.numFilterNoLakeP;
    const int newHydrologyC = numHydrologyC > shared.numFilterHydrologyC
                                  ? numHydrologyC : shared.numFilterHydrologyC;

    const bool changed = newTopos != numTopounits ||
                         newGrid != numGridcells ||
                         newNoLakeC != shared.numFilterNoLakeC ||
                         newNoLakeP != shared.numFilterNoLakeP ||
                         newHydrologyC != shared.numFilterHydrologyC;
    if (!changed) return;

    AllocateSharedMetadata(newTopos, newGrid, newNoLakeC, newNoLakeP,
                           newHydrologyC);
  }

  /// Mark the urban surface records (allocated with `urban`) as coupled:
  /// the driver seeds them next and then builds urbanAux.
  void AllocateUrbanSurface() { urbanSurfaceAllocated = true; }

  /// Allocate the lake surface: lakeCol, the coupled path's lake state
  /// (plan Stage 6.5, L-D1). ELM's one patch per lake column lives in it.
  /// Distinct from AllocateLakeState below, which serves the standalone
  /// replay tests only.
  void AllocateLakeSurface(int nCols) {
    numLakeColumns = nCols;
    lakeCol = LakeColumnData(nCols);
    lakeSnowdp = Array1DReal("lake_snowdp", nCols);
    dustLake = DustDryDepData(nCols);
    lakeSurfaceAllocated = true;
  }

  /// Allocate the glacier surface and its never-restarted aux views.
  void AllocateGlacierSurface(int nCols) {
    numGlacierColumns = nCols;
    glacier = GlacierColumnData(nCols);
    dustGlacier = DustDryDepData(nCols);
    auto &a = glacierAux;
    a.soilSpval   = Array2DReal("glacier_soil_spval", nCols, NLEVGRND);
    a.soilSpval10 = Array2DReal("glacier_soil_spval10", nCols, NLEVSOI);
    a.zeroR  = Array1DReal("glacier_zeroR", nCols);
    a.zeroI  = Array1DI4("glacier_zeroI", nCols);
    a.filter = Array1DI4("glacier_filter", nCols);
    a.t_grnd0 = Array1DR8("glacier_t_grnd0", nCols);
    a.tinc    = Array1DR8("glacier_tinc", nCols);
    a.egsmax  = Array1DR8("glacier_egsmax", nCols);
    a.topsoil_evap_tot = Array1DR8("glacier_topsoil_evap_tot", nCols);
    a.egirat  = Array1DR8("glacier_egirat", nCols);
    a.fact_out = Array2DR8("glacier_fact_out", nCols, NLEVTOT_P1);
    a.fn_out   = Array2DR8("glacier_fn_out", nCols, NLEVTOT_P1);
    a.cos_slope = Array1DReal("glacier_cos_slope", nCols);
    Kokkos::deep_copy(a.cos_slope, 1.0);
    Kokkos::deep_copy(a.soilSpval, SPVAL);
    Kokkos::deep_copy(a.soilSpval10, SPVAL);
    auto filt = a.filter;
    Kokkos::parallel_for("GlacierFilter", nCols, KOKKOS_LAMBDA(const int c) { filt(c) = c; });
    Kokkos::fence();
    glacierSurfaceAllocated = true;
  }

  /// Allocate persistent lake column/patch state.
  /// Call once after the grid is known; initial values are written via
  /// kELMSetupLakeInitialState (Step 3 of the persistent-state refactor).
  void AllocateLakeState(int nCols, int nPatches) {
    numLakeColumns = nCols;
    lakeState = LakePersistentData(nCols, nPatches);
  }
};

} // namespace KELM

#endif // KELM_IMPL_H
