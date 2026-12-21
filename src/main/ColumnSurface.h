/// @file ColumnSurface.h
/// The natural column surface as the column kernels' view builders see it.
/// Natural only: an urban surface record has its own reference and builders
/// (main/UrbanSurface.h, kELMUrban.cpp).
///
/// ELM runs SoilTemperature, SoilFluxes, the snow kernels and the soil
/// hydrology over every soil-like column, urban ones included, through
/// filters. kELM keeps natural columns in naturalCol/naturalPatch and each
/// urban surface in its own record (urban.roof, ...). The kernels'
/// per-kernel data structs are shared; their builders are not: these build
/// them from naturalCol/naturalPatch and the shared metadata, and the urban
/// builders (Build*ViewUrban) from an UrbanSurfaceRef. Cell-level forcing
/// (precipitation, flood) stays shared: both index it by cell.
// kELM-only: no ELM counterpart (ELM has one column array for all types)
#ifndef KELM_COLUMN_SURFACE_H
#define KELM_COLUMN_SURFACE_H

#include "main/ELMImpl.h"
#include "biogeophys/BalanceCheckData.h"
#include "biogeophys/SoilWaterMovementData.h"

namespace KELM {

struct ColumnSurfaceRef {
  NaturalColumnData col;
  NaturalPatchData patch;
  int nc = 0;              // columns in col
  int np = 0;              // patches in patch
  int numFilterNoLakeC = 0;
  int numFilterNoLakeP = 0;
  int numFilterHydrologyC = 0;
  Array1DI4 filter_nolakec, filter_nolakep, filter_hydrologyc;
  // Per-call kernel temporaries, sized for this surface's columns.
  Array1DR8 t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
  Array2DR8 fact_out, fn_out;
  // BGC mode: this surface's BGC driver inputs (btran2 is written by the
  // root stress); nullptr in SP mode.
  BgcInputs *bgcIn = nullptr;
  // SNICAR and SnowAge scratch, sized for this surface's columns.
  SnicarData *snicarDir = nullptr, *snicarDif = nullptr;
  SnowAgeData *snowAge = nullptr;
  // The crop surface's crop-only members (crop plan C6); nullptr on natural.
  CropPatchData *crop = nullptr;
};

} // namespace KELM

KELM::ColumnSurfaceRef NaturalSurfaceRef(kELMType elm);

/// The natural column kernels on a surface (crop plan C3). The C API
/// ...Natural entry points call them with NaturalSurfaceRef(elm).
void SoilWaterSurface(kELMType elm, const KELM::ColumnSurfaceRef &s, double dtime);
void SurfaceRunoffInfiltrationSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void RootWaterUpdateSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void BeginWaterBalanceSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void WaterBalanceCheckSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void WaterTableSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void HydrologyDrainageSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void SoilTemperatureSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);   // scratch sized by the caller
void SoilFluxesSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);        // scratch sized by the caller
void UpdateGroundTemperatureSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void SatellitePhenologySurface(kELMType elm, const KELM::ColumnSurfaceRef &s, int first_month,
                               int second_month, double wt_first, double wt_second);
void GroundHeatFluxSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void SoilMoistStressSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void GatherForcingSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void GatherStaticsSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);
void SnowAgeGrainSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);   // needs SNICAR tables and scratch
void SurfaceAlbedoSurface(kELMType elm, const KELM::ColumnSurfaceRef &s);  // SNICAR scratch sized if tables
void PhotosynForcingSurface(kELMType elm, const KELM::ColumnSurfaceRef &s, int nstep, int t10_period,
                            double declin, double co2_ppmv);

KELM::SoilWaterData BuildSoilWaterView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::SoilTemperatureData BuildSoilTemperatureView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::SoilFluxesData BuildSoilFluxesView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::SurfaceRunoffInfiltrationData BuildSurfaceRunoffInfiltrationView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::BalanceCheckData BuildBalanceCheckView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::SoilHydrologyData BuildSoilHydrologyView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::RootWaterUpdateData BuildRootWaterUpdateView(kELMType elm, const KELM::ColumnSurfaceRef &s);
KELM::HydrologyDrainageData BuildHydrologyDrainageView(kELMType elm, const KELM::ColumnSurfaceRef &s);

/// The NLEVTOT (ELM-ordered) mirrors rebuilt from the split views, which are
/// the master copy (see RefreshCombinedFromSplit in kELM.cpp).
void RefreshCombinedFromSplitCol(const KELM::NaturalColumnData &col, int nc);
/// SoilTemperature's _p1 layout rebuilt from the split views, and back.
void ExpandSoilTemperatureState(const KELM::ColumnSurfaceRef &s);
void CollapseSoilTemperatureState(const KELM::ColumnSurfaceRef &s);

#endif // KELM_COLUMN_SURFACE_H
