/// @file ColumnSurface.h
/// One soil/snow column surface -- natural or urban -- as the column kernels'
/// view builders see it (plan Stage 6.7, U2).
///
/// ELM runs SoilTemperature, SoilFluxes, the snow kernels and the soil
/// hydrology over every soil-like column, urban ones included, through
/// filters. ELMxx keeps natural and urban columns in separate containers of
/// the same layout (naturalCol/naturalPatch, urbanCol/urbanPatch), so one
/// builder per kernel serves both: it reads the container, the column count
/// and the filters from a ColumnSurfaceRef rather than from naturalCol and
/// the shared metadata directly. Cell-level forcing (precipitation, flood)
/// stays shared: both surfaces index it by cell.
// ELMxx-only: no ELM counterpart (ELM has one column array for all types)
#ifndef ELMXX_COLUMN_SURFACE_H
#define ELMXX_COLUMN_SURFACE_H

#include "main/ELMImpl.h"
#include "biogeophys/BalanceCheckData.h"
#include "biogeophys/SoilWaterMovementData.h"

namespace ELMXX {

struct ColumnSurfaceRef {
  NaturalColumnData col;
  NaturalPatchData patch;
  int nc = 0;              // columns in col
  int np = 0;              // patches in patch
  int numLandunits = 0;    // extent of urbpoi
  int numFilterNoLakeC = 0;
  int numFilterNoLakeP = 0;
  int numFilterHydrologyC = 0;
  int numFilterUrbanC = 0;
  Array1DI4 filter_nolakec, filter_nolakep, filter_hydrologyc, filter_urbanc;
  Array1DI4 urbpoi;        // indexed by patch_landunit
  // Per-call kernel temporaries, sized for this surface's columns.
  Array1DR8 t_grnd0, tinc, egsmax, topsoil_evap_tot, egirat;
  Array2DR8 fact_out, fn_out;
};

} // namespace ELMXX

ELMXX::ColumnSurfaceRef NaturalSurfaceRef(ELMxxType elm);

ELMXX::SoilWaterData BuildSoilWaterView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::SoilTemperatureData BuildSoilTemperatureView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::SoilFluxesData BuildSoilFluxesView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::SurfaceRunoffInfiltrationData BuildSurfaceRunoffInfiltrationView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::BalanceCheckData BuildBalanceCheckView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::SoilHydrologyData BuildSoilHydrologyView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::RootWaterUpdateData BuildRootWaterUpdateView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);
ELMXX::HydrologyDrainageData BuildHydrologyDrainageView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s);

/// The NLEVTOT (ELM-ordered) mirrors rebuilt from the split views, which are
/// the master copy (see RefreshCombinedFromSplit in ELMxx.cpp).
void RefreshCombinedFromSplitCol(const ELMXX::NaturalColumnData &col, int nc);
/// SoilTemperature's _p1 layout rebuilt from the split views, and back.
void ExpandSoilTemperatureState(const ELMXX::ColumnSurfaceRef &s);
void CollapseSoilTemperatureState(const ELMXX::ColumnSurfaceRef &s);

#endif // ELMXX_COLUMN_SURFACE_H
