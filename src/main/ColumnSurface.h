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
};

} // namespace KELM

KELM::ColumnSurfaceRef NaturalSurfaceRef(kELMType elm);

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
