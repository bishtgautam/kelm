#ifndef KELM_DYN_HARVEST_H
#define KELM_DYN_HARVEST_H

/// @file dynHarvest.h
/// Drivers of wood harvest (dynHarvestImpl.h). Called with BgcInputs::dynPft on.

#include "biogeochem/EcosystemDynData.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

namespace KELM {

/// The harvest fluxes, their litter and wood products on the column, then
/// the StateUpdate2h routines. After gap mortality, before WoodProducts.
// ELM: dynHarvestMod :: CNHarvest, CNHarvestPftToColumn; CarbonStateUpdate2h, NitrogenStateUpdate2h, PhosphorusStateUpdate2h
void CNHarvest(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk);

/// The harvest terms of the flux summaries, after the summaries without them.
// ELM: VegetationDataType :: veg_cf_Summary, veg_nf_Summary, veg_pf_Summary (the hrv_* and wood_harvest statements)
void VegSummaryHarvest(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in);

} // namespace KELM

#endif // KELM_DYN_HARVEST_H
