/// @file dynHarvest.cpp
/// Wood harvest over the natural patches and columns (ELM dynHarvestMod).

#include "dyn_subgrid/dynHarvest.h"
#include "dyn_subgrid/dynHarvestImpl.h"
#include "data_types/VegetationDataTypeImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

void CNHarvest(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in, const BgcParams &p, const BgcClock &clk) {
  const BgcPatchData P = pat;
  const BgcColumnData C = col;
  const DynPftBgcPatchData h = in.dynPft->patch;
  const DynPftBgcColumnData d = in.dynPft->column;
  const auto pft = p.pft;
  const auto phen_pft = p.phen_pft;
  const auto itype = in.itype, pcol = in.patch_column, pfirst = in.col_pfirst, npatch = in.col_npatches;
  const auto wtcol = in.wtcol;
  const int np = static_cast<int>(h.prior_wtcol.extent(0)), nc = static_cast<int>(d.wtgcell.extent(0));
  const int nlevdecomp = col.dims.nlevdecomp;
  const double dt = clk.dt, dayspyr = clk.dayspyr;
  Kokkos::parallel_for("CNHarvest", np, KOKKOS_LAMBDA(int k) {
    const AllocPftParams &a = pft(itype(k));
    CNHarvestPatch(k, d.harvest_rate(pcol(k)), dayspyr, a.woody, a.pprodharv10, P, h);
  });
  Kokkos::parallel_for("CNHarvestPftToColumn", nc, KOKKOS_LAMBDA(int c) {
    const int k0 = pfirst(c), k1 = k0 + npatch(c);
    for (int j = 0; j < nlevdecomp; ++j) {
      for (const DynElementColumn *e : {&d.c, &d.n, &d.p}) {
        e->harvest_to_litr_met(c, j) = 0.0;
        e->harvest_to_litr_cel(c, j) = 0.0;
        e->harvest_to_litr_lig(c, j) = 0.0;
        e->harvest_to_cwd(c, j) = 0.0;
      }
      for (int k = k0; k < k1; ++k)
        if (wtcol(k) > 0.0)
          CNHarvestPftToColumnPatch(c, j, k, wtcol(k), phen_pft(itype(k)), P.cnstate, h, d);
    }
    const int n = npatch(c);
    d.c.hrv_deadstem_to_prod10(c) = P2CColumn(k0, n, wtcol, h.c.hrv_deadstem_to_prod10);
    d.c.hrv_deadstem_to_prod100(c) = P2CColumn(k0, n, wtcol, h.c.hrv_deadstem_to_prod100);
    d.n.hrv_deadstem_to_prod10(c) = P2CColumn(k0, n, wtcol, h.n.hrv_deadstem_to_prod10);
    d.n.hrv_deadstem_to_prod100(c) = P2CColumn(k0, n, wtcol, h.n.hrv_deadstem_to_prod100);
    d.p.hrv_deadstem_to_prod10(c) = P2CColumn(k0, n, wtcol, h.p.hrv_deadstem_to_prod10);
    d.p.hrv_deadstem_to_prod100(c) = P2CColumn(k0, n, wtcol, h.p.hrv_deadstem_to_prod100);
    StateUpdate2hColumn(c, nlevdecomp, dt, d.c, C.cs.base);
    StateUpdate2hColumn(c, nlevdecomp, dt, d.n, C.ns.base);
    StateUpdate2hColumn(c, nlevdecomp, dt, d.p, C.ps.base);
  });
  Kokkos::parallel_for("StateUpdate2h", np, KOKKOS_LAMBDA(int k) { StateUpdate2hPatch(k, dt, P, h); });
}

void VegSummaryHarvest(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in) {
  const BgcPatchData P = pat;
  const DynPftBgcPatchData h = in.dynPft->patch;
  const int np = static_cast<int>(h.prior_wtcol.extent(0));
  Kokkos::parallel_for("VegSummaryHarvest", np, KOKKOS_LAMBDA(int k) {
    VegCfSummaryHarvestPatch(k, P.cf, h);
    VegNutrientHarvestSummaryPatch(k, h.n, h.hrv_retransn_to_litter, h.wood_harvestn, h.hrv_nloss_litter);
    VegNutrientHarvestSummaryPatch(k, h.p, h.hrv_retransp_to_litter, h.wood_harvestp, h.hrv_ploss_litter);
  });
  const auto out = col.cf.hrv_xsmrpool_to_atm;
  const auto pfirst = in.col_pfirst, npatch = in.col_npatches;
  const auto wtcol = in.wtcol;
  Kokkos::parallel_for("VegSummaryHarvestP2C", static_cast<int>(pfirst.extent(0)), KOKKOS_LAMBDA(int c) {
    out(c) = P2CColumn(pfirst(c), npatch(c), wtcol, h.hrv_xsmrpool_to_atm);
  });
}

} // namespace KELM
