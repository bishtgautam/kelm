#ifndef KELM_DYN_HARVEST_IMPL_H
#define KELM_DYN_HARVEST_IMPL_H

/// @file dynHarvestImpl.h
/// Wood harvest (ELM dynHarvestMod) and its state updates (ELM's
/// StateUpdate2h routines): trees lose a fraction of every pool at the
/// year's harvest rate; dead stem goes to the wood product pools, the maintenance
/// respiration pool to the atmosphere, the rest to litter and CWD.

#include "dyn_subgrid/dynConsBiogeochemImpl.h"

namespace KELM {

/// The harvest fluxes every element has, rate m [1/s].
// kELM-only: the per-element statements of ELM's CNHarvest
KOKKOS_INLINE_FUNCTION
void HarvestElement(int p, double m, double pprodharv10, const VegElementState &s, const HarvestElementFlux &h) {
  h.hrv_leaf_to_litter(p) = s.leaf(p) * m;
  h.hrv_froot_to_litter(p) = s.froot(p) * m;
  h.hrv_livestem_to_litter(p) = s.livestem(p) * m;
  h.hrv_deadstem_to_prod10(p) = s.deadstem(p) * m * pprodharv10;
  h.hrv_deadstem_to_prod100(p) = s.deadstem(p) * m * (1.0 - pprodharv10);
  h.hrv_livecroot_to_litter(p) = s.livecroot(p) * m;
  h.hrv_deadcroot_to_litter(p) = s.deadcroot(p) * m;
  h.hrv_pool_to_litter(p) = s.pool(p) * m;
  h.hrv_leaf_storage_to_litter(p) = s.leaf_storage(p) * m;
  h.hrv_froot_storage_to_litter(p) = s.froot_storage(p) * m;
  h.hrv_livestem_storage_to_litter(p) = s.livestem_storage(p) * m;
  h.hrv_deadstem_storage_to_litter(p) = s.deadstem_storage(p) * m;
  h.hrv_livecroot_storage_to_litter(p) = s.livecroot_storage(p) * m;
  h.hrv_deadcroot_storage_to_litter(p) = s.deadcroot_storage(p) * m;
  h.hrv_leaf_xfer_to_litter(p) = s.leaf_xfer(p) * m;
  h.hrv_froot_xfer_to_litter(p) = s.froot_xfer(p) * m;
  h.hrv_livestem_xfer_to_litter(p) = s.livestem_xfer(p) * m;
  h.hrv_deadstem_xfer_to_litter(p) = s.deadstem_xfer(p) * m;
  h.hrv_livecroot_xfer_to_litter(p) = s.livecroot_xfer(p) * m;
  h.hrv_deadcroot_xfer_to_litter(p) = s.deadcroot_xfer(p) * m;
}

/// harvest_rate: the sum over ELM's harvest types [1/yr]. Only trees (woody
/// == 1, so no shrubs) are harvested; every other patch gets zeros.
// ELM: dynHarvestMod :: CNHarvest (the patch loop)
KOKKOS_INLINE_FUNCTION
void CNHarvestPatch(int p, double harvest_rate, double dayspyr, double woody, double pprodharv10,
                    const BgcPatchData &pat, const DynPftBgcPatchData &d) {
  const double m = woody == 1.0 ? harvest_rate / (dayspyr * PHEN_SECSPDAY) : 0.0;
  HarvestElement(p, m, pprodharv10, pat.cs.base, d.c);
  d.hrv_xsmrpool_to_atm(p) = pat.cs.xsmrpool(p) * m;
  d.hrv_gresp_storage_to_litter(p) = pat.cs.gresp_storage(p) * m;
  d.hrv_gresp_xfer_to_litter(p) = pat.cs.gresp_xfer(p) * m;
  HarvestElement(p, m, pprodharv10, pat.ns.base, d.n);
  d.hrv_retransn_to_litter(p) = pat.ns.nutrient.retrans(p) * m;
  HarvestElement(p, m, pprodharv10, pat.ps.base, d.p);
  d.hrv_retransp_to_litter(p) = pat.ps.nutrient.retrans(p) * m;
}

/// Leaves and fine roots split over the litter pools, live stem and coarse
/// roots to CWD: the statements every element shares.
// kELM-only: the first statements of each element in ELM's CNHarvestPftToColumn
KOKKOS_INLINE_FUNCTION
void HarvestPftToColumnHead(int c, int j, int p, const PhenologyPftParams &pft, double wt, double lp, double fp,
                            double sp, double crp, const HarvestElementFlux &h, const DynElementColumn &d) {
  auto &met = d.harvest_to_litr_met;
  auto &cel = d.harvest_to_litr_cel;
  auto &lig = d.harvest_to_litr_lig;
  auto &cwd = d.harvest_to_cwd;
  met(c, j) = met(c, j) + h.hrv_leaf_to_litter(p) * pft.lf_flab * wt * lp;
  cel(c, j) = cel(c, j) + h.hrv_leaf_to_litter(p) * pft.lf_fcel * wt * lp;
  lig(c, j) = lig(c, j) + h.hrv_leaf_to_litter(p) * pft.lf_flig * wt * lp;
  met(c, j) = met(c, j) + h.hrv_froot_to_litter(p) * pft.fr_flab * wt * fp;
  cel(c, j) = cel(c, j) + h.hrv_froot_to_litter(p) * pft.fr_fcel * wt * fp;
  lig(c, j) = lig(c, j) + h.hrv_froot_to_litter(p) * pft.fr_flig * wt * fp;
  cwd(c, j) = cwd(c, j) + h.hrv_livestem_to_litter(p) * wt * sp;
  cwd(c, j) = cwd(c, j) + h.hrv_livecroot_to_litter(p) * wt * crp;
  cwd(c, j) = cwd(c, j) + h.hrv_deadcroot_to_litter(p) * wt * crp;
}

// kELM-only: the storage statements of each element in ELM's CNHarvestPftToColumn
KOKKOS_INLINE_FUNCTION
void HarvestPftToColumnStorage(int c, int j, int p, double wt, double lp, double fp, double sp, double crp,
                               const HarvestElementFlux &h, const Array2DReal &met) {
  met(c, j) = met(c, j) + h.hrv_leaf_storage_to_litter(p) * wt * lp;
  met(c, j) = met(c, j) + h.hrv_froot_storage_to_litter(p) * wt * fp;
  met(c, j) = met(c, j) + h.hrv_livestem_storage_to_litter(p) * wt * sp;
  met(c, j) = met(c, j) + h.hrv_deadstem_storage_to_litter(p) * wt * sp;
  met(c, j) = met(c, j) + h.hrv_livecroot_storage_to_litter(p) * wt * crp;
  met(c, j) = met(c, j) + h.hrv_deadcroot_storage_to_litter(p) * wt * crp;
}

// kELM-only: the transfer-pool statements of each element in ELM's CNHarvestPftToColumn
KOKKOS_INLINE_FUNCTION
void HarvestPftToColumnXfer(int c, int j, int p, double wt, double lp, double fp, double sp, double crp,
                            const HarvestElementFlux &h, const Array2DReal &met) {
  met(c, j) = met(c, j) + h.hrv_leaf_xfer_to_litter(p) * wt * lp;
  met(c, j) = met(c, j) + h.hrv_froot_xfer_to_litter(p) * wt * fp;
  met(c, j) = met(c, j) + h.hrv_livestem_xfer_to_litter(p) * wt * sp;
  met(c, j) = met(c, j) + h.hrv_deadstem_xfer_to_litter(p) * wt * sp;
  met(c, j) = met(c, j) + h.hrv_livecroot_xfer_to_litter(p) * wt * crp;
  met(c, j) = met(c, j) + h.hrv_deadcroot_xfer_to_litter(p) * wt * crp;
}

/// Active patch p's harvest litter on column c, level j, in ELM's order.
// ELM: dynHarvestMod :: CNHarvestPftToColumn (the body of its level and patch loops)
KOKKOS_INLINE_FUNCTION
void CNHarvestPftToColumnPatch(int c, int j, int p, double wt, const PhenologyPftParams &pft, const CNStatePatch &cn,
                               const DynPftBgcPatchData &h, const DynPftBgcColumnData &d) {
  const double lp = cn.leaf_prof(p, j), fp = cn.froot_prof(p, j), sp = cn.stem_prof(p, j),
               crp = cn.croot_prof(p, j);
  auto add = [&](const Array2DReal &met, double flux) { met(c, j) = met(c, j) + flux * wt * lp; };
  {
    const Array2DReal &met = d.c.harvest_to_litr_met;
    HarvestPftToColumnHead(c, j, p, pft, wt, lp, fp, sp, crp, h.c, d.c);
    HarvestPftToColumnStorage(c, j, p, wt, lp, fp, sp, crp, h.c, met);
    add(met, h.hrv_gresp_storage_to_litter(p));
    add(met, h.c.hrv_pool_to_litter(p));
    HarvestPftToColumnXfer(c, j, p, wt, lp, fp, sp, crp, h.c, met);
    add(met, h.hrv_gresp_xfer_to_litter(p));
  }
  auto nutrient = [&](const HarvestElementFlux &e, double retrans, const DynElementColumn &dc) {
    const Array2DReal &met = dc.harvest_to_litr_met;
    HarvestPftToColumnHead(c, j, p, pft, wt, lp, fp, sp, crp, e, dc);
    add(met, retrans);
    add(met, e.hrv_pool_to_litter(p));
    HarvestPftToColumnStorage(c, j, p, wt, lp, fp, sp, crp, e, met);
    HarvestPftToColumnXfer(c, j, p, wt, lp, fp, sp, crp, e, met);
  };
  nutrient(h.n, h.hrv_retransn_to_litter(p), d.n);
  nutrient(h.p, h.hrv_retransp_to_litter(p), d.p);
}

/// Harvest litter onto one element's decomposing pools of column c.
// ELM: CarbonStateUpdate2Mod :: CarbonStateUpdate2h (the column loop; N, P alike)
KOKKOS_INLINE_FUNCTION
void StateUpdate2hColumn(int c, int nlevdecomp, double dt, const DynElementColumn &d, const ColElementState &s) {
  for (int j = 0; j < nlevdecomp; ++j) {
    auto pool = [&](int l) -> double & { return s.decomp_pools_vr(c, j, l); };
    pool(I_MET_LIT) = pool(I_MET_LIT) + d.harvest_to_litr_met(c, j) * dt;
    pool(I_CEL_LIT) = pool(I_CEL_LIT) + d.harvest_to_litr_cel(c, j) * dt;
    pool(I_LIG_LIT) = pool(I_LIG_LIT) + d.harvest_to_litr_lig(c, j) * dt;
    pool(I_CWD) = pool(I_CWD) + d.harvest_to_cwd(c, j) * dt;
  }
}

/// Harvest out of one element's plant pools.
// kELM-only: the patch statements ELM repeats in Carbon/Nitrogen/PhosphorusStateUpdate2h
KOKKOS_INLINE_FUNCTION
void StateUpdate2hElement(int p, double dt, const VegElementState &s, const HarvestElementFlux &h) {
  s.leaf(p) = s.leaf(p) - h.hrv_leaf_to_litter(p) * dt;
  s.froot(p) = s.froot(p) - h.hrv_froot_to_litter(p) * dt;
  s.livestem(p) = s.livestem(p) - h.hrv_livestem_to_litter(p) * dt;
  s.deadstem(p) = s.deadstem(p) - h.hrv_deadstem_to_prod10(p) * dt;
  s.deadstem(p) = s.deadstem(p) - h.hrv_deadstem_to_prod100(p) * dt;
  s.livecroot(p) = s.livecroot(p) - h.hrv_livecroot_to_litter(p) * dt;
  s.deadcroot(p) = s.deadcroot(p) - h.hrv_deadcroot_to_litter(p) * dt;
  s.pool(p) = s.pool(p) - h.hrv_pool_to_litter(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) - h.hrv_leaf_storage_to_litter(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - h.hrv_froot_storage_to_litter(p) * dt;
  s.livestem_storage(p) = s.livestem_storage(p) - h.hrv_livestem_storage_to_litter(p) * dt;
  s.deadstem_storage(p) = s.deadstem_storage(p) - h.hrv_deadstem_storage_to_litter(p) * dt;
  s.livecroot_storage(p) = s.livecroot_storage(p) - h.hrv_livecroot_storage_to_litter(p) * dt;
  s.deadcroot_storage(p) = s.deadcroot_storage(p) - h.hrv_deadcroot_storage_to_litter(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - h.hrv_leaf_xfer_to_litter(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - h.hrv_froot_xfer_to_litter(p) * dt;
  s.livestem_xfer(p) = s.livestem_xfer(p) - h.hrv_livestem_xfer_to_litter(p) * dt;
  s.deadstem_xfer(p) = s.deadstem_xfer(p) - h.hrv_deadstem_xfer_to_litter(p) * dt;
  s.livecroot_xfer(p) = s.livecroot_xfer(p) - h.hrv_livecroot_xfer_to_litter(p) * dt;
  s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - h.hrv_deadcroot_xfer_to_litter(p) * dt;
}

// ELM: CarbonStateUpdate2h, NitrogenStateUpdate2h, PhosphorusStateUpdate2h (the patch loops)
KOKKOS_INLINE_FUNCTION
void StateUpdate2hPatch(int p, double dt, const BgcPatchData &pat, const DynPftBgcPatchData &h) {
  StateUpdate2hElement(p, dt, pat.cs.base, h.c);
  pat.cs.xsmrpool(p) = pat.cs.xsmrpool(p) - h.hrv_xsmrpool_to_atm(p) * dt;
  pat.cs.gresp_storage(p) = pat.cs.gresp_storage(p) - h.hrv_gresp_storage_to_litter(p) * dt;
  pat.cs.gresp_xfer(p) = pat.cs.gresp_xfer(p) - h.hrv_gresp_xfer_to_litter(p) * dt;
  StateUpdate2hElement(p, dt, pat.ns.base, h.n);
  pat.ns.nutrient.retrans(p) = pat.ns.nutrient.retrans(p) - h.hrv_retransn_to_litter(p) * dt;
  StateUpdate2hElement(p, dt, pat.ps.base, h.p);
  pat.ps.nutrient.retrans(p) = pat.ps.nutrient.retrans(p) - h.hrv_retransp_to_litter(p) * dt;
}

/// The harvest terms of the carbon flux summary, after VegCfSummaryPatch.
// ELM: VegetationDataType :: veg_cf_Summary (the hrv_* statements)
KOKKOS_INLINE_FUNCTION
void VegCfSummaryHarvestPatch(int p, const VegCarbonFlux &cf, const DynPftBgcPatchData &d) {
  const HarvestElementFlux &h = d.c;
  cf.litfall(p) = cf.litfall(p) + h.hrv_leaf_to_litter(p) + h.hrv_leaf_storage_to_litter(p) + h.hrv_leaf_xfer_to_litter(p) +
                  h.hrv_froot_to_litter(p) + h.hrv_froot_storage_to_litter(p) + h.hrv_froot_xfer_to_litter(p) +
                  h.hrv_livestem_to_litter(p) + h.hrv_livestem_storage_to_litter(p) +
                  h.hrv_livestem_xfer_to_litter(p) + h.hrv_deadstem_storage_to_litter(p) +
                  h.hrv_deadstem_xfer_to_litter(p) + h.hrv_livecroot_to_litter(p) +
                  h.hrv_livecroot_storage_to_litter(p) + h.hrv_livecroot_xfer_to_litter(p) +
                  h.hrv_deadcroot_to_litter(p) + h.hrv_deadcroot_storage_to_litter(p) +
                  h.hrv_deadcroot_xfer_to_litter(p) + d.hrv_gresp_storage_to_litter(p) +
                  d.hrv_gresp_xfer_to_litter(p) + h.hrv_pool_to_litter(p);
  d.wood_harvestc(p) = h.hrv_deadstem_to_prod10(p) + h.hrv_deadstem_to_prod100(p);
  cf.frootc_loss(p) = cf.frootc_loss(p) + h.hrv_froot_to_litter(p);
  cf.leafc_loss(p) = cf.leafc_loss(p) + h.hrv_leaf_to_litter(p);
  cf.woodc_loss(p) = cf.woodc_loss(p) + h.hrv_livestem_to_litter(p) + h.hrv_livestem_storage_to_litter(p) +
                     h.hrv_livestem_xfer_to_litter(p) + h.hrv_deadstem_to_prod10(p) +
                     h.hrv_deadstem_to_prod100(p) + h.hrv_deadstem_storage_to_litter(p) +
                     h.hrv_deadstem_xfer_to_litter(p) + h.hrv_livecroot_to_litter(p) +
                     h.hrv_livecroot_storage_to_litter(p) + h.hrv_livecroot_xfer_to_litter(p) +
                     h.hrv_deadcroot_to_litter(p) + h.hrv_deadcroot_storage_to_litter(p) +
                     h.hrv_deadcroot_xfer_to_litter(p);
}

/// The harvest members of the N or P flux summary.
// ELM: VegetationDataType :: veg_nf_Summary, veg_pf_Summary (wood_harvest, hrv_loss_litter)
KOKKOS_INLINE_FUNCTION
void VegNutrientHarvestSummaryPatch(int p, const HarvestElementFlux &h, const Array1DReal &hrv_retrans,
                                    const Array1DReal &wood_harvest, const Array1DReal &hrv_loss_litter) {
  wood_harvest(p) = h.hrv_deadstem_to_prod10(p) + h.hrv_deadstem_to_prod100(p);
  hrv_loss_litter(p) = hrv_retrans(p) + h.hrv_pool_to_litter(p) + h.hrv_leaf_to_litter(p) +
                       h.hrv_leaf_storage_to_litter(p) + h.hrv_leaf_xfer_to_litter(p) + h.hrv_froot_to_litter(p) +
                       h.hrv_froot_storage_to_litter(p) + h.hrv_froot_xfer_to_litter(p) +
                       h.hrv_livestem_to_litter(p) + h.hrv_livestem_storage_to_litter(p) +
                       h.hrv_livestem_xfer_to_litter(p) + h.hrv_deadstem_storage_to_litter(p) +
                       h.hrv_deadstem_xfer_to_litter(p) + h.hrv_livecroot_to_litter(p) +
                       h.hrv_livecroot_storage_to_litter(p) + h.hrv_livecroot_xfer_to_litter(p) +
                       h.hrv_deadcroot_to_litter(p) + h.hrv_deadcroot_storage_to_litter(p) +
                       h.hrv_deadcroot_xfer_to_litter(p);
}

}  // namespace KELM

#endif
