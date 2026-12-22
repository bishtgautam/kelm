#ifndef KELM_VEGETATION_DATA_TYPE_IMPL_H
#define KELM_VEGETATION_DATA_TYPE_IMPL_H

/// @file VegetationDataTypeImpl.h
/// Summary routines of ELM's VegetationDataType that BGC calls mid-step,
/// kELM BGC plan B4 group (g).

#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// iscft: a prognostic crop patch, whose grain allocation (crf, read only
/// then) counts as aboveground NPP.
// ELM: VegetationDataType :: veg_cf_summary_for_ch4 (the patch loop)
KOKKOS_INLINE_FUNCTION
void VegCfSummaryForCh4Patch(int p, const VegCarbonFlux &cf, bool iscft, const CropElementFlux &crf) {
  const VegElementFlux &v = cf.base;
  cf.agnpp(p) = v.pool_to_leaf(p) + v.leaf_xfer_to_leaf(p) + v.pool_to_livestem(p) + v.livestem_xfer_to_livestem(p) +
                v.pool_to_deadstem(p) + v.deadstem_xfer_to_deadstem(p);
  if (iscft) cf.agnpp(p) = cf.agnpp(p) + crf.pool_to_grain(p);
  cf.bgnpp(p) = v.pool_to_froot(p) + v.froot_xfer_to_froot(p) + v.pool_to_livecroot(p) +
                v.livecroot_xfer_to_livecroot(p) + v.pool_to_deadcroot(p) + v.deadcroot_xfer_to_deadcroot(p);
  cf.agwdnpp(p) =
      v.pool_to_livestem(p) + v.livestem_xfer_to_livestem(p) + v.pool_to_deadstem(p) + v.deadstem_xfer_to_deadstem(p);
}

/// The column sum of a patch field over its patches of positive weight, in
/// patch order.
// ELM: subgridAveMod :: p2c (p2c_1d_filter, one column)
KOKKOS_INLINE_FUNCTION
double P2CColumn(int k0, int np, const Array1DReal &wtcol, const Array1DReal &v) {
  double a = 0.0;
  for (int p = k0; p < k0 + np; ++p)
    if (wtcol(p) > 0) a = a + v(p) * wtcol(p);
  return a;
}

/// Bulk carbon, non-crop patches, nu_com = 'RD' (no xsmrpool_turnover).
/// The harvest fluxes (hrv_*) are 0 without harvest and are left out:
/// adding them changes no sum.
// ELM: VegetationDataType :: veg_cf_Summary (the patch loop, isotope 'bulk')
KOKKOS_INLINE_FUNCTION
/// iscft: a prognostic crop patch (crop plan C7), cr its crop members.
void VegCfSummaryPatch(int p, const VegCarbonFlux &cf, bool iscft, const CropCarbonFlux &cr) {
  const VegElementFlux &v = cf.base;
  cf.gpp(p) = cf.psnsun_to_cpool(p) + cf.psnshade_to_cpool(p);
  cf.leaf_mr(p) = cf.leaf_curmr(p) + cf.leaf_xsmr(p);
  cf.froot_mr(p) = cf.froot_curmr(p) + cf.froot_xsmr(p);
  cf.livestem_mr(p) = cf.livestem_curmr(p) + cf.livestem_xsmr(p);
  cf.livecroot_mr(p) = cf.livecroot_curmr(p) + cf.livecroot_xsmr(p);
  cf.mr(p) = cf.leaf_mr(p) + cf.froot_mr(p) + cf.livestem_mr(p) + cf.livecroot_mr(p);
  if (iscft) cf.mr(p) = cf.mr(p) + cr.grain_mr(p);
  cf.current_gr(p) = cf.cpool_leaf_gr(p) + cf.cpool_froot_gr(p) + cf.cpool_livestem_gr(p) + cf.cpool_deadstem_gr(p) +
                     cf.cpool_livecroot_gr(p) + cf.cpool_deadcroot_gr(p);
  cf.transfer_gr(p) = cf.transfer_leaf_gr(p) + cf.transfer_froot_gr(p) + cf.transfer_livestem_gr(p) +
                      cf.transfer_deadstem_gr(p) + cf.transfer_livecroot_gr(p) + cf.transfer_deadcroot_gr(p);
  cf.storage_gr(p) = cf.cpool_leaf_storage_gr(p) + cf.cpool_froot_storage_gr(p) + cf.cpool_livestem_storage_gr(p) +
                     cf.cpool_deadstem_storage_gr(p) + cf.cpool_livecroot_storage_gr(p) +
                     cf.cpool_deadcroot_storage_gr(p);
  if (iscft) {
    cf.current_gr(p) = cf.current_gr(p) + cr.cpool_grain_gr(p);
    cf.storage_gr(p) = cf.storage_gr(p) + cr.cpool_grain_storage_gr(p);
  }
  cf.gr(p) = cf.current_gr(p) + cf.transfer_gr(p) + cf.storage_gr(p);
  if (iscft)
    cf.ar(p) = cf.mr(p) + cf.gr(p) + cf.xr(p) + cr.xsmrpool_to_atm(p);
  else
    cf.ar(p) = cf.mr(p) + cf.gr(p) + cf.xr(p);
  cf.npp(p) = cf.gpp(p) - cf.ar(p);
  cf.tempsum_npp(p) = cf.tempsum_npp(p) + cf.npp(p);
  cf.litfall(p) = v.leaf_to_litter(p) + v.froot_to_litter(p) + v.m_leaf_to_litter(p) + v.m_leaf_storage_to_litter(p) +
                  v.m_leaf_xfer_to_litter(p) + v.m_froot_to_litter(p) + v.m_froot_storage_to_litter(p) +
                  v.m_froot_xfer_to_litter(p) + v.m_livestem_to_litter(p) + v.m_livestem_storage_to_litter(p) +
                  v.m_livestem_xfer_to_litter(p) + v.m_deadstem_to_litter(p) + v.m_deadstem_storage_to_litter(p) +
                  v.m_deadstem_xfer_to_litter(p) + v.m_livecroot_to_litter(p) + v.m_livecroot_storage_to_litter(p) +
                  v.m_livecroot_xfer_to_litter(p) + v.m_deadcroot_to_litter(p) + v.m_deadcroot_storage_to_litter(p) +
                  v.m_deadcroot_xfer_to_litter(p) + cf.m_gresp_storage_to_litter(p) + cf.m_gresp_xfer_to_litter(p) +
                  v.m_leaf_to_litter_fire(p) + v.m_leaf_storage_to_litter_fire(p) + v.m_leaf_xfer_to_litter_fire(p) +
                  v.m_livestem_to_litter_fire(p) + v.m_livestem_storage_to_litter_fire(p) +
                  v.m_livestem_xfer_to_litter_fire(p) + v.m_deadstem_to_litter_fire(p) +
                  v.m_deadstem_storage_to_litter_fire(p) + v.m_deadstem_xfer_to_litter_fire(p) +
                  v.m_froot_to_litter_fire(p) + v.m_froot_storage_to_litter_fire(p) + v.m_froot_xfer_to_litter_fire(p) +
                  v.m_livecroot_to_litter_fire(p) + v.m_livecroot_storage_to_litter_fire(p) +
                  v.m_livecroot_xfer_to_litter_fire(p) + v.m_deadcroot_to_litter_fire(p) +
                  v.m_deadcroot_storage_to_litter_fire(p) + v.m_deadcroot_xfer_to_litter_fire(p) +
                  cf.m_gresp_storage_to_litter_fire(p) + cf.m_gresp_xfer_to_litter_fire(p);
  cf.vegfire(p) = 0.0;
  cf.fire_closs(p) = v.m_leaf_to_fire(p) + v.m_leaf_storage_to_fire(p) + v.m_leaf_xfer_to_fire(p) + v.m_froot_to_fire(p) +
                     v.m_froot_storage_to_fire(p) + v.m_froot_xfer_to_fire(p) + v.m_livestem_to_fire(p) +
                     v.m_livestem_storage_to_fire(p) + v.m_livestem_xfer_to_fire(p) + v.m_deadstem_to_fire(p) +
                     v.m_deadstem_storage_to_fire(p) + v.m_deadstem_xfer_to_fire(p) + v.m_livecroot_to_fire(p) +
                     v.m_livecroot_storage_to_fire(p) + v.m_livecroot_xfer_to_fire(p) + v.m_deadcroot_to_fire(p) +
                     v.m_deadcroot_storage_to_fire(p) + v.m_deadcroot_xfer_to_fire(p) + cf.m_gresp_storage_to_fire(p) +
                     cf.m_gresp_xfer_to_fire(p) + v.m_pool_to_fire(p);
  if (iscft) cf.litfall(p) = cf.litfall(p) + cr.base.livestem_to_litter(p);  // ELM adds grainc_to_food, always 0
  cf.frootc_alloc(p) = v.froot_xfer_to_froot(p) + v.pool_to_froot(p);
  cf.frootc_loss(p) = v.m_froot_to_litter(p) + v.m_froot_to_fire(p) + v.m_froot_to_litter_fire(p) + v.froot_to_litter(p);
  cf.leafc_alloc(p) = v.leaf_xfer_to_leaf(p) + v.pool_to_leaf(p);
  cf.leafc_loss(p) = v.m_leaf_to_litter(p) + v.m_leaf_to_fire(p) + v.m_leaf_to_litter_fire(p) + v.leaf_to_litter(p);
  if (iscft) cf.leafc_loss(p) = cf.leafc_loss(p) + cr.base.hrv_leaf_to_prod1(p);
  cf.woodc_alloc(p) = v.livestem_xfer_to_livestem(p) + v.deadstem_xfer_to_deadstem(p) +
                      v.livecroot_xfer_to_livecroot(p) + v.deadcroot_xfer_to_deadcroot(p) + v.pool_to_livestem(p) +
                      v.pool_to_deadstem(p) + v.pool_to_livecroot(p) + v.pool_to_deadcroot(p);
  cf.woodc_loss(p) = v.m_livestem_to_litter(p) + v.m_deadstem_to_litter(p) + v.m_livecroot_to_litter(p) +
                     v.m_deadcroot_to_litter(p) + v.m_livestem_to_fire(p) + v.m_deadstem_to_fire(p) +
                     v.m_livecroot_to_fire(p) + v.m_deadcroot_to_fire(p);
  if (iscft) cf.woodc_loss(p) = cf.woodc_loss(p) + cr.base.hrv_grain_to_prod1(p) + cr.base.hrv_livestem_to_prod1(p);
}

// ELM: VegetationDataType :: veg_cs_Summary (the patch loop)
KOKKOS_INLINE_FUNCTION
/// iscft: a prognostic crop patch; its grain pools (cr, read only then)
/// count as displayed and stored C.
void VegCsSummaryPatch(int p, const VegCarbonState &cs, bool iscft, const CropElementState &cr) {
  const VegElementState &s = cs.base;
  s.dispveg(p) = s.leaf(p) + s.froot(p) + s.livestem(p) + s.deadstem(p) + s.livecroot(p) + s.deadcroot(p);
  s.storveg(p) = s.pool(p) + s.leaf_storage(p) + s.froot_storage(p) + s.livestem_storage(p) + s.deadstem_storage(p) +
                 s.livecroot_storage(p) + s.deadcroot_storage(p) + s.leaf_xfer(p) + s.froot_xfer(p) +
                 s.livestem_xfer(p) + s.deadstem_xfer(p) + s.livecroot_xfer(p) + s.deadcroot_xfer(p) +
                 cs.gresp_storage(p) + cs.gresp_xfer(p);
  if (iscft) {
    s.dispveg(p) = s.dispveg(p) + cr.grain(p);
    s.storveg(p) = s.storveg(p) + cr.grain_storage(p);
  }
  s.totveg(p) = s.dispveg(p) + s.storveg(p);
  s.totpft(p) = s.totveg(p) + cs.xsmrpool(p) + s.trunc(p);
  cs.woodc(p) = s.deadstem(p) + s.livestem(p) + s.deadcroot(p) + s.livecroot(p);
  cs.totvegc_abg(p) = s.leaf(p) + s.leaf_storage(p) + s.leaf_xfer(p) + s.livestem(p) + s.livestem_storage(p) +
                      s.livestem_xfer(p) + s.deadstem(p) + s.deadstem_storage(p) + s.deadstem_xfer(p);
}

/// N or P; iscft and cr as in VegCsSummaryPatch.
// ELM: VegetationDataType :: veg_ns_Summary, veg_ps_Summary (the patch loop)
KOKKOS_INLINE_FUNCTION
void VegNutrientStateSummaryPatch(int p, const VegElementState &s, const VegNutrientState &n, bool iscft,
                                  const CropElementState &cr) {
  s.dispveg(p) = s.leaf(p) + s.froot(p) + s.livestem(p) + s.deadstem(p) + s.livecroot(p) + s.deadcroot(p);
  s.storveg(p) = s.leaf_storage(p) + s.froot_storage(p) + s.livestem_storage(p) + s.deadstem_storage(p) +
                 s.livecroot_storage(p) + s.deadcroot_storage(p) + s.leaf_xfer(p) + s.froot_xfer(p) +
                 s.livestem_xfer(p) + s.deadstem_xfer(p) + s.livecroot_xfer(p) + s.deadcroot_xfer(p) + s.pool(p) +
                 n.retrans(p);
  if (iscft) {
    s.dispveg(p) = s.dispveg(p) + cr.grain(p);
    s.storveg(p) = s.storveg(p) + cr.grain_storage(p);
  }
  s.totveg(p) = s.dispveg(p) + s.storveg(p);
  s.totpft(p) = s.totveg(p) + s.trunc(p);
}

/// N or P, non-crop patches; harvest fluxes are 0 and left out. ELM aborts
/// on a NaN senescence term; kELM does not check.
// ELM: VegetationDataType :: veg_nf_Summary, veg_pf_Summary (the patch loop)
KOKKOS_INLINE_FUNCTION
/// crop_prog: the crop surface (ELM's crop_prog sum, livestem litter first,
/// on every patch); cr its crop members.
void VegNutrientFluxSummaryPatch(int p, const VegElementFlux &v, const VegNutrientFlux &n, bool crop_prog,
                                 const CropElementFlux &cr) {
  n.deploy(p) = n.smin_to_pool(p) + n.retrans_to_pool(p);
  n.fire_loss(p) = v.m_leaf_to_fire(p) + v.m_leaf_storage_to_fire(p) + v.m_leaf_xfer_to_fire(p) + v.m_froot_to_fire(p) +
                   v.m_froot_storage_to_fire(p) + v.m_froot_xfer_to_fire(p) + v.m_livestem_to_fire(p) +
                   v.m_livestem_storage_to_fire(p) + v.m_livestem_xfer_to_fire(p) + v.m_deadstem_to_fire(p) +
                   v.m_deadstem_storage_to_fire(p) + v.m_deadstem_xfer_to_fire(p) + v.m_livecroot_to_fire(p) +
                   v.m_livecroot_storage_to_fire(p) + v.m_livecroot_xfer_to_fire(p) + v.m_deadcroot_to_fire(p) +
                   v.m_deadcroot_storage_to_fire(p) + v.m_deadcroot_xfer_to_fire(p) + n.m_retrans_to_fire(p) +
                   v.m_pool_to_fire(p);
  n.gap_loss_litter(p) = v.m_leaf_to_litter(p) + v.m_leaf_storage_to_litter(p) + v.m_leaf_xfer_to_litter(p) +
                         v.m_froot_to_litter(p) + v.m_froot_storage_to_litter(p) + v.m_froot_xfer_to_litter(p) +
                         v.m_livestem_to_litter(p) + v.m_livestem_storage_to_litter(p) +
                         v.m_livestem_xfer_to_litter(p) + v.m_deadstem_to_litter(p) +
                         v.m_deadstem_storage_to_litter(p) + v.m_deadstem_xfer_to_litter(p) +
                         v.m_livecroot_to_litter(p) + v.m_livecroot_storage_to_litter(p) +
                         v.m_livecroot_xfer_to_litter(p) + v.m_deadcroot_to_litter(p) +
                         v.m_deadcroot_storage_to_litter(p) + v.m_deadcroot_xfer_to_litter(p) +
                         n.m_retrans_to_litter(p) + v.m_pool_to_litter(p);
  n.fire_loss_litter(p) = v.m_deadstem_to_litter_fire(p) + v.m_deadcroot_to_litter_fire(p) +
                          n.m_retrans_to_litter_fire(p) + v.m_pool_to_litter_fire(p) + v.m_leaf_to_litter_fire(p) +
                          v.m_froot_to_litter_fire(p) + v.m_livestem_to_litter_fire(p) +
                          v.m_livecroot_to_litter_fire(p) + v.m_leaf_storage_to_litter_fire(p) +
                          v.m_froot_storage_to_litter_fire(p) + v.m_livestem_storage_to_litter_fire(p) +
                          v.m_deadstem_storage_to_litter_fire(p) + v.m_livecroot_storage_to_litter_fire(p) +
                          v.m_deadcroot_storage_to_litter_fire(p) + v.m_leaf_xfer_to_litter_fire(p) +
                          v.m_froot_xfer_to_litter_fire(p) + v.m_livestem_xfer_to_litter_fire(p) +
                          v.m_deadstem_xfer_to_litter_fire(p) + v.m_livecroot_xfer_to_litter_fire(p) +
                          v.m_deadcroot_xfer_to_litter_fire(p);
  if (crop_prog)
    n.sen_loss_litter(p) = cr.livestem_to_litter(p) + v.leaf_to_litter(p) + v.froot_to_litter(p);
  else
    n.sen_loss_litter(p) = v.leaf_to_litter(p) + v.froot_to_litter(p);
}

}  // namespace KELM

#endif
