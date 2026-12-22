#ifndef KELM_GAP_MORTALITY_IMPL_H
#define KELM_GAP_MORTALITY_IMPL_H

/// @file GapMortalityImpl.h
/// Background (gap) mortality and its litter onto the column (ELM
/// GapMortalityMod), kELM BGC plan B4 group (f). nu_com = 'RD' (the rate
/// comes from mortality_rate_soilorder).

#include "biogeochem/PhenologyImpl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// kELM-only: the size of soilorder_varcon r_mort_soilorder(0:nsoilorder) kELM holds
constexpr int GAPM_MAX_SOILORDER = 32;

/// GapMortality's parameters, read once.
// kELM-only: ELM CNGapMortParamsInst, soilorder_varcon and elm_varctl
struct GapMortalityParams {
  double am = 0.0;                       // ELM: CNGapMortParamsInst%am [1/yr] (unused under RD)
  double spinup_mortality_factor = 1.0;  // ELM: elm_varctl spinup_mortality_factor
  double r_mort_soilorder[GAPM_MAX_SOILORDER] = {};  // ELM: soilorder_varcon r_mort_soilorder(0:nsoilorder), index = soil order
};

/// The PFT columns mortality_rate_soilorder reads.
// kELM-only: ELM veg_vp, by itype
struct GapMortalityPftParams {
  double woody = 0.0;      // ELM: veg_vp%woody
  double needleleaf = 0.0;  // ELM: veg_vp%needleleaf
  double climatezone = 0.0; // ELM: veg_vp%climatezone
};

// ELM: GapMortalityMod :: mortality_rate_soilorder
KOKKOS_INLINE_FUNCTION
void MortalityRateSoilorderPatch(int p, const CNStatePatch &cn, const GapMortalityPftParams &pft,
                                 const GapMortalityParams &gp, int isoilorder) {
  if (pft.woody == 1.0 && pft.needleleaf == 0 && pft.climatezone == 1) {
    cn.r_mort_cal(p) = gp.r_mort_soilorder[isoilorder];
  } else {
    cn.r_mort_cal(p) = 0.02;
  }
}

/// The mortality fluxes every element has, rate m [1/s]. leaf_stem: false
/// on a prognostic crop patch that is not live, which loses no leaf or
/// live stem here.
// kELM-only: the per-element statements of ELM's GapMortality
KOKKOS_INLINE_FUNCTION
void GapMortalityElement(int p, double m, bool spinup, double smf, const VegElementState &s,
                         const VegElementFlux &f, bool leaf_stem) {
  f.m_leaf_to_litter(p) = leaf_stem ? s.leaf(p) * m : 0.0;
  f.m_livestem_to_litter(p) = leaf_stem ? s.livestem(p) * m : 0.0;
  f.m_froot_to_litter(p) = s.froot(p) * m;
  f.m_deadstem_to_litter(p) = s.deadstem(p) * m;
  f.m_livecroot_to_litter(p) = s.livecroot(p) * m;
  f.m_deadcroot_to_litter(p) = s.deadcroot(p) * m;
  if (spinup) {
    f.m_deadstem_to_litter(p) = s.deadstem(p) * m * smf;
    f.m_deadcroot_to_litter(p) = s.deadcroot(p) * m * smf;
  }
  f.m_pool_to_litter(p) = s.pool(p) * m;
  f.m_leaf_storage_to_litter(p) = s.leaf_storage(p) * m;
  f.m_froot_storage_to_litter(p) = s.froot_storage(p) * m;
  f.m_livestem_storage_to_litter(p) = s.livestem_storage(p) * m;
  f.m_deadstem_storage_to_litter(p) = s.deadstem_storage(p) * m;
  f.m_livecroot_storage_to_litter(p) = s.livecroot_storage(p) * m;
  f.m_deadcroot_storage_to_litter(p) = s.deadcroot_storage(p) * m;
  f.m_leaf_xfer_to_litter(p) = s.leaf_xfer(p) * m;
  f.m_froot_xfer_to_litter(p) = s.froot_xfer(p) * m;
  f.m_livestem_xfer_to_litter(p) = s.livestem_xfer(p) * m;
  f.m_deadstem_xfer_to_litter(p) = s.deadstem_xfer(p) * m;
  f.m_livecroot_xfer_to_litter(p) = s.livecroot_xfer(p) * m;
  f.m_deadcroot_xfer_to_litter(p) = s.deadcroot_xfer(p) * m;
}

/// r_mort_cal must be set (MortalityRateSoilorderPatch). iscft: a
/// prognostic crop patch; croplive its crop_vars%croplive_patch.
// ELM: GapMortalityMod :: GapMortality (the patch loop)
KOKKOS_INLINE_FUNCTION
void GapMortalityPatch(int p, const BgcPatchData &pat, const GapMortalityParams &gp, int spinup_state,
                       double dayspyr, bool iscft, bool croplive) {
  const bool leaf_stem = !iscft || croplive;
  const double am = pat.cnstate.r_mort_cal(p);  // nu_com == 'RD'
  const double m = am / (dayspyr * PHEN_SECSPDAY);
  const bool spinup = spinup_state >= 1;
  const double smf = gp.spinup_mortality_factor;
  GapMortalityElement(p, m, spinup, smf, pat.cs.base, pat.cf.base, leaf_stem);
  pat.cf.m_gresp_storage_to_litter(p) = pat.cs.gresp_storage(p) * m;
  pat.cf.m_gresp_xfer_to_litter(p) = pat.cs.gresp_xfer(p) * m;
  GapMortalityElement(p, m, spinup, smf, pat.ns.base, pat.nf.base, leaf_stem);
  pat.nf.nutrient.m_retrans_to_litter(p) = iscft ? 0.0 : pat.ns.nutrient.retrans(p) * m;
  GapMortalityElement(p, m, spinup, smf, pat.ps.base, pat.pf.base, leaf_stem);
  pat.pf.nutrient.m_retrans_to_litter(p) = iscft ? 0.0 : pat.ps.nutrient.retrans(p) * m;
}

/// Leaf and fine-root litter split, and stems and coarse roots to CWD: the
/// statements every element shares, in ELM's order.
// kELM-only: the first statements of each element in ELM's CNGapPftToColumn
KOKKOS_INLINE_FUNCTION
void GapPftToColumnHead(int c, int j, int p, const PhenologyPftParams &pft, double wt, double lp, double fp,
                        double sp, double crp, const VegElementFlux &v, const ColElementFlux &g) {
  g.gap_mortality_to_litr_met(c, j) = g.gap_mortality_to_litr_met(c, j) + v.m_leaf_to_litter(p) * pft.lf_flab * wt * lp;
  g.gap_mortality_to_litr_cel(c, j) = g.gap_mortality_to_litr_cel(c, j) + v.m_leaf_to_litter(p) * pft.lf_fcel * wt * lp;
  g.gap_mortality_to_litr_lig(c, j) = g.gap_mortality_to_litr_lig(c, j) + v.m_leaf_to_litter(p) * pft.lf_flig * wt * lp;
  g.gap_mortality_to_litr_met(c, j) = g.gap_mortality_to_litr_met(c, j) + v.m_froot_to_litter(p) * pft.fr_flab * wt * fp;
  g.gap_mortality_to_litr_cel(c, j) = g.gap_mortality_to_litr_cel(c, j) + v.m_froot_to_litter(p) * pft.fr_fcel * wt * fp;
  g.gap_mortality_to_litr_lig(c, j) = g.gap_mortality_to_litr_lig(c, j) + v.m_froot_to_litter(p) * pft.fr_flig * wt * fp;
  g.gap_mortality_to_cwd(c, j) =
      g.gap_mortality_to_cwd(c, j) + (v.m_livestem_to_litter(p) + v.m_deadstem_to_litter(p)) * wt * sp;
  g.gap_mortality_to_cwd(c, j) =
      g.gap_mortality_to_cwd(c, j) + (v.m_livecroot_to_litter(p) + v.m_deadcroot_to_litter(p)) * wt * crp;
}

/// Storage and transfer pools (after the element's own pool terms) to metabolic litter.
// kELM-only: the shared tail of each element in ELM's CNGapPftToColumn
KOKKOS_INLINE_FUNCTION
void GapPftToColumnStorageXfer(int c, int j, int p, double wt, double lp, double fp, double sp, double crp,
                               double leaf_storage, double leaf_xfer, const VegElementFlux &v,
                               const ColElementFlux &g) {
  auto &met = g.gap_mortality_to_litr_met;
  met(c, j) = met(c, j) + leaf_storage * wt * lp;
  met(c, j) = met(c, j) + v.m_froot_storage_to_litter(p) * wt * fp;
  met(c, j) = met(c, j) + (v.m_livestem_storage_to_litter(p) + v.m_deadstem_storage_to_litter(p)) * wt * sp;
  met(c, j) = met(c, j) + (v.m_livecroot_storage_to_litter(p) + v.m_deadcroot_storage_to_litter(p)) * wt * crp;
  met(c, j) = met(c, j) + leaf_xfer * wt * lp;
  met(c, j) = met(c, j) + v.m_froot_xfer_to_litter(p) * wt * fp;
  met(c, j) = met(c, j) + (v.m_livestem_xfer_to_litter(p) + v.m_deadstem_xfer_to_litter(p)) * wt * sp;
  met(c, j) = met(c, j) + (v.m_livecroot_xfer_to_litter(p) + v.m_deadcroot_xfer_to_litter(p)) * wt * crp;
}

/// Patch p's mortality litter on column c, level j, for C, N and P in
/// ELM's statement order. C sends cpool, leaf storage and growth
/// respiration storage with the leaf storage term; N and P send retrans
/// and their pool first, then leaf storage alone.
// ELM: GapMortalityMod :: CNGapPftToColumn (the body of its patch loop)
KOKKOS_INLINE_FUNCTION
void CNGapPftToColumnPatch(int c, int j, int p, const BgcPatchData &pat, const BgcColumnData &col,
                           const PhenologyPftParams &pft, double wt) {
  const CNStatePatch &cn = pat.cnstate;
  const double lp = cn.leaf_prof(p, j), fp = cn.froot_prof(p, j), sp = cn.stem_prof(p, j),
               crp = cn.croot_prof(p, j);
  {
    const VegElementFlux &v = pat.cf.base;
    GapPftToColumnHead(c, j, p, pft, wt, lp, fp, sp, crp, v, col.cf.base);
    GapPftToColumnStorageXfer(
        c, j, p, wt, lp, fp, sp, crp,
        v.m_pool_to_litter(p) + v.m_leaf_storage_to_litter(p) + pat.cf.m_gresp_storage_to_litter(p),
        v.m_leaf_xfer_to_litter(p) + pat.cf.m_gresp_xfer_to_litter(p), v, col.cf.base);
  }
  auto nutrient = [&](const VegElementFlux &v, const VegNutrientFlux &vn, const ColElementFlux &g) {
    GapPftToColumnHead(c, j, p, pft, wt, lp, fp, sp, crp, v, g);
    g.gap_mortality_to_litr_met(c, j) = g.gap_mortality_to_litr_met(c, j) + vn.m_retrans_to_litter(p) * wt * lp;
    g.gap_mortality_to_litr_met(c, j) = g.gap_mortality_to_litr_met(c, j) + v.m_pool_to_litter(p) * wt * lp;
    GapPftToColumnStorageXfer(c, j, p, wt, lp, fp, sp, crp, v.m_leaf_storage_to_litter(p),
                              v.m_leaf_xfer_to_litter(p), v, g);
  };
  nutrient(pat.nf.base, pat.nf.nutrient, col.nf.base);
  nutrient(pat.pf.base, pat.pf.nutrient, col.pf.base);
}

}  // namespace KELM

#endif
