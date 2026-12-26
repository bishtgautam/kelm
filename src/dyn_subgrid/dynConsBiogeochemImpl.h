#ifndef KELM_DYN_CONS_BIOGEOCHEM_IMPL_H
#define KELM_DYN_CONS_BIOGEOCHEM_IMPL_H

/// @file dynConsBiogeochemImpl.h
/// The C, N and P a patch weight change moves (ELM dynConsBiogeochemMod,
/// with dynPatchStateUpdaterMod, ComputeSeedMod, dynSubgridAdjustmentsMod and
/// the StateUpdateDynPatch routines). A growing patch dilutes its pools and
/// takes seed; a shrinking one leaves its density alone and sends the lost
/// area's pools to litter, CWD, wood products and the atmosphere.
///
/// ELM quirks kept: the conversion flux is per gridcell area yet is added to
/// the column's flux, while litter and wood products are per column area. ELM
/// also hands P the N pool's seed; neither is ever set (both stay 0), so the
/// pool seeds are left out. No carbon isotopes. A crop patch fills its column,
/// so only the column's area changes: DynCropPatchRef carries its grain and
/// seed deficit. dyn_cnbal_column, needed once column areas change, is in
/// kELMBgc.cpp over dynColumnStateUpdaterImpl.h.

#include "biogeochem/AllocationImpl.h"
#include "biogeochem/CarbonStateUpdate2Impl.h"
#include "biogeochem/PhenologyImpl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"
#include "data_types/DynPftBgcData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: ComputeSeedMod leafc_seed_param, deadstemc_seed_param [gC/m2]
constexpr double LEAFC_SEED_PARAM = 1.0;
constexpr double DEADSTEMC_SEED_PARAM = 0.1;

/// One patch's weight change on the gridcell.
// ELM: dynPatchStateUpdaterMod patch_state_updater_type (one patch)
struct PatchStateUpdater {
  double dwt;                   // ELM: dwt
  double dwt_col;               // ELM: dwt/cwtgcell_old
  double growing_old_fraction;  // ELM: growing_old_fraction
  double growing_new_fraction;  // ELM: growing_new_fraction
};

// ELM: dynPatchStateUpdaterMod :: set_old_patch_weights, set_new_patch_weights
KOKKOS_INLINE_FUNCTION
PatchStateUpdater MakePatchStateUpdater(double pwtgcell_old, double pwtgcell_new, double cwtgcell_old) {
  PatchStateUpdater u;
  u.dwt = pwtgcell_new - pwtgcell_old;
  u.dwt_col = u.dwt < 0.0 ? u.dwt / cwtgcell_old : 0.0;
  if (u.dwt > 0.0) {
    u.growing_old_fraction = pwtgcell_old / pwtgcell_new;
    u.growing_new_fraction = u.dwt / pwtgcell_new;
  } else {
    u.growing_old_fraction = 1.0;
    u.growing_new_fraction = 0.0;
  }
  return u;
}

/// flux_wt is u.dwt for a flux per gridcell area, u.dwt_col per column area.
// ELM: dynPatchStateUpdaterMod :: update_patch_state
KOKKOS_INLINE_FUNCTION
void UpdatePatchState(const PatchStateUpdater &u, double &var, double flux_wt, double &flux_out) {
  if (u.dwt > 0.0)
    var = var * u.growing_old_fraction;
  else if (u.dwt < 0.0)
    flux_out = flux_out + var * flux_wt;
}

/// The same, a growing patch also taking seed.
// ELM: dynPatchStateUpdaterMod :: update_patch_state (seed, seed_addition)
KOKKOS_INLINE_FUNCTION
void UpdatePatchStateSeed(const PatchStateUpdater &u, double &var, double flux_wt, double &flux_out, double seed,
                          double &seed_addition) {
  UpdatePatchState(u, var, flux_wt, flux_out);
  if (u.dwt > 0.0) {
    var = var + seed * u.growing_new_fraction;
    seed_addition = seed_addition + seed * u.dwt;
  }
}

/// Seed of one element for newly covered area [g/m2].
// ELM: ComputeSeedMod :: ComputeSeedAmounts (its outputs)
struct SeedAmounts {
  double leaf = 0.0;          // ELM: seed_leaf_patch
  double leaf_storage = 0.0;  // ELM: seed_leaf_storage_patch (the xfer seed is always 0)
  double deadstem = 0.0;      // ELM: seed_deadstem_patch
};

/// leaf_mult, deadwood_mult: 1 for C, 1/leafcn and 1/deadwdcn for N,
/// 1/leafcp and 1/deadwdcp for P (ELM SpeciesTypeMultiplier).
// ELM: ComputeSeedMod :: ComputeSeedAmounts, LeafProportions
KOKKOS_INLINE_FUNCTION
SeedAmounts ComputeSeedAmounts(bool patch_grew, int itype, bool evergreen, double woody, double leaf_mult,
                               double deadwood_mult) {
  SeedAmounts s;
  if (!patch_grew || itype == 0) return s;
  const double my_leaf_seed = LEAFC_SEED_PARAM * leaf_mult;
  if (evergreen)
    s.leaf = my_leaf_seed;
  else
    s.leaf_storage = my_leaf_seed;
  if (woody >= 1.0) s.deadstem = DEADSTEMC_SEED_PARAM * deadwood_mult;
  return s;
}

/// What one patch's change moves, per element. Losses are negative, as ELM
/// has them until dyn_cnbal_patch divides by -dt; the root litter terms are
/// already multiplied by ELM's -1.
// ELM: dynConsBiogeochemMod :: dyn_cnbal_patch (its patch-level locals)
struct DynPatchFluxes {
  double leaf_seed = 0.0;           // ELM: dwt_leafc_seed
  double deadstem_seed = 0.0;       // ELM: dwt_deadstemc_seed
  double conv = 0.0;                // ELM: conv_cflux
  double froot_to_litter = 0.0;     // ELM: dwt_frootc_to_litter
  double livecroot_to_litter = 0.0; // ELM: dwt_livecrootc_to_litter
  double deadcroot_to_litter = 0.0; // ELM: dwt_deadcrootc_to_litter
  double prod10 = 0.0;              // ELM: prod10_cflux
  double prod100 = 0.0;             // ELM: prod100_cflux
  double crop_product = 0.0;        // ELM: crop_product_cflux
};

/// The pools every element has. ELM's P takes dead stem before live stem;
/// the order only sets how conv is summed. The caller adds the element's
/// own pools, then its totals (UpdatePatchTotals).
// ELM: dynSubgridAdjustmentsMod :: dyn_veg_cs_Adjustments, dyn_veg_ns_Adjustments, dyn_veg_ps_Adjustments
KOKKOS_INLINE_FUNCTION
void DynVegAdjustmentsElement(int p, const PatchStateUpdater &u, const SeedAmounts &seed, const AllocPftParams &pp,
                              bool deadstem_first, const VegElementState &s, DynPatchFluxes &f) {
  const double g = u.dwt, col = u.dwt_col;
  UpdatePatchStateSeed(u, s.leaf(p), g, f.conv, seed.leaf, f.leaf_seed);
  UpdatePatchStateSeed(u, s.leaf_storage(p), g, f.conv, seed.leaf_storage, f.leaf_seed);
  UpdatePatchState(u, s.leaf_xfer(p), g, f.conv);
  double froot = 0.0, livecroot = 0.0, deadcroot = 0.0;
  UpdatePatchState(u, s.froot(p), col, froot);
  UpdatePatchState(u, s.froot_storage(p), g, f.conv);
  UpdatePatchState(u, s.froot_xfer(p), g, f.conv);
  auto livestem = [&]() {
    UpdatePatchState(u, s.livestem(p), g, f.conv);
    UpdatePatchState(u, s.livestem_storage(p), g, f.conv);
    UpdatePatchState(u, s.livestem_xfer(p), g, f.conv);
  };
  auto deadstem = [&]() {
    // ELM: update_patch_state_partition_flux_by_type, three times: the two
    // product shares per column area on copies, the conversion on the pool.
    if (u.dwt < 0.0) {
      f.prod10 = f.prod10 + s.deadstem(p) * col * pp.pprod10;
      f.prod100 = f.prod100 + s.deadstem(p) * col * pp.pprod100;
    }
    double total = 0.0;
    UpdatePatchStateSeed(u, s.deadstem(p), g, total, seed.deadstem, f.deadstem_seed);
    f.conv = f.conv + total * pp.pconv;
    UpdatePatchState(u, s.deadstem_storage(p), g, f.conv);
    UpdatePatchState(u, s.deadstem_xfer(p), g, f.conv);
  };
  if (deadstem_first) {
    deadstem();
    livestem();
  } else {
    livestem();
    deadstem();
  }
  UpdatePatchState(u, s.livecroot(p), col, livecroot);
  UpdatePatchState(u, s.livecroot_storage(p), g, f.conv);
  UpdatePatchState(u, s.livecroot_xfer(p), g, f.conv);
  UpdatePatchState(u, s.deadcroot(p), col, deadcroot);
  UpdatePatchState(u, s.deadcroot_storage(p), g, f.conv);
  UpdatePatchState(u, s.deadcroot_xfer(p), g, f.conv);
  f.froot_to_litter = -1.0 * froot;
  f.livecroot_to_litter = -1.0 * livecroot;
  f.deadcroot_to_litter = -1.0 * deadcroot;
}

/// What a crop patch adds, on the crop surface only.
// kELM-only: ELM's use_crop branches read the same types on every patch
struct DynCropPatchRef {
  bool on = false;
  CropElementState c, n, p;
  Array1DReal prod1_gain_c;  // ELM: col_cf%dwt_crop_productc_gain
  Array1DReal prod1_gain_n;  // ELM: col_nf%dwt_crop_productn_gain
  Array1DReal prod1_gain_p;  // ELM: col_pf%dwt_crop_productp_gain
};

/// Grain goes to the 1-year product pool; the seed deficit, a negative pool,
/// is taken back from the atmosphere. ELM's grain_xfer is always 0.
// kELM-only: the use_crop block of ELM's dyn_veg_{cs,ns,ps}_Adjustments
KOKKOS_INLINE_FUNCTION
void DynVegAdjustmentsCrop(int p, const PatchStateUpdater &u, const CropElementState &s, DynPatchFluxes &f) {
  UpdatePatchState(u, s.grain(p), u.dwt_col, f.crop_product);
  UpdatePatchState(u, s.grain_storage(p), u.dwt, f.conv);
  UpdatePatchState(u, s.cropseed_deficit(p), u.dwt, f.conv);
}

/// The summary pools: diluted, no flux.
// kELM-only: the last statements of ELM's dyn_veg_{cs,ns,ps}_Adjustments
KOKKOS_INLINE_FUNCTION
void UpdatePatchTotals(int p, const PatchStateUpdater &u, const VegElementState &s) {
  double none = 0.0;
  UpdatePatchState(u, s.dispveg(p), 0.0, none);
  UpdatePatchState(u, s.storveg(p), 0.0, none);
  UpdatePatchState(u, s.totveg(p), 0.0, none);
  UpdatePatchState(u, s.totpft(p), 0.0, none);
}

/// Zero one element's plant pools.
// ELM: dynConsBiogeochemMod :: CarbonStateVarsInit, NitrogenStateVarsInit, PhosphorusStateVarsInit
KOKKOS_INLINE_FUNCTION
void StateVarsInitElement(int p, const VegElementState &s) {
  s.leaf(p) = 0.0;
  s.leaf_storage(p) = 0.0;
  s.leaf_xfer(p) = 0.0;
  s.froot(p) = 0.0;
  s.froot_storage(p) = 0.0;
  s.froot_xfer(p) = 0.0;
  s.livestem(p) = 0.0;
  s.livestem_storage(p) = 0.0;
  s.livestem_xfer(p) = 0.0;
  s.deadstem(p) = 0.0;
  s.deadstem_storage(p) = 0.0;
  s.deadstem_xfer(p) = 0.0;
  s.livecroot(p) = 0.0;
  s.livecroot_storage(p) = 0.0;
  s.livecroot_xfer(p) = 0.0;
  s.deadcroot(p) = 0.0;
  s.deadcroot_storage(p) = 0.0;
  s.deadcroot_xfer(p) = 0.0;
  s.pool(p) = 0.0;
  s.trunc(p) = 0.0;
  s.dispveg(p) = 0.0;
  s.storveg(p) = 0.0;
  s.totveg(p) = 0.0;
  s.totpft(p) = 0.0;
}

/// Everything ELM resets on a patch that comes back from zero weight, but
/// for the canopy's laisun, laisha, psnsun and psnsha (the caller's).
// ELM: dynConsBiogeochemMod :: CarbonStateVarsInit, ..., CNStateVarsInit, PhosphorusFluxVarsInit
KOKKOS_INLINE_FUNCTION
void InitiatePatch(int p, double annavg_t2m_col, const BgcPatchData &pat) {
  StateVarsInitElement(p, pat.cs.base);
  pat.cs.gresp_storage(p) = 0.0;
  pat.cs.gresp_xfer(p) = 0.0;
  pat.cs.xsmrpool(p) = 0.0;
  StateVarsInitElement(p, pat.ns.base);
  pat.ns.nutrient.retrans(p) = 0.0;
  StateVarsInitElement(p, pat.ps.base);
  pat.ps.nutrient.retrans(p) = 0.0;
  // ELM: CNStateVarsInit
  const CNStatePatch &cn = pat.cnstate;
  cn.dormant_flag(p) = 1.0;
  cn.annavg_t2m(p) = annavg_t2m_col;
  cn.days_active(p) = 0.0;
  cn.onset_flag(p) = 0.0;
  cn.onset_counter(p) = 0.0;
  cn.onset_gddflag(p) = 0.0;
  cn.onset_fdd(p) = 0.0;
  cn.onset_gdd(p) = 0.0;
  cn.onset_swi(p) = 0.0;
  cn.offset_flag(p) = 0.0;
  cn.offset_counter(p) = 0.0;
  cn.offset_fdd(p) = 0.0;
  cn.offset_swi(p) = 0.0;
  cn.lgsf(p) = 0.0;
  cn.bglfr_leaf(p) = 0.0;
  cn.bglfr_froot(p) = 0.0;
  cn.bgtr(p) = 0.0;
  cn.tempavg_t2m(p) = 0.0;
  cn.c_allometry(p) = 0.0;
  cn.n_allometry(p) = 0.0;
  cn.p_allometry(p) = 0.0;
  cn.tempsum_potential_gpp(p) = 0.0;
  cn.annsum_potential_gpp(p) = 0.0;
  cn.tempmax_retransn(p) = 0.0;
  cn.annmax_retransn(p) = 0.0;
  cn.downreg(p) = 0.0;
  cn.tempmax_retransp(p) = 0.0;
  cn.annmax_retransp(p) = 0.0;
  // ELM: CarbonFluxVarsInit, NitrogenFluxVarsInit, PhosphorusFluxVarsInit
  const VegCarbonFlux &cf = pat.cf;
  cf.xsmrpool_recover(p) = 0.0;
  cf.excess_cflux(p) = 0.0;
  cf.prev_leafc_to_litter(p) = 0.0;
  cf.prev_frootc_to_litter(p) = 0.0;
  cf.availc(p) = 0.0;
  cf.gpp_before_downreg(p) = 0.0;
  cf.tempsum_npp(p) = 0.0;
  cf.annsum_npp(p) = 0.0;
  cf.base.plant_alloc(p) = 0.0;
  pat.nf.nutrient.plant_demand(p) = 0.0;
  pat.nf.nutrient.avail_retrans(p) = 0.0;
  pat.nf.base.plant_alloc(p) = 0.0;
  pat.pf.nutrient.plant_demand(p) = 0.0;
  pat.pf.nutrient.avail_retrans(p) = 0.0;
  pat.pf.base.plant_alloc(p) = 0.0;
}

/// Zero one element's weight-change fluxes on column c.
// ELM: ColumnDataType :: col_cf_ZeroDwt (and nf, pf), GridcellDataType :: grc_cf_ZeroDwt (and nf, pf)
KOKKOS_INLINE_FUNCTION
void ZeroDwtColumn(int c, int nlevdecomp, const DynElementColumn &d, const ColElementFlux &f) {
  for (int j = 0; j < nlevdecomp; ++j) {
    d.dwt_froot_to_litr_met(c, j) = 0.0;
    d.dwt_froot_to_litr_cel(c, j) = 0.0;
    d.dwt_froot_to_litr_lig(c, j) = 0.0;
    d.dwt_livecroot_to_cwd(c, j) = 0.0;
    d.dwt_deadcroot_to_cwd(c, j) = 0.0;
  }
  d.dwt_prod10_gain(c) = 0.0;
  d.dwt_prod100_gain(c) = 0.0;
  d.dwt_slash_flux(c) = 0.0;
  d.dwt_seed_to_leaf(c) = 0.0;
  d.dwt_seed_to_deadstem(c) = 0.0;
  f.dwt_conv_flux(c) = 0.0;
}

/// Patch p's change onto one element of column c, as rates.
// ELM: dynConsBiogeochemMod :: dyn_cnbal_patch (the loops after the adjustments)
KOKKOS_INLINE_FUNCTION
void DynPatchToColumn(int c, int p, int nlevdecomp, double dt, const DynPatchFluxes &x, const PhenologyPftParams &pft,
                      const CNStatePatch &cn, const DynElementColumn &d, const ColElementFlux &f) {
  d.dwt_seed_to_leaf(c) = d.dwt_seed_to_leaf(c) + x.leaf_seed / dt;
  d.dwt_seed_to_deadstem(c) = d.dwt_seed_to_deadstem(c) + x.deadstem_seed / dt;
  d.dwt_slash_flux(c) =
      d.dwt_slash_flux(c) + x.froot_to_litter / dt + x.livecroot_to_litter / dt + x.deadcroot_to_litter / dt;
  for (int j = 0; j < nlevdecomp; ++j) {
    const double fp = cn.froot_prof(p, j), crp = cn.croot_prof(p, j);
    d.dwt_froot_to_litr_met(c, j) = d.dwt_froot_to_litr_met(c, j) + (x.froot_to_litter * pft.fr_flab) / dt * fp;
    d.dwt_froot_to_litr_cel(c, j) = d.dwt_froot_to_litr_cel(c, j) + (x.froot_to_litter * pft.fr_fcel) / dt * fp;
    d.dwt_froot_to_litr_lig(c, j) = d.dwt_froot_to_litr_lig(c, j) + (x.froot_to_litter * pft.fr_flig) / dt * fp;
    d.dwt_livecroot_to_cwd(c, j) = d.dwt_livecroot_to_cwd(c, j) + x.livecroot_to_litter / dt * crp;
    d.dwt_deadcroot_to_cwd(c, j) = d.dwt_deadcroot_to_cwd(c, j) + x.deadcroot_to_litter / dt * crp;
  }
  f.dwt_conv_flux(c) = f.dwt_conv_flux(c) - x.conv / dt;
  d.dwt_prod10_gain(c) = d.dwt_prod10_gain(c) - x.prod10 / dt;
  d.dwt_prod100_gain(c) = d.dwt_prod100_gain(c) - x.prod100 / dt;
}

/// The column pools' share. The prod1 gain is crop's (BgcDynCnbalPatch).
// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdateDynPatch, NitrogenStateUpdateDynPatch, PhosphorusStateUpdateDynPatch
KOKKOS_INLINE_FUNCTION
void StateUpdateDynPatchColumn(int c, int nlevdecomp, double dt, const DynElementColumn &d,
                               const ColElementState &s) {
  d.seed(c) = d.seed(c) - d.dwt_seed_to_leaf(c) * dt - d.dwt_seed_to_deadstem(c) * dt;
  s.prod10(c) = s.prod10(c) + d.dwt_prod10_gain(c) * dt;
  s.prod100(c) = s.prod100(c) + d.dwt_prod100_gain(c) * dt;
  for (int j = 0; j < nlevdecomp; ++j) {
    auto pool = [&](int l) -> double & { return s.decomp_pools_vr(c, j, l); };
    pool(I_MET_LIT) = pool(I_MET_LIT) + d.dwt_froot_to_litr_met(c, j) * dt;
    pool(I_CEL_LIT) = pool(I_CEL_LIT) + d.dwt_froot_to_litr_cel(c, j) * dt;
    pool(I_LIG_LIT) = pool(I_LIG_LIT) + d.dwt_froot_to_litr_lig(c, j) * dt;
    pool(I_CWD) = pool(I_CWD) + (d.dwt_livecroot_to_cwd(c, j) + d.dwt_deadcroot_to_cwd(c, j)) * dt;
  }
}

/// One patch: reset it if it comes back from zero, then move its C, N, P.
/// wt_old, wt_new: its weight on the column; cwt_old, cwt_new: the column's on
/// the gridcell.
// ELM: dynConsBiogeochemMod :: dyn_cnbal_patch (one patch)
KOKKOS_INLINE_FUNCTION
void DynCnbalPatch(int c, int p, int itype, double wt_old, double wt_new, double cwt_old, double cwt_new, int nlevdecomp,
                   double dt, const AllocPftParams &al, const PhenologyPftParams &ph, const BgcPatchData &pat,
                   const BgcColumnData &col, const DynPftBgcColumnData &dc, const DynCropPatchRef &crop) {
  const double dwt = wt_new - wt_old;
  pat.cnstate.lfpftd(p) = -dwt;
  if (dwt > 0.0 && wt_old == 0.0) InitiatePatch(p, col.cnstate.annavg_t2m(c), pat);
  const PatchStateUpdater u = MakePatchStateUpdater(wt_old * cwt_old, wt_new * cwt_new, cwt_old);
  if (u.dwt == 0.0) return;
  const bool grew = u.dwt > 0.0, evergreen = ph.evergreen == 1.0;
  {
    DynPatchFluxes x;
    DynVegAdjustmentsElement(p, u, ComputeSeedAmounts(grew, itype, evergreen, al.woody, 1.0, 1.0), al, false,
                             pat.cs.base, x);
    UpdatePatchState(u, pat.cs.gresp_storage(p), u.dwt, x.conv);
    UpdatePatchState(u, pat.cs.gresp_xfer(p), u.dwt, x.conv);
    UpdatePatchState(u, pat.cs.base.pool(p), u.dwt, x.conv);
    UpdatePatchState(u, pat.cs.xsmrpool(p), u.dwt, x.conv);
    UpdatePatchState(u, pat.cs.base.trunc(p), u.dwt, x.conv);
    UpdatePatchTotals(p, u, pat.cs.base);
    if (crop.on) {
      DynVegAdjustmentsCrop(p, u, crop.c, x);
      crop.prod1_gain_c(c) = crop.prod1_gain_c(c) - x.crop_product / dt;
    }
    DynPatchToColumn(c, p, nlevdecomp, dt, x, ph, pat.cnstate, dc.c, col.cf.base);
  }
  auto nutrient = [&](const VegElementState &s, const VegNutrientState &n, double leaf_ratio, double deadwood_ratio,
                      bool deadstem_first, const DynElementColumn &d, const ColElementFlux &f,
                      const CropElementState &grain, const Array1DReal &prod1_gain) {
    DynPatchFluxes x;
    // Bare ground has no C:N ratios: no seed, and no division.
    const SeedAmounts seed = itype == 0 ? SeedAmounts()
                                        : ComputeSeedAmounts(grew, itype, evergreen, al.woody, 1.0 / leaf_ratio,
                                                             al.woody >= 1.0 ? 1.0 / deadwood_ratio : 0.0);
    DynVegAdjustmentsElement(p, u, seed, al, deadstem_first, s, x);
    UpdatePatchState(u, n.retrans(p), u.dwt, x.conv);
    UpdatePatchState(u, s.trunc(p), u.dwt, x.conv);
    UpdatePatchState(u, s.pool(p), u.dwt, x.conv);
    UpdatePatchTotals(p, u, s);
    if (crop.on) {
      DynVegAdjustmentsCrop(p, u, grain, x);
      prod1_gain(c) = prod1_gain(c) - x.crop_product / dt;
    }
    DynPatchToColumn(c, p, nlevdecomp, dt, x, ph, pat.cnstate, d, f);
  };
  nutrient(pat.ns.base, pat.ns.nutrient, al.leafcn, al.deadwdcn, false, dc.n, col.nf.base, crop.n,
           crop.prod1_gain_n);
  nutrient(pat.ps.base, pat.ps.nutrient, al.leafcp, al.deadwdcp, true, dc.p, col.pf.base, crop.p,
           crop.prod1_gain_p);
}

}  // namespace KELM

#endif
