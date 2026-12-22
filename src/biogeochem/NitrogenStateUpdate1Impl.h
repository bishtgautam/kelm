#ifndef KELM_NITROGEN_STATE_UPDATE1_IMPL_H
#define KELM_NITROGEN_STATE_UPDATE1_IMPL_H

/// @file NitrogenStateUpdate1Impl.h
/// Nitrogen state update from phenology, allocation, decomposition and
/// nitrification fluxes (ELM NitrogenStateUpdate1Mod), kELM BGC plan B4
/// group (d). The plant update and the decomposing pools' source/sink are
/// the same statements for N and P (PhosphorusStateUpdate1Mod), so they are
/// written once here on the element base and nutrient structs (R6a) and
/// PhosphorusStateUpdate1Impl.h calls them. No FATES, no BeTR or
/// PFLOTRAN, nu_com = 'RD', NFIX_PTASE_plant and forest_fert_exp off.

#include "biogeochem/CarbonStateUpdate1Impl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: elm_varcon nitrif_n2o_loss_frac
constexpr double NITRIF_N2O_LOSS_FRAC = 6.e-4;

/// The decomposing pools' source/sink for N or P: litterfall onto the
/// litter pools, then the cascade (donor loss, receiver gain including the
/// mineral flux, or donor loss of the mineral flux at a terminal step).
// kELM-only: the statements ELM repeats in NitrogenStateUpdate1 and PhosphorusStateUpdate1
KOKKOS_INLINE_FUNCTION
void NutrientSourceSinkUpdate1(int c, const ColElementFlux &f, const ColNutrientFlux &nu,
                               const DecompCascadeCon &con, int nlevdecomp, int ntrans, double dt) {
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k] - 1;
    for (int j = 0; j < nlevdecomp; ++j)
      f.decomp_pools_sourcesink(c, j, d) = f.decomp_pools_sourcesink(c, j, d) - f.decomp_cascade_transfer_vr(c, j, k) * dt;
  }
  for (int k = 0; k < ntrans; ++k) {
    if (con.cascade_receiver_pool[k] != 0) {
      const int r = con.cascade_receiver_pool[k] - 1;
      for (int j = 0; j < nlevdecomp; ++j)
        f.decomp_pools_sourcesink(c, j, r) =
            f.decomp_pools_sourcesink(c, j, r) +
            (f.decomp_cascade_transfer_vr(c, j, k) + nu.decomp_cascade_smin_flux_vr(c, j, k)) * dt;
    } else {
      const int d = con.cascade_donor_pool[k] - 1;
      for (int j = 0; j < nlevdecomp; ++j)
        f.decomp_pools_sourcesink(c, j, d) =
            f.decomp_pools_sourcesink(c, j, d) - nu.decomp_cascade_smin_flux_vr(c, j, k) * dt;
    }
  }
}

/// Litterfall onto the three litter pools' source/sink.
// kELM-only: the statements ELM repeats in NitrogenStateUpdate1 and PhosphorusStateUpdate1
KOKKOS_INLINE_FUNCTION
void LitterSourceSinkUpdate1(int c, int j, const ColElementFlux &f, double dt) {
  f.decomp_pools_sourcesink(c, j, I_MET_LIT) = f.phenology_to_litr_met(c, j) * dt;
  f.decomp_pools_sourcesink(c, j, I_CEL_LIT) = f.phenology_to_litr_cel(c, j) * dt;
  f.decomp_pools_sourcesink(c, j, I_LIG_LIT) = f.phenology_to_litr_lig(c, j) * dt;
}

/// The plant update of one patch for N or P, in ELM's statement order.
// kELM-only: the patch loop ELM repeats in NitrogenStateUpdate1 and PhosphorusStateUpdate1
KOKKOS_INLINE_FUNCTION
/// iscft: a prognostic crop patch; cs/cf/cn are then its crop members.
void VegNutrientStateUpdate1(int p, bool woody, double dt, const VegElementState &s, const VegNutrientState &sn,
                             const VegElementFlux &f, const VegNutrientFlux &fn, bool iscft,
                             const CropElementState &cs, const CropElementFlux &cf, const CropNutrientFlux &cn) {
  s.leaf(p) = s.leaf(p) + f.leaf_xfer_to_leaf(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) - f.leaf_xfer_to_leaf(p) * dt;
  s.froot(p) = s.froot(p) + f.froot_xfer_to_froot(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) - f.froot_xfer_to_froot(p) * dt;
  if (woody) {
    s.livestem(p) = s.livestem(p) + f.livestem_xfer_to_livestem(p) * dt;
    s.livestem_xfer(p) = s.livestem_xfer(p) - f.livestem_xfer_to_livestem(p) * dt;
    s.deadstem(p) = s.deadstem(p) + f.deadstem_xfer_to_deadstem(p) * dt;
    s.deadstem_xfer(p) = s.deadstem_xfer(p) - f.deadstem_xfer_to_deadstem(p) * dt;
    s.livecroot(p) = s.livecroot(p) + f.livecroot_xfer_to_livecroot(p) * dt;
    s.livecroot_xfer(p) = s.livecroot_xfer(p) - f.livecroot_xfer_to_livecroot(p) * dt;
    s.deadcroot(p) = s.deadcroot(p) + f.deadcroot_xfer_to_deadcroot(p) * dt;
    s.deadcroot_xfer(p) = s.deadcroot_xfer(p) - f.deadcroot_xfer_to_deadcroot(p) * dt;
  }
  if (iscft) {
    s.livestem(p) = s.livestem(p) + f.livestem_xfer_to_livestem(p) * dt;
    s.livestem_xfer(p) = s.livestem_xfer(p) - f.livestem_xfer_to_livestem(p) * dt;
  }
  s.leaf(p) = s.leaf(p) - f.leaf_to_litter(p) * dt;
  s.froot(p) = s.froot(p) - f.froot_to_litter(p) * dt;
  s.leaf(p) = s.leaf(p) - fn.leaf_to_retrans(p) * dt;
  sn.retrans(p) = sn.retrans(p) + fn.leaf_to_retrans(p) * dt;
  if (woody) {
    s.livestem(p) = s.livestem(p) - f.livestem_to_deadstem(p) * dt;
    s.deadstem(p) = s.deadstem(p) + f.livestem_to_deadstem(p) * dt;
    s.livestem(p) = s.livestem(p) - fn.livestem_to_retrans(p) * dt;
    sn.retrans(p) = sn.retrans(p) + fn.livestem_to_retrans(p) * dt;
    s.livecroot(p) = s.livecroot(p) - f.livecroot_to_deadcroot(p) * dt;
    s.deadcroot(p) = s.deadcroot(p) + f.livecroot_to_deadcroot(p) * dt;
    s.livecroot(p) = s.livecroot(p) - fn.livecroot_to_retrans(p) * dt;
    sn.retrans(p) = sn.retrans(p) + fn.livecroot_to_retrans(p) * dt;
  }
  if (iscft) {
    s.froot(p) = s.froot(p) - cn.froot_to_retrans(p) * dt;
    sn.retrans(p) = sn.retrans(p) + cn.froot_to_retrans(p) * dt;
    s.livestem(p) = s.livestem(p) - cf.livestem_to_litter(p) * dt;
    s.livestem(p) = s.livestem(p) - fn.livestem_to_retrans(p) * dt;
    sn.retrans(p) = sn.retrans(p) + fn.livestem_to_retrans(p) * dt;
    cs.cropseed_deficit(p) = cs.cropseed_deficit(p) - cf.crop_seed_to_leaf(p) * dt;
  }
  s.pool(p) = s.pool(p) + fn.smin_to_pool(p) * dt;
  s.pool(p) = s.pool(p) + fn.retrans_to_pool(p) * dt;
  sn.retrans(p) = sn.retrans(p) - fn.retrans_to_pool(p) * dt;
  s.pool(p) = s.pool(p) - f.pool_to_leaf(p) * dt;
  s.leaf(p) = s.leaf(p) + f.pool_to_leaf(p) * dt;
  s.pool(p) = s.pool(p) - f.pool_to_leaf_storage(p) * dt;
  s.leaf_storage(p) = s.leaf_storage(p) + f.pool_to_leaf_storage(p) * dt;
  s.pool(p) = s.pool(p) - f.pool_to_froot(p) * dt;
  s.froot(p) = s.froot(p) + f.pool_to_froot(p) * dt;
  s.pool(p) = s.pool(p) - f.pool_to_froot_storage(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) + f.pool_to_froot_storage(p) * dt;
  if (woody) {
    s.pool(p) = s.pool(p) - f.pool_to_livestem(p) * dt;
    s.livestem(p) = s.livestem(p) + f.pool_to_livestem(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_livestem_storage(p) * dt;
    s.livestem_storage(p) = s.livestem_storage(p) + f.pool_to_livestem_storage(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_deadstem(p) * dt;
    s.deadstem(p) = s.deadstem(p) + f.pool_to_deadstem(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_deadstem_storage(p) * dt;
    s.deadstem_storage(p) = s.deadstem_storage(p) + f.pool_to_deadstem_storage(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_livecroot(p) * dt;
    s.livecroot(p) = s.livecroot(p) + f.pool_to_livecroot(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_livecroot_storage(p) * dt;
    s.livecroot_storage(p) = s.livecroot_storage(p) + f.pool_to_livecroot_storage(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_deadcroot(p) * dt;
    s.deadcroot(p) = s.deadcroot(p) + f.pool_to_deadcroot(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_deadcroot_storage(p) * dt;
    s.deadcroot_storage(p) = s.deadcroot_storage(p) + f.pool_to_deadcroot_storage(p) * dt;
  }
  if (iscft) {
    s.pool(p) = s.pool(p) - f.pool_to_livestem(p) * dt;
    s.livestem(p) = s.livestem(p) + f.pool_to_livestem(p) * dt;
    s.pool(p) = s.pool(p) - f.pool_to_livestem_storage(p) * dt;
    s.livestem_storage(p) = s.livestem_storage(p) + f.pool_to_livestem_storage(p) * dt;
    s.pool(p) = s.pool(p) - cf.pool_to_grain(p) * dt;
    cs.grain(p) = cs.grain(p) + cf.pool_to_grain(p) * dt;
    s.pool(p) = s.pool(p) - cf.pool_to_grain_storage(p) * dt;
    cs.grain_storage(p) = cs.grain_storage(p) + cf.pool_to_grain_storage(p) * dt;
  }
  s.leaf_storage(p) = s.leaf_storage(p) - f.leaf_storage_to_xfer(p) * dt;
  s.leaf_xfer(p) = s.leaf_xfer(p) + f.leaf_storage_to_xfer(p) * dt;
  s.froot_storage(p) = s.froot_storage(p) - f.froot_storage_to_xfer(p) * dt;
  s.froot_xfer(p) = s.froot_xfer(p) + f.froot_storage_to_xfer(p) * dt;
  if (woody) {
    s.livestem_storage(p) = s.livestem_storage(p) - f.livestem_storage_to_xfer(p) * dt;
    s.livestem_xfer(p) = s.livestem_xfer(p) + f.livestem_storage_to_xfer(p) * dt;
    s.deadstem_storage(p) = s.deadstem_storage(p) - f.deadstem_storage_to_xfer(p) * dt;
    s.deadstem_xfer(p) = s.deadstem_xfer(p) + f.deadstem_storage_to_xfer(p) * dt;
    s.livecroot_storage(p) = s.livecroot_storage(p) - f.livecroot_storage_to_xfer(p) * dt;
    s.livecroot_xfer(p) = s.livecroot_xfer(p) + f.livecroot_storage_to_xfer(p) * dt;
    s.deadcroot_storage(p) = s.deadcroot_storage(p) - f.deadcroot_storage_to_xfer(p) * dt;
    s.deadcroot_xfer(p) = s.deadcroot_xfer(p) + f.deadcroot_storage_to_xfer(p) * dt;
  }
  if (iscft) {
    s.livestem_storage(p) = s.livestem_storage(p) - f.livestem_storage_to_xfer(p) * dt;
    s.livestem_xfer(p) = s.livestem_xfer(p) + f.livestem_storage_to_xfer(p) * dt;
  }
}

/// The column half: soil mineral N and the decomposing pools' source/sink.
/// crop: a crop column; cc (read only then) holds its fertilizer and
/// soybean fixation fluxes.
// ELM: NitrogenStateUpdate1Mod :: NitrogenStateUpdate1 (the column loops)
KOKKOS_INLINE_FUNCTION
void NitrogenStateUpdate1Column(int c, const BgcColumnData &col, const DecompCascadeCon &con, int nlevdecomp,
                                int ntrans, double dt, bool crop, const CropColumnData &cc) {
  const ColNitrogenFlux &nf = col.nf;
  const ColNitrogenState &ns = col.ns;
  for (int j = 0; j < nlevdecomp; ++j) {
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + nf.nutrient.dep_to_smin(c) * dt * col.cnstate.ndep_prof(c, j);
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + nf.nfix_to_sminn(c) * dt * col.cnstate.nfixation_prof(c, j);
    LitterSourceSinkUpdate1(c, j, nf.base, dt);
    if (crop) {
      ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + cc.fert_to_sminn(c) * dt * col.cnstate.ndep_prof(c, j);
      ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + cc.soyfixn_to_sminn(c) * dt * col.cnstate.nfixation_prof(c, j);
    }
  }
  NutrientSourceSinkUpdate1(c, nf.base, nf.nutrient, con, nlevdecomp, ntrans, dt);
  for (int j = 0; j < nlevdecomp; ++j) {
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + nf.nutrient.gross_min_vr(c, j) * dt;
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) - nf.actual_immob_nh4_vr(c, j) * dt;
    ns.smin_no3_vr(c, j) = ns.smin_no3_vr(c, j) - nf.actual_immob_no3_vr(c, j) * dt;
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) - nf.smin_nh4_to_plant_vr(c, j) * dt;
    ns.smin_no3_vr(c, j) = ns.smin_no3_vr(c, j) - nf.smin_no3_to_plant_vr(c, j) * dt;
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) - nf.f_nit_vr(c, j) * dt;
    ns.smin_no3_vr(c, j) = ns.smin_no3_vr(c, j) + nf.f_nit_vr(c, j) * dt * (1.0 - NITRIF_N2O_LOSS_FRAC);
    ns.smin_no3_vr(c, j) = ns.smin_no3_vr(c, j) - nf.f_denit_vr(c, j) * dt;
    ns.smin_nh4_vr(c, j) = ns.smin_nh4_vr(c, j) + nf.nutrient.supplement_to_smin_vr(c, j) * dt;
    ns.sminn_vr(c, j) = ns.smin_nh4_vr(c, j) + ns.smin_no3_vr(c, j);
  }
}

// ELM: NitrogenStateUpdate1Mod :: NitrogenStateUpdate1 (the patch loop)
KOKKOS_INLINE_FUNCTION
void NitrogenStateUpdate1Patch(int p, const BgcPatchData &pat, bool woody, double dt, bool iscft,
                               const CropPatchData &cr) {
  VegNutrientStateUpdate1(p, woody, dt, pat.ns.base, pat.ns.nutrient, pat.nf.base, pat.nf.nutrient, iscft,
                          cr.ns.base, cr.nf.base, cr.nf.nutrient);
}

}  // namespace KELM

#endif
