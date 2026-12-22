#ifndef KELM_CARBON_STATE_UPDATE1_IMPL_H
#define KELM_CARBON_STATE_UPDATE1_IMPL_H

/// @file CarbonStateUpdate1Impl.h
/// Carbon state update from phenology, allocation and decomposition fluxes
/// (ELM CarbonStateUpdate1Mod), kELM BGC plan B4 group (d). No crop, no
/// FATES, no BeTR or PFLOTRAN, nu_com = 'RD'.

#include "biogeochem/DecompCascadeCNImpl.h"
#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"
#include "biogeochem/CropImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: DecompCascadeCNMod i_met_lit, i_cel_lit, i_lig_lit (1-based), as 0-based pool slots
constexpr int I_MET_LIT = 0, I_CEL_LIT = 1, I_LIG_LIT = 2;
// ELM: CarbonStateUpdate1 copies pool 6 (SOM2) into decomp_som2c_vr
constexpr int I_SOM2 = 5;

// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdate0
KOKKOS_INLINE_FUNCTION
void CarbonStateUpdate0Patch(int p, const BgcPatchData &pat, double dt) {
  pat.cs.base.pool(p) = pat.cs.base.pool(p) + pat.cf.psnsun_to_cpool(p) * dt;
  pat.cs.base.pool(p) = pat.cs.base.pool(p) + pat.cf.psnshade_to_cpool(p) * dt;
}

/// The column half: the SOM2 copy and the decomposing pools' source/sink.
// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdate1 (the column loops)
KOKKOS_INLINE_FUNCTION
void CarbonStateUpdate1Column(int c, const BgcColumnData &col, const DecompCascadeCon &con, int nlevdecomp,
                              int ntrans, double dt) {
  const ColElementFlux &f = col.cf.base;
  for (int j = 0; j < nlevdecomp; ++j) col.cs.decomp_som2c_vr(c, j) = col.cs.base.decomp_pools_vr(c, j, I_SOM2);
  for (int j = 0; j < nlevdecomp; ++j) {
    f.decomp_pools_sourcesink(c, j, I_MET_LIT) = f.phenology_to_litr_met(c, j) * dt;
    f.decomp_pools_sourcesink(c, j, I_CEL_LIT) = f.phenology_to_litr_cel(c, j) * dt;
    f.decomp_pools_sourcesink(c, j, I_LIG_LIT) = f.phenology_to_litr_lig(c, j) * dt;
  }
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k] - 1;
    for (int j = 0; j < nlevdecomp; ++j)
      f.decomp_pools_sourcesink(c, j, d) =
          f.decomp_pools_sourcesink(c, j, d) -
          (col.cf.decomp_cascade_hr_vr(c, j, k) + f.decomp_cascade_transfer_vr(c, j, k)) * dt;
  }
  for (int k = 0; k < ntrans; ++k) {
    if (con.cascade_receiver_pool[k] != 0) {
      const int r = con.cascade_receiver_pool[k] - 1;
      for (int j = 0; j < nlevdecomp; ++j)
        f.decomp_pools_sourcesink(c, j, r) = f.decomp_pools_sourcesink(c, j, r) + f.decomp_cascade_transfer_vr(c, j, k) * dt;
    }
  }
}

/// The patch half, in ELM's statement order.
// ELM: CarbonStateUpdate1Mod :: CarbonStateUpdate1 (the patch loop)
KOKKOS_INLINE_FUNCTION
/// iscft: a prognostic crop patch (crop surface only); cr is then the crop
/// container.
void CarbonStateUpdate1Patch(int p, const BgcPatchData &pat, bool woody, double dt, bool iscft,
                             const CropPatchData &cr) {
  const VegElementState &s = pat.cs.base;
  const VegElementFlux &f = pat.cf.base;
  const VegCarbonFlux &cf = pat.cf;
  const VegCarbonState &cs = pat.cs;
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
  if (woody) {
    s.livestem(p) = s.livestem(p) - f.livestem_to_deadstem(p) * dt;
    s.deadstem(p) = s.deadstem(p) + f.livestem_to_deadstem(p) * dt;
    s.livecroot(p) = s.livecroot(p) - f.livecroot_to_deadcroot(p) * dt;
    s.deadcroot(p) = s.deadcroot(p) + f.livecroot_to_deadcroot(p) * dt;
  }
  if (iscft) {
    s.livestem(p) = s.livestem(p) - cr.cf.base.livestem_to_litter(p) * dt;
    cr.cs.base.cropseed_deficit(p) = cr.cs.base.cropseed_deficit(p) - cr.cf.base.crop_seed_to_leaf(p) * dt;
  }
  s.pool(p) = s.pool(p) - cf.cpool_to_xsmrpool(p) * dt;
  s.pool(p) = s.pool(p) - cf.leaf_curmr(p) * dt;
  s.pool(p) = s.pool(p) - cf.froot_curmr(p) * dt;
  if (woody) {
    s.pool(p) = s.pool(p) - cf.livestem_curmr(p) * dt;
    s.pool(p) = s.pool(p) - cf.livecroot_curmr(p) * dt;
  }
  if (iscft) {
    s.pool(p) = s.pool(p) - cf.livestem_curmr(p) * dt;
    s.pool(p) = s.pool(p) - cr.cf.grain_curmr(p) * dt;
  }
  s.pool(p) = s.pool(p) - cf.xr(p) * dt;
  cs.xsmrpool(p) = cs.xsmrpool(p) + cf.cpool_to_xsmrpool(p) * dt;
  cs.xsmrpool(p) = cs.xsmrpool(p) - cf.leaf_xsmr(p) * dt;
  cs.xsmrpool(p) = cs.xsmrpool(p) - cf.froot_xsmr(p) * dt;
  // nu_com == 'RD': no xsmrpool_turnover
  if (woody) {
    cs.xsmrpool(p) = cs.xsmrpool(p) - cf.livestem_xsmr(p) * dt;
    cs.xsmrpool(p) = cs.xsmrpool(p) - cf.livecroot_xsmr(p) * dt;
  }
  if (iscft) {
    cs.xsmrpool(p) = cs.xsmrpool(p) - cf.livestem_xsmr(p) * dt;
    cs.xsmrpool(p) = cs.xsmrpool(p) - cr.cf.grain_xsmr(p) * dt;
    if (cr.harvdate(p) < CROP_NOT_HARVESTED) {  // beginning at harvest, send to atm
      cr.cf.xsmrpool_to_atm(p) = cr.cf.xsmrpool_to_atm(p) + cs.xsmrpool(p) / dt;
      cs.xsmrpool(p) = cs.xsmrpool(p) - cr.cf.xsmrpool_to_atm(p) * dt;
    }
  }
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
    s.pool(p) = s.pool(p) - cr.cf.base.pool_to_grain(p) * dt;
    cr.cs.base.grain(p) = cr.cs.base.grain(p) + cr.cf.base.pool_to_grain(p) * dt;
    s.pool(p) = s.pool(p) - cr.cf.base.pool_to_grain_storage(p) * dt;
    cr.cs.base.grain_storage(p) = cr.cs.base.grain_storage(p) + cr.cf.base.pool_to_grain_storage(p) * dt;
  }
  s.pool(p) = s.pool(p) - cf.cpool_leaf_gr(p) * dt;
  s.pool(p) = s.pool(p) - cf.cpool_froot_gr(p) * dt;
  if (woody) {
    s.pool(p) = s.pool(p) - cf.cpool_livestem_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_deadstem_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_livecroot_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_deadcroot_gr(p) * dt;
  }
  if (iscft) {
    s.pool(p) = s.pool(p) - cf.cpool_livestem_gr(p) * dt;
    s.pool(p) = s.pool(p) - cr.cf.cpool_grain_gr(p) * dt;
  }
  cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_leaf_gr(p) * dt;
  cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_froot_gr(p) * dt;
  if (woody) {
    cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_livestem_gr(p) * dt;
    cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_deadstem_gr(p) * dt;
    cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_livecroot_gr(p) * dt;
    cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_deadcroot_gr(p) * dt;
  }
  if (iscft) cs.gresp_xfer(p) = cs.gresp_xfer(p) - cf.transfer_livestem_gr(p) * dt;
  s.pool(p) = s.pool(p) - cf.cpool_leaf_storage_gr(p) * dt;
  s.pool(p) = s.pool(p) - cf.cpool_froot_storage_gr(p) * dt;
  if (woody) {
    s.pool(p) = s.pool(p) - cf.cpool_livestem_storage_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_deadstem_storage_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_livecroot_storage_gr(p) * dt;
    s.pool(p) = s.pool(p) - cf.cpool_deadcroot_storage_gr(p) * dt;
  }
  if (iscft) {
    s.pool(p) = s.pool(p) - cf.cpool_livestem_storage_gr(p) * dt;
    s.pool(p) = s.pool(p) - cr.cf.cpool_grain_storage_gr(p) * dt;
  }
  s.pool(p) = s.pool(p) - cf.cpool_to_gresp_storage(p) * dt;
  cs.gresp_storage(p) = cs.gresp_storage(p) + cf.cpool_to_gresp_storage(p) * dt;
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
    cs.gresp_storage(p) = cs.gresp_storage(p) - cf.gresp_storage_to_xfer(p) * dt;
    cs.gresp_xfer(p) = cs.gresp_xfer(p) + cf.gresp_storage_to_xfer(p) * dt;
  }
  if (iscft) {
    s.livestem_storage(p) = s.livestem_storage(p) - f.livestem_storage_to_xfer(p) * dt;
    s.livestem_xfer(p) = s.livestem_xfer(p) + f.livestem_storage_to_xfer(p) * dt;
  }
}

}  // namespace KELM

#endif
