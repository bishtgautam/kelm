#ifndef KELM_DYN_PFT_BGC_DATA_H
#define KELM_DYN_PFT_BGC_DATA_H

#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// @file DynPftBgcData.h
/// What transient land use adds to BGC on the natural surface: the fluxes of
/// a patch weight change (ELM dyn_cnbal_patch), of wood harvest (CNHarvest),
/// and copies of what an inactive patch keeps. Allocated by the first
/// kELMSetDynPftSlices of a BGC run; without it every view is empty.
///
/// ELM's gridcell-level members (seedc, dwt_seedc_to_leaf, ...) are per
/// natural column here: a cell has one natural column.

/// Wood harvest of one element's plant pools [g/m2/s], by natural patch.
// kELM-only: one struct for the hrv_* members of ELM's veg_cf, veg_nf, veg_pf
struct HarvestElementFlux {
  DECLARE_DEVICE_VIEW(1DReal, hrv_leaf_to_litter) // ELM: veg_cf%hrv_leafc_to_litter, veg_nf%hrv_leafn_to_litter, veg_pf%hrv_leafp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_froot_to_litter) // ELM: veg_cf%hrv_frootc_to_litter, veg_nf%hrv_frootn_to_litter, veg_pf%hrv_frootp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livestem_to_litter) // ELM: veg_cf%hrv_livestemc_to_litter, veg_nf%hrv_livestemn_to_litter, veg_pf%hrv_livestemp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livecroot_to_litter) // ELM: veg_cf%hrv_livecrootc_to_litter, veg_nf%hrv_livecrootn_to_litter, veg_pf%hrv_livecrootp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadcroot_to_litter) // ELM: veg_cf%hrv_deadcrootc_to_litter, veg_nf%hrv_deadcrootn_to_litter, veg_pf%hrv_deadcrootp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_pool_to_litter) // ELM: veg_cf%hrv_cpool_to_litter, veg_nf%hrv_npool_to_litter, veg_pf%hrv_ppool_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_to_prod10) // ELM: veg_cf%hrv_deadstemc_to_prod10c, veg_nf%hrv_deadstemn_to_prod10n, veg_pf%hrv_deadstemp_to_prod10p
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_to_prod100) // ELM: veg_cf%hrv_deadstemc_to_prod100c, veg_nf%hrv_deadstemn_to_prod100n, veg_pf%hrv_deadstemp_to_prod100p
  DECLARE_DEVICE_VIEW(1DReal, hrv_leaf_storage_to_litter) // ELM: veg_cf%hrv_leafc_storage_to_litter, veg_nf%hrv_leafn_storage_to_litter, veg_pf%hrv_leafp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_froot_storage_to_litter) // ELM: veg_cf%hrv_frootc_storage_to_litter, veg_nf%hrv_frootn_storage_to_litter, veg_pf%hrv_frootp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livestem_storage_to_litter) // ELM: veg_cf%hrv_livestemc_storage_to_litter, veg_nf%hrv_livestemn_storage_to_litter, veg_pf%hrv_livestemp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_storage_to_litter) // ELM: veg_cf%hrv_deadstemc_storage_to_litter, veg_nf%hrv_deadstemn_storage_to_litter, veg_pf%hrv_deadstemp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livecroot_storage_to_litter) // ELM: veg_cf%hrv_livecrootc_storage_to_litter, veg_nf%hrv_livecrootn_storage_to_litter, veg_pf%hrv_livecrootp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadcroot_storage_to_litter) // ELM: veg_cf%hrv_deadcrootc_storage_to_litter, veg_nf%hrv_deadcrootn_storage_to_litter, veg_pf%hrv_deadcrootp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_leaf_xfer_to_litter) // ELM: veg_cf%hrv_leafc_xfer_to_litter, veg_nf%hrv_leafn_xfer_to_litter, veg_pf%hrv_leafp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_froot_xfer_to_litter) // ELM: veg_cf%hrv_frootc_xfer_to_litter, veg_nf%hrv_frootn_xfer_to_litter, veg_pf%hrv_frootp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livestem_xfer_to_litter) // ELM: veg_cf%hrv_livestemc_xfer_to_litter, veg_nf%hrv_livestemn_xfer_to_litter, veg_pf%hrv_livestemp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_xfer_to_litter) // ELM: veg_cf%hrv_deadstemc_xfer_to_litter, veg_nf%hrv_deadstemn_xfer_to_litter, veg_pf%hrv_deadstemp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_livecroot_xfer_to_litter) // ELM: veg_cf%hrv_livecrootc_xfer_to_litter, veg_nf%hrv_livecrootn_xfer_to_litter, veg_pf%hrv_livecrootp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadcroot_xfer_to_litter) // ELM: veg_cf%hrv_deadcrootc_xfer_to_litter, veg_nf%hrv_deadcrootn_xfer_to_litter, veg_pf%hrv_deadcrootp_xfer_to_litter

  HarvestElementFlux() = default;
  explicit HarvestElementFlux(int n) {
    ALLOCATE_DEVICE_VIEW(hrv_leaf_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_froot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livestem_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livecroot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadcroot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_pool_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_to_prod10, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_to_prod100, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_leaf_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_froot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livestem_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livecroot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadcroot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_leaf_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_froot_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livestem_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_livecroot_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadcroot_xfer_to_litter, Array1DReal, n)
  }
};

/// Harvest and weight-change fluxes of one element, by natural column.
/// Per level [g/m3/s], per column [g/m2/s]; seed is a state [g/m2 of cell].
// kELM-only: one struct for ELM's col_cf/nf/pf and grc_cs/ns/ps, grc_cf/nf/pf members
struct DynElementColumn {
  DECLARE_DEVICE_VIEW(2DReal, harvest_to_litr_met) // ELM: col_cf%harvest_c_to_litr_met_c, col_nf%harvest_n_to_litr_met_n, col_pf%harvest_p_to_litr_met_p
  DECLARE_DEVICE_VIEW(2DReal, harvest_to_litr_cel) // ELM: col_cf%harvest_c_to_litr_cel_c, col_nf%harvest_n_to_litr_cel_n, col_pf%harvest_p_to_litr_cel_p
  DECLARE_DEVICE_VIEW(2DReal, harvest_to_litr_lig) // ELM: col_cf%harvest_c_to_litr_lig_c, col_nf%harvest_n_to_litr_lig_n, col_pf%harvest_p_to_litr_lig_p
  DECLARE_DEVICE_VIEW(2DReal, harvest_to_cwd) // ELM: col_cf%harvest_c_to_cwdc, col_nf%harvest_n_to_cwdn, col_pf%harvest_p_to_cwdp
  DECLARE_DEVICE_VIEW(2DReal, dwt_froot_to_litr_met) // ELM: col_cf%dwt_frootc_to_litr_met_c, col_nf%dwt_frootn_to_litr_met_n, col_pf%dwt_frootp_to_litr_met_p
  DECLARE_DEVICE_VIEW(2DReal, dwt_froot_to_litr_cel) // ELM: col_cf%dwt_frootc_to_litr_cel_c, col_nf%dwt_frootn_to_litr_cel_n, col_pf%dwt_frootp_to_litr_cel_p
  DECLARE_DEVICE_VIEW(2DReal, dwt_froot_to_litr_lig) // ELM: col_cf%dwt_frootc_to_litr_lig_c, col_nf%dwt_frootn_to_litr_lig_n, col_pf%dwt_frootp_to_litr_lig_p
  DECLARE_DEVICE_VIEW(2DReal, dwt_livecroot_to_cwd) // ELM: col_cf%dwt_livecrootc_to_cwdc, col_nf%dwt_livecrootn_to_cwdn, col_pf%dwt_livecrootp_to_cwdp
  DECLARE_DEVICE_VIEW(2DReal, dwt_deadcroot_to_cwd) // ELM: col_cf%dwt_deadcrootc_to_cwdc, col_nf%dwt_deadcrootn_to_cwdn, col_pf%dwt_deadcrootp_to_cwdp
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_to_prod10) // ELM: col_cf%hrv_deadstemc_to_prod10c, col_nf%hrv_deadstemn_to_prod10n, col_pf%hrv_deadstemp_to_prod10p
  DECLARE_DEVICE_VIEW(1DReal, hrv_deadstem_to_prod100) // ELM: col_cf%hrv_deadstemc_to_prod100c, col_nf%hrv_deadstemn_to_prod100n, col_pf%hrv_deadstemp_to_prod100p
  DECLARE_DEVICE_VIEW(1DReal, dwt_prod10_gain) // ELM: col_cf%dwt_prod10c_gain, col_nf%dwt_prod10n_gain, col_pf%dwt_prod10p_gain
  DECLARE_DEVICE_VIEW(1DReal, dwt_prod100_gain) // ELM: col_cf%dwt_prod100c_gain, col_nf%dwt_prod100n_gain, col_pf%dwt_prod100p_gain
  DECLARE_DEVICE_VIEW(1DReal, dwt_slash_flux) // ELM: col_cf%dwt_slash_cflux, col_nf%dwt_slash_nflux, col_pf%dwt_slash_pflux
  DECLARE_DEVICE_VIEW(1DReal, dwt_seed_to_leaf) // ELM: grc_cf%dwt_seedc_to_leaf, grc_nf%dwt_seedn_to_leaf, grc_pf%dwt_seedp_to_leaf
  DECLARE_DEVICE_VIEW(1DReal, dwt_seed_to_deadstem) // ELM: grc_cf%dwt_seedc_to_deadstem, grc_nf%dwt_seedn_to_deadstem, grc_pf%dwt_seedp_to_deadstem
  DECLARE_DEVICE_VIEW(1DReal, seed) // ELM: grc_cs%seedc, grc_ns%seedn, grc_ps%seedp

  DynElementColumn() = default;
  DynElementColumn(int n, int nlevdecomp_full) {
    ALLOCATE_DEVICE_VIEW(harvest_to_litr_met, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(harvest_to_litr_cel, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(harvest_to_litr_lig, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(harvest_to_cwd, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(dwt_froot_to_litr_met, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(dwt_froot_to_litr_cel, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(dwt_froot_to_litr_lig, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(dwt_livecroot_to_cwd, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(dwt_deadcroot_to_cwd, Array2DReal, n, nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_to_prod10, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(hrv_deadstem_to_prod100, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwt_prod10_gain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwt_prod100_gain, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwt_slash_flux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwt_seed_to_leaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(dwt_seed_to_deadstem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(seed, Array1DReal, n)
  }
};

/// By natural patch.
// kELM-only: no ELM counterpart
struct DynPftBgcPatchData {
  HarvestElementFlux c; // ELM: veg_cf (hrv_* members)
  HarvestElementFlux n; // ELM: veg_nf (hrv_* members)
  HarvestElementFlux p; // ELM: veg_pf (hrv_* members)
  DECLARE_DEVICE_VIEW(1DReal, hrv_xsmrpool_to_atm) // ELM: veg_cf%hrv_xsmrpool_to_atm
  DECLARE_DEVICE_VIEW(1DReal, hrv_gresp_storage_to_litter) // ELM: veg_cf%hrv_gresp_storage_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_gresp_xfer_to_litter) // ELM: veg_cf%hrv_gresp_xfer_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_retransn_to_litter) // ELM: veg_nf%hrv_retransn_to_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_retransp_to_litter) // ELM: veg_pf%hrv_retransp_to_litter
  DECLARE_DEVICE_VIEW(1DReal, wood_harvestc) // ELM: veg_cf%wood_harvestc
  DECLARE_DEVICE_VIEW(1DReal, wood_harvestn) // ELM: veg_nf%wood_harvestn
  DECLARE_DEVICE_VIEW(1DReal, wood_harvestp) // ELM: veg_pf%wood_harvestp
  DECLARE_DEVICE_VIEW(1DReal, hrv_nloss_litter) // ELM: veg_nf%hrv_nloss_litter
  DECLARE_DEVICE_VIEW(1DReal, hrv_ploss_litter) // ELM: veg_pf%hrv_ploss_litter

  // The weight before this step's change.
  DECLARE_DEVICE_VIEW(1DReal, prior_wtcol) // ELM: dynPriorWeightsMod prior_weights%pwtcol

  // An inactive patch's canopy and annual NPP means stand still (ELM's
  // filters skip it) and, unlike its pools and phenology, are not reset when
  // it comes back (see DynSubgridRestoreInactive).
  DECLARE_DEVICE_VIEW(1DReal, keep_tlai) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_tsai) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_htop) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_hbot) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_elai) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_esai) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_tempavg_agnpp) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_tempavg_bgnpp) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_annavg_agnpp) // kELM-only:
  DECLARE_DEVICE_VIEW(1DReal, keep_annavg_bgnpp) // kELM-only:
  DECLARE_DEVICE_VIEW(1DI4, keep_frac_veg_nosno_alb) // kELM-only:

  DynPftBgcPatchData() = default;
  explicit DynPftBgcPatchData(int np) : c(np), n(np), p(np) {
    ALLOCATE_DEVICE_VIEW(hrv_xsmrpool_to_atm, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_gresp_storage_to_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_gresp_xfer_to_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_retransn_to_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_retransp_to_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(wood_harvestc, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(wood_harvestn, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(wood_harvestp, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_nloss_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(hrv_ploss_litter, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(prior_wtcol, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_tlai, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_tsai, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_htop, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_hbot, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_elai, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_esai, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_tempavg_agnpp, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_tempavg_bgnpp, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_annavg_agnpp, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW(keep_annavg_bgnpp, Array1DReal, np)
    ALLOCATE_DEVICE_VIEW_INT(keep_frac_veg_nosno_alb, Array1DI4, np)
  }
};

/// By natural column.
// kELM-only: no ELM counterpart
struct DynPftBgcColumnData {
  DynElementColumn c; // ELM: col_cf, grc_cf, grc_cs
  DynElementColumn n; // ELM: col_nf, grc_nf, grc_ns
  DynElementColumn p; // ELM: col_pf, grc_pf, grc_ps
  DECLARE_DEVICE_VIEW(1DReal, wtgcell) // ELM: col_pp%wtgcell
  // The sum of ELM's five harvest types, 0 while do_cn_harvest is false [1/yr].
  DECLARE_DEVICE_VIEW(1DReal, harvest_rate) // ELM: dynHarvestMod harvest_rates, summed over varnum
  DECLARE_DEVICE_VIEW(1DReal, lfc2) // ELM: cnstate_vars%lfc2_col

  DynPftBgcColumnData() = default;
  DynPftBgcColumnData(int nc, int nlevdecomp_full)
      : c(nc, nlevdecomp_full), n(nc, nlevdecomp_full), p(nc, nlevdecomp_full) {
    // SPVAL until the host sets it, so a missing call shows in every flux.
    ALLOCATE_DEVICE_VIEW_SPVAL(wtgcell, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(harvest_rate, Array1DReal, nc)
    ALLOCATE_DEVICE_VIEW(lfc2, Array1DReal, nc)
  }
};

} // namespace KELM

#endif // KELM_DYN_PFT_BGC_DATA_H
