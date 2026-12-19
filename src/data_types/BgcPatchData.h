#ifndef KELM_BGC_PATCH_DATA_H
#define KELM_BGC_PATCH_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/BgcElementData.h"

namespace KELM {

/// The BGC patch container (BGC plan §3a.2, decision B-12): one record per
/// ELM instance, named as ELM names them, so `bgcPatch.ns.base.leaf` is
/// veg_ns%leafn. Indexed by natural patch, the same index as naturalPatch;
/// BGC runs on naturally vegetated patches only (B-6). Allocated only in
/// BGC mode (kELMAllocateBgc); in SP mode every view is empty, so the
/// restart writer and reader skip them.
///
/// Element-only members keep ELM's names; shared members live in `base`
/// (C, N, P) and `nutrient` (N, P), BgcElementData.h.

/// veg_cs: plant carbon pools [gC/m2].
// kELM-only: ELM vegetation_carbon_state, split into base and C-only members
struct VegCarbonState {
  VegElementState base;
  DECLARE_DEVICE_VIEW(1DReal, xsmrpool)  // ELM: veg_cs%xsmrpool — abstract C pool to meet excess MR demand [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, gresp_storage) // ELM: veg_cs%gresp_storage — growth respiration storage [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, gresp_xfer) // ELM: veg_cs%gresp_xfer — growth respiration transfer [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, totvegc_abg) // ELM: veg_cs%totvegc_abg — aboveground vegetation carbon (summary) [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, woodc) // ELM: veg_cs%woodc — wood carbon (summary) [gC/m2]

  VegCarbonState() = default;
  explicit VegCarbonState(int n) : base(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(xsmrpool, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gresp_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gresp_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totvegc_abg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(woodc, Array1DReal, n)
  }
};

/// veg_ns: plant nitrogen pools [gN/m2].
// kELM-only: ELM vegetation_nitrogen_state, split into base, nutrient and N-only members
struct VegNitrogenState {
  VegElementState base;
  VegNutrientState nutrient;
  DECLARE_DEVICE_VIEW(1DReal, benefit_pgpp_pleafc)  // ELM: veg_ns%benefit_pgpp_pleafc — partial GPP / partial leaf C (symbiotic N2 fixation)
  DECLARE_DEVICE_VIEW(1DReal, plant_n_buffer) // ELM: veg_ns%plant_n_buffer — abstract plant N storage, 1 from cold start [gN/m2]

  VegNitrogenState() = default;
  explicit VegNitrogenState(int n) : base(n), nutrient(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(benefit_pgpp_pleafc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_n_buffer, Array1DReal, n)
  }
};

/// veg_ps: plant phosphorus pools [gP/m2].
// kELM-only: ELM vegetation_phosphorus_state, split into base and nutrient members
struct VegPhosphorusState {
  VegElementState base;
  VegNutrientState nutrient;

  VegPhosphorusState() = default;
  explicit VegPhosphorusState(int n) : base(n), nutrient(n) {}
};

/// veg_cf: plant carbon fluxes [gC/m2/s unless noted].
// kELM-only: ELM vegetation_carbon_flux, split into base and C-only members
struct VegCarbonFlux {
  VegElementFlux base;
  DECLARE_DEVICE_VIEW(1DReal, psnsun_to_cpool)         // ELM: veg_cf%psnsun_to_cpool — C fixation from the sunlit canopy
  DECLARE_DEVICE_VIEW(1DReal, psnshade_to_cpool)       // ELM: veg_cf%psnshade_to_cpool — C fixation from the shaded canopy
  DECLARE_DEVICE_VIEW(1DReal, gpp_before_downreg)      // ELM: veg_cf%gpp_before_downreg — GPP before downregulation
  DECLARE_DEVICE_VIEW(1DReal, availc)                  // ELM: veg_cf%availc — C flux available for allocation
  DECLARE_DEVICE_VIEW(1DReal, excess_cflux)            // ELM: veg_cf%excess_cflux — C flux not allocated due to downregulation
  DECLARE_DEVICE_VIEW(1DReal, xsmrpool_recover)        // ELM: veg_cf%xsmrpool_recover — C flux to recover a negative cpool
  DECLARE_DEVICE_VIEW(1DReal, cpool_to_xsmrpool)       // ELM: veg_cf%cpool_to_xsmrpool — allocation to the MR storage pool
  DECLARE_DEVICE_VIEW(1DReal, cpool_to_gresp_storage)  // ELM: veg_cf%cpool_to_gresp_storage — allocation to growth respiration storage
  DECLARE_DEVICE_VIEW(1DReal, annsum_npp)              // ELM: veg_cf%annsum_npp — annual sum of NPP [gC/m2/yr]
  DECLARE_DEVICE_VIEW(1DReal, xr)                      // ELM: veg_cf%xr — respiration from excess cpool
  DECLARE_DEVICE_VIEW(1DReal, leaf_mr)                 // ELM: veg_cf%leaf_mr — leaf maintenance respiration
  DECLARE_DEVICE_VIEW(1DReal, froot_mr)                // ELM: veg_cf%froot_mr — fine root maintenance respiration
  DECLARE_DEVICE_VIEW(1DReal, livestem_mr)             // ELM: veg_cf%livestem_mr — live stem maintenance respiration
  DECLARE_DEVICE_VIEW(1DReal, livecroot_mr)            // ELM: veg_cf%livecroot_mr — live coarse root maintenance respiration
  DECLARE_DEVICE_VIEW(1DReal, grain_mr)                // ELM: veg_cf%grain_mr — grain maintenance respiration (crop; 0 on non-crop patches)
  DECLARE_DEVICE_VIEW(1DReal, leaf_curmr)              // ELM: veg_cf%leaf_curmr — leaf MR from current GPP
  DECLARE_DEVICE_VIEW(1DReal, froot_curmr)             // ELM: veg_cf%froot_curmr — fine root MR from current GPP
  DECLARE_DEVICE_VIEW(1DReal, livestem_curmr)          // ELM: veg_cf%livestem_curmr — live stem MR from current GPP
  DECLARE_DEVICE_VIEW(1DReal, livecroot_curmr)         // ELM: veg_cf%livecroot_curmr — live coarse root MR from current GPP
  DECLARE_DEVICE_VIEW(1DReal, grain_curmr)             // ELM: veg_cf%grain_curmr — grain MR from current GPP
  DECLARE_DEVICE_VIEW(1DReal, leaf_xsmr)               // ELM: veg_cf%leaf_xsmr — leaf MR from storage
  DECLARE_DEVICE_VIEW(1DReal, froot_xsmr)              // ELM: veg_cf%froot_xsmr — fine root MR from storage
  DECLARE_DEVICE_VIEW(1DReal, livestem_xsmr)           // ELM: veg_cf%livestem_xsmr — live stem MR from storage
  DECLARE_DEVICE_VIEW(1DReal, livecroot_xsmr)          // ELM: veg_cf%livecroot_xsmr — live coarse root MR from storage
  DECLARE_DEVICE_VIEW(1DReal, grain_xsmr)              // ELM: veg_cf%grain_xsmr — grain MR from storage
  DECLARE_DEVICE_VIEW(1DReal, gresp_storage_to_xfer) // ELM: veg_cf%gresp_storage_to_xfer — growth respiration storage to transfer
  DECLARE_DEVICE_VIEW(1DReal, prev_leafc_to_litter) // ELM: veg_cf%prev_leafc_to_litter — leaf C litterfall of the previous step
  DECLARE_DEVICE_VIEW(1DReal, prev_frootc_to_litter) // ELM: veg_cf%prev_frootc_to_litter — fine root C litterfall of the previous step
  DECLARE_DEVICE_VIEW(1DReal, cpool_leaf_gr) // ELM: veg_cf%cpool_leaf_gr — leaf growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_leaf_storage_gr) // ELM: veg_cf%cpool_leaf_storage_gr — leaf storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_leaf_gr) // ELM: veg_cf%transfer_leaf_gr — leaf growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, cpool_froot_gr) // ELM: veg_cf%cpool_froot_gr — fine root growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_froot_storage_gr) // ELM: veg_cf%cpool_froot_storage_gr — fine root storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_froot_gr) // ELM: veg_cf%transfer_froot_gr — fine root growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, cpool_livestem_gr) // ELM: veg_cf%cpool_livestem_gr — live stem growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_livestem_storage_gr) // ELM: veg_cf%cpool_livestem_storage_gr — live stem storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_livestem_gr) // ELM: veg_cf%transfer_livestem_gr — live stem growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, cpool_deadstem_gr) // ELM: veg_cf%cpool_deadstem_gr — dead stem growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_deadstem_storage_gr) // ELM: veg_cf%cpool_deadstem_storage_gr — dead stem storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_deadstem_gr) // ELM: veg_cf%transfer_deadstem_gr — dead stem growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, cpool_livecroot_gr) // ELM: veg_cf%cpool_livecroot_gr — live coarse root growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_livecroot_storage_gr) // ELM: veg_cf%cpool_livecroot_storage_gr — live coarse root storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_livecroot_gr) // ELM: veg_cf%transfer_livecroot_gr — live coarse root growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, cpool_deadcroot_gr) // ELM: veg_cf%cpool_deadcroot_gr — dead coarse root growth respiration
  DECLARE_DEVICE_VIEW(1DReal, cpool_deadcroot_storage_gr) // ELM: veg_cf%cpool_deadcroot_storage_gr — dead coarse root storage growth respiration
  DECLARE_DEVICE_VIEW(1DReal, transfer_deadcroot_gr) // ELM: veg_cf%transfer_deadcroot_gr — dead coarse root growth respiration from storage
  DECLARE_DEVICE_VIEW(1DReal, rr) // ELM: veg_cf%rr — root respiration (fine root MR + total root GR)
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_storage_to_litter) // ELM: veg_cf%m_gresp_storage_to_litter — gap mortality [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_xfer_to_litter) // ELM: veg_cf%m_gresp_xfer_to_litter — gap mortality [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_storage_to_fire) // ELM: veg_cf%m_gresp_storage_to_fire — fire loss to the atmosphere [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_xfer_to_fire) // ELM: veg_cf%m_gresp_xfer_to_fire — fire loss to the atmosphere [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_storage_to_litter_fire) // ELM: veg_cf%m_gresp_storage_to_litter_fire — fire mortality to litter [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_gresp_xfer_to_litter_fire) // ELM: veg_cf%m_gresp_xfer_to_litter_fire — fire mortality to litter [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, agnpp) // ELM: veg_cf%agnpp — aboveground NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, bgnpp) // ELM: veg_cf%bgnpp — belowground NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, agwdnpp) // ELM: veg_cf%agwdnpp — aboveground wood NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, tempsum_npp) // ELM: veg_cf%tempsum_npp — running sum of NPP over the year [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, gpp) // ELM: veg_cf%gpp — gross primary production [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, mr) // ELM: veg_cf%mr — maintenance respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, current_gr) // ELM: veg_cf%current_gr — growth respiration for new growth [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, transfer_gr) // ELM: veg_cf%transfer_gr — growth respiration for transfer growth [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, storage_gr) // ELM: veg_cf%storage_gr — growth respiration for growth sent to storage [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, gr) // ELM: veg_cf%gr — total growth respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ar) // ELM: veg_cf%ar — autotrophic respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, npp) // ELM: veg_cf%npp — net primary production [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, litfall) // ELM: veg_cf%litfall — litterfall, leaves and fine roots [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, vegfire) // ELM: veg_cf%vegfire — patch-level fire loss (always 0) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fire_closs) // ELM: veg_cf%fire_closs — total patch-level fire C loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, frootc_alloc) // ELM: veg_cf%frootc_alloc — fine root C allocation [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, frootc_loss) // ELM: veg_cf%frootc_loss — fine root C loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, leafc_alloc) // ELM: veg_cf%leafc_alloc — leaf C allocation [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, leafc_loss) // ELM: veg_cf%leafc_loss — leaf C loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, woodc_alloc) // ELM: veg_cf%woodc_alloc — wood C allocation [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, woodc_loss) // ELM: veg_cf%woodc_loss — wood C loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, tempavg_agnpp) // ELM: veg_cf%tempavg_agnpp — running annual mean of aboveground NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, tempavg_bgnpp) // ELM: veg_cf%tempavg_bgnpp — running annual mean of belowground NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, annavg_agnpp) // ELM: veg_cf%annavg_agnpp — annual mean of aboveground NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, annavg_bgnpp) // ELM: veg_cf%annavg_bgnpp — annual mean of belowground NPP [gC/m2/s]

  VegCarbonFlux() = default;
  explicit VegCarbonFlux(int n) : base(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(psnsun_to_cpool,        Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(psnshade_to_cpool,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gpp_before_downreg,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(availc,                 Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(excess_cflux,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(xsmrpool_recover,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_to_xsmrpool,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_to_gresp_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annsum_npp,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(xr,                     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_mr,                Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_mr,               Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_mr,            Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_mr,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grain_mr,               Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_curmr,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_curmr,            Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_curmr,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_curmr,        Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grain_curmr,            Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_xsmr,              Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_xsmr,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_xsmr,          Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_xsmr,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grain_xsmr,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gresp_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_leafc_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_frootc_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_leaf_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_leaf_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_leaf_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_froot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_froot_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_froot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_livestem_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_livestem_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_livestem_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_deadstem_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_deadstem_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_deadstem_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_livecroot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_livecroot_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_livecroot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_deadcroot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cpool_deadcroot_storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_deadcroot_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_gresp_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(agnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(bgnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(agwdnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempsum_npp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(mr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(current_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(transfer_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(storage_gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ar, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(npp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(litfall, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(vegfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_closs, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(frootc_alloc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(frootc_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leafc_alloc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leafc_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(woodc_alloc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(woodc_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempavg_agnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempavg_bgnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_agnpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_bgnpp, Array1DReal, n)
  }
};

/// veg_nf: plant nitrogen fluxes [gN/m2/s].
// kELM-only: ELM vegetation_nitrogen_flux, split into base and nutrient members
struct VegNitrogenFlux {
  VegElementFlux base;
  VegNutrientFlux nutrient;

  VegNitrogenFlux() = default;
  explicit VegNitrogenFlux(int n) : base(n), nutrient(n) {}
};

/// veg_pf: plant phosphorus fluxes [gP/m2/s].
// kELM-only: ELM vegetation_phosphorus_flux, split into base and nutrient members
struct VegPhosphorusFlux {
  VegElementFlux base;
  VegNutrientFlux nutrient;

  VegPhosphorusFlux() = default;
  explicit VegPhosphorusFlux(int n) : base(n), nutrient(n) {}
};

/// cnstate_vars, patch members (B-11: added with the group that uses them).
/// Names drop ELM's `_patch` suffix.
// kELM-only: the patch half of ELM's cnstate_type
struct CNStatePatch {
  DECLARE_DEVICE_VIEW(1DReal, annsum_potential_gpp)   // ELM: cnstate_vars%annsum_potential_gpp_patch — annual sum of potential GPP
  DECLARE_DEVICE_VIEW(1DReal, tempsum_potential_gpp)  // ELM: cnstate_vars%tempsum_potential_gpp_patch — running annual sum of potential GPP
  DECLARE_DEVICE_VIEW(1DReal, annmax_retransn)        // ELM: cnstate_vars%annmax_retransn_patch — annual max of the retranslocated N pool [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, tempmax_retransn)       // ELM: cnstate_vars%tempmax_retransn_patch — running annual max of the retranslocated N pool [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, annmax_retransp)        // ELM: cnstate_vars%annmax_retransp_patch — annual max of the retranslocated P pool [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, tempmax_retransp)       // ELM: cnstate_vars%tempmax_retransp_patch — running annual max of the retranslocated P pool [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, c_allometry)            // ELM: cnstate_vars%c_allometry_patch — C allocation index [-]
  DECLARE_DEVICE_VIEW(1DReal, n_allometry)            // ELM: cnstate_vars%n_allometry_patch — N allocation index [-]
  DECLARE_DEVICE_VIEW(1DReal, p_allometry)            // ELM: cnstate_vars%p_allometry_patch — P allocation index [-]
  DECLARE_DEVICE_VIEW(1DReal, downreg)                // ELM: cnstate_vars%downreg_patch — fractional reduction in GPP due to N limitation [-]
  DECLARE_DEVICE_VIEW(2DReal, leaf_prof)              // ELM: cnstate_vars%leaf_prof_patch — leaf profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, froot_prof)             // ELM: cnstate_vars%froot_prof_patch — fine root profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, croot_prof)             // ELM: cnstate_vars%croot_prof_patch — coarse root profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, stem_prof)              // ELM: cnstate_vars%stem_prof_patch — stem profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, dormant_flag) // ELM: cnstate_vars%dormant_flag_patch — dormancy flag [0 or 1]
  DECLARE_DEVICE_VIEW(1DReal, days_active) // ELM: cnstate_vars%days_active_patch — days since the last dormancy
  DECLARE_DEVICE_VIEW(1DReal, onset_flag) // ELM: cnstate_vars%onset_flag_patch — onset flag [0 or 1]
  DECLARE_DEVICE_VIEW(1DReal, onset_counter) // ELM: cnstate_vars%onset_counter_patch — onset days remaining [s]
  DECLARE_DEVICE_VIEW(1DReal, onset_gddflag) // ELM: cnstate_vars%onset_gddflag_patch — onset freeze flag [0 or 1]
  DECLARE_DEVICE_VIEW(1DReal, onset_fdd) // ELM: cnstate_vars%onset_fdd_patch — onset freezing degree-day counter
  DECLARE_DEVICE_VIEW(1DReal, onset_gdd) // ELM: cnstate_vars%onset_gdd_patch — onset growing degree days
  DECLARE_DEVICE_VIEW(1DReal, onset_swi) // ELM: cnstate_vars%onset_swi_patch — onset soil water index
  DECLARE_DEVICE_VIEW(1DReal, offset_flag) // ELM: cnstate_vars%offset_flag_patch — offset flag [0 or 1]
  DECLARE_DEVICE_VIEW(1DReal, offset_counter) // ELM: cnstate_vars%offset_counter_patch — offset days remaining [s]
  DECLARE_DEVICE_VIEW(1DReal, offset_fdd) // ELM: cnstate_vars%offset_fdd_patch — offset freezing degree-day counter
  DECLARE_DEVICE_VIEW(1DReal, offset_swi) // ELM: cnstate_vars%offset_swi_patch — offset soil water index
  DECLARE_DEVICE_VIEW(1DReal, annavg_t2m) // ELM: cnstate_vars%annavg_t2m_patch — annual average 2-m air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, tempavg_t2m) // ELM: cnstate_vars%tempavg_t2m_patch — running average 2-m air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, bglfr_leaf) // ELM: cnstate_vars%bglfr_leaf_patch — background leaf litterfall rate [1/s]
  DECLARE_DEVICE_VIEW(1DReal, bglfr_froot) // ELM: cnstate_vars%bglfr_froot_patch — background fine root litterfall rate [1/s]
  DECLARE_DEVICE_VIEW(1DReal, bgtr) // ELM: cnstate_vars%bgtr_patch — background transfer growth rate [1/s]
  DECLARE_DEVICE_VIEW(1DReal, lgsf) // ELM: cnstate_vars%lgsf_patch — long growing season factor [0-1]
  DECLARE_DEVICE_VIEW(1DReal, r_mort_cal) // ELM: cnstate_vars%r_mort_cal_patch — gap mortality rate (RD) [1/yr]
  DECLARE_DEVICE_VIEW(1DReal, lfpftd) // ELM: cnstate_vars%lfpftd_patch — decrease of patch weight on the column over a step (deforestation fire) [-]
  DECLARE_DEVICE_VIEW(1DReal, burndate) // ELM: cnstate_vars%burndate_patch — crop burn date; an integer in ELM, held exactly [day]
  DECLARE_DEVICE_VIEW(1DReal, htmx) // ELM: cnstate_vars%htmx_patch — max height attained by a crop during the year [m]
  DECLARE_DEVICE_VIEW(1DI4, peaklai) // ELM: cnstate_vars%peaklai_patch — 1 if the crop has reached its maximum LAI

  CNStatePatch() = default;
  CNStatePatch(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(annsum_potential_gpp,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempsum_potential_gpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annmax_retransn,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempmax_retransn,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annmax_retransp,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempmax_retransp,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(c_allometry,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(n_allometry,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(p_allometry,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(downreg,               Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_prof,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_prof,            Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(croot_prof,            Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(stem_prof,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(dormant_flag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(days_active, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_flag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_counter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_gddflag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_fdd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_gdd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(onset_swi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(offset_flag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(offset_counter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(offset_fdd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(offset_swi, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_t2m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempavg_t2m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(bglfr_leaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(bglfr_froot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(bgtr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lgsf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(r_mort_cal, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lfpftd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(burndate, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(htmx, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(peaklai, Array1DI4, n)
  }
};

// kELM-only: ELM keeps these in six global instances (veg_cs, ..., veg_pf) and cnstate_vars
/// The canopy structure VegStructUpdate writes from the leaf and stem C.
/// SP mode reads these from NaturalPatchData; under BGC the coupled step
/// will alias those views to these.
struct CanopyStatePatch {
  DECLARE_DEVICE_VIEW(1DReal, tlai)                // ELM: canopystate_vars%tlai_patch — total projected LAI (no snow burial) [m2/m2]
  DECLARE_DEVICE_VIEW(1DReal, tsai)                // ELM: canopystate_vars%tsai_patch — total projected SAI (no snow burial) [m2/m2]
  DECLARE_DEVICE_VIEW(1DReal, htop)                // ELM: canopystate_vars%htop_patch — canopy top height [m]
  DECLARE_DEVICE_VIEW(1DReal, hbot)                // ELM: canopystate_vars%hbot_patch — canopy bottom height [m]
  DECLARE_DEVICE_VIEW(1DReal, elai)                // ELM: canopystate_vars%elai_patch — LAI with snow burial [m2/m2]
  DECLARE_DEVICE_VIEW(1DReal, esai)                // ELM: canopystate_vars%esai_patch — SAI with snow burial [m2/m2]
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno_alb)    // ELM: canopystate_vars%frac_veg_nosno_alb_patch — 1 if elai+esai > 0

  CanopyStatePatch() = default;
  explicit CanopyStatePatch(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(tlai, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tsai, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(htop, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(hbot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(elai, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(esai, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(frac_veg_nosno_alb, Array1DI4, n)
  }
};

/// Patch biophysics state only BGC needs (BgcBiophysColumn's counterpart).
// kELM-only: ELM keeps it in energyflux_vars
struct BgcBiophysPatch {
  // State, not scratch: a patch without leaves keeps the value of the last
  // step its canopy ran, and FireArea reads it. BgcInputs::btran2 is this
  // view (ELMImpl::AllocateBgc).
  DECLARE_DEVICE_VIEW(1DReal, btran2)  // ELM: energyflux_vars%btran2_patch — root-zone wetness factor from total water [-]

  BgcBiophysPatch() = default;
  explicit BgcBiophysPatch(int n) {
    // spval until CanopyFluxes first runs on the patch, as ELM allocates it:
    // FireArea leaves such a patch (bare, or never leafed) out of wtlf.
    ALLOCATE_DEVICE_VIEW_SPVAL(btran2, Array1DReal, n)
  }
};

struct BgcPatchData {
  VegCarbonState     cs;       // ELM: veg_cs
  VegCarbonFlux      cf;       // ELM: veg_cf
  VegNitrogenState   ns;       // ELM: veg_ns
  VegNitrogenFlux    nf;       // ELM: veg_nf
  VegPhosphorusState ps;       // ELM: veg_ps
  VegPhosphorusFlux  pf;       // ELM: veg_pf
  CNStatePatch       cnstate;  // ELM: cnstate_vars (patch members)
  CanopyStatePatch   canopy;   // ELM: canopystate_vars (the members VegStructUpdate writes)
  BgcBiophysPatch    biophys;  // ELM: energyflux_vars%btran2_patch

  BgcPatchData() = default;
  BgcPatchData(int numPatches, const BgcDims &d)
      : cs(numPatches), cf(numPatches), ns(numPatches), nf(numPatches),
        ps(numPatches), pf(numPatches), cnstate(numPatches, d), canopy(numPatches), biophys(numPatches) {}
};

} // namespace KELM

#endif // KELM_BGC_PATCH_DATA_H
