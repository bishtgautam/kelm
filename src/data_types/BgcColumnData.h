#ifndef KELM_BGC_COLUMN_DATA_H
#define KELM_BGC_COLUMN_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"
#include "data_types/BgcElementData.h"

namespace KELM {

/// The BGC column container (BGC plan §3a.2, decision B-12): one record per
/// ELM instance, named as ELM names them, so `bgcColumn.ns.base.decomp_pools_vr`
/// is col_ns%decomp_npools_vr. Indexed by natural column, the same index as
/// naturalCol; BGC runs on naturally vegetated columns only (B-6). Allocated
/// only in BGC mode (kELMAllocateBgc); in SP mode every view is empty, so the
/// restart writer and reader skip them.
///
/// Level j-1 is ELM level j. Rank-3 views add the pool (ndecomp_pools) or
/// cascade transition (ndecomp_cascade_transitions) index, 0-based; the
/// restart file holds them as (n, nlev*npool) in row-major order.

/// col_cs: soil carbon pools.
// kELM-only: ELM column_carbon_state, split into base members
struct ColCarbonState {
  ColElementState base;
  DECLARE_DEVICE_VIEW(2DReal, decomp_som2c_vr) // ELM: col_cs%decomp_som2c_vr — SOM2 C, for the nitrification model [gC/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, rootc) // ELM: col_cs%rootc — root carbon (p2c) [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, leafc) // ELM: col_cs%leafc — leaf carbon (p2c) [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, deadstemc) // ELM: col_cs%deadstemc — dead stem carbon (p2c) [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, fuelc) // ELM: col_cs%fuelc — fuel load [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, fuelc_crop) // ELM: col_cs%fuelc_crop — crop fuel load [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, totvegc_abg) // ELM: col_cs%totvegc_abg — aboveground vegetation carbon (p2c) [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, totabgc) // ELM: col_cs%totabgc — total aboveground carbon [gC/m2]

  ColCarbonState() = default;
  ColCarbonState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_som2c_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(rootc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leafc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstemc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fuelc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fuelc_crop, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totvegc_abg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totabgc, Array1DReal, n)
  }
};

/// col_ns: soil nitrogen pools.
// kELM-only: ELM column_nitrogen_state, split into base and N-only members
struct ColNitrogenState {
  ColElementState base;
  DECLARE_DEVICE_VIEW(2DReal, smin_nh4_vr)  // ELM: col_ns%smin_nh4_vr — soil mineral NH4 [gN/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_vr)  // ELM: col_ns%smin_no3_vr — soil mineral NO3 [gN/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, sminn_vr) // ELM: col_ns%sminn_vr — soil mineral N, NH4 + NO3 [gN/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, totabgn) // ELM: col_ns%totabgn — total aboveground nitrogen [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, totblgn) // ELM: col_ns%totblgn — total belowground nitrogen [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, smin_no3) // ELM: col_ns%smin_no3 — soil mineral NO3, vertically integrated [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, smin_nh4) // ELM: col_ns%smin_nh4 — soil mineral NH4, vertically integrated [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, sminn) // ELM: col_ns%sminn — soil mineral N, vertically integrated [gN/m2]
  DECLARE_DEVICE_VIEW(1DReal, plant_n_buffer) // ELM: col_ns%plant_n_buffer — abstract plant N storage (p2c) [gN/m2]

  ColNitrogenState() = default;
  ColNitrogenState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_nh4_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminn_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(totabgn, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totblgn, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_nh4, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminn, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_n_buffer, Array1DReal, n)
  }
};

/// col_ps: soil phosphorus pools.
// kELM-only: ELM column_phosphorus_state, split into base and P-only members
struct ColPhosphorusState {
  ColElementState base;
  DECLARE_DEVICE_VIEW(2DReal, solutionp_vr)  // ELM: col_ps%solutionp_vr — soil solution P [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, labilep_vr) // ELM: col_ps%labilep_vr — soil labile mineral P [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, secondp_vr) // ELM: col_ps%secondp_vr — soil secondary mineral P [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, occlp_vr) // ELM: col_ps%occlp_vr — soil occluded mineral P [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, primp_vr) // ELM: col_ps%primp_vr — soil primary mineral P [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, sminp_vr) // ELM: col_ps%sminp_vr — soil mineral P, solution + labile + secondary [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, secondp_vr_prev) // ELM: col_ps%secondp_vr_prev — secondp_vr before PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, occlp_vr_prev) // ELM: col_ps%occlp_vr_prev — occlp_vr before PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, primp_vr_prev) // ELM: col_ps%primp_vr_prev — primp_vr before PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, secondp_vr_cur) // ELM: col_ps%secondp_vr_cur — secondp_vr after PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, occlp_vr_cur) // ELM: col_ps%occlp_vr_cur — occlp_vr after PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, primp_vr_cur) // ELM: col_ps%primp_vr_cur — primp_vr after PhosphorusStateUpdate3 [gP/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, solutionp) // ELM: col_ps%solutionp — soil solution P, vertically integrated [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, labilep) // ELM: col_ps%labilep — soil labile P, vertically integrated [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, secondp) // ELM: col_ps%secondp — soil secondary P, vertically integrated [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, occlp) // ELM: col_ps%occlp — soil occluded P, vertically integrated [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, primp) // ELM: col_ps%primp — soil primary P, vertically integrated [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, sminp) // ELM: col_ps%sminp — soil mineral P, vertically integrated [gP/m2]

  ColPhosphorusState() = default;
  ColPhosphorusState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(solutionp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(labilep_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(occlp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(primp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_vr_prev, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(occlp_vr_prev, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(primp_vr_prev, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_vr_cur, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(occlp_vr_cur, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(primp_vr_cur, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(solutionp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(labilep, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(occlp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(primp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminp, Array1DReal, n)
  }
};

/// col_cf: soil carbon fluxes and the decomposition rate terms.
// kELM-only: ELM column_carbon_flux, split into base and C-only members
struct ColCarbonFlux {
  ColElementFlux base;
  DECLARE_DEVICE_VIEW(3DReal, decomp_k)              // ELM: col_cf%decomp_k — decomposition rate constant [1/s] (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(3DReal, decomp_cascade_hr_vr)  // ELM: col_cf%decomp_cascade_hr_vr — heterotrophic respiration per transition [gC/m3/s] (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(2DReal, t_scalar)              // ELM: col_cf%t_scalar — temperature limitation of decomposition [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, w_scalar)              // ELM: col_cf%w_scalar — moisture limitation of decomposition [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, o_scalar)              // ELM: col_cf%o_scalar — anoxia limitation of decomposition [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, phr_vr)                // ELM: col_cf%phr_vr — potential (not N-limited) heterotrophic respiration [gC/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, fphr)                  // ELM: col_cf%fphr — fraction of potential heterotrophic respiration [-] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(1DReal, annsum_npp)            // ELM: col_cf%annsum_npp — annual sum of NPP, from the patches [gC/m2/yr]
  DECLARE_DEVICE_VIEW(1DReal, lag_npp)               // ELM: col_cf%lag_npp — lagged NPP [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, rr) // ELM: col_cf%rr — root respiration, p2c of veg_cf%rr
  DECLARE_DEVICE_VIEW(1DReal, somc_fire) // ELM: col_cf%somc_fire — soil organic carbon burned (peat fire) [gC/m2/s]
  DECLARE_DEVICE_VIEW(2DReal, decomp_cascade_hr) // ELM: col_cf%decomp_cascade_hr — heterotrophic respiration per cascade transition [gC/m2/s] (n, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(2DReal, hr_vr) // ELM: col_cf%hr_vr — heterotrophic respiration [gC/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, lithr) // ELM: col_cf%lithr — litter heterotrophic respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, somhr) // ELM: col_cf%somhr — soil organic matter heterotrophic respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, gpp) // ELM: col_cf%gpp — gross primary production (p2c) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ar) // ELM: col_cf%ar — autotrophic respiration (p2c) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, npp) // ELM: col_cf%npp — net primary production (p2c) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, vegfire) // ELM: col_cf%vegfire — patch-level fire loss (p2c, always 0) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, litfall) // ELM: col_cf%litfall — litterfall (p2c) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hr) // ELM: col_cf%hr — heterotrophic respiration [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, sr) // ELM: col_cf%sr — soil respiration, root + heterotrophic [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, er) // ELM: col_cf%er — ecosystem respiration, autotrophic + heterotrophic [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, litfire) // ELM: col_cf%litfire — litter fire loss (always 0) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, somfire) // ELM: col_cf%somfire — SOM fire loss (always 0) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, totfire) // ELM: col_cf%totfire — total fire loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, nep) // ELM: col_cf%nep — net ecosystem production [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, nbp) // ELM: col_cf%nbp — net biome production [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, nee) // ELM: col_cf%nee — net ecosystem exchange [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, landuseflux) // ELM: col_cf%landuseflux — land-use flux [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, landuptake) // ELM: col_cf%landuptake — land uptake, NEE minus land use [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, cwdc_loss) // ELM: col_cf%cwdc_loss — CWD loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, cwdc_hr) // ELM: col_cf%cwdc_hr — CWD heterotrophic respiration (0) [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, litterc_loss) // ELM: col_cf%litterc_loss — litter loss [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, hrv_xsmrpool_to_atm) // ELM: col_cf%hrv_xsmrpool_to_atm — excess MR pool harvest mortality to the atmosphere (p2c) [gC/m2/s]

  ColCarbonFlux() = default;
  ColCarbonFlux(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_k,             Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_hr_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(t_scalar,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(w_scalar,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(o_scalar,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(phr_vr,               Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(fphr,                 Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(annsum_npp,           Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lag_npp,              Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(rr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(somc_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_hr, Array2DReal, n, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(hr_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(lithr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(somhr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gpp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ar, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(npp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(vegfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(litfall, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(hr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(er, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(litfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(somfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(nep, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(nbp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(nee, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(landuseflux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(landuptake, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cwdc_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cwdc_hr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(litterc_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(hrv_xsmrpool_to_atm, Array1DReal, n)
  }
};

/// col_nf: soil nitrogen fluxes, including nitrification and denitrification
/// [gN/m2/s; _vr: gN/m3/s].
// kELM-only: ELM column_nitrogen_flux, split into base, nutrient and N-only members
struct ColNitrogenFlux {
  ColElementFlux base;
  ColNutrientFlux nutrient;
  DECLARE_DEVICE_VIEW(1DReal, nfix_to_sminn)                  // ELM: col_nf%nfix_to_sminn — symbiotic/asymbiotic N fixation to soil mineral N
  DECLARE_DEVICE_VIEW(1DReal, actual_immob_nh4)               // ELM: col_nf%actual_immob_nh4 — actual NH4 immobilization
  DECLARE_DEVICE_VIEW(1DReal, actual_immob_no3)               // ELM: col_nf%actual_immob_no3 — actual NO3 immobilization
  DECLARE_DEVICE_VIEW(2DReal, actual_immob_nh4_vr)            // ELM: col_nf%actual_immob_nh4_vr — actual NH4 immobilization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, actual_immob_no3_vr)            // ELM: col_nf%actual_immob_no3_vr — actual NO3 immobilization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_nh4_to_plant_vr)           // ELM: col_nf%smin_nh4_to_plant_vr — plant uptake of soil NH4 (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_to_plant_vr)           // ELM: col_nf%smin_no3_to_plant_vr — plant uptake of soil NO3 (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, f_nit_vr)                       // ELM: col_nf%f_nit_vr — nitrification flux (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, f_denit_vr)                     // ELM: col_nf%f_denit_vr — denitrification flux (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, pot_f_nit_vr)                   // ELM: col_nf%pot_f_nit_vr — potential nitrification flux (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, pot_f_denit_vr)                 // ELM: col_nf%pot_f_denit_vr — potential denitrification flux (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, f_denit_base_vr)                // ELM: col_nf%f_denit_base_vr — base denitrification flux (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, f_n2o_nit_vr)                   // ELM: col_nf%f_n2o_nit_vr — N2O flux from nitrification (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, f_n2o_denit_vr)                 // ELM: col_nf%f_n2o_denit_vr — N2O flux from denitrification (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, n2_n2o_ratio_denit_vr)          // ELM: col_nf%n2_n2o_ratio_denit_vr — N2 : N2O ratio of denitrification [gN/gN] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, k_nitr_t_vr)                    // ELM: col_nf%k_nitr_t_vr — nitrification temperature factor [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, k_nitr_ph_vr)                   // ELM: col_nf%k_nitr_ph_vr — nitrification pH factor [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, k_nitr_h2o_vr)                  // ELM: col_nf%k_nitr_h2o_vr — nitrification moisture factor [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, k_nitr_vr)                      // ELM: col_nf%k_nitr_vr — nitrification rate constant [1/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, wfps_vr)                        // ELM: col_nf%wfps_vr — water-filled pore space [%] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, fmax_denit_carbonsubstrate_vr)  // ELM: col_nf%fmax_denit_carbonsubstrate_vr — max denitrification, C-limited (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, fmax_denit_nitrate_vr)          // ELM: col_nf%fmax_denit_nitrate_vr — max denitrification, nitrate-limited (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_massdens_vr)           // ELM: col_nf%smin_no3_massdens_vr — soil nitrate concentration [ugN/g soil] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, soil_bulkdensity)               // ELM: col_nf%soil_bulkdensity — soil bulk density [kg/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, soil_co2_prod)                  // ELM: col_nf%soil_co2_prod — soil CO2 production [ug C/g soil/day] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, fr_WFPS)                        // ELM: col_nf%fr_WFPS — WFPS factor of denitrification [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, r_psi)                          // ELM: col_nf%r_psi — pore radius from soil water potential [m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, anaerobic_frac)                 // ELM: col_nf%anaerobic_frac — anaerobic fraction of the soil [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, diffus)                         // ELM: col_nf%diffus — diffusivity, fraction of total diffusivity [-] (NitrifDenitrif; the type says m2/s) (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, ratio_k1)                       // ELM: col_nf%ratio_k1 — N2:N2O ratio factor, from diffusivity [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, ratio_no3_co2)                  // ELM: col_nf%ratio_no3_co2 — NO3 : CO2 ratio [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, denit) // ELM: col_nf%denit — total denitrification [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, f_nit) // ELM: col_nf%f_nit — nitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, f_denit) // ELM: col_nf%f_denit — denitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, pot_f_nit) // ELM: col_nf%pot_f_nit — potential nitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, pot_f_denit) // ELM: col_nf%pot_f_denit — potential denitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, f_n2o_nit) // ELM: col_nf%f_n2o_nit — N2O from nitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, f_n2o_denit) // ELM: col_nf%f_n2o_denit — N2O from denitrification, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_leached_vr) // ELM: col_nf%smin_no3_leached_vr — NO3 leaching [gN/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_runoff_vr) // ELM: col_nf%smin_no3_runoff_vr — NO3 loss to surface runoff [gN/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, smin_no3_leached) // ELM: col_nf%smin_no3_leached — NO3 leaching, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, smin_no3_runoff) // ELM: col_nf%smin_no3_runoff — NO3 runoff loss, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, smin_no3_to_plant) // ELM: col_nf%smin_no3_to_plant — plant uptake of NO3, vertically integrated [gN/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, smin_nh4_to_plant) // ELM: col_nf%smin_nh4_to_plant — plant uptake of NH4, vertically integrated [gN/m2/s]

  ColNitrogenFlux() = default;
  ColNitrogenFlux(int n, const BgcDims &d) : base(n, d), nutrient(n, d) {
    const int nl = d.nlevdecomp_full;
    ALLOCATE_DEVICE_VIEW_SPVAL(nfix_to_sminn,                 Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob_nh4,              Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob_no3,              Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob_nh4_vr,           Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob_no3_vr,           Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_nh4_to_plant_vr,          Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_to_plant_vr,          Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_nit_vr,                      Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_denit_vr,                    Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(pot_f_nit_vr,                  Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(pot_f_denit_vr,                Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_denit_base_vr,               Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_n2o_nit_vr,                  Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_n2o_denit_vr,                Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(n2_n2o_ratio_denit_vr,         Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(k_nitr_t_vr,                   Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(k_nitr_ph_vr,                  Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(k_nitr_h2o_vr,                 Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(k_nitr_vr,                     Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(wfps_vr,                       Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(fmax_denit_carbonsubstrate_vr, Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(fmax_denit_nitrate_vr,         Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_massdens_vr,          Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(soil_bulkdensity,              Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(soil_co2_prod,                 Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(fr_WFPS,                       Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(r_psi,                         Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(anaerobic_frac,                Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(diffus,                        Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(ratio_k1,                      Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(ratio_no3_co2,                 Array2DReal, n, nl)
    ALLOCATE_DEVICE_VIEW_SPVAL(denit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_nit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_denit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pot_f_nit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pot_f_denit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_n2o_nit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(f_n2o_denit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_leached_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_runoff_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_leached, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_runoff, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_to_plant, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_nh4_to_plant, Array1DReal, n)
  }
};

/// col_pf: soil phosphorus fluxes.
// kELM-only: ELM column_phosphorus_flux, split into base and nutrient members
struct ColPhosphorusFlux {
  ColElementFlux base;
  ColNutrientFlux nutrient;
  DECLARE_DEVICE_VIEW(2DReal, primp_to_labilep_vr) // ELM: col_pf%primp_to_labilep_vr — weathering of primary P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, labilep_to_secondp_vr) // ELM: col_pf%labilep_to_secondp_vr — adsorption, labile to secondary P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, secondp_to_labilep_vr) // ELM: col_pf%secondp_to_labilep_vr — desorption, secondary to labile P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, secondp_to_occlp_vr) // ELM: col_pf%secondp_to_occlp_vr — occlusion of secondary P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, sminp_leached_vr) // ELM: col_pf%sminp_leached_vr — solution P leaching [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, biochem_pmin_vr) // ELM: col_pf%biochem_pmin_vr — biochemical P mineralization [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(3DReal, biochem_pmin_ppools_vr) // ELM: col_pf%biochem_pmin_ppools_vr — biochemical P mineralization per pool [gP/m3/s] (n, nlevdecomp_full, ndecomp_pools)
  DECLARE_DEVICE_VIEW(2DReal, adsorb_to_labilep_vr) // ELM: col_pf%adsorb_to_labilep_vr — adsorption to labile P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, desorb_to_solutionp_vr) // ELM: col_pf%desorb_to_solutionp_vr — desorption to solution P [gP/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, primp_to_labilep) // ELM: col_pf%primp_to_labilep — weathering, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, labilep_to_secondp) // ELM: col_pf%labilep_to_secondp — adsorption, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, secondp_to_labilep) // ELM: col_pf%secondp_to_labilep — desorption, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, secondp_to_occlp) // ELM: col_pf%secondp_to_occlp — occlusion, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, sminp_leached) // ELM: col_pf%sminp_leached — P leaching, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, biochem_pmin) // ELM: col_pf%biochem_pmin — biochemical P mineralization, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, adsorb_to_labilep) // ELM: col_pf%adsorb_to_labilep — adsorption to labile P, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, desorb_to_solutionp) // ELM: col_pf%desorb_to_solutionp — desorption to solution P, vertically integrated [gP/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, smin_p_to_plant) // ELM: col_pf%smin_p_to_plant — plant uptake of soil mineral P, vertically integrated (ELM also has sminp_to_plant) [gP/m2/s]

  ColPhosphorusFlux() = default;
  ColPhosphorusFlux(int n, const BgcDims &d) : base(n, d), nutrient(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(primp_to_labilep_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(labilep_to_secondp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_to_labilep_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_to_occlp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminp_leached_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(biochem_pmin_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(biochem_pmin_ppools_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(adsorb_to_labilep_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(desorb_to_solutionp_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(primp_to_labilep, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(labilep_to_secondp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_to_labilep, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(secondp_to_occlp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminp_leached, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(biochem_pmin, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(adsorb_to_labilep, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(desorb_to_solutionp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_p_to_plant, Array1DReal, n)
  }
};

/// cnstate_vars, column members (B-11: added with the group that uses them).
/// Names drop ELM's `_col` suffix.
// kELM-only: the column half of ELM's cnstate_type
struct CNStateColumn {
  DECLARE_DEVICE_VIEW(1DReal, fpg)                      // ELM: cnstate_vars%fpg_col — fraction of potential GPP (N) [-]
  DECLARE_DEVICE_VIEW(1DReal, fpg_p)                    // ELM: cnstate_vars%fpg_p_col — fraction of potential GPP (P) [-]
  DECLARE_DEVICE_VIEW(1DReal, fpi)                      // ELM: cnstate_vars%fpi_col — fraction of potential immobilization (N) [-]
  DECLARE_DEVICE_VIEW(1DReal, fpi_p)                    // ELM: cnstate_vars%fpi_p_col — fraction of potential immobilization (P) [-]
  DECLARE_DEVICE_VIEW(2DReal, fpi_vr)                   // ELM: cnstate_vars%fpi_vr_col — fraction of potential immobilization (N) [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, fpi_p_vr)                 // ELM: cnstate_vars%fpi_p_vr_col — fraction of potential immobilization (P) [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, nfixation_prof)           // ELM: cnstate_vars%nfixation_prof_col — N fixation profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, ndep_prof)                // ELM: cnstate_vars%ndep_prof_col — N deposition profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, pdep_prof)                // ELM: cnstate_vars%pdep_prof_col — P deposition profile [1/m] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, scalaravg)                // ELM: cnstate_vars%scalaravg_col — average decomposition scalar, for AD spinup [-] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(3DReal, rf_decomp_cascade)        // ELM: cnstate_vars%rf_decomp_cascade_col — respired fraction per transition [-] (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(3DReal, pathfrac_decomp_cascade)  // ELM: cnstate_vars%pathfrac_decomp_cascade_col — fraction of C leaving a pool that takes each transition [-] (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(2DReal, som_adv_coef) // ELM: cnstate_vars%som_adv_coef_col — SOM advective flux [m/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, som_diffus_coef) // ELM: cnstate_vars%som_diffus_coef_col — SOM diffusivity due to bio/cryo-turbation [m2/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, cropf) // ELM: cnstate_vars%cropf_col — crop fraction of the column [-]
  DECLARE_DEVICE_VIEW(1DReal, lfwt) // ELM: cnstate_vars%lfwt_col — natural vegetation fraction of the column [-]
  DECLARE_DEVICE_VIEW(1DReal, fsr) // ELM: cnstate_vars%fsr_col — fire spread rate [m/s]
  DECLARE_DEVICE_VIEW(1DReal, fd) // ELM: cnstate_vars%fd_col — fire duration [s]
  DECLARE_DEVICE_VIEW(1DReal, lgdp) // ELM: cnstate_vars%lgdp_col — GDP effect on fire occurrence [-]
  DECLARE_DEVICE_VIEW(1DReal, lgdp1) // ELM: cnstate_vars%lgdp1_col — GDP effect on fire spread [-]
  DECLARE_DEVICE_VIEW(1DReal, lpop) // ELM: cnstate_vars%lpop_col — population effect on fire spread [-]
  DECLARE_DEVICE_VIEW(1DReal, wtlf) // ELM: cnstate_vars%wtlf_col — fire-prone patch weight [-]
  DECLARE_DEVICE_VIEW(1DReal, trotr1) // ELM: cnstate_vars%trotr1_col — tropical broadleaf evergreen tree weight [-]
  DECLARE_DEVICE_VIEW(1DReal, trotr2) // ELM: cnstate_vars%trotr2_col — tropical broadleaf deciduous tree weight [-]
  DECLARE_DEVICE_VIEW(1DReal, dtrotr) // ELM: cnstate_vars%dtrotr_col — decrease of tropical tree weight (deforestation) [-]
  DECLARE_DEVICE_VIEW(1DReal, lfc) // ELM: cnstate_vars%lfc_col — conversion area fraction of BET and BDT not yet burned [-]
  DECLARE_DEVICE_VIEW(1DReal, baf_crop) // ELM: cnstate_vars%baf_crop_col — burned area fraction, cropland [1/s]
  DECLARE_DEVICE_VIEW(1DReal, baf_peatf) // ELM: cnstate_vars%baf_peatf_col — burned area fraction, peatland [1/s]
  DECLARE_DEVICE_VIEW(1DReal, fbac) // ELM: cnstate_vars%fbac_col — total burned area out of conversion [1/s]
  DECLARE_DEVICE_VIEW(1DReal, fbac1) // ELM: cnstate_vars%fbac1_col — burned area out of conversion [1/s]
  DECLARE_DEVICE_VIEW(1DReal, farea_burned) // ELM: cnstate_vars%farea_burned_col — burned area fraction [1/s]
  DECLARE_DEVICE_VIEW(1DReal, nfire) // ELM: cnstate_vars%nfire_col — fire counts [count/km2/s]
  DECLARE_DEVICE_VIEW(1DReal, gdp_lf) // ELM: cnstate_vars%gdp_lf_col — GDP (surface data) [k 1995US$/capita]
  DECLARE_DEVICE_VIEW(1DReal, peatf_lf) // ELM: cnstate_vars%peatf_lf_col — peatland fraction (surface data) [-]
  DECLARE_DEVICE_VIEW(1DReal, abm_lf) // ELM: cnstate_vars%abm_lf_col — peak crop fire month (surface data); an integer in ELM, held exactly [month]
  DECLARE_DEVICE_VIEW(1DReal, annsum_counter) // ELM: cnstate_vars%annsum_counter_col — seconds since the last annual update [s]
  DECLARE_DEVICE_VIEW(1DReal, annavg_t2m) // ELM: cnstate_vars%annavg_t2m_col — annual average 2-m air temperature, from the patches [K]

  CNStateColumn() = default;
  CNStateColumn(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(fpg,                     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fpg_p,                   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fpi,                     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fpi_p,                   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fpi_vr,                  Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(fpi_p_vr,                Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(nfixation_prof,          Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(ndep_prof,               Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(pdep_prof,               Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(scalaravg,               Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(rf_decomp_cascade,       Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(pathfrac_decomp_cascade, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_adv_coef, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_diffus_coef, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(cropf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lfwt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fsr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lgdp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lgdp1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lpop, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(wtlf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(trotr1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(trotr2, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dtrotr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(lfc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(baf_crop, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(baf_peatf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fbac, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fbac1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(farea_burned, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(nfire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gdp_lf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(peatf_lf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(abm_lf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annsum_counter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_t2m, Array1DReal, n)
  }
};

// kELM-only: ELM keeps these in six global instances (col_cs, ..., col_pf) and cnstate_vars
/// The members ELM keeps once for the inundated (sat) and once for the
/// unsaturated (unsat) fraction of a column; the CH4 kernels take one record.
struct CH4VarsSat {
  DECLARE_DEVICE_VIEW(2DReal, conc_ch4) // ELM: ch4_vars%conc_ch4_sat_col, ch4_vars%conc_ch4_unsat_col — CH4 concentration [mol/m3 total] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, conc_o2) // ELM: ch4_vars%conc_o2_sat_col, ch4_vars%conc_o2_unsat_col — O2 concentration [mol/m3 total] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4_prod_depth) // ELM: ch4_vars%ch4_prod_depth_sat_col, ch4_vars%ch4_prod_depth_unsat_col — CH4 production [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4_oxid_depth) // ELM: ch4_vars%ch4_oxid_depth_sat_col, ch4_vars%ch4_oxid_depth_unsat_col — CH4 oxidation [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4_aere_depth) // ELM: ch4_vars%ch4_aere_depth_sat_col, ch4_vars%ch4_aere_depth_unsat_col — CH4 loss through aerenchyma and transpiration [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4_tran_depth) // ELM: ch4_vars%ch4_tran_depth_sat_col, ch4_vars%ch4_tran_depth_unsat_col — CH4 loss through transpiration [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4_ebul_depth) // ELM: ch4_vars%ch4_ebul_depth_sat_col, ch4_vars%ch4_ebul_depth_unsat_col — CH4 ebullition [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, o2_oxid_depth) // ELM: ch4_vars%o2_oxid_depth_sat_col, ch4_vars%o2_oxid_depth_unsat_col — O2 consumed by CH4 oxidation [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, o2_decomp_depth) // ELM: ch4_vars%o2_decomp_depth_sat_col, ch4_vars%o2_decomp_depth_unsat_col — O2 consumed by heterotrophic and root respiration and nitrification [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, o2_aere_depth) // ELM: ch4_vars%o2_aere_depth_sat_col, ch4_vars%o2_aere_depth_unsat_col — O2 gain through aerenchyma [mol/m3/s] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, o2stress) // ELM: ch4_vars%o2stress_sat_col, ch4_vars%o2stress_unsat_col — ratio of O2 available to O2 demand [-] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(2DReal, ch4stress) // ELM: ch4_vars%ch4stress_sat_col, ch4_vars%ch4stress_unsat_col — ratio of CH4 available to CH4 demand [-] (n, nlevgrnd)
  DECLARE_DEVICE_VIEW(1DReal, ch4_ebul_total) // ELM: ch4_vars%ch4_ebul_total_sat_col, ch4_vars%ch4_ebul_total_unsat_col — total CH4 ebullition [mol/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ch4_surf_aere) // ELM: ch4_vars%ch4_surf_aere_sat_col, ch4_vars%ch4_surf_aere_unsat_col — CH4 aerenchyma flux to the atmosphere [mol/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ch4_surf_ebul) // ELM: ch4_vars%ch4_surf_ebul_sat_col, ch4_vars%ch4_surf_ebul_unsat_col — CH4 ebullition flux to the atmosphere [mol/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ch4_surf_diff) // ELM: ch4_vars%ch4_surf_diff_sat_col, ch4_vars%ch4_surf_diff_unsat_col — CH4 diffusive flux to the atmosphere [mol/m2/s]

  CH4VarsSat() = default;
  explicit CH4VarsSat(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(conc_ch4, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(conc_o2, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_prod_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_oxid_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_aere_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_tran_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_ebul_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(o2_oxid_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(o2_decomp_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(o2_aere_depth, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(o2stress, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4stress, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_ebul_total, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_surf_aere, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_surf_ebul, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_surf_diff, Array1DReal, n)
  }
};

/// ELM: ch4_vars (column members) and the methane model's column state.
struct CH4Vars {
  CH4VarsSat sat;    // ELM: ch4_vars *_sat_col (inundated fraction)
  CH4VarsSat unsat;  // ELM: ch4_vars *_unsat_col (unsaturated fraction)
  DECLARE_DEVICE_VIEW(1DReal, finundated) // ELM: ch4_vars%finundated_col — fractional inundated area [-]
  DECLARE_DEVICE_VIEW(1DReal, finundated_lag) // ELM: ch4_vars%finundated_lag_col — time-lagged inundated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, fsat_bef) // ELM: ch4_vars%fsat_bef_col — inundated fraction of the previous step [-]
  DECLARE_DEVICE_VIEW(1DReal, qflx_surf_lag) // ELM: ch4_vars%qflx_surf_lag_col — time-lagged surface runoff [mm H2O/s]
  DECLARE_DEVICE_VIEW(1DReal, annsum_counter) // ELM: ch4_vars%annsum_counter_col — seconds since the last annual reset [s]
  DECLARE_DEVICE_VIEW(1DReal, tempavg_somhr) // ELM: ch4_vars%tempavg_somhr_col — running annual mean of SOM HR [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, annavg_somhr) // ELM: ch4_vars%annavg_somhr_col — annual mean of SOM HR [gC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, tempavg_finrw) // ELM: ch4_vars%tempavg_finrw_col — running annual HR-weighted inundated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, annavg_finrw) // ELM: ch4_vars%annavg_finrw_col — annual HR-weighted inundated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, sif) // ELM: ch4_vars%sif_col — seasonal inundation factor [-]
  DECLARE_DEVICE_VIEW(1DReal, totcolch4) // ELM: ch4_vars%totcolch4_col — total column CH4 [gC/m2]
  DECLARE_DEVICE_VIEW(1DReal, ch4_surf_flux_tot) // ELM: ch4_vars%ch4_surf_flux_tot_col — CH4 flux to the atmosphere [kgC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, ch4_dfsat_flux) // ELM: ch4_vars%ch4_dfsat_flux_col — CH4 flux to the atmosphere from a shrinking inundated fraction [kgC/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, zwt_ch4_unsat) // ELM: ch4_vars%zwt_ch4_unsat_col — depth of the water table for the unsaturated fraction [m]
  DECLARE_DEVICE_VIEW(1DReal, grnd_ch4_cond) // ELM: ch4_vars%grnd_ch4_cond_col — tracer conductance of the boundary layer (p2c) [m/s]
  DECLARE_DEVICE_VIEW(1DReal, f0) // ELM: ch4_vars%f0_col — maximum inundated fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, p3) // ELM: ch4_vars%p3_col — coefficient of qflx_surf_lag in finundated [s/mm]
  DECLARE_DEVICE_VIEW(1DReal, zwt0) // ELM: ch4_vars%zwt0_col — decay depth of finundated with the water table [m]
  DECLARE_DEVICE_VIEW(1DReal, pH) // ELM: ch4_vars%pH_col — soil pH [-]
  DECLARE_DEVICE_VIEW(2DReal, layer_sat_lag) // ELM: ch4_vars%layer_sat_lag_col — time-lagged saturation of a layer below the water table [-] (n, nlevgrnd)

  CH4Vars() = default;
  explicit CH4Vars(int n) : sat(n), unsat(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(finundated, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(finundated_lag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fsat_bef, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(qflx_surf_lag, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annsum_counter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempavg_somhr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_somhr, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(tempavg_finrw, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(annavg_finrw, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sif, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totcolch4, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_surf_flux_tot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(ch4_dfsat_flux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(zwt_ch4_unsat, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grnd_ch4_cond, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(f0, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(p3, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(zwt0, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pH, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(layer_sat_lag, Array2DReal, n, NLEVGRND)
  }
};

/// The biophysical state BGC reads that SP mode never needed (B7a): the
/// active layer (ELM ActiveLayerMod), the precipitation running means
/// (ELM accumulators PREC10, PREC60) and the day length (ELM DaylengthMod),
/// plus the soil and P statics the host seeds by name at init.
///
/// ELM holds prec10d/prec60d per topounit and dayl per gridcell; kELM has
/// one topounit per cell and keeps them per natural column, each column
/// computing its own cell's value, so every BGC-mode view stays in this
/// container and none is allocated in SP mode.
///
/// Real views start at spval, as every BGC view does, so an unseeded one
/// fails loudly: ELM's InitCold sets the active-layer state to 0 and
/// InitDaylength the day length, and kELM's cold start must too (B7e).
/// The layer indices start at 0, as ELM's do.
// kELM-only: one record for the B7a biophysics state ELM spreads over canopystate_vars, top_af and grc_pp
struct BgcBiophysColumn {
  // ELM ActiveLayerMod :: alt_calc. Indices are ELM's 1-based layer numbers (0 = none).
  DECLARE_DEVICE_VIEW(1DReal, alt)                  // ELM: canopystate_vars%alt_col — active layer thickness [m]
  DECLARE_DEVICE_VIEW(1DReal, altmax)               // ELM: canopystate_vars%altmax_col — this year's maximum [m]
  DECLARE_DEVICE_VIEW(1DReal, altmax_lastyear)      // ELM: canopystate_vars%altmax_lastyear_col — last year's maximum [m]
  DECLARE_DEVICE_VIEW(1DReal, altmax_ever)          // ELM: canopystate_vars%altmax_ever_col — maximum ever (0 in spinup) [m]
  DECLARE_DEVICE_VIEW(1DI4, alt_indx)               // ELM: canopystate_vars%alt_indx_col
  DECLARE_DEVICE_VIEW(1DI4, altmax_indx)            // ELM: canopystate_vars%altmax_indx_col
  DECLARE_DEVICE_VIEW(1DI4, altmax_lastyear_indx)   // ELM: canopystate_vars%altmax_lastyear_indx_col
  DECLARE_DEVICE_VIEW(1DI4, altmax_ever_indx)       // ELM: canopystate_vars%altmax_ever_indx_col
  // ELM accumulators (UpdateAccVars), of the column's topounit.
  DECLARE_DEVICE_VIEW(1DReal, prec10d)              // ELM: top_af%prec10d — 10-day running mean precipitation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, prec60d)              // ELM: top_af%prec60d — 60-day running mean precipitation [mm/s]
  // ELM DaylengthMod, of the column's gridcell.
  DECLARE_DEVICE_VIEW(1DReal, dayl)                 // ELM: grc_pp%dayl — day length [s]
  DECLARE_DEVICE_VIEW(1DReal, prev_dayl)            // ELM: grc_pp%prev_dayl — previous step's day length [s]
  // Statics, seeded by the host at init (surface data).
  DECLARE_DEVICE_VIEW(2DReal, bd)                   // ELM: soilstate_vars%bd_col — bulk density [kg/m3] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, cellorg)              // ELM: soilstate_vars%cellorg_col — organic matter [kg/m3] (n, NLEVGRND)
  DECLARE_DEVICE_VIEW(1DI4, isoilorder)             // ELM: cnstate_vars%isoilorder — soil order
  DECLARE_DEVICE_VIEW(1DReal, labp)                 // ELM: cnstate_vars%labp_col — labile P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, secp)                 // ELM: cnstate_vars%secp_col — secondary P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, occp)                 // ELM: cnstate_vars%occp_col — occluded P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, prip)                 // ELM: cnstate_vars%prip_col — primary P [gP/m2]
  DECLARE_DEVICE_VIEW(1DReal, wttopounit)           // ELM: col_pp%wttopounit — column weight in its topounit [-]

  BgcBiophysColumn() = default;
  explicit BgcBiophysColumn(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(alt, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(altmax, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(altmax_lastyear, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(altmax_ever, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_INT(alt_indx, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(altmax_indx, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(altmax_lastyear_indx, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_INT(altmax_ever_indx, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prec10d, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prec60d, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dayl, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prev_dayl, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(bd, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_SPVAL(cellorg, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_INT(isoilorder, Array1DI4, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(labp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(secp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(occp, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prip, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(wttopounit, Array1DReal, n)
  }
};

struct BgcColumnData {
  BgcDims dims;                  // kELM-only: the extents this container was allocated with
  ColCarbonState     cs;         // ELM: col_cs
  ColCarbonFlux      cf;         // ELM: col_cf
  ColNitrogenState   ns;         // ELM: col_ns
  ColNitrogenFlux    nf;         // ELM: col_nf
  ColPhosphorusState ps;         // ELM: col_ps
  ColPhosphorusFlux  pf;         // ELM: col_pf
  CNStateColumn      cnstate;    // ELM: cnstate_vars (column members)
  CH4Vars          ch4;        // ELM: ch4_vars (column members)
  BgcBiophysColumn biophys;    // kELM-only: B7a biophysics state and statics (see BgcBiophysColumn)

  BgcColumnData() = default;
  BgcColumnData(int numColumns, const BgcDims &d)
      : dims(d), cs(numColumns, d), cf(numColumns, d), ns(numColumns, d),
        nf(numColumns, d), ps(numColumns, d), pf(numColumns, d),
        cnstate(numColumns, d), ch4(numColumns), biophys(numColumns) {}
};

} // namespace KELM

#endif // KELM_BGC_COLUMN_DATA_H
