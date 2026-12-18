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

  ColCarbonState() = default;
  ColCarbonState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_som2c_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(rootc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leafc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstemc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fuelc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fuelc_crop, Array1DReal, n)
  }
};

/// col_ns: soil nitrogen pools.
// kELM-only: ELM column_nitrogen_state, split into base and N-only members
struct ColNitrogenState {
  ColElementState base;
  DECLARE_DEVICE_VIEW(2DReal, smin_nh4_vr)  // ELM: col_ns%smin_nh4_vr — soil mineral NH4 [gN/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, smin_no3_vr)  // ELM: col_ns%smin_no3_vr — soil mineral NO3 [gN/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, sminn_vr) // ELM: col_ns%sminn_vr — soil mineral N, NH4 + NO3 [gN/m3] (n, nlevdecomp_full)

  ColNitrogenState() = default;
  ColNitrogenState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_nh4_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_no3_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(sminn_vr, Array2DReal, n, d.nlevdecomp_full)
  }
};

/// col_ps: soil phosphorus pools.
// kELM-only: ELM column_phosphorus_state, split into base and P-only members
struct ColPhosphorusState {
  ColElementState base;
  DECLARE_DEVICE_VIEW(2DReal, solutionp_vr)  // ELM: col_ps%solutionp_vr — soil solution P [gP/m3] (n, nlevdecomp_full)

  ColPhosphorusState() = default;
  ColPhosphorusState(int n, const BgcDims &d) : base(n, d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(solutionp_vr, Array2DReal, n, d.nlevdecomp_full)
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
  }
};

/// col_pf: soil phosphorus fluxes.
// kELM-only: ELM column_phosphorus_flux, split into base and nutrient members
struct ColPhosphorusFlux {
  ColElementFlux base;
  ColNutrientFlux nutrient;

  ColPhosphorusFlux() = default;
  ColPhosphorusFlux(int n, const BgcDims &d) : base(n, d), nutrient(n, d) {}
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
struct BgcColumnData {
  BgcDims dims;                  // kELM-only: the extents this container was allocated with
  ColCarbonState     cs;         // ELM: col_cs
  ColCarbonFlux      cf;         // ELM: col_cf
  ColNitrogenState   ns;         // ELM: col_ns
  ColNitrogenFlux    nf;         // ELM: col_nf
  ColPhosphorusState ps;         // ELM: col_ps
  ColPhosphorusFlux  pf;         // ELM: col_pf
  CNStateColumn      cnstate;    // ELM: cnstate_vars (column members)

  BgcColumnData() = default;
  BgcColumnData(int numColumns, const BgcDims &d)
      : dims(d), cs(numColumns, d), cf(numColumns, d), ns(numColumns, d),
        nf(numColumns, d), ps(numColumns, d), pf(numColumns, d),
        cnstate(numColumns, d) {}
};

} // namespace KELM

#endif // KELM_BGC_COLUMN_DATA_H
