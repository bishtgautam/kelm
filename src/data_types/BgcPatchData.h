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

  VegCarbonState() = default;
  explicit VegCarbonState(int n) : base(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(xsmrpool, Array1DReal, n)
  }
};

/// veg_ns: plant nitrogen pools [gN/m2].
// kELM-only: ELM vegetation_nitrogen_state, split into base, nutrient and N-only members
struct VegNitrogenState {
  VegElementState base;
  VegNutrientState nutrient;
  DECLARE_DEVICE_VIEW(1DReal, benefit_pgpp_pleafc)  // ELM: veg_ns%benefit_pgpp_pleafc — partial GPP / partial leaf C (symbiotic N2 fixation)

  VegNitrogenState() = default;
  explicit VegNitrogenState(int n) : base(n), nutrient(n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(benefit_pgpp_pleafc, Array1DReal, n)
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
  }
};

// kELM-only: ELM keeps these in six global instances (veg_cs, ..., veg_pf) and cnstate_vars
struct BgcPatchData {
  VegCarbonState     cs;       // ELM: veg_cs
  VegCarbonFlux      cf;       // ELM: veg_cf
  VegNitrogenState   ns;       // ELM: veg_ns
  VegNitrogenFlux    nf;       // ELM: veg_nf
  VegPhosphorusState ps;       // ELM: veg_ps
  VegPhosphorusFlux  pf;       // ELM: veg_pf
  CNStatePatch       cnstate;  // ELM: cnstate_vars (patch members)

  BgcPatchData() = default;
  BgcPatchData(int numPatches, const BgcDims &d)
      : cs(numPatches), cf(numPatches), ns(numPatches), nf(numPatches),
        ps(numPatches), pf(numPatches), cnstate(numPatches, d) {}
};

} // namespace KELM

#endif // KELM_BGC_PATCH_DATA_H
