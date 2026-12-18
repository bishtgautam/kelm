#ifndef KELM_BGC_ELEMENT_DATA_H
#define KELM_BGC_ELEMENT_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// The C/N/P element base types (BGC plan §3a.2, decisions B-10 and R6a).
///
/// ELM keeps carbon, nitrogen and phosphorus in separate types whose members
/// are mostly the same quantity spelled with a different element letter
/// (veg_cs%leafc, veg_ns%leafn, veg_ps%leafp). kELM holds each such member
/// once, in a base struct shared by the three elements, under ELM's name with
/// the element letter removed (`leaf`). Members ELM has for N and P only go in
/// a nutrient struct. Each element's own record (BgcPatchData.h,
/// BgcColumnData.h) holds `base`, `nutrient` (N, P) and its element-only
/// members, so a kernel ELM writes three times is written once and takes the
/// base struct, which is the same type for C, N and P.
///
/// Every `// ELM:` comment lists all the ELM names a member stands for, so
/// grepping any of them finds it. Plain structs, composition only: no
/// inheritance, no templates.
///
/// The members are the ones the ported kernels use (B-9: hand-written, grown
/// with each kernel group; B3a member table, plans/archive). Views are
/// allocated with ELM's extents and filled with SPVAL, as ELM allocates them.
/// Indexed by natural patch or natural column; levels are slot j-1 for ELM
/// level j.

/// The decomposition extents a BGC container is allocated with. Runtime
/// values, from ELM's configuration. With use_vertsoilc (the configuration
/// kELM supports) ELM sets nlevdecomp = nlevsoi and nlevdecomp_full =
/// nlevgrnd (elm_varpar), so the two differ: each member keeps ELM's own.
// kELM-only: ELM keeps these as module variables of elm_varpar
struct BgcDims {
  int nlevdecomp = 0;                   // ELM: elm_varpar nlevdecomp
  int nlevdecomp_full = 0;              // ELM: elm_varpar nlevdecomp_full
  int ndecomp_pools = 0;                // ELM: elm_varpar ndecomp_pools
  int ndecomp_cascade_transitions = 0;  // ELM: elm_varpar ndecomp_cascade_transitions
};

// ─────────────────────────────────────────────────────────────────────────
// Patch (vegetation) members
// ─────────────────────────────────────────────────────────────────────────

/// Plant pools of one element [gC/m2, gN/m2 or gP/m2].
// kELM-only: one struct for ELM's vegetation_{carbon,nitrogen,phosphorus}_state
struct VegElementState {
  DECLARE_DEVICE_VIEW(1DReal, leaf)       // ELM: veg_cs%leafc, veg_ns%leafn, veg_ps%leafp — leaf pool
  DECLARE_DEVICE_VIEW(1DReal, froot)      // ELM: veg_cs%frootc, veg_ns%frootn, veg_ps%frootp — fine root pool
  DECLARE_DEVICE_VIEW(1DReal, livestem)   // ELM: veg_cs%livestemc, veg_ns%livestemn, veg_ps%livestemp — live stem pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot)  // ELM: veg_cs%livecrootc, veg_ns%livecrootn, veg_ps%livecrootp — live coarse root pool
  DECLARE_DEVICE_VIEW(1DReal, grain)      // ELM: veg_cs%grainc, veg_ns%grainn, veg_ps%grainp — grain pool (crop; 0 on non-crop patches)
  DECLARE_DEVICE_VIEW(1DReal, pool)       // ELM: veg_cs%cpool, veg_ns%npool, veg_ps%ppool — temporary plant pool (photosynthate C; available N, P)

  VegElementState() = default;
  explicit VegElementState(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grain,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool,      Array1DReal, n)
  }
};

/// Plant fluxes of one element [gC/m2/s, gN/m2/s or gP/m2/s].
// kELM-only: one struct for ELM's vegetation_{carbon,nitrogen,phosphorus}_flux
struct VegElementFlux {
  DECLARE_DEVICE_VIEW(1DReal, plant_alloc)                // ELM: veg_cf%plant_calloc, veg_nf%plant_nalloc, veg_pf%plant_palloc — total allocated flux
  DECLARE_DEVICE_VIEW(1DReal, pool_to_leaf)               // ELM: veg_cf%cpool_to_leafc, veg_nf%npool_to_leafn, veg_pf%ppool_to_leafp — allocation to leaf
  DECLARE_DEVICE_VIEW(1DReal, pool_to_leaf_storage)       // ELM: veg_cf%cpool_to_leafc_storage, veg_nf%npool_to_leafn_storage, veg_pf%ppool_to_leafp_storage — allocation to leaf storage
  DECLARE_DEVICE_VIEW(1DReal, pool_to_froot)              // ELM: veg_cf%cpool_to_frootc, veg_nf%npool_to_frootn, veg_pf%ppool_to_frootp — allocation to fine root
  DECLARE_DEVICE_VIEW(1DReal, pool_to_froot_storage)      // ELM: veg_cf%cpool_to_frootc_storage, veg_nf%npool_to_frootn_storage, veg_pf%ppool_to_frootp_storage — allocation to fine root storage
  DECLARE_DEVICE_VIEW(1DReal, pool_to_livestem)           // ELM: veg_cf%cpool_to_livestemc, veg_nf%npool_to_livestemn, veg_pf%ppool_to_livestemp — allocation to live stem
  DECLARE_DEVICE_VIEW(1DReal, pool_to_livestem_storage)   // ELM: veg_cf%cpool_to_livestemc_storage, veg_nf%npool_to_livestemn_storage, veg_pf%ppool_to_livestemp_storage — allocation to live stem storage
  DECLARE_DEVICE_VIEW(1DReal, pool_to_deadstem)           // ELM: veg_cf%cpool_to_deadstemc, veg_nf%npool_to_deadstemn, veg_pf%ppool_to_deadstemp — allocation to dead stem
  DECLARE_DEVICE_VIEW(1DReal, pool_to_deadstem_storage)   // ELM: veg_cf%cpool_to_deadstemc_storage, veg_nf%npool_to_deadstemn_storage, veg_pf%ppool_to_deadstemp_storage — allocation to dead stem storage
  DECLARE_DEVICE_VIEW(1DReal, pool_to_livecroot)          // ELM: veg_cf%cpool_to_livecrootc, veg_nf%npool_to_livecrootn, veg_pf%ppool_to_livecrootp — allocation to live coarse root
  DECLARE_DEVICE_VIEW(1DReal, pool_to_livecroot_storage)  // ELM: veg_cf%cpool_to_livecrootc_storage, veg_nf%npool_to_livecrootn_storage, veg_pf%ppool_to_livecrootp_storage — allocation to live coarse root storage
  DECLARE_DEVICE_VIEW(1DReal, pool_to_deadcroot)          // ELM: veg_cf%cpool_to_deadcrootc, veg_nf%npool_to_deadcrootn, veg_pf%ppool_to_deadcrootp — allocation to dead coarse root
  DECLARE_DEVICE_VIEW(1DReal, pool_to_deadcroot_storage)  // ELM: veg_cf%cpool_to_deadcrootc_storage, veg_nf%npool_to_deadcrootn_storage, veg_pf%ppool_to_deadcrootp_storage — allocation to dead coarse root storage

  VegElementFlux() = default;
  explicit VegElementFlux(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_alloc,               Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_leaf,              Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_leaf_storage,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_froot,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_froot_storage,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_livestem,          Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_livestem_storage,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_deadstem,          Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_deadstem_storage,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_livecroot,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_livecroot_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_deadcroot,         Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool_to_deadcroot_storage, Array1DReal, n)
  }
};

/// Plant pools ELM has for N and P only [gN/m2 or gP/m2].
// kELM-only: the N/P members of vegetation_{nitrogen,phosphorus}_state
struct VegNutrientState {
  DECLARE_DEVICE_VIEW(1DReal, retrans)  // ELM: veg_ns%retransn, veg_ps%retransp — plant pool of retranslocated nutrient

  VegNutrientState() = default;
  explicit VegNutrientState(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(retrans, Array1DReal, n)
  }
};

/// Plant fluxes ELM has for N and P only [gN/m2/s or gP/m2/s].
// kELM-only: the N/P members of vegetation_{nitrogen,phosphorus}_flux
struct VegNutrientFlux {
  DECLARE_DEVICE_VIEW(1DReal, plant_demand)     // ELM: veg_nf%plant_ndemand, veg_pf%plant_pdemand — demand to support initial GPP
  DECLARE_DEVICE_VIEW(1DReal, avail_retrans)    // ELM: veg_nf%avail_retransn, veg_pf%avail_retransp — flux available from the retranslocation pool
  DECLARE_DEVICE_VIEW(1DReal, retrans_to_pool)  // ELM: veg_nf%retransn_to_npool, veg_pf%retransp_to_ppool — deployment of retranslocated nutrient
  DECLARE_DEVICE_VIEW(1DReal, smin_to_pool)     // ELM: veg_nf%sminn_to_npool, veg_pf%sminp_to_ppool — deployment of soil mineral uptake

  VegNutrientFlux() = default;
  explicit VegNutrientFlux(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_demand,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(avail_retrans,   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(retrans_to_pool, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_to_pool,    Array1DReal, n)
  }
};

// ─────────────────────────────────────────────────────────────────────────
// Column (soil) members
// ─────────────────────────────────────────────────────────────────────────

/// Soil pools of one element [gC/m3, gN/m3 or gP/m3].
// kELM-only: one struct for ELM's column_{carbon,nitrogen,phosphorus}_state
struct ColElementState {
  DECLARE_DEVICE_VIEW(3DReal, decomp_pools_vr)  // ELM: col_cs%decomp_cpools_vr, col_ns%decomp_npools_vr, col_ps%decomp_ppools_vr — decomposing (litter, cwd, soil) pools (n, nlevdecomp_full, ndecomp_pools)

  ColElementState() = default;
  ColElementState(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
  }
};

/// Soil fluxes of one element [gC/m3/s, gN/m3/s or gP/m3/s].
// kELM-only: one struct for ELM's column_{carbon,nitrogen,phosphorus}_flux
struct ColElementFlux {
  DECLARE_DEVICE_VIEW(3DReal, decomp_cascade_transfer_vr)  // ELM: col_cf%decomp_cascade_ctransfer_vr, col_nf%decomp_cascade_ntransfer_vr, col_pf%decomp_cascade_ptransfer_vr — transfer along each decomposition cascade transition (n, nlevdecomp_full, ndecomp_cascade_transitions)

  ColElementFlux() = default;
  ColElementFlux(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_transfer_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
  }
};

/// Soil fluxes ELM has for N and P only [gN/m2/s or gP/m2/s; _vr: per m3].
// kELM-only: the N/P members of column_{nitrogen,phosphorus}_flux
struct ColNutrientFlux {
  DECLARE_DEVICE_VIEW(1DReal, dep_to_smin)                  // ELM: col_nf%ndep_to_sminn, col_pf%pdep_to_sminp — atmospheric deposition to soil mineral pool
  DECLARE_DEVICE_VIEW(1DReal, plant_demand)                 // ELM: col_nf%plant_ndemand, col_pf%plant_pdemand — plant demand to support initial GPP
  DECLARE_DEVICE_VIEW(2DReal, col_plant_demand_vr)          // ELM: col_nf%col_plant_ndemand_vr, col_pf%col_plant_pdemand_vr — plant demand by level (n, nlevdecomp)
  DECLARE_DEVICE_VIEW(3DReal, pmf_decomp_cascade)           // ELM: col_nf%pmnf_decomp_cascade, col_pf%pmpf_decomp_cascade — potential mineral flux per transition (n, nlevdecomp, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(1DReal, potential_immob)              // ELM: col_nf%potential_immob, col_pf%potential_immob_p — potential immobilization, vertically integrated
  DECLARE_DEVICE_VIEW(2DReal, potential_immob_vr)           // ELM: col_nf%potential_immob_vr, col_pf%potential_immob_p_vr — potential immobilization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, actual_immob)                 // ELM: col_nf%actual_immob, col_pf%actual_immob_p — actual immobilization, vertically integrated
  DECLARE_DEVICE_VIEW(2DReal, actual_immob_vr)              // ELM: col_nf%actual_immob_vr, col_pf%actual_immob_p_vr — actual immobilization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, smin_to_plant)                // ELM: col_nf%sminn_to_plant, col_pf%sminp_to_plant — plant uptake of soil mineral, vertically integrated
  DECLARE_DEVICE_VIEW(2DReal, smin_to_plant_vr)             // ELM: col_nf%sminn_to_plant_vr, col_pf%sminp_to_plant_vr — plant uptake of soil mineral (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, supplement_to_smin_vr)        // ELM: col_nf%supplement_to_sminn_vr, col_pf%supplement_to_sminp_vr — supplemental supply (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(3DReal, decomp_cascade_smin_flux_vr)  // ELM: col_nf%decomp_cascade_sminn_flux_vr, col_pf%decomp_cascade_sminp_flux_vr — mineral flux per transition (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(1DReal, gross_min)                    // ELM: col_nf%gross_nmin, col_pf%gross_pmin — gross mineralization, vertically integrated
  DECLARE_DEVICE_VIEW(2DReal, gross_min_vr)                 // ELM: col_nf%gross_nmin_vr, col_pf%gross_pmin_vr — gross mineralization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, net_min)                      // ELM: col_nf%net_nmin, col_pf%net_pmin — net mineralization, vertically integrated
  DECLARE_DEVICE_VIEW(2DReal, net_min_vr)                   // ELM: col_nf%net_nmin_vr, col_pf%net_pmin_vr — net mineralization (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, plant_uptake_flux)            // ELM: col_nf%plant_n_uptake_flux, col_pf%plant_p_uptake_flux — plant uptake, for the mass balance check

  ColNutrientFlux() = default;
  ColNutrientFlux(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(dep_to_smin,                 Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_demand,                Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(col_plant_demand_vr,         Array2DReal, n, d.nlevdecomp)
    ALLOCATE_DEVICE_VIEW_SPVAL(pmf_decomp_cascade,          Array3DReal, n, d.nlevdecomp, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(potential_immob,             Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(potential_immob_vr,          Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob,                Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(actual_immob_vr,             Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_to_plant,               Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_to_plant_vr,            Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(supplement_to_smin_vr,       Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_smin_flux_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(gross_min,                   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gross_min_vr,                Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(net_min,                     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(net_min_vr,                  Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_uptake_flux,           Array1DReal, n)
  }
};

} // namespace KELM

#endif // KELM_BGC_ELEMENT_DATA_H
