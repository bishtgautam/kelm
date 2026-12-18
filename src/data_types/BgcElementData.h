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
  DECLARE_DEVICE_VIEW(1DReal, leaf_storage) // ELM: veg_cs%leafc_storage, veg_ns%leafn_storage, veg_ps%leafp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, leaf_xfer) // ELM: veg_cs%leafc_xfer, veg_ns%leafn_xfer, veg_ps%leafp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, froot_storage) // ELM: veg_cs%frootc_storage, veg_ns%frootn_storage, veg_ps%frootp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, froot_xfer) // ELM: veg_cs%frootc_xfer, veg_ns%frootn_xfer, veg_ps%frootp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, livestem_storage) // ELM: veg_cs%livestemc_storage, veg_ns%livestemn_storage, veg_ps%livestemp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, livestem_xfer) // ELM: veg_cs%livestemc_xfer, veg_ns%livestemn_xfer, veg_ps%livestemp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, deadstem) // ELM: veg_cs%deadstemc, veg_ns%deadstemn, veg_ps%deadstemp — dead stem pool
  DECLARE_DEVICE_VIEW(1DReal, deadstem_storage) // ELM: veg_cs%deadstemc_storage, veg_ns%deadstemn_storage, veg_ps%deadstemp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, deadstem_xfer) // ELM: veg_cs%deadstemc_xfer, veg_ns%deadstemn_xfer, veg_ps%deadstemp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot_storage) // ELM: veg_cs%livecrootc_storage, veg_ns%livecrootn_storage, veg_ps%livecrootp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot_xfer) // ELM: veg_cs%livecrootc_xfer, veg_ns%livecrootn_xfer, veg_ps%livecrootp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, deadcroot) // ELM: veg_cs%deadcrootc, veg_ns%deadcrootn, veg_ps%deadcrootp — dead coarse root pool
  DECLARE_DEVICE_VIEW(1DReal, deadcroot_storage) // ELM: veg_cs%deadcrootc_storage, veg_ns%deadcrootn_storage, veg_ps%deadcrootp_storage — storage pool
  DECLARE_DEVICE_VIEW(1DReal, deadcroot_xfer) // ELM: veg_cs%deadcrootc_xfer, veg_ns%deadcrootn_xfer, veg_ps%deadcrootp_xfer — transfer pool
  DECLARE_DEVICE_VIEW(1DReal, totveg) // ELM: veg_cs%totvegc, veg_ns%totvegn, veg_ps%totvegp — total vegetation (summary) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, dispveg) // ELM: veg_cs%dispvegc, veg_ns%dispvegn, veg_ps%dispvegp — displayed vegetation (summary) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, storveg) // ELM: veg_cs%storvegc, veg_ns%storvegn, veg_ps%storvegp — stored vegetation (summary) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totpft) // ELM: veg_cs%totpftc, veg_ns%totpftn, veg_ps%totpftp — total patch-level (summary) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, trunc) // ELM: veg_cs%ctrunc, veg_ns%ntrunc, veg_ps%ptrunc — sink for truncation by PrecisionControl [g/m2]

  VegElementState() = default;
  explicit VegElementState(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem,  Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(grain,     Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(pool,      Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstem_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstem_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadcroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadcroot_storage, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadcroot_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totveg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dispveg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(storveg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totpft, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(trunc, Array1DReal, n)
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
  DECLARE_DEVICE_VIEW(1DReal, leaf_xfer_to_leaf) // ELM: veg_cf%leafc_xfer_to_leafc, veg_nf%leafn_xfer_to_leafn, veg_pf%leafp_xfer_to_leafp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, froot_xfer_to_froot) // ELM: veg_cf%frootc_xfer_to_frootc, veg_nf%frootn_xfer_to_frootn, veg_pf%frootp_xfer_to_frootp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, livestem_xfer_to_livestem) // ELM: veg_cf%livestemc_xfer_to_livestemc, veg_nf%livestemn_xfer_to_livestemn, veg_pf%livestemp_xfer_to_livestemp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, deadstem_xfer_to_deadstem) // ELM: veg_cf%deadstemc_xfer_to_deadstemc, veg_nf%deadstemn_xfer_to_deadstemn, veg_pf%deadstemp_xfer_to_deadstemp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot_xfer_to_livecroot) // ELM: veg_cf%livecrootc_xfer_to_livecrootc, veg_nf%livecrootn_xfer_to_livecrootn, veg_pf%livecrootp_xfer_to_livecrootp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, deadcroot_xfer_to_deadcroot) // ELM: veg_cf%deadcrootc_xfer_to_deadcrootc, veg_nf%deadcrootn_xfer_to_deadcrootn, veg_pf%deadcrootp_xfer_to_deadcrootp — transfer pool to display pool
  DECLARE_DEVICE_VIEW(1DReal, leaf_storage_to_xfer) // ELM: veg_cf%leafc_storage_to_xfer, veg_nf%leafn_storage_to_xfer, veg_pf%leafp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, froot_storage_to_xfer) // ELM: veg_cf%frootc_storage_to_xfer, veg_nf%frootn_storage_to_xfer, veg_pf%frootp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, livestem_storage_to_xfer) // ELM: veg_cf%livestemc_storage_to_xfer, veg_nf%livestemn_storage_to_xfer, veg_pf%livestemp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, deadstem_storage_to_xfer) // ELM: veg_cf%deadstemc_storage_to_xfer, veg_nf%deadstemn_storage_to_xfer, veg_pf%deadstemp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot_storage_to_xfer) // ELM: veg_cf%livecrootc_storage_to_xfer, veg_nf%livecrootn_storage_to_xfer, veg_pf%livecrootp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, deadcroot_storage_to_xfer) // ELM: veg_cf%deadcrootc_storage_to_xfer, veg_nf%deadcrootn_storage_to_xfer, veg_pf%deadcrootp_storage_to_xfer — storage pool to transfer pool
  DECLARE_DEVICE_VIEW(1DReal, leaf_to_litter) // ELM: veg_cf%leafc_to_litter, veg_nf%leafn_to_litter, veg_pf%leafp_to_litter — leaf litterfall
  DECLARE_DEVICE_VIEW(1DReal, froot_to_litter) // ELM: veg_cf%frootc_to_litter, veg_nf%frootn_to_litter, veg_pf%frootp_to_litter — fine root litterfall
  DECLARE_DEVICE_VIEW(1DReal, livestem_to_deadstem) // ELM: veg_cf%livestemc_to_deadstemc, veg_nf%livestemn_to_deadstemn, veg_pf%livestemp_to_deadstemp — live wood turnover, stem
  DECLARE_DEVICE_VIEW(1DReal, livecroot_to_deadcroot) // ELM: veg_cf%livecrootc_to_deadcrootc, veg_nf%livecrootn_to_deadcrootn, veg_pf%livecrootp_to_deadcrootp — live wood turnover, coarse root
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_to_litter) // ELM: veg_cf%m_leafc_to_litter, veg_nf%m_leafn_to_litter, veg_pf%m_leafp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_to_litter) // ELM: veg_cf%m_frootc_to_litter, veg_nf%m_frootn_to_litter, veg_pf%m_frootp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_to_litter) // ELM: veg_cf%m_livestemc_to_litter, veg_nf%m_livestemn_to_litter, veg_pf%m_livestemp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_to_litter) // ELM: veg_cf%m_deadstemc_to_litter, veg_nf%m_deadstemn_to_litter, veg_pf%m_deadstemp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_to_litter) // ELM: veg_cf%m_livecrootc_to_litter, veg_nf%m_livecrootn_to_litter, veg_pf%m_livecrootp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_to_litter) // ELM: veg_cf%m_deadcrootc_to_litter, veg_nf%m_deadcrootn_to_litter, veg_pf%m_deadcrootp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_storage_to_litter) // ELM: veg_cf%m_leafc_storage_to_litter, veg_nf%m_leafn_storage_to_litter, veg_pf%m_leafp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_storage_to_litter) // ELM: veg_cf%m_frootc_storage_to_litter, veg_nf%m_frootn_storage_to_litter, veg_pf%m_frootp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_storage_to_litter) // ELM: veg_cf%m_livestemc_storage_to_litter, veg_nf%m_livestemn_storage_to_litter, veg_pf%m_livestemp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_storage_to_litter) // ELM: veg_cf%m_deadstemc_storage_to_litter, veg_nf%m_deadstemn_storage_to_litter, veg_pf%m_deadstemp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_storage_to_litter) // ELM: veg_cf%m_livecrootc_storage_to_litter, veg_nf%m_livecrootn_storage_to_litter, veg_pf%m_livecrootp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_storage_to_litter) // ELM: veg_cf%m_deadcrootc_storage_to_litter, veg_nf%m_deadcrootn_storage_to_litter, veg_pf%m_deadcrootp_storage_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_xfer_to_litter) // ELM: veg_cf%m_leafc_xfer_to_litter, veg_nf%m_leafn_xfer_to_litter, veg_pf%m_leafp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_xfer_to_litter) // ELM: veg_cf%m_frootc_xfer_to_litter, veg_nf%m_frootn_xfer_to_litter, veg_pf%m_frootp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_xfer_to_litter) // ELM: veg_cf%m_livestemc_xfer_to_litter, veg_nf%m_livestemn_xfer_to_litter, veg_pf%m_livestemp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_xfer_to_litter) // ELM: veg_cf%m_deadstemc_xfer_to_litter, veg_nf%m_deadstemn_xfer_to_litter, veg_pf%m_deadstemp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_xfer_to_litter) // ELM: veg_cf%m_livecrootc_xfer_to_litter, veg_nf%m_livecrootn_xfer_to_litter, veg_pf%m_livecrootp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_xfer_to_litter) // ELM: veg_cf%m_deadcrootc_xfer_to_litter, veg_nf%m_deadcrootn_xfer_to_litter, veg_pf%m_deadcrootp_xfer_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_pool_to_litter) // ELM: veg_cf%m_cpool_to_litter, veg_nf%m_npool_to_litter, veg_pf%m_ppool_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_to_fire) // ELM: veg_cf%m_leafc_to_fire, veg_nf%m_leafn_to_fire, veg_pf%m_leafp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_to_litter_fire) // ELM: veg_cf%m_leafc_to_litter_fire, veg_nf%m_leafn_to_litter_fire, veg_pf%m_leafp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_storage_to_fire) // ELM: veg_cf%m_leafc_storage_to_fire, veg_nf%m_leafn_storage_to_fire, veg_pf%m_leafp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_storage_to_litter_fire) // ELM: veg_cf%m_leafc_storage_to_litter_fire, veg_nf%m_leafn_storage_to_litter_fire, veg_pf%m_leafp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_xfer_to_fire) // ELM: veg_cf%m_leafc_xfer_to_fire, veg_nf%m_leafn_xfer_to_fire, veg_pf%m_leafp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_leaf_xfer_to_litter_fire) // ELM: veg_cf%m_leafc_xfer_to_litter_fire, veg_nf%m_leafn_xfer_to_litter_fire, veg_pf%m_leafp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_to_fire) // ELM: veg_cf%m_frootc_to_fire, veg_nf%m_frootn_to_fire, veg_pf%m_frootp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_to_litter_fire) // ELM: veg_cf%m_frootc_to_litter_fire, veg_nf%m_frootn_to_litter_fire, veg_pf%m_frootp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_storage_to_fire) // ELM: veg_cf%m_frootc_storage_to_fire, veg_nf%m_frootn_storage_to_fire, veg_pf%m_frootp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_storage_to_litter_fire) // ELM: veg_cf%m_frootc_storage_to_litter_fire, veg_nf%m_frootn_storage_to_litter_fire, veg_pf%m_frootp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_xfer_to_fire) // ELM: veg_cf%m_frootc_xfer_to_fire, veg_nf%m_frootn_xfer_to_fire, veg_pf%m_frootp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_froot_xfer_to_litter_fire) // ELM: veg_cf%m_frootc_xfer_to_litter_fire, veg_nf%m_frootn_xfer_to_litter_fire, veg_pf%m_frootp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_to_fire) // ELM: veg_cf%m_livestemc_to_fire, veg_nf%m_livestemn_to_fire, veg_pf%m_livestemp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_to_litter_fire) // ELM: veg_cf%m_livestemc_to_litter_fire, veg_nf%m_livestemn_to_litter_fire, veg_pf%m_livestemp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_storage_to_fire) // ELM: veg_cf%m_livestemc_storage_to_fire, veg_nf%m_livestemn_storage_to_fire, veg_pf%m_livestemp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_storage_to_litter_fire) // ELM: veg_cf%m_livestemc_storage_to_litter_fire, veg_nf%m_livestemn_storage_to_litter_fire, veg_pf%m_livestemp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_xfer_to_fire) // ELM: veg_cf%m_livestemc_xfer_to_fire, veg_nf%m_livestemn_xfer_to_fire, veg_pf%m_livestemp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_xfer_to_litter_fire) // ELM: veg_cf%m_livestemc_xfer_to_litter_fire, veg_nf%m_livestemn_xfer_to_litter_fire, veg_pf%m_livestemp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_to_fire) // ELM: veg_cf%m_deadstemc_to_fire, veg_nf%m_deadstemn_to_fire, veg_pf%m_deadstemp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_to_litter_fire) // ELM: veg_cf%m_deadstemc_to_litter_fire, veg_nf%m_deadstemn_to_litter_fire, veg_pf%m_deadstemp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_storage_to_fire) // ELM: veg_cf%m_deadstemc_storage_to_fire, veg_nf%m_deadstemn_storage_to_fire, veg_pf%m_deadstemp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_storage_to_litter_fire) // ELM: veg_cf%m_deadstemc_storage_to_litter_fire, veg_nf%m_deadstemn_storage_to_litter_fire, veg_pf%m_deadstemp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_xfer_to_fire) // ELM: veg_cf%m_deadstemc_xfer_to_fire, veg_nf%m_deadstemn_xfer_to_fire, veg_pf%m_deadstemp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadstem_xfer_to_litter_fire) // ELM: veg_cf%m_deadstemc_xfer_to_litter_fire, veg_nf%m_deadstemn_xfer_to_litter_fire, veg_pf%m_deadstemp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_to_fire) // ELM: veg_cf%m_livecrootc_to_fire, veg_nf%m_livecrootn_to_fire, veg_pf%m_livecrootp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_to_litter_fire) // ELM: veg_cf%m_livecrootc_to_litter_fire, veg_nf%m_livecrootn_to_litter_fire, veg_pf%m_livecrootp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_storage_to_fire) // ELM: veg_cf%m_livecrootc_storage_to_fire, veg_nf%m_livecrootn_storage_to_fire, veg_pf%m_livecrootp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_storage_to_litter_fire) // ELM: veg_cf%m_livecrootc_storage_to_litter_fire, veg_nf%m_livecrootn_storage_to_litter_fire, veg_pf%m_livecrootp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_xfer_to_fire) // ELM: veg_cf%m_livecrootc_xfer_to_fire, veg_nf%m_livecrootn_xfer_to_fire, veg_pf%m_livecrootp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_xfer_to_litter_fire) // ELM: veg_cf%m_livecrootc_xfer_to_litter_fire, veg_nf%m_livecrootn_xfer_to_litter_fire, veg_pf%m_livecrootp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_to_fire) // ELM: veg_cf%m_deadcrootc_to_fire, veg_nf%m_deadcrootn_to_fire, veg_pf%m_deadcrootp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_to_litter_fire) // ELM: veg_cf%m_deadcrootc_to_litter_fire, veg_nf%m_deadcrootn_to_litter_fire, veg_pf%m_deadcrootp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_storage_to_fire) // ELM: veg_cf%m_deadcrootc_storage_to_fire, veg_nf%m_deadcrootn_storage_to_fire, veg_pf%m_deadcrootp_storage_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_storage_to_litter_fire) // ELM: veg_cf%m_deadcrootc_storage_to_litter_fire, veg_nf%m_deadcrootn_storage_to_litter_fire, veg_pf%m_deadcrootp_storage_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_xfer_to_fire) // ELM: veg_cf%m_deadcrootc_xfer_to_fire, veg_nf%m_deadcrootn_xfer_to_fire, veg_pf%m_deadcrootp_xfer_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_deadcroot_xfer_to_litter_fire) // ELM: veg_cf%m_deadcrootc_xfer_to_litter_fire, veg_nf%m_deadcrootn_xfer_to_litter_fire, veg_pf%m_deadcrootp_xfer_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_pool_to_fire) // ELM: veg_cf%m_cpool_to_fire, veg_nf%m_npool_to_fire, veg_pf%m_ppool_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_pool_to_litter_fire) // ELM: veg_cf%m_cpool_to_litter_fire, veg_nf%m_npool_to_litter_fire, veg_pf%m_ppool_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livestem_to_deadstem_fire) // ELM: veg_cf%m_livestemc_to_deadstemc_fire, veg_nf%m_livestemn_to_deadstemn_fire, veg_pf%m_livestemp_to_deadstemp_fire — fire: live stem to dead stem [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_livecroot_to_deadcroot_fire) // ELM: veg_cf%m_livecrootc_to_deadcrootc_fire, veg_nf%m_livecrootn_to_deadcrootn_fire, veg_pf%m_livecrootp_to_deadcrootp_fire — fire: live coarse root to dead coarse root [g/m2/s]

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
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_xfer_to_leaf, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_xfer_to_froot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_xfer_to_livestem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstem_xfer_to_deadstem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_xfer_to_livecroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadcroot_xfer_to_deadcroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadstem_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deadcroot_storage_to_xfer, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(froot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_to_deadstem, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_to_deadcroot, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_storage_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_xfer_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_pool_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_leaf_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_froot_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadstem_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_storage_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_storage_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_xfer_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_deadcroot_xfer_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_pool_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_pool_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livestem_to_deadstem_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_livecroot_to_deadcroot_fire, Array1DReal, n)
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
  DECLARE_DEVICE_VIEW(1DReal, leaf_to_retrans) // ELM: veg_nf%leafn_to_retransn, veg_pf%leafp_to_retransp — leaf nutrient to the retranslocation pool
  DECLARE_DEVICE_VIEW(1DReal, livestem_to_retrans) // ELM: veg_nf%livestemn_to_retransn, veg_pf%livestemp_to_retransp — live stem nutrient to the retranslocation pool
  DECLARE_DEVICE_VIEW(1DReal, livecroot_to_retrans) // ELM: veg_nf%livecrootn_to_retransn, veg_pf%livecrootp_to_retransp — live coarse root nutrient to the retranslocation pool
  DECLARE_DEVICE_VIEW(1DReal, m_retrans_to_litter) // ELM: veg_nf%m_retransn_to_litter, veg_pf%m_retransp_to_litter — gap mortality [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_retrans_to_fire) // ELM: veg_nf%m_retransn_to_fire, veg_pf%m_retransp_to_fire — fire loss to the atmosphere [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, m_retrans_to_litter_fire) // ELM: veg_nf%m_retransn_to_litter_fire, veg_pf%m_retransp_to_litter_fire — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, deploy) // ELM: veg_nf%ndeploy, veg_pf%pdeploy — total nutrient deployed to new growth [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fire_loss) // ELM: veg_nf%fire_nloss, veg_pf%fire_ploss — total patch-level fire loss [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, gap_loss_litter) // ELM: veg_nf%gap_nloss_litter, veg_pf%gap_ploss_litter — gap mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fire_loss_litter) // ELM: veg_nf%fire_nloss_litter, veg_pf%fire_ploss_litter — fire mortality to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, sen_loss_litter) // ELM: veg_nf%sen_nloss_litter, veg_pf%sen_ploss_litter — senescence to litter [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, supplement_to_plant) // ELM: veg_nf%supplement_to_plantn, veg_pf%supplement_to_plantp — supplemental uptake by the plant [g/m2/s]

  VegNutrientFlux() = default;
  explicit VegNutrientFlux(int n) {
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_demand,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(avail_retrans,   Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(retrans_to_pool, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(smin_to_pool,    Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(leaf_to_retrans, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livestem_to_retrans, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(livecroot_to_retrans, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_retrans_to_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_retrans_to_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_retrans_to_litter_fire, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(deploy, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(gap_loss_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_loss_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(sen_loss_litter, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(supplement_to_plant, Array1DReal, n)
  }
};

// ─────────────────────────────────────────────────────────────────────────
// Column (soil) members
// ─────────────────────────────────────────────────────────────────────────

/// Soil pools of one element [gC/m3, gN/m3 or gP/m3].
// kELM-only: one struct for ELM's column_{carbon,nitrogen,phosphorus}_state
struct ColElementState {
  DECLARE_DEVICE_VIEW(3DReal, decomp_pools_vr)  // ELM: col_cs%decomp_cpools_vr, col_ns%decomp_npools_vr, col_ps%decomp_ppools_vr — decomposing (litter, cwd, soil) pools (n, nlevdecomp_full, ndecomp_pools)
  DECLARE_DEVICE_VIEW(1DReal, prod10) // ELM: col_cs%prod10c, col_ns%prod10n, col_ps%prod10p — 10-year wood/crop product pool [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, prod100) // ELM: col_cs%prod100c, col_ns%prod100n, col_ps%prod100p — 100-year wood/crop product pool [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, prod1) // ELM: col_cs%prod1c, col_ns%prod1n, col_ps%prod1p — 1-year wood/crop product pool [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totveg) // ELM: col_cs%totvegc, col_ns%totvegn, col_ps%totvegp — total vegetation (p2c) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totlit) // ELM: col_cs%totlitc, col_ns%totlitn, col_ps%totlitp — total litter [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totsom) // ELM: col_cs%totsomc, col_ns%totsomn, col_ps%totsomp — total soil organic matter [g/m2]
  DECLARE_DEVICE_VIEW(2DReal, decomp_pools) // ELM: col_cs%decomp_cpools, col_ns%decomp_npools, col_ps%decomp_ppools — decomposing pools, vertically integrated [g/m2] (n, ndecomp_pools)
  DECLARE_DEVICE_VIEW(2DReal, decomp_pools_1m) // ELM: col_cs%decomp_cpools_1m, col_ns%decomp_npools_1m, col_ps%decomp_ppools_1m — decomposing pools to 1 m [g/m2] (n, ndecomp_pools)
  DECLARE_DEVICE_VIEW(1DReal, totlit_1m) // ELM: col_cs%totlitc_1m, col_ns%totlitn_1m, col_ps%totlitp_1m — total litter to 1 m [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totsom_1m) // ELM: col_cs%totsomc_1m, col_ns%totsomn_1m, col_ps%totsomp_1m — total soil organic matter to 1 m [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, cwd) // ELM: col_cs%cwdc, col_ns%cwdn, col_ps%cwdp — coarse woody debris [g/m2]
  DECLARE_DEVICE_VIEW(2DReal, trunc_vr) // ELM: col_cs%ctrunc_vr, col_ns%ntrunc_vr, col_ps%ptrunc_vr — sink for truncation by PrecisionControl [g/m3] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, trunc) // ELM: col_cs%ctrunc, col_ns%ntrunc, col_ps%ptrunc — truncation sink, vertically integrated [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totpft) // ELM: col_cs%totpftc, col_ns%totpftn, col_ps%totpftp — total patch-level (p2c) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totecosys) // ELM: col_cs%totecosysc, col_ns%totecosysn, col_ps%totecosysp — total ecosystem, excluding the truncation sink [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, totcol) // ELM: col_cs%totcolc, col_ns%totcoln, col_ps%totcolp — total column, including the truncation sink [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, begb) // ELM: col_cs%begcb, col_ns%begnb, col_ps%begpb — column total at the start of the step (balance check) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, endb) // ELM: col_cs%endcb, col_ns%endnb, col_ps%endpb — column total at the end of the step (balance check) [g/m2]
  DECLARE_DEVICE_VIEW(1DReal, errb) // ELM: col_cs%errcb, col_ns%errnb, col_ps%errpb — balance error of the step [g/m2]

  ColElementState() = default;
  ColElementState(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod10, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod100, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod1, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totveg, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totlit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totsom, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools, Array2DReal, n, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_1m, Array2DReal, n, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(totlit_1m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totsom_1m, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(cwd, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(trunc_vr, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(trunc, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totpft, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totecosys, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(totcol, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(begb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(endb, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(errb, Array1DReal, n)
  }
};

/// Soil fluxes of one element [gC/m3/s, gN/m3/s or gP/m3/s].
// kELM-only: one struct for ELM's column_{carbon,nitrogen,phosphorus}_flux
struct ColElementFlux {
  DECLARE_DEVICE_VIEW(3DReal, decomp_cascade_transfer_vr)  // ELM: col_cf%decomp_cascade_ctransfer_vr, col_nf%decomp_cascade_ntransfer_vr, col_pf%decomp_cascade_ptransfer_vr — transfer along each decomposition cascade transition (n, nlevdecomp_full, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(2DReal, phenology_to_litr_met) // ELM: col_cf%phenology_c_to_litr_met_c, col_nf%phenology_n_to_litr_met_n, col_pf%phenology_p_to_litr_met_p — phenological litterfall to metabolic litter (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, phenology_to_litr_cel) // ELM: col_cf%phenology_c_to_litr_cel_c, col_nf%phenology_n_to_litr_cel_n, col_pf%phenology_p_to_litr_cel_p — phenological litterfall to cellulose litter (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, phenology_to_litr_lig) // ELM: col_cf%phenology_c_to_litr_lig_c, col_nf%phenology_n_to_litr_lig_n, col_pf%phenology_p_to_litr_lig_p — phenological litterfall to lignin litter (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(3DReal, decomp_pools_sourcesink) // ELM: col_cf%decomp_cpools_sourcesink, col_nf%decomp_npools_sourcesink, col_pf%decomp_ppools_sourcesink — change in decomposing pools this step [g/m3] (n, nlevdecomp_full, ndecomp_pools)
  DECLARE_DEVICE_VIEW(3DReal, decomp_pools_transport_tendency) // ELM: col_cf%decomp_cpools_transport_tendency, col_nf%decomp_npools_transport_tendency, col_pf%decomp_ppools_transport_tendency — vertical transport tendency of the decomposing pools [g/m3/s] (n, nlevdecomp_full, ndecomp_pools)
  DECLARE_DEVICE_VIEW(2DReal, gap_mortality_to_litr_met) // ELM: col_cf%gap_mortality_c_to_litr_met_c, col_nf%gap_mortality_n_to_litr_met_n, col_pf%gap_mortality_p_to_litr_met_p — gap mortality to litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, gap_mortality_to_litr_cel) // ELM: col_cf%gap_mortality_c_to_litr_cel_c, col_nf%gap_mortality_n_to_litr_cel_n, col_pf%gap_mortality_p_to_litr_cel_p — gap mortality to litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, gap_mortality_to_litr_lig) // ELM: col_cf%gap_mortality_c_to_litr_lig_c, col_nf%gap_mortality_n_to_litr_lig_n, col_pf%gap_mortality_p_to_litr_lig_p — gap mortality to litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, gap_mortality_to_cwd) // ELM: col_cf%gap_mortality_c_to_cwdc, col_nf%gap_mortality_n_to_cwdn, col_pf%gap_mortality_p_to_cwdp — gap mortality to coarse woody debris [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(1DReal, prod10_loss) // ELM: col_cf%prod10c_loss, col_nf%prod10n_loss, col_pf%prod10p_loss — decay of the 10-year product pool [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, prod100_loss) // ELM: col_cf%prod100c_loss, col_nf%prod100n_loss, col_pf%prod100p_loss — decay of the 100-year product pool [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, prod1_loss) // ELM: col_cf%prod1c_loss, col_nf%prod1n_loss, col_pf%prod1p_loss — decay of the 1-year product pool [g/m2/s]
  DECLARE_DEVICE_VIEW(2DReal, fire_mortality_to_cwd) // ELM: col_cf%fire_mortality_c_to_cwdc, col_nf%fire_mortality_n_to_cwdn, col_pf%fire_mortality_p_to_cwdp — fire mortality to coarse woody debris [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, m_to_litr_met_fire) // ELM: col_cf%m_c_to_litr_met_fire, col_nf%m_n_to_litr_met_fire, col_pf%m_p_to_litr_met_fire — fire mortality to met litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, m_to_litr_cel_fire) // ELM: col_cf%m_c_to_litr_cel_fire, col_nf%m_n_to_litr_cel_fire, col_pf%m_p_to_litr_cel_fire — fire mortality to cel litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(2DReal, m_to_litr_lig_fire) // ELM: col_cf%m_c_to_litr_lig_fire, col_nf%m_n_to_litr_lig_fire, col_pf%m_p_to_litr_lig_fire — fire mortality to lig litter [g/m3/s] (n, nlevdecomp_full)
  DECLARE_DEVICE_VIEW(3DReal, m_decomp_pools_to_fire_vr) // ELM: col_cf%m_decomp_cpools_to_fire_vr, col_nf%m_decomp_npools_to_fire_vr, col_pf%m_decomp_ppools_to_fire_vr — decomposing pools burned [g/m3/s] (n, nlevdecomp_full, ndecomp_pools)
  DECLARE_DEVICE_VIEW(2DReal, decomp_cascade_transfer) // ELM: col_cf%decomp_cascade_ctransfer, col_nf%decomp_cascade_ntransfer, col_pf%decomp_cascade_ptransfer — transfer along each cascade transition, vertically integrated [g/m2/s] (n, ndecomp_cascade_transitions)
  DECLARE_DEVICE_VIEW(2DReal, m_decomp_pools_to_fire) // ELM: col_cf%m_decomp_cpools_to_fire, col_nf%m_decomp_npools_to_fire, col_pf%m_decomp_ppools_to_fire — decomposing pools burned, vertically integrated [g/m2/s] (n, ndecomp_pools)
  DECLARE_DEVICE_VIEW(2DReal, decomp_pools_leached) // ELM: col_cf%decomp_cpools_leached, col_nf%decomp_npools_leached, col_pf%decomp_ppools_leached — vertically integrated transport tendency (the leaching loss) [g/m2/s] (n, ndecomp_pools)
  DECLARE_DEVICE_VIEW(1DReal, som_leached) // ELM: col_cf%som_c_leached, col_nf%som_n_leached, col_pf%som_p_leached — total SOM leaching [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, som_erode) // ELM: col_cf%somc_erode, col_nf%somn_erode, col_pf%somp_erode — SOM erosion (0: no erosion) [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, som_deposit) // ELM: col_cf%somc_deposit, col_nf%somn_deposit, col_pf%somp_deposit — SOM deposition (0: no erosion) [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, som_yield) // ELM: col_cf%somc_yield, col_nf%somn_yield, col_pf%somp_yield — SOM yield (0: no erosion) [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fire_loss_p2c) // ELM: col_cf%fire_closs_p2c, col_nf%fire_nloss_p2c, col_pf%fire_ploss_p2c — patch-level fire loss (p2c) [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, fire_loss) // ELM: col_cf%fire_closs, col_nf%fire_nloss, col_pf%fire_ploss — total column-level fire loss [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, dwt_conv_flux) // ELM: col_cf%dwt_conv_cflux, col_nf%dwt_conv_nflux, col_pf%dwt_conv_pflux — land-cover conversion flux [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, dwt_loss) // ELM: col_cf%dwt_closs, col_nf%dwt_nloss, col_pf%dwt_ploss — land-cover change loss [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, product_loss) // ELM: col_cf%product_closs, col_nf%product_nloss, col_pf%product_ploss — decay of the product pools [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, plant_to_litter_flux) // ELM: col_cf%plant_to_litter_cflux, col_nf%plant_to_litter_nflux, col_pf%plant_to_litter_pflux — plant to litter, vertically integrated [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, plant_to_cwd_flux) // ELM: col_cf%plant_to_cwd_cflux, col_nf%plant_to_cwd_nflux, col_pf%plant_to_cwd_pflux — plant to CWD, vertically integrated [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, inputs) // ELM: col_cf%cinputs, col_nf%ninputs, col_pf%pinputs — column inputs (balance check) [g/m2/s]
  DECLARE_DEVICE_VIEW(1DReal, outputs) // ELM: col_cf%coutputs, col_nf%noutputs, col_pf%poutputs — column outputs (balance check) [g/m2/s]

  ColElementFlux() = default;
  ColElementFlux(int n, const BgcDims &d) {
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_transfer_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(phenology_to_litr_met, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(phenology_to_litr_cel, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(phenology_to_litr_lig, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_sourcesink, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_transport_tendency, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(gap_mortality_to_litr_met, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(gap_mortality_to_litr_cel, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(gap_mortality_to_litr_lig, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(gap_mortality_to_cwd, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod10_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod100_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(prod1_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_mortality_to_cwd, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_to_litr_met_fire, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_to_litr_cel_fire, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_to_litr_lig_fire, Array2DReal, n, d.nlevdecomp_full)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_decomp_pools_to_fire_vr, Array3DReal, n, d.nlevdecomp_full, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_transfer, Array2DReal, n, d.ndecomp_cascade_transitions)
    ALLOCATE_DEVICE_VIEW_SPVAL(m_decomp_pools_to_fire, Array2DReal, n, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_pools_leached, Array2DReal, n, d.ndecomp_pools)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_leached, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_erode, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_deposit, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(som_yield, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_loss_p2c, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(fire_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dwt_conv_flux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(dwt_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(product_loss, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_to_litter_flux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(plant_to_cwd_flux, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(inputs, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(outputs, Array1DReal, n)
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
  DECLARE_DEVICE_VIEW(1DReal, supplement_to_smin) // ELM: col_nf%supplement_to_sminn, col_pf%supplement_to_sminp — supplemental supply, vertically integrated [g/m2/s]
  DECLARE_DEVICE_VIEW(2DReal, decomp_cascade_smin_flux) // ELM: col_nf%decomp_cascade_sminn_flux, col_pf%decomp_cascade_sminp_flux — mineral flux per transition, vertically integrated [g/m2/s] (n, ndecomp_cascade_transitions)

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
    ALLOCATE_DEVICE_VIEW_SPVAL(supplement_to_smin, Array1DReal, n)
    ALLOCATE_DEVICE_VIEW_SPVAL(decomp_cascade_smin_flux, Array2DReal, n, d.ndecomp_cascade_transitions)
  }
};

} // namespace KELM

#endif // KELM_BGC_ELEMENT_DATA_H
