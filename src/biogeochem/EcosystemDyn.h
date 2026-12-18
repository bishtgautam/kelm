#ifndef KELM_ECOSYSTEM_DYN_H
#define KELM_ECOSYSTEM_DYN_H

/// @file EcosystemDyn.h
/// BGC drivers on the containers (BGC plan B3c): each runs one ELM
/// subroutine of groups (a)-(c) over every entry of bgcPatch / bgcColumn,
/// in ELM's order inside EcosystemDynNoLeaching1:
///
///   NitrogenDeposition, NitrogenFixation, PhosphorusDeposition,
///   MaintenanceResp, DecompRateConstantsCN, DecompVertProfiles,
///   Allocation1PlantNPDemand, SoilLittDecompAlloc (its potential fluxes,
///   NitrifDenitrif, Allocation2ResolveNPLimit, its actual fluxes),
///   SoilLittDecompAlloc2 (PlantCNPAllocRD, then the column sums).
///
/// Each driver gathers one entity's members into local arrays, calls the
/// validated per-entity kernel (biogeochem/*Impl.h) and scatters its
/// outputs, so the kernels do not depend on the views' layout. CNZero runs
/// first and zeroes exactly the members ELM's *_SetValues(0) zeroes.

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "biogeochem/EcosystemDynData.h"

namespace KELM {

/// Zero the flux members ELM's CNZero zeroes, on every BGC patch and column,
/// and no others: the list (biogeochem/CNZero.inc) is generated from ELM's
/// veg_/col_ cf/nf/pf_SetValues by tools/gen_bgc_cnzero.py. N and P differ
/// (col_pf zeroes potential_immob_p_vr, col_nf leaves potential_immob_vr), so
/// the zeroing is per member, not per element base.
// ELM: EcosystemDynMod :: EcosystemDynNoLeaching1 (the CNZero block)
void CNZero(BgcPatchData &bgcPatch, BgcColumnData &bgcColumn);

// Group (a).
// ELM: NitrogenDynamicsMod :: NitrogenDeposition
void NitrogenDeposition(BgcColumnData &col, const BgcInputs &in);
// ELM: PhosphorusDynamicsMod :: PhosphorusDeposition
void PhosphorusDeposition(BgcColumnData &col, const BgcInputs &in);
// ELM: NitrogenDynamicsMod :: NitrogenFixation
void NitrogenFixation(BgcColumnData &col, const BgcParams &p, const BgcClock &clk);
/// leaf/froot/livestem/livecroot/grain_mr and xr are in/out (CNZero's 0).
// ELM: MaintenanceRespMod :: MaintenanceResp
void MaintenanceResp(BgcPatchData &pat, const BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p);

// Group (b).
// ELM: DecompCascadeCNMod :: decomp_rate_constants_cn
void DecompRateConstantsCN(BgcColumnData &col, const BgcInputs &in, const BgcParams &p,
                           const BgcClock &clk);
// ELM: VerticalProfileMod :: decomp_vertprofiles
void DecompVertProfiles(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                        const BgcParams &p);
// ELM: AllocationMod :: Allocation1_PlantNPDemand
void Allocation1PlantNPDemand(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                              const BgcParams &p, const BgcClock &clk);

// Group (c).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (potential fluxes, before nitrif_denitrif)
void SoilLittDecompAllocPotential(BgcColumnData &col, SoilLittDecompAllocData &loc,
                                  const BgcParams &p);
// ELM: NitrifDenitrifMod :: nitrif_denitrif
void NitrifDenitrif(BgcColumnData &col, const BgcInputs &in, const BgcParams &p);
// ELM: AllocationMod :: Allocation2_ResolveNPLimit
void Allocation2ResolveNPLimit(BgcColumnData &col, const BgcParams &p, const BgcClock &clk);
/// net_nmin_vr and net_pmin_vr are in/out (CNZero's 0).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (actual fluxes, after Allocation2_ResolveNPLimit)
void SoilLittDecompAllocActual(BgcColumnData &col, SoilLittDecompAllocData &loc,
                               const BgcParams &p);
/// The four above, in ELM's order.
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc
void SoilLittDecompAlloc(BgcColumnData &col, SoilLittDecompAllocData &loc, const BgcInputs &in,
                         const BgcParams &p, const BgcClock &clk);
// ELM: AllocationMod :: PlantCNPAlloc_RD (DistributeN_RD per patch, the column rescale)
void PlantCNPAllocRD(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                     const BgcParams &p);
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc2 (the column sums)
void SoilLittDecompAlloc2Sums(BgcColumnData &col, const BgcParams &p);
/// PlantCNPAllocRD, then the sums.
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc2
void SoilLittDecompAlloc2(BgcPatchData &pat, BgcColumnData &col, const BgcInputs &in,
                          const BgcParams &p);

} // namespace KELM

#endif // KELM_ECOSYSTEM_DYN_H
