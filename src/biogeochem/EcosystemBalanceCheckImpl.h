// EcosystemBalanceCheckImpl.h
// ELM: EcosystemBalanceCheckMod :: BeginColCBalance, BeginColNBalance,
// BeginColPBalance, ColCBalanceCheck, ColNBalanceCheck, ColPBalanceCheck
//
// The column C, N and P balances of the step. ELM aborts (endrun) when an
// error exceeds balance_check_tolerance after the first step; on the device
// the check only counts the failing columns, and the host decides.
//
// Branches of the supported configuration only: no FATES, PFLOTRAN, BeTR,
// FAN, forest fertilization experiment or
// erosion (ero_ccycle); NFIX_PTASE_plant false; nu_com 'RD' (no
// ECA_Pconst_RGspin term). ColPBalanceCheck's p2c of leaf/froot P litter
// and its mineralization sum feed only ELM's error print, so they are not
// ported. GridCBalanceCheck is not ported (gridcell state, outside the
// natural-column scope).
#pragma once

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: EcosystemBalanceCheckMod balance_check_tolerance (namelist bgc_balance_check_tolerance)
constexpr double BALANCE_CHECK_TOLERANCE = 1e-7;

/// ELM: BeginColCBalance / BeginColNBalance / BeginColPBalance (one element).
KOKKOS_INLINE_FUNCTION
void BeginColBalance(int c, const ColElementState &s) { s.begb(c) = s.totcol(c); }

/// ELM: EcosystemBalanceCheckMod :: ColCBalanceCheck (one column). Returns
/// true if the error exceeds the tolerance.
KOKKOS_INLINE_FUNCTION
bool ColCBalanceCheck(int c, double dt, const ColCarbonState &cs, const ColCarbonFlux &cf) {
  cs.base.endb(c) = cs.base.totcol(c);
  cf.base.inputs(c) = cf.gpp(c);
  cf.base.outputs(c) = cf.er(c) + cf.base.fire_loss(c) + cf.hrv_xsmrpool_to_atm(c);
  cf.base.outputs(c) = cf.base.outputs(c) + cf.base.prod1_loss(c) + cf.base.prod10_loss(c) + cf.base.prod100_loss(c);
  cf.base.outputs(c) = cf.base.outputs(c) - cf.base.som_leached(c);
  cs.base.errb(c) = (cf.base.inputs(c) - cf.base.outputs(c)) * dt - (cs.base.endb(c) - cs.base.begb(c));
  return Kokkos::fabs(cs.base.errb(c)) > BALANCE_CHECK_TOLERANCE;
}

/// ELM: EcosystemBalanceCheckMod :: ColNBalanceCheck (one column); the
/// plant supplement is summed over the column's vegetated patches.
KOKKOS_INLINE_FUNCTION
bool ColNBalanceCheck(int c, int k0, int np, double dt, const Array1DI4 &itype, const Array1DReal &wtcol,
                      const VegNitrogenFlux &vnf, const ColNitrogenState &ns, const ColNitrogenFlux &nf, bool crop,
                      const CropColumnData &cc) {
  ns.base.endb(c) = ns.base.totcol(c);
  nf.base.inputs(c) = nf.nutrient.dep_to_smin(c) + nf.nfix_to_sminn(c) + nf.nutrient.supplement_to_smin(c);
  if (crop) nf.base.inputs(c) = nf.base.inputs(c) + cc.fert_to_sminn(c) + cc.soyfixn_to_sminn(c);
  for (int k = k0; k < k0 + np; ++k)
    if (itype(k) != 0) nf.base.inputs(c) = nf.base.inputs(c) + vnf.nutrient.supplement_to_plant(k) * wtcol(k);
  nf.base.outputs(c) = nf.denit(c) + nf.base.fire_loss(c);
  nf.base.outputs(c) = nf.base.outputs(c) + nf.f_n2o_nit(c);
  nf.base.outputs(c) = nf.base.outputs(c) + nf.smin_no3_leached(c) + nf.smin_no3_runoff(c);
  nf.base.outputs(c) = nf.base.outputs(c) + nf.base.prod1_loss(c) + nf.base.prod10_loss(c) + nf.base.prod100_loss(c);
  nf.base.outputs(c) = nf.base.outputs(c) - nf.base.som_leached(c);
  ns.base.errb(c) = (nf.base.inputs(c) - nf.base.outputs(c)) * dt - (ns.base.endb(c) - ns.base.begb(c));
  return Kokkos::fabs(ns.base.errb(c)) > BALANCE_CHECK_TOLERANCE;
}

/// ELM: EcosystemBalanceCheckMod :: ColPBalanceCheck (one column).
KOKKOS_INLINE_FUNCTION
bool ColPBalanceCheck(int c, int k0, int np, double dt, const Array1DI4 &itype, const Array1DReal &wtcol,
                      const VegPhosphorusFlux &vpf, const ColPhosphorusState &ps, const ColPhosphorusFlux &pf, bool crop,
                      const CropColumnData &cc) {
  ps.base.endb(c) = ps.base.totcol(c);
  pf.base.inputs(c) = pf.primp_to_labilep(c) + pf.nutrient.supplement_to_smin(c);
  if (crop) pf.base.inputs(c) = pf.base.inputs(c) + cc.fert_p_to_sminp(c);
  for (int k = k0; k < k0 + np; ++k)
    if (itype(k) != 0) pf.base.inputs(c) = pf.base.inputs(c) + vpf.nutrient.supplement_to_plant(k) * wtcol(k);
  pf.base.outputs(c) = pf.secondp_to_occlp(c) + pf.sminp_leached(c) + pf.base.fire_loss(c);
  pf.base.outputs(c) = pf.base.outputs(c) + pf.base.prod1_loss(c) + pf.base.prod10_loss(c) + pf.base.prod100_loss(c);
  ps.base.errb(c) = (pf.base.inputs(c) - pf.base.outputs(c)) * dt - (ps.base.endb(c) - ps.base.begb(c));
  return Kokkos::fabs(ps.base.errb(c)) > BALANCE_CHECK_TOLERANCE;
}

}  // namespace KELM
