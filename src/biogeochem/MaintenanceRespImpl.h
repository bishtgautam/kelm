#ifndef KELM_MAINTENANCE_RESP_IMPL_H
#define KELM_MAINTENANCE_RESP_IMPL_H

/// @file MaintenanceRespImpl.h
/// Plant maintenance respiration (ELM MaintenanceRespMod), kELM BGC plan
/// B4 group (a), with NitrogenDynamicsImpl.h and PhosphorusDynamicsImpl.h.
///
/// Scalar KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, so the replay test
/// (test_bgc_val, boundaries bgc_s0 -> bgc_s1) grades the code a step runs.
/// Literals and their order follow ELM.
///
/// Configuration covered: nu_com = 'RD' (no P weathering or biochemical
/// mineralization in this span), no FATES, no crop (iscft is .false. on
/// every natural PFT), use_fan off.

#include "main/Constants.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

// ELM: shr_const_mod SHR_CONST_TKFRZ
constexpr double MR_TKFRZ = 273.15;
// ELM: MaintenanceResp literal, umol CO2 -> gC
constexpr double MR_UMOL_TO_GC = 12.011e-6;

/// Temperature correction for one soil layer.
// ELM: MaintenanceRespMod :: MaintenanceResp (tcsoi)
KOKKOS_INLINE_FUNCTION
double MaintenanceRespTcsoi(double q10, double t_soisno) {
  return Kokkos::pow(q10, (t_soisno - MR_TKFRZ - 20.0) / 10.0);
}

/// Maintenance respiration of one soil patch.
///
/// t_soi and rootfr are the patch's column soil temperature and the patch's
/// root fraction on ELM's soil layers 1..nlevgrnd (ELM t_soisno(c,1:),
/// rootfr_patch(p,1:)). froot_mr is accumulated onto its input, as ELM
/// does; CNZero has set it to 0. livestem_mr, livecroot_mr and grain_mr are
/// written only on the branches ELM writes them.
// ELM: MaintenanceRespMod :: MaintenanceResp
KOKKOS_INLINE_FUNCTION
void MaintenanceRespPatch(double br_mr, double q10, double woody, bool iscft, double br_xr,
                          int frac_veg_nosno, double laisun, double laisha, double lmrsun,
                          double lmrsha, double t_ref2m, double cpool, double frootn,
                          double livestemn, double livecrootn, double grainn,
                          const double *t_soi, const double *rootfr, int nlevgrnd,
                          double &leaf_mr, double &froot_mr, double &livestem_mr,
                          double &livecroot_mr, double &grain_mr, double &xr) {
  const double tc = Kokkos::pow(q10, (t_ref2m - MR_TKFRZ - 20.0) / 10.0);
  if (frac_veg_nosno == 1) {
    leaf_mr = lmrsun * laisun * MR_UMOL_TO_GC + lmrsha * laisha * MR_UMOL_TO_GC;
  } else {
    leaf_mr = 0.0;
  }

  if (woody >= 1.0) {
    livestem_mr = livestemn * br_mr * tc;
    livecroot_mr = livecrootn * br_mr * tc;
  } else if (iscft && livestemn > 0.0) {
    livestem_mr = livestemn * br_mr * tc;
    grain_mr = grainn * br_mr * tc;
  }
  if (br_xr > 1e-9) {
    xr = cpool * br_xr * tc;
  } else {
    xr = 0.0;
  }

  for (int j = 0; j < nlevgrnd; ++j) {
    froot_mr = froot_mr + frootn * br_mr * MaintenanceRespTcsoi(q10, t_soi[j]) * rootfr[j];
  }
}

}  // namespace KELM

#endif
