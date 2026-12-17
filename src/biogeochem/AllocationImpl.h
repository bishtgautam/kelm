#ifndef KELM_ALLOCATION_IMPL_H
#define KELM_ALLOCATION_IMPL_H

/// @file AllocationImpl.h
/// Plant N and P demand, allocation phase 1 (ELM AllocationMod ::
/// Allocation1_PlantNPDemand / TotalNPDemand), kELM BGC plan B4 group (b).
///
/// Scalar KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by
/// test_bgc_val (bgc_s1 -> bgc_s2). Configuration covered: nu_com = 'RD',
/// no crop (iscft is .false.; the crop phase block is not ported), no C13/C14,
/// no PFLOTRAN (the RD uptake profiles calc_nuptake_prof/calc_puptake_prof
/// feed only PFLOTRAN in this routine, so they are not computed here).
///
/// Literals follow ELM, quirks included: the stem_leaf == -1 allometry is
/// written with default-real literals (2.7, 1.0, 0.004, 300.0), so 2.7 and
/// 0.004 are single-precision values promoted to double.

#include <Kokkos_Core.hpp>

namespace KELM {

/// One PFT's allocation parameters (ELM veg_vp / pftvarcon by itype).
struct AllocPftParams {
  double woody;       // ELM: veg_vp%woody
  double froot_leaf;  // ELM: veg_vp%froot_leaf
  double croot_stem;  // ELM: veg_vp%croot_stem
  double stem_leaf;   // ELM: veg_vp%stem_leaf (< 0: dynamic, from annsum_npp)
  double flivewd;     // ELM: veg_vp%flivewd
  double grperc;      // ELM: pftvarcon grperc
  double leafcn, frootcn, livewdcn, deadwdcn;  // ELM: veg_vp%*cn
  double leafcp, frootcp, livewdcp, deadwdcp;  // ELM: veg_vp%*cp
};

/// TotalNPDemand's patch state: inputs, in/out accumulators and outputs.
struct NPDemandPatch {
  // Inputs.
  double psnsun, psnsha, laisun, laisha;  // ELM: photosyns_vars%psn*_patch, canopystate_vars%lai*_patch
  double leafc;                           // ELM: veg_cs%leafc
  double xsmrpool;                        // ELM: veg_cs%xsmrpool
  double leaf_mr, froot_mr, livestem_mr, livecroot_mr, grain_mr;  // ELM: veg_cf%*_mr
  double annsum_npp;                      // ELM: veg_cf%annsum_npp
  double retransn, retransp;              // ELM: veg_ns%retransn, veg_ps%retransp
  double annsum_potential_gpp;            // ELM: cnstate_vars%annsum_potential_gpp_patch
  double annmax_retransn, annmax_retransp;  // ELM: cnstate_vars%annmax_retrans{n,p}_patch
  // In/out.
  double tempsum_potential_gpp;  // ELM: cnstate_vars%tempsum_potential_gpp_patch
  double tempmax_retransn;       // ELM: cnstate_vars%tempmax_retransn_patch
  double tempmax_retransp;       // ELM: cnstate_vars%tempmax_retransp_patch
  double xsmrpool_recover;       // ELM: veg_cf%xsmrpool_recover (written only when xsmrpool < 0)
  double cpool_to_xsmrpool;      // ELM: veg_cf%cpool_to_xsmrpool (written only when xsmrpool < 0)
  // Outputs.
  double psnsun_to_cpool, psnshade_to_cpool, gpp;  // ELM: veg_cf%psn*_to_cpool, gpp_before_downreg
  double benefit_pgpp_pleafc;                       // ELM: veg_ns%benefit_pgpp_pleafc
  double availc;                                    // ELM: veg_cf%availc
  double leaf_curmr, leaf_xsmr, froot_curmr, froot_xsmr, livestem_curmr, livestem_xsmr,
      livecroot_curmr, livecroot_xsmr, grain_curmr, grain_xsmr;  // ELM: veg_cf%*_curmr, *_xsmr
  double c_allometry, n_allometry, p_allometry;     // ELM: cnstate_vars%*_allometry_patch
  double plant_ndemand, plant_pdemand;              // ELM: veg_nf%plant_ndemand, veg_pf%plant_pdemand
  double avail_retransn, avail_retransp;            // ELM: veg_nf%avail_retransn, veg_pf%avail_retransp
  double retransn_to_npool, retransp_to_ppool;      // ELM: veg_nf%retransn_to_npool, veg_pf%retransp_to_ppool
};

/// Potential GPP, maintenance-respiration split, allometry and plant N/P
/// demand of one soil patch (non-crop).
// ELM: AllocationMod :: TotalNPDemand
KOKKOS_INLINE_FUNCTION
void TotalNPDemandPatch(const AllocPftParams &f, double dayscrecover, double dt,
                        NPDemandPatch &s) {
  constexpr double secspday = 86400.0;  // ELM: elm_varcon secspday
  s.psnsun_to_cpool = s.psnsun * s.laisun * 12.011e-6;
  s.psnshade_to_cpool = s.psnsha * s.laisha * 12.011e-6;
  s.gpp = s.psnsun_to_cpool + s.psnshade_to_cpool;
  s.benefit_pgpp_pleafc = Kokkos::fmax(s.gpp / Kokkos::fmax(s.leafc, 1e-20), 0.0);

  double mr = s.leaf_mr + s.froot_mr;
  if (f.woody >= 1.0) mr = mr + s.livestem_mr + s.livecroot_mr;
  s.availc = s.gpp - mr;
  double curmr_ratio;
  if (mr > 0.0 && s.availc < 0.0) {
    const double curmr = s.gpp;
    curmr_ratio = curmr / mr;
  } else {
    curmr_ratio = 1.0;
  }
  s.leaf_curmr = s.leaf_mr * curmr_ratio;
  s.leaf_xsmr = s.leaf_mr - s.leaf_curmr;
  s.froot_curmr = s.froot_mr * curmr_ratio;
  s.froot_xsmr = s.froot_mr - s.froot_curmr;
  s.livestem_curmr = s.livestem_mr * curmr_ratio;
  s.livestem_xsmr = s.livestem_mr - s.livestem_curmr;
  s.livecroot_curmr = s.livecroot_mr * curmr_ratio;
  s.livecroot_xsmr = s.livecroot_mr - s.livecroot_curmr;
  s.grain_curmr = s.grain_mr * curmr_ratio;
  s.grain_xsmr = s.grain_mr - s.grain_curmr;
  s.availc = Kokkos::fmax(s.availc, 0.0);
  if (s.xsmrpool < 0.0) {
    s.xsmrpool_recover = -s.xsmrpool / (dayscrecover * secspday);
    if (s.xsmrpool_recover < s.availc) {
      s.availc = s.availc - s.xsmrpool_recover;
    } else {
      s.xsmrpool_recover = s.availc;
      s.availc = 0.0;
    }
    s.cpool_to_xsmrpool = s.xsmrpool_recover;
  }

  const double f1 = f.froot_leaf;
  const double f2 = f.croot_stem;
  double f3;
  if (f.stem_leaf < 0.0) {
    if (f.stem_leaf == -1.0) {
      // ELM: default-real literals 2.7 and 0.004 (single precision).
      f3 = Kokkos::fmax((static_cast<double>(2.7f) /
                         (1.0 + Kokkos::exp(-static_cast<double>(0.004f) * (s.annsum_npp - 300.0)))) -
                            0.4,
                        0.2);
    } else {
      f3 = Kokkos::fmax((-1.0 * f.stem_leaf * 2.7) /
                                (1.0 + Kokkos::exp(-0.004 * (s.annsum_npp - 300.0))) -
                            0.4,
                        0.2);
    }
  } else {
    f3 = f.stem_leaf;
  }
  const double f4 = f.flivewd;
  const double g1 = f.grperc;
  const double cnl = f.leafcn, cnfr = f.frootcn, cnlw = f.livewdcn, cndw = f.deadwdcn;
  const double cpl = f.leafcp, cpfr = f.frootcp, cplw = f.livewdcp, cpdw = f.deadwdcp;

  if (f.woody >= 1.0) {
    s.c_allometry = (1.0 + g1) * (1.0 + f1 + f3 * (1.0 + f2));
    s.n_allometry = 1.0 / cnl + f1 / cnfr + (f3 * f4 * (1.0 + f2)) / cnlw +
                    (f3 * (1.0 - f4) * (1.0 + f2)) / cndw;
    s.p_allometry = 1.0 / cpl + f1 / cpfr + (f3 * f4 * (1.0 + f2)) / cplw +
                    (f3 * (1.0 - f4) * (1.0 + f2)) / cpdw;
  } else {
    s.c_allometry = 1.0 + g1 + f1 + f1 * g1;
    s.n_allometry = 1.0 / cnl + f1 / cnfr;
    s.p_allometry = 1.0 / cpl + f1 / cpfr;
  }
  s.plant_ndemand = s.availc * (s.n_allometry / s.c_allometry);
  s.plant_pdemand = s.availc * (s.p_allometry / s.c_allometry);

  s.tempsum_potential_gpp = s.tempsum_potential_gpp + s.gpp;
  s.tempmax_retransn = Kokkos::fmax(s.tempmax_retransn, s.retransn);
  s.tempmax_retransp = Kokkos::fmax(s.tempmax_retransp, s.retransp);

  if (s.annsum_potential_gpp > 0.0) {
    s.avail_retransn = (s.annmax_retransn / 2.0) * (s.gpp / s.annsum_potential_gpp) / dt;
    s.avail_retransp = (s.annmax_retransp / 2.0) * (s.gpp / s.annsum_potential_gpp) / dt;
  } else {
    s.avail_retransn = 0.0;
    s.avail_retransp = 0.0;
  }
  s.avail_retransn = Kokkos::fmin(s.avail_retransn, s.retransn / dt);
  s.avail_retransp = Kokkos::fmin(s.avail_retransp, s.retransp / dt);

  if (s.plant_ndemand > s.avail_retransn) {
    s.retransn_to_npool = s.avail_retransn;
  } else {
    s.retransn_to_npool = s.plant_ndemand;
  }
  s.plant_ndemand = s.plant_ndemand - s.retransn_to_npool;
  if (s.plant_pdemand > s.avail_retransp) {
    s.retransp_to_ppool = s.avail_retransp;
  } else {
    s.retransp_to_ppool = s.plant_pdemand;
  }
  s.plant_pdemand = s.plant_pdemand - s.retransp_to_ppool;
}

}  // namespace KELM

#endif
