#ifndef KELM_ALLOCATION_IMPL_H
#define KELM_ALLOCATION_IMPL_H

/// @file AllocationImpl.h
/// Plant N and P demand, allocation phase 1 (ELM AllocationMod ::
/// Allocation1_PlantNPDemand / TotalNPDemand), kELM BGC plan B4 group (b),
/// and the competition for mineral N and P, phase 2
/// (Allocation2_ResolveNPLimit, RD), group (c).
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

// ---------------------------------------------------------------------------
// Allocation phase 2, B4 group (c): the plant / heterotroph competition for
// soil mineral N and P, nu_com = 'RD' only, CNP (carbon_only,
// carbonnitrogen_only and carbonphosphorus_only are .false.; their branches
// are not ported), no FATES, no PFLOTRAN. Per soil column, on its
// nlevdecomp layers (0-based arrays [j]); pmnf/pmpf are
// SoilLittDecompAllocPotentialColumn's, [j * DECOMP_CN_NTRANS + k].

constexpr double ALLOC_NITRIF_N2O_LOSS_FRAC = 6.e-4;  // ELM: elm_varcon nitrif_n2o_loss_frac

/// Competition parameters, read once.
struct Alloc2Params {
  double compet_plant_nh4, compet_decomp_nh4;  // ELM: AllocParamsInst%compet_plant_nh4, compet_decomp_nh4
  double compet_plant_no3, compet_decomp_no3;  // ELM: AllocParamsInst%compet_plant_no3, compet_decomp_no3
  double compet_nit, compet_denit;             // ELM: AllocParamsInst%compet_nit, compet_denit
};

/// Plant N uptake profile: mineral N by layer over its column total, or the
/// N fixation profile where the column has none.
// ELM: AllocationMod :: calc_nuptake_prof (use_pflotran .and. pf_cmode is .false.)
KOKKOS_INLINE_FUNCTION
void CalcNuptakeProfColumn(int nlevdecomp, const double *smin_no3_vr, const double *smin_nh4_vr,
                           const double *nfixation_prof, const double *dzsoi_decomp,
                           double *nuptake_prof) {
  double sum1 = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    const double sminn_vr_loc = smin_no3_vr[j] + smin_nh4_vr[j];
    sum1 = sum1 + sminn_vr_loc * dzsoi_decomp[j];
  }
  const double sminn_tot = sum1;
  for (int j = 0; j < nlevdecomp; ++j) {
    const double sminn_vr_loc = smin_no3_vr[j] + smin_nh4_vr[j];
    if (sminn_tot > 0.0) nuptake_prof[j] = sminn_vr_loc / sminn_tot;
    else nuptake_prof[j] = nfixation_prof[j];
  }
}

// ELM: AllocationMod :: calc_puptake_prof
KOKKOS_INLINE_FUNCTION
void CalcPuptakeProfColumn(int nlevdecomp, const double *solutionp_vr, const double *nfixation_prof,
                           const double *dzsoi_decomp, double *puptake_prof) {
  double sum1 = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) sum1 = sum1 + solutionp_vr[j] * dzsoi_decomp[j];
  const double solutionp_tot = sum1;
  for (int j = 0; j < nlevdecomp; ++j) {
    if (solutionp_tot > 0.) puptake_prof[j] = solutionp_vr[j] / solutionp_tot;
    else puptake_prof[j] = nfixation_prof[j];
  }
}

/// RD competition for NH4, then NO3, on one layer.
// ELM: AllocationMod :: NAllocationRD (one column, one layer)
KOKKOS_INLINE_FUNCTION
void NAllocationRDLayer(const Alloc2Params &p, double dt, double col_plant_ndemand_vr,
                        double potential_immob_vr, double smin_nh4_vr, double smin_no3_vr,
                        double pot_f_nit_vr, double pot_f_denit_vr, double &fpi_nh4_vr,
                        double &actual_immob_nh4_vr, double &smin_nh4_to_plant_vr,
                        double &fpi_no3_vr, double &actual_immob_no3_vr,
                        double &smin_no3_to_plant_vr, double &f_nit_vr, double &f_denit_vr) {
  const double sum_nh4_demand = col_plant_ndemand_vr + potential_immob_vr + pot_f_nit_vr;
  const double sum_nh4_demand_scaled = col_plant_ndemand_vr * p.compet_plant_nh4 +
                                       potential_immob_vr * p.compet_decomp_nh4 +
                                       pot_f_nit_vr * p.compet_nit;
  if (sum_nh4_demand * dt < smin_nh4_vr) {
    fpi_nh4_vr = 1.0;
    actual_immob_nh4_vr = potential_immob_vr;
    smin_nh4_to_plant_vr = col_plant_ndemand_vr;
    f_nit_vr = pot_f_nit_vr;
  } else {
    if (sum_nh4_demand > 0.0 && smin_nh4_vr > 0.0 && sum_nh4_demand_scaled > 0.0) {
      actual_immob_nh4_vr = Kokkos::fmin(
          (smin_nh4_vr / dt) * (potential_immob_vr * p.compet_decomp_nh4 / sum_nh4_demand_scaled),
          potential_immob_vr);
      smin_nh4_to_plant_vr = Kokkos::fmin(
          (smin_nh4_vr / dt) * (col_plant_ndemand_vr * p.compet_plant_nh4 / sum_nh4_demand_scaled),
          col_plant_ndemand_vr);
      f_nit_vr = Kokkos::fmin((smin_nh4_vr / dt) * (pot_f_nit_vr * p.compet_nit / sum_nh4_demand_scaled),
                              pot_f_nit_vr);
    } else {
      actual_immob_nh4_vr = 0.0;
      smin_nh4_to_plant_vr = 0.0;
      f_nit_vr = 0.0;
    }
    if (potential_immob_vr > 0.0) fpi_nh4_vr = actual_immob_nh4_vr / potential_immob_vr;
    else fpi_nh4_vr = 0.0;
  }
  const double sum_no3_demand = (col_plant_ndemand_vr - smin_nh4_to_plant_vr) +
                                (potential_immob_vr - actual_immob_nh4_vr) + pot_f_denit_vr;
  const double sum_no3_demand_scaled =
      (col_plant_ndemand_vr - smin_nh4_to_plant_vr) * p.compet_plant_no3 +
      (potential_immob_vr - actual_immob_nh4_vr) * p.compet_decomp_no3 + pot_f_denit_vr * p.compet_denit;
  if (sum_no3_demand * dt < smin_no3_vr) {
    fpi_no3_vr = 1.0 - fpi_nh4_vr;
    actual_immob_no3_vr = (potential_immob_vr - actual_immob_nh4_vr);
    smin_no3_to_plant_vr = (col_plant_ndemand_vr - smin_nh4_to_plant_vr);
    f_denit_vr = pot_f_denit_vr;
  } else {
    if (sum_no3_demand > 0.0 && smin_no3_vr > 0.0 && sum_no3_demand_scaled > 0.0) {
      actual_immob_no3_vr = Kokkos::fmin(
          (smin_no3_vr / dt) *
              ((potential_immob_vr - actual_immob_nh4_vr) * p.compet_decomp_no3 / sum_no3_demand_scaled),
          potential_immob_vr - actual_immob_nh4_vr);
      smin_no3_to_plant_vr = Kokkos::fmin(
          (smin_no3_vr / dt) *
              ((col_plant_ndemand_vr - smin_nh4_to_plant_vr) * p.compet_plant_no3 / sum_no3_demand_scaled),
          col_plant_ndemand_vr - smin_nh4_to_plant_vr);
      f_denit_vr = Kokkos::fmin(
          (smin_no3_vr / dt) * (pot_f_denit_vr * p.compet_denit / sum_no3_demand_scaled), pot_f_denit_vr);
    } else {
      actual_immob_no3_vr = 0.0;
      smin_no3_to_plant_vr = 0.0;
      f_denit_vr = 0.0;
    }
    if (potential_immob_vr > 0.0) fpi_no3_vr = actual_immob_no3_vr / potential_immob_vr;
    else fpi_no3_vr = 0.0;
  }
}

/// RD competition for solution P on one layer (CNP: the carbon_only /
/// carbonnitrogen_only branch is not ported).
// ELM: AllocationMod :: PAllocationRD (one column, one layer)
KOKKOS_INLINE_FUNCTION
void PAllocationRDLayer(double dt, double col_plant_pdemand_vr, double potential_immob_p_vr,
                        double solutionp_vr, double &fpi_p_vr, double &actual_immob_p_vr,
                        double &sminp_to_plant_vr) {
  const double sum_pdemand = col_plant_pdemand_vr + potential_immob_p_vr;
  if (sum_pdemand * dt < solutionp_vr) {
    fpi_p_vr = 1.0;
    actual_immob_p_vr = potential_immob_p_vr;
    sminp_to_plant_vr = col_plant_pdemand_vr;
  } else {
    if (sum_pdemand > 0.0 && solutionp_vr > 0.0)
      actual_immob_p_vr = (solutionp_vr / dt) * (potential_immob_p_vr / sum_pdemand);
    else
      actual_immob_p_vr = 0.0;
    if (potential_immob_p_vr > 0.0) fpi_p_vr = actual_immob_p_vr / potential_immob_p_vr;
    else fpi_p_vr = 0.0;
    sminp_to_plant_vr = Kokkos::fmax(0.0, (solutionp_vr / dt) - actual_immob_p_vr);
  }
}

/// Inputs of one soil column.
struct Alloc2In {
  double dt;
  const double *dzsoi_decomp;                    // ELM: elm_varcon dzsoi_decomp
  double plant_ndemand, plant_pdemand;           // ELM: col_nf%plant_ndemand, col_pf%plant_pdemand
  const double *smin_nh4_vr, *smin_no3_vr;       // ELM: col_ns%smin_nh4_vr, smin_no3_vr
  const double *solutionp_vr;                    // ELM: col_ps%solutionp_vr
  const double *nfixation_prof;                  // ELM: cnstate_vars%nfixation_prof_col
  const double *potential_immob_vr;              // ELM: col_nf%potential_immob_vr
  const double *potential_immob_p_vr;            // ELM: col_pf%potential_immob_p_vr
  const double *pot_f_nit_vr, *pot_f_denit_vr;   // ELM: col_nf%pot_f_nit_vr, pot_f_denit_vr
  const double *n2_n2o_ratio_denit_vr;           // ELM: col_nf%n2_n2o_ratio_denit_vr
  const double *pmnf_decomp_cascade;             // ELM: col_nf%pmnf_decomp_cascade (potential)
  const double *pmpf_decomp_cascade;             // ELM: col_pf%pmpf_decomp_cascade (potential)
};

/// Outputs of one soil column: layer arrays, then column scalars.
struct Alloc2Out {
  double *col_plant_ndemand_vr, *col_plant_pdemand_vr;  // ELM: col_nf%col_plant_ndemand_vr, col_pf%col_plant_pdemand_vr
  double *actual_immob_nh4_vr, *actual_immob_no3_vr;    // ELM: col_nf%*
  double *smin_nh4_to_plant_vr, *smin_no3_to_plant_vr;  // ELM: col_nf%*
  double *f_nit_vr, *f_denit_vr, *f_n2o_nit_vr, *f_n2o_denit_vr;  // ELM: col_nf%*
  double *supplement_to_sminn_vr, *sminn_to_plant_vr, *actual_immob_vr;  // ELM: col_nf%*
  double *fpi_vr, *fpi_p_vr;                            // ELM: cnstate_vars%fpi_vr_col, fpi_p_vr_col
  double *actual_immob_p_vr, *sminp_to_plant_vr;        // ELM: col_pf%*
  double sminn_to_plant, sminp_to_plant;                // ELM: col_nf%sminn_to_plant, col_pf%sminp_to_plant
  double actual_immob, potential_immob;                 // ELM: col_nf%actual_immob, potential_immob
  double actual_immob_no3, actual_immob_nh4;            // ELM: col_nf%actual_immob_no3, actual_immob_nh4
  double actual_immob_p, potential_immob_p;             // ELM: col_pf%actual_immob_p, potential_immob_p
  double fpg, fpi, fpg_p, fpi_p;                        // ELM: cnstate_vars%fpg_col, fpi_col, fpg_p_col, fpi_p_col
};

// ELM: AllocationMod :: Allocation2_ResolveNPLimit
KOKKOS_INLINE_FUNCTION
void Allocation2ResolveNPLimitColumn(const Alloc2Params &p, int nlevdecomp, int ntrans,
                                     const Alloc2In &in, Alloc2Out &o) {
  constexpr int MAXLEV = 25;
  double nuptake_prof[MAXLEV], puptake_prof[MAXLEV];  // ELM: locals nuptake_prof, puptake_prof
  double fpi_nh4_vr[MAXLEV], fpi_no3_vr[MAXLEV];      // ELM: locals fpi_nh4_vr, fpi_no3_vr
  CalcNuptakeProfColumn(nlevdecomp, in.smin_no3_vr, in.smin_nh4_vr, in.nfixation_prof,
                        in.dzsoi_decomp, nuptake_prof);
  CalcPuptakeProfColumn(nlevdecomp, in.solutionp_vr, in.nfixation_prof, in.dzsoi_decomp, puptake_prof);
  for (int j = 0; j < nlevdecomp; ++j) {
    o.col_plant_ndemand_vr[j] = in.plant_ndemand * nuptake_prof[j];
    o.col_plant_pdemand_vr[j] = in.plant_pdemand * puptake_prof[j];
  }
  for (int j = 0; j < nlevdecomp; ++j)
    NAllocationRDLayer(p, in.dt, o.col_plant_ndemand_vr[j], in.potential_immob_vr[j],
                       in.smin_nh4_vr[j], in.smin_no3_vr[j], in.pot_f_nit_vr[j],
                       in.pot_f_denit_vr[j], fpi_nh4_vr[j], o.actual_immob_nh4_vr[j],
                       o.smin_nh4_to_plant_vr[j], fpi_no3_vr[j], o.actual_immob_no3_vr[j],
                       o.smin_no3_to_plant_vr[j], o.f_nit_vr[j], o.f_denit_vr[j]);
  for (int j = 0; j < nlevdecomp; ++j) {
    o.f_n2o_nit_vr[j] = o.f_nit_vr[j] * ALLOC_NITRIF_N2O_LOSS_FRAC;
    o.f_n2o_denit_vr[j] = o.f_denit_vr[j] / (1.0 + in.n2_n2o_ratio_denit_vr[j]);
    o.supplement_to_sminn_vr[j] = 0.0;
    o.fpi_vr[j] = fpi_nh4_vr[j] + fpi_no3_vr[j];
    o.sminn_to_plant_vr[j] = o.smin_no3_to_plant_vr[j] + o.smin_nh4_to_plant_vr[j];
    o.actual_immob_vr[j] = o.actual_immob_no3_vr[j] + o.actual_immob_nh4_vr[j];
  }
  for (int j = 0; j < nlevdecomp; ++j)
    PAllocationRDLayer(in.dt, o.col_plant_pdemand_vr[j], in.potential_immob_p_vr[j],
                       in.solutionp_vr[j], o.fpi_p_vr[j], o.actual_immob_p_vr[j],
                       o.sminp_to_plant_vr[j]);
  // np_bothactive, RD: a layer more limited by one nutrient gives back the
  // immobilization of the other beyond that limit.
  for (int j = 0; j < nlevdecomp; ++j) {
    const double *pmnf = in.pmnf_decomp_cascade + j * ntrans;
    const double *pmpf = in.pmpf_decomp_cascade + j * ntrans;
    if (o.fpi_vr[j] <= o.fpi_p_vr[j]) {  // more N limited
      double sum1 = o.actual_immob_p_vr[j];
      for (int k = 0; k < ntrans; ++k)
        if (pmnf[k] > 0.0 && pmpf[k] > 0.0) sum1 = sum1 - pmpf[k] * (o.fpi_p_vr[j] - o.fpi_vr[j]);
      o.actual_immob_p_vr[j] = sum1;
    } else {
      if (fpi_nh4_vr[j] > o.fpi_p_vr[j]) {  // more P limited
        double sum1 = o.actual_immob_nh4_vr[j];
        double sum2 = o.actual_immob_no3_vr[j];
        for (int k = 0; k < ntrans; ++k)
          if (pmnf[k] > 0.0 && pmpf[k] > 0.0) {
            sum1 = sum1 - pmnf[k] * (fpi_nh4_vr[j] - o.fpi_p_vr[j]);
            sum2 = sum2 - pmnf[k] * fpi_no3_vr[j];
          }
        o.actual_immob_nh4_vr[j] = sum1;
        o.actual_immob_no3_vr[j] = sum2;
      } else {
        double sum1 = o.actual_immob_no3_vr[j];
        for (int k = 0; k < ntrans; ++k)
          if (pmnf[k] > 0.0 && pmpf[k] > 0.0)
            sum1 = sum1 - pmnf[k] * (fpi_nh4_vr[j] + fpi_no3_vr[j] - o.fpi_p_vr[j]);
        o.actual_immob_no3_vr[j] = sum1;
      }
    }
    o.actual_immob_vr[j] = o.actual_immob_no3_vr[j] + o.actual_immob_nh4_vr[j];
  }
  double sum1 = 0.0, sum2 = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    sum1 = sum1 + o.sminn_to_plant_vr[j] * in.dzsoi_decomp[j];
    sum2 = sum2 + o.sminp_to_plant_vr[j] * in.dzsoi_decomp[j];
  }
  o.sminn_to_plant = sum1;
  o.sminp_to_plant = sum2;
  sum1 = 0.0; sum2 = 0.0;
  double sum_immob_no3 = 0.0, sum_immob_nh4 = 0.0, sum_immob_p = 0.0, sum_pot_immob_p = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    sum1 = sum1 + o.actual_immob_vr[j] * in.dzsoi_decomp[j];
    sum2 = sum2 + in.potential_immob_vr[j] * in.dzsoi_decomp[j];
    sum_immob_no3 = sum_immob_no3 + o.actual_immob_no3_vr[j] * in.dzsoi_decomp[j];
    sum_immob_nh4 = sum_immob_nh4 + o.actual_immob_nh4_vr[j] * in.dzsoi_decomp[j];
    sum_immob_p = sum_immob_p + o.actual_immob_p_vr[j] * in.dzsoi_decomp[j];
    sum_pot_immob_p = sum_pot_immob_p + in.potential_immob_p_vr[j] * in.dzsoi_decomp[j];
  }
  o.actual_immob = sum1;
  o.potential_immob = sum2;
  o.actual_immob_no3 = sum_immob_no3;
  o.actual_immob_nh4 = sum_immob_nh4;
  o.actual_immob_p = sum_immob_p;
  o.potential_immob_p = sum_pot_immob_p;
  if (in.plant_ndemand > 0.0) o.fpg = o.sminn_to_plant / in.plant_ndemand;
  else o.fpg = 1.0;
  if (o.potential_immob > 0.0) o.fpi = o.actual_immob / o.potential_immob;
  else o.fpi = 1.0;
  if (in.plant_pdemand > 0.0) o.fpg_p = o.sminp_to_plant / in.plant_pdemand;
  else o.fpg_p = 1.0;
  if (o.potential_immob_p > 0.0) o.fpi_p = o.actual_immob_p / o.potential_immob_p;
  else o.fpi_p = 1.0;
}

}  // namespace KELM

#endif
