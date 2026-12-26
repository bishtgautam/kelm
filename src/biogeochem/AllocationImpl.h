#ifndef KELM_ALLOCATION_IMPL_H
#define KELM_ALLOCATION_IMPL_H

/// @file AllocationImpl.h
/// Plant N and P demand, allocation phase 1 (ELM AllocationMod ::
/// Allocation1_PlantNPDemand / TotalNPDemand), kELM BGC plan B4 group (b),
/// the competition for mineral N and P, phase 2
/// (Allocation2_ResolveNPLimit, RD), and the allocation to tissues, phase 3
/// (PlantCNPAlloc_RD, DistributeN_RD), group (c).
///
/// Scalar KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by
/// test_bgc_val (bgc_s1 -> bgc_s2). Configuration covered: nu_com = 'RD',
/// natural PFTs and prognostic crops, annual and
/// perennial (percrop = 1), no C13/C14,
/// no PFLOTRAN (the RD uptake profiles calc_nuptake_prof/calc_puptake_prof
/// feed only PFLOTRAN in this routine, so they are not computed here).
///
/// Literals follow ELM, quirks included: the stem_leaf == -1 allometry is
/// written with default-real literals (2.7, 1.0, 0.004, 300.0), so 2.7 and
/// 0.004 are single-precision values promoted to double.

#include "biogeochem/CropImpl.h"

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
  // Phase 3 (DistributeN_RD) only.
  double grpnow;  // ELM: pftvarcon grpnow
  double fcur;    // ELM: veg_vp%fcur
  double nstor;   // ELM: veg_vp%nstor
  double br_xr;   // ELM: veg_vp%br_xr
  // Transient land use: where lost and harvested dead stem goes.
  double pconv;       // ELM: pftvarcon pconv
  double pprod10;     // ELM: pftvarcon pprod10
  double pprod100;    // ELM: pftvarcon pprod100
  double pprodharv10; // ELM: pftvarcon pprodharv10
};

/// New stem C per new leaf C (f3), shared by phases 1 and 3, which write
/// it the same way: for stem_leaf == -1 with default-real (single
/// precision) literals 2.7 and 0.004, otherwise with r8 literals.
// kELM-only: an expression ELM repeats in TotalNPDemand and DistributeN_RD
KOKKOS_INLINE_FUNCTION
double AllocStemLeafRatio(double stem_leaf, double annsum_npp) {
  if (stem_leaf < 0.0) {
    if (stem_leaf == -1.0)
      return Kokkos::fmax((static_cast<double>(2.7f) /
                           (1.0 + Kokkos::exp(-static_cast<double>(0.004f) * (annsum_npp - 300.0)))) -
                              0.4,
                          0.2);
    return Kokkos::fmax((-1.0 * stem_leaf * 2.7) / (1.0 + Kokkos::exp(-0.004 * (annsum_npp - 300.0))) - 0.4,
                        0.2);
  }
  return stem_leaf;
}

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

/// The crop members of TotalNPDemand and DistributeN_RD for one patch.
struct CropAllocPatch {
  // Inputs.
  bool croplive;                         // ELM: crop_vars%croplive_patch
  int peaklai;                           // ELM: cnstate_vars%peaklai_patch
  double hui, leafout;                   // ELM: crop_vars%gddplant_patch, gddtsoi_patch
  double huileaf, huigrain, gddmaturity; // ELM: cnstate_vars%huileaf_patch, huigrain_patch, gddmaturity_patch
  double vf, cphase;                     // ELM: crop_vars%vf_patch, cphase_patch
  double leafc, livestemc, frootc;       // ELM: veg_cs%leafc, livestemc, frootc
  double onset_gdd;                      // ELM: cnstate_vars%onset_gdd_patch
  int nyrs_crop_active;                  // ELM: crop_vars%nyrs_crop_active_patch
  // In/out: kept where a branch does not set them.
  double aleafi, astemi, aleaf, astem;   // ELM: cnstate_vars%aleafi_patch, astemi_patch, aleaf_patch, astem_patch
  double aroot, arepr;                   // ELM: AllocationMod aroot, arepr
  double grain_flag;                     // ELM: cnstate_vars%grain_flag_patch
  double leafn_to_retransn, livestemn_to_retransn, frootn_to_retransn;  // ELM: veg_nf%*n_to_retransn
  // DistributeN_RD outputs.
  double cpool_to_grainc, cpool_to_grainc_storage;  // ELM: veg_cf%cpool_to_grainc, cpool_to_grainc_storage
  double npool_to_grainn, npool_to_grainn_storage;  // ELM: veg_nf%npool_to_grainn, npool_to_grainn_storage
  double ppool_to_grainp, ppool_to_grainp_storage;  // ELM: veg_pf%ppool_to_grainp, ppool_to_grainp_storage
};

/// The allocation coefficients of a live annual crop by phenology phase,
/// and the one-time move of tissue N to the retranslocation pool at grain
/// fill. leafcn, livewdcn, frootcn are AllocPftParams'.
// ELM: AllocationMod :: TotalNPDemand (the croplive .and. percrop == 0 block)
KOKKOS_INLINE_FUNCTION
void CropAllocCoefficients(const CropPftParams &f, double leafcn, double livewdcn, double frootcn, double dt,
                           CropAllocPatch &a) {
  constexpr int max_lai = 1;       // ELM: TotalNPDemand max_lai
  constexpr double cphase_gf = 3;  // ELM: TotalNPDemand cphase_gf
  const bool wcereal = f.wcereal != 0.0;
  if (a.leafout >= a.huileaf && a.hui < a.huigrain) {  // phase 2: emergence to leaf decline
    a.arepr = 0.0;
    a.aroot = Kokkos::fmax(
        0.0, Kokkos::fmin(1.0, f.arooti - (f.arooti - f.arootf) * Kokkos::fmin(1.0, a.hui / a.gddmaturity)));
    if (a.peaklai == max_lai) {
      a.aleaf = 1.e-5;
    } else {
      const double fleaf = f.fleafi * (Kokkos::exp(-f.bfact) - Kokkos::exp(-f.bfact * a.hui / a.huigrain)) /
                           (Kokkos::exp(-f.bfact) - 1);
      a.aleaf = Kokkos::fmax(1.e-5, (1.0 - a.aroot) * fleaf);
    }
    a.astem = 1.0 - a.arepr - a.aleaf - a.aroot;
    a.astemi = a.astem;
    a.aleafi = a.aleaf;
    a.grain_flag = 0.0;
    if (a.peaklai == max_lai && wcereal) a.astemi = 0.8;
  } else if (a.hui >= a.huigrain) {  // phase 3: grain fill
    a.aroot = Kokkos::fmax(
        0.0, Kokkos::fmin(1.0, f.arooti - (f.arooti - f.arootf) * Kokkos::fmin(1.0, a.hui / a.gddmaturity)));
    const double decline =
        Kokkos::fmin((a.hui - a.huigrain) / ((a.gddmaturity * f.declfact) - a.huigrain), 1.0);
    if (a.astemi > f.astemf)
      a.astem = Kokkos::fmax(0.0, Kokkos::fmax(f.astemf, a.astem * (1.0 - Kokkos::pow(decline, f.allconss))));
    if (a.aleafi > f.aleaff)
      a.aleaf = Kokkos::fmax(1.e-5, Kokkos::fmax(f.aleaff, a.aleaf * (1.0 - Kokkos::pow(decline, f.allconsl))));
    if (f.nsoybean == 0.0 || a.astem == f.astemf || a.peaklai == max_lai) {
      if (a.grain_flag == 0.0) {
        const double t1 = 1 / dt;
        a.leafn_to_retransn = t1 * ((a.leafc / leafcn) - (a.leafc / f.fleafcn));
        a.livestemn_to_retransn = t1 * ((a.livestemc / livewdcn) - (a.livestemc / f.fstemcn));
        a.frootn_to_retransn = 0.0;
        if (f.ffrootcn > 0.0) a.frootn_to_retransn = t1 * ((a.frootc / frootcn) - (a.frootc / f.ffrootcn));
        a.grain_flag = 1.0;
      }
    }
    a.arepr = 1.0 - a.aroot - a.astem - a.aleaf;
    if (a.cphase == cphase_gf && wcereal) {
      a.arepr = a.arepr * a.vf;
      a.aroot = 1.0 - a.aleaf - a.astem - a.arepr;
    }
  } else {  // before emergence
    a.aleaf = 1.e-5;
    a.astem = 0.0;
    a.aroot = 0.0;
    a.arepr = 0.0;
  }
}

/// The allocation coefficients of a live perennial crop: sugarcane by
/// relative maturity, the grasses as an annual before grain fill. ELM's
/// 0.6 is a single-precision literal.
// ELM: AllocationMod :: TotalNPDemand (the croplive .and. percrop == 1 block)
KOKKOS_INLINE_FUNCTION
void PerennialCropAllocCoefficients(const CropPftParams &f, CropAllocPatch &a) {
  if (f.sugarcane != 0.0) {
    // ELM: TotalNPDemand rootd, sf1, ipf1, ecf2, ipf2, sf3, ipf3, ecf4, ipf4
    const double rootd = 0.3, sf1 = 0.02, ipf1 = 1.0, ecf2 = 0.065, ipf2 = 10.0;
    const double sf3 = 0.006, ipf3 = 5.0, ecf4 = 0.017, ipf4 = 10.0;
    const double rmat = 100.0 * (a.onset_gdd / a.gddmaturity);
    double aerial;
    if (a.nyrs_crop_active == 0)
      aerial = (1.0 - f.arootf) *
               Kokkos::fmin(1.0, (1 - Kokkos::exp(-(rootd * static_cast<double>(0.6f) * rmat))));
    else
      aerial = (1.0 - f.arootf) * Kokkos::fmin(1.0, (1 - Kokkos::exp(-(rootd * rmat))));
    a.aroot = 1.0 - aerial;
    const double af1 = Kokkos::fmax(0.0, (rmat * sf1) - (ipf1 * sf1));
    const double af2 = Kokkos::fmax(0.0, (1.0 - Kokkos::exp(-((rmat * ecf2) - (ipf2 * ecf2)))));
    a.astem = Kokkos::fmin((1.0 - f.aleaff - f.arootf), (aerial * Kokkos::fmax(af1, af2)));
    a.aleaf = Kokkos::fmax(1.e-5, (aerial - a.astem));
    const double sipf3 = ipf1 + (100.0 - ipf1) * (ipf3 / 100.0);
    const double sipf4 = ipf2 + (100.0 - ipf2) * (ipf4 / 100.0);
    const double af3 = Kokkos::fmax(0.0, (rmat * sf3) - (sipf3 * sf3));
    const double af4 = Kokkos::fmax(0.0, (1.0 - Kokkos::exp(-((rmat * ecf4) - (sipf4 * ecf4)))));
    a.arepr = a.astem * Kokkos::fmax(0.0, Kokkos::fmax(af3, af4));
    a.astem = a.astem - a.arepr;
  } else {
    a.arepr = 0.0;
    a.aroot = Kokkos::fmax(
        0.0, Kokkos::fmin(1.0, f.arooti - (f.arooti - f.arootf) * Kokkos::fmin(1.0, a.hui / a.gddmaturity)));
    const double fleaf = f.fleafi * (Kokkos::exp(-f.bfact) - Kokkos::exp(-f.bfact * a.hui / a.gddmaturity)) /
                         (Kokkos::exp(-f.bfact) - 1);
    a.aleaf = Kokkos::fmax(1.e-5, (1.0 - a.aroot) * fleaf);
    a.astem = 1.0 - a.arepr - a.aleaf - a.aroot;
  }
}

/// Potential GPP, maintenance-respiration split, allometry and plant N/P
/// demand of one soil patch. iscft: a prognostic crop patch; cp and a (read
/// only then) are its crop parameters and members.
// ELM: AllocationMod :: TotalNPDemand
KOKKOS_INLINE_FUNCTION
void TotalNPDemandPatch(const AllocPftParams &f, double dayscrecover, double dt, NPDemandPatch &s, bool iscft,
                        const CropPftParams &cp, CropAllocPatch &a) {
  constexpr double secspday = 86400.0;  // ELM: elm_varcon secspday
  s.psnsun_to_cpool = s.psnsun * s.laisun * 12.011e-6;
  s.psnshade_to_cpool = s.psnsha * s.laisha * 12.011e-6;
  s.gpp = s.psnsun_to_cpool + s.psnshade_to_cpool;
  s.benefit_pgpp_pleafc = Kokkos::fmax(s.gpp / Kokkos::fmax(s.leafc, 1e-20), 0.0);

  double mr = s.leaf_mr + s.froot_mr;
  if (f.woody >= 1.0) {
    mr = mr + s.livestem_mr + s.livecroot_mr;
  } else if (iscft) {
    if (a.croplive) mr = mr + s.livestem_mr + s.grain_mr;
  }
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

  double f1 = f.froot_leaf;
  const double f2 = f.croot_stem;
  double f3 = AllocStemLeafRatio(f.stem_leaf, s.annsum_npp);
  const double f4 = f.flivewd;
  double g1 = f.grperc;
  const double cnl = f.leafcn, cnfr = f.frootcn, cnlw = f.livewdcn, cndw = f.deadwdcn;
  const double cpl = f.leafcp, cpfr = f.frootcp, cplw = f.livewdcp, cpdw = f.deadwdcp;
  double f5 = 0.0;
  if (iscft) {
    if (a.croplive) {
      if (cp.percrop == 1.0)
        PerennialCropAllocCoefficients(cp, a);
      else
        CropAllocCoefficients(cp, f.leafcn, f.livewdcn, f.frootcn, dt, a);
      f1 = a.aroot / a.aleaf;
      f3 = a.astem / a.aleaf;
      f5 = a.arepr / a.aleaf;
    } else {
      f1 = 0.0;
      f3 = 0.0;
    }
    g1 = 0.25;
  }

  if (f.woody >= 1.0) {
    s.c_allometry = (1.0 + g1) * (1.0 + f1 + f3 * (1.0 + f2));
    s.n_allometry = 1.0 / cnl + f1 / cnfr + (f3 * f4 * (1.0 + f2)) / cnlw +
                    (f3 * (1.0 - f4) * (1.0 + f2)) / cndw;
    s.p_allometry = 1.0 / cpl + f1 / cpfr + (f3 * f4 * (1.0 + f2)) / cplw +
                    (f3 * (1.0 - f4) * (1.0 + f2)) / cpdw;
  } else if (iscft) {
    s.c_allometry = (1.0 + g1) * (1.0 + f1 + f5 + f3 * (1.0 + f2));
    s.n_allometry = 1.0 / cnl + f1 / cnfr + f5 / cp.graincn + (f3 * f4 * (1.0 + f2)) / cnlw +
                    (f3 * (1.0 - f4) * (1.0 + f2)) / cndw;
    s.p_allometry = 1.0 / cpl + f1 / cpfr + f5 / cp.graincp + (f3 * f4 * (1.0 + f2)) / cplw +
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

  // Crops draw on the retranslocation pool only during grain fill.
  if (iscft && a.grain_flag == 1.0) {
    s.avail_retransn = s.plant_ndemand;
    s.avail_retransp = s.plant_pdemand;
  } else if (!iscft && s.annsum_potential_gpp > 0.0) {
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


// ---------------------------------------------------------------------------
// Allocation phase 3, B4 group (c): PlantCNPAlloc_RD and DistributeN_RD,
// CNP, no C13/C14.

/// One soil patch through DistributeN_RD: inputs, in/out, outputs.
struct DistributeNPatch {
  // Inputs.
  double annsum_npp;                    // ELM: veg_cf%annsum_npp
  double plant_ndemand, plant_pdemand;  // ELM: veg_nf%plant_ndemand, veg_pf%plant_pdemand
  double fpg, fpg_p;                    // ELM: cnstate_vars%fpg_col, fpg_p_col (the patch's column)
  double c_allometry, n_allometry, p_allometry;  // ELM: cnstate_vars%*_allometry_patch
  double npool, ppool;                  // ELM: veg_ns%npool, veg_ps%ppool
  double availc;                        // ELM: veg_cf%availc
  double gpp;                           // ELM: veg_cf%gpp_before_downreg
  // In/out.
  double retransn_to_npool, retransp_to_ppool;  // ELM: veg_nf%retransn_to_npool, veg_pf%retransp_to_ppool
  double psnsun_to_cpool, psnshade_to_cpool;    // ELM: veg_cf%psnsun_to_cpool, psnshade_to_cpool
  double downreg;  // ELM: cnstate_vars%downreg_patch (written only where gpp > 0)
  // Outputs.
  double sminn_to_npool, sminp_to_ppool;  // ELM: veg_nf%sminn_to_npool, veg_pf%sminp_to_ppool
  double plant_nalloc, plant_palloc, plant_calloc;  // ELM: veg_nf/veg_pf/veg_cf%plant_*alloc
  double excess_cflux;                    // ELM: veg_cf%excess_cflux
  double cpool_to_leafc, cpool_to_leafc_storage, cpool_to_frootc, cpool_to_frootc_storage,
      cpool_to_livestemc, cpool_to_livestemc_storage, cpool_to_deadstemc,
      cpool_to_deadstemc_storage, cpool_to_livecrootc, cpool_to_livecrootc_storage,
      cpool_to_deadcrootc, cpool_to_deadcrootc_storage, cpool_to_gresp_storage;  // ELM: veg_cf%cpool_to_*
  double npool_to_leafn, npool_to_leafn_storage, npool_to_frootn, npool_to_frootn_storage,
      npool_to_livestemn, npool_to_livestemn_storage, npool_to_deadstemn,
      npool_to_deadstemn_storage, npool_to_livecrootn, npool_to_livecrootn_storage,
      npool_to_deadcrootn, npool_to_deadcrootn_storage;  // ELM: veg_nf%npool_to_*
  double ppool_to_leafp, ppool_to_leafp_storage, ppool_to_frootp, ppool_to_frootp_storage,
      ppool_to_livestemp, ppool_to_livestemp_storage, ppool_to_deadstemp,
      ppool_to_deadstemp_storage, ppool_to_livecrootp, ppool_to_livecrootp_storage,
      ppool_to_deadcrootp, ppool_to_deadcrootp_storage;  // ELM: veg_pf%ppool_to_*
};

/// Allocation of one soil patch's C, N and P to its tissues, after the
/// soil competition (fpg, fpg_p). Woody tissue fluxes are written only for
/// woody PFTs and prognostic crops, grain fluxes for crops, as in ELM.
/// iscft, cp and a as in TotalNPDemandPatch.
// ELM: AllocationMod :: DistributeN_RD
KOKKOS_INLINE_FUNCTION
void DistributeNRDPatch(const AllocPftParams &f, DistributeNPatch &s, bool iscft, const CropPftParams &cp,
                        CropAllocPatch &a) {
  double f1 = f.froot_leaf;
  const double f2 = f.croot_stem;
  double f3 = AllocStemLeafRatio(f.stem_leaf, s.annsum_npp);
  const double f4 = f.flivewd;
  double g1 = f.grperc;
  const double g2 = f.grpnow;
  const double cnl = f.leafcn, cnfr = f.frootcn, cnlw = f.livewdcn, cndw = f.deadwdcn;
  const double cpl = f.leafcp, cpfr = f.frootcp, cplw = f.livewdcp, cpdw = f.deadwdcp;
  const double fcur = f.fcur;
  double f5 = 0.0;
  if (iscft) {
    if (a.croplive) {
      f1 = a.aroot / a.aleaf;
      f3 = a.astem / a.aleaf;
      f5 = a.arepr / a.aleaf;
    } else {
      f1 = 0.0;
      f3 = 0.0;
    }
    g1 = 0.25;
  }
  if (f.nstor > 1e-6) {
    s.sminn_to_npool = s.plant_ndemand * Kokkos::fmin(s.fpg, s.fpg_p);
    s.sminp_to_ppool = s.plant_pdemand * Kokkos::fmin(s.fpg, s.fpg_p);
    const double rc = f.nstor * Kokkos::fmax(s.annsum_npp * s.n_allometry / s.c_allometry, 0.01);
    const double rc_p = f.nstor * Kokkos::fmax(s.annsum_npp * s.p_allometry / s.c_allometry, 0.01);
    double r = Kokkos::fmax(1.0, rc / Kokkos::fmax(s.npool, 1e-15));
    s.plant_nalloc = (s.plant_ndemand + s.retransn_to_npool) / r;
    r = Kokkos::fmax(1.0, rc_p / Kokkos::fmax(s.ppool, 1e-15));
    s.plant_palloc = (s.plant_pdemand + s.retransp_to_ppool) / r;
  } else {
    s.sminn_to_npool = s.plant_ndemand * s.fpg;
    s.sminp_to_ppool = s.plant_pdemand * s.fpg_p;
    s.plant_nalloc = s.sminn_to_npool + s.retransn_to_npool;
    s.plant_palloc = s.sminp_to_ppool + s.retransp_to_ppool;
  }
  if (s.plant_nalloc * (s.c_allometry / s.n_allometry) < s.plant_palloc * (s.c_allometry / s.p_allometry)) {
    s.plant_calloc = s.plant_nalloc * (s.c_allometry / s.n_allometry);
    s.plant_palloc = s.plant_nalloc * (s.p_allometry / s.n_allometry);
    if (f.nstor < 1e-6) {
      s.sminp_to_ppool = Kokkos::fmax(s.plant_palloc - s.retransp_to_ppool, 0.0);
      s.retransp_to_ppool = Kokkos::fmin(s.plant_palloc, s.retransp_to_ppool);
    }
  } else {
    s.plant_calloc = s.plant_palloc * (s.c_allometry / s.p_allometry);
    s.plant_nalloc = s.plant_palloc * (s.n_allometry / s.p_allometry);
    if (f.nstor < 1e-6) {
      s.sminn_to_npool = Kokkos::fmax(s.plant_nalloc - s.retransn_to_npool, 0.0);
      s.retransn_to_npool = Kokkos::fmin(s.plant_nalloc, s.retransn_to_npool);
    }
  }
  s.excess_cflux = s.availc - s.plant_calloc;
  if (s.gpp > 0.0) {
    s.downreg = s.excess_cflux / s.gpp;
    if (!(f.br_xr > 1e-9)) {
      s.psnsun_to_cpool = s.psnsun_to_cpool * (1.0 - s.downreg);
      s.psnshade_to_cpool = s.psnshade_to_cpool * (1.0 - s.downreg);
    }
  }
  const double nlc = s.plant_calloc / s.c_allometry;
  s.cpool_to_leafc = nlc * fcur;
  s.cpool_to_leafc_storage = nlc * (1.0 - fcur);
  s.cpool_to_frootc = nlc * f1 * fcur;
  s.cpool_to_frootc_storage = nlc * f1 * (1.0 - fcur);
  const bool woody = f.woody >= 1.0;
  const bool stems = woody || iscft;  // ELM writes the same eight statements under each
  if (stems) {
    s.cpool_to_livestemc = nlc * f3 * f4 * fcur;
    s.cpool_to_livestemc_storage = nlc * f3 * f4 * (1.0 - fcur);
    s.cpool_to_deadstemc = nlc * f3 * (1.0 - f4) * fcur;
    s.cpool_to_deadstemc_storage = nlc * f3 * (1.0 - f4) * (1.0 - fcur);
    s.cpool_to_livecrootc = nlc * f2 * f3 * f4 * fcur;
    s.cpool_to_livecrootc_storage = nlc * f2 * f3 * f4 * (1.0 - fcur);
    s.cpool_to_deadcrootc = nlc * f2 * f3 * (1.0 - f4) * fcur;
    s.cpool_to_deadcrootc_storage = nlc * f2 * f3 * (1.0 - f4) * (1.0 - fcur);
  }
  if (iscft) {
    a.cpool_to_grainc = nlc * f5 * fcur;
    a.cpool_to_grainc_storage = nlc * f5 * (1.0 - fcur);
  }
  s.npool_to_leafn = (nlc / cnl) * fcur;
  s.npool_to_leafn_storage = (nlc / cnl) * (1.0 - fcur);
  s.npool_to_frootn = (nlc * f1 / cnfr) * fcur;
  s.npool_to_frootn_storage = (nlc * f1 / cnfr) * (1.0 - fcur);
  if (stems) {
    s.npool_to_livestemn = (nlc * f3 * f4 / cnlw) * fcur;
    s.npool_to_livestemn_storage = (nlc * f3 * f4 / cnlw) * (1.0 - fcur);
    s.npool_to_deadstemn = (nlc * f3 * (1.0 - f4) / cndw) * fcur;
    s.npool_to_deadstemn_storage = (nlc * f3 * (1.0 - f4) / cndw) * (1.0 - fcur);
    s.npool_to_livecrootn = (nlc * f2 * f3 * f4 / cnlw) * fcur;
    s.npool_to_livecrootn_storage = (nlc * f2 * f3 * f4 / cnlw) * (1.0 - fcur);
    s.npool_to_deadcrootn = (nlc * f2 * f3 * (1.0 - f4) / cndw) * fcur;
    s.npool_to_deadcrootn_storage = (nlc * f2 * f3 * (1.0 - f4) / cndw) * (1.0 - fcur);
  }
  if (iscft) {
    a.npool_to_grainn = (nlc * f5 / cp.graincn) * fcur;
    a.npool_to_grainn_storage = (nlc * f5 / cp.graincn) * (1.0 - fcur);
  }
  s.ppool_to_leafp = (nlc / cpl) * fcur;
  s.ppool_to_leafp_storage = (nlc / cpl) * (1.0 - fcur);
  s.ppool_to_frootp = (nlc * f1 / cpfr) * fcur;
  s.ppool_to_frootp_storage = (nlc * f1 / cpfr) * (1.0 - fcur);
  if (stems) {
    s.ppool_to_livestemp = (nlc * f3 * f4 / cplw) * fcur;
    s.ppool_to_livestemp_storage = (nlc * f3 * f4 / cplw) * (1.0 - fcur);
    s.ppool_to_deadstemp = (nlc * f3 * (1.0 - f4) / cpdw) * fcur;
    s.ppool_to_deadstemp_storage = (nlc * f3 * (1.0 - f4) / cpdw) * (1.0 - fcur);
    s.ppool_to_livecrootp = (nlc * f2 * f3 * f4 / cplw) * fcur;
    s.ppool_to_livecrootp_storage = (nlc * f2 * f3 * f4 / cplw) * (1.0 - fcur);
    s.ppool_to_deadcrootp = (nlc * f2 * f3 * (1.0 - f4) / cpdw) * fcur;
    s.ppool_to_deadcrootp_storage = (nlc * f2 * f3 * (1.0 - f4) / cpdw) * (1.0 - fcur);
  }
  if (iscft) {
    a.ppool_to_grainp = (nlc * f5 / cp.graincp) * fcur;
    a.ppool_to_grainp_storage = (nlc * f5 / cp.graincp) * (1.0 - fcur);
  }
  double gresp_storage = s.cpool_to_leafc_storage + s.cpool_to_frootc_storage;
  if (woody) {
    gresp_storage = gresp_storage + s.cpool_to_livestemc_storage;
    gresp_storage = gresp_storage + s.cpool_to_deadstemc_storage;
    gresp_storage = gresp_storage + s.cpool_to_livecrootc_storage;
    gresp_storage = gresp_storage + s.cpool_to_deadcrootc_storage;
  }
  if (iscft) {
    gresp_storage = gresp_storage + s.cpool_to_livestemc_storage;
    gresp_storage = gresp_storage + a.cpool_to_grainc_storage;
  }
  s.cpool_to_gresp_storage = gresp_storage * g1 * (1.0 - g2);
}

/// PlantCNPAlloc_RD's column step after DistributeN_RD: the soil uptake
/// becomes the patches' deployed uptake (sminn_to_plant_new, the p2c of
/// sminn_to_npool), and each layer's uptake is rescaled by the ratio.
/// sminn_to_plant and sminp_to_plant are in/out (Allocation2's in).
// ELM: AllocationMod :: PlantCNPAlloc_RD (the rescale after DistributeN_RD, CNP)
KOKKOS_INLINE_FUNCTION
void PlantCNPAllocRDRescaleColumn(int nlevdecomp, double sminn_to_plant_new, double sminp_to_plant_new,
                                  double &sminn_to_plant, double &sminp_to_plant,
                                  double *sminn_to_plant_vr, double *smin_nh4_to_plant_vr,
                                  double *smin_no3_to_plant_vr, double *sminp_to_plant_vr) {
  const double temp_sminn_to_plant = sminn_to_plant;
  const double temp_sminp_to_plant = sminp_to_plant;
  sminn_to_plant = sminn_to_plant_new;
  sminp_to_plant = sminp_to_plant_new;
  for (int j = 0; j < nlevdecomp; ++j) {
    if (temp_sminn_to_plant > 0.0) {
      sminn_to_plant_vr[j] = sminn_to_plant_vr[j] * (sminn_to_plant / temp_sminn_to_plant);
      smin_nh4_to_plant_vr[j] = smin_nh4_to_plant_vr[j] * (sminn_to_plant / temp_sminn_to_plant);
      smin_no3_to_plant_vr[j] = smin_no3_to_plant_vr[j] * (sminn_to_plant / temp_sminn_to_plant);
    } else {
      sminn_to_plant_vr[j] = 0.0;
      smin_nh4_to_plant_vr[j] = 0.0;
      smin_no3_to_plant_vr[j] = 0.0;
    }
    if (temp_sminp_to_plant > 0.0)
      sminp_to_plant_vr[j] = sminp_to_plant_vr[j] * (sminp_to_plant / temp_sminp_to_plant);
    else
      sminp_to_plant_vr[j] = 0.0;
  }
}

}  // namespace KELM

#endif
