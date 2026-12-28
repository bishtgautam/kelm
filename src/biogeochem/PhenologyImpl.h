#ifndef KELM_PHENOLOGY_IMPL_H
#define KELM_PHENOLOGY_IMPL_H

/// @file PhenologyImpl.h
/// CN phenology (ELM PhenologyMod), kELM BGC plan B4 group (d).
///
/// Per-patch KOKKOS_INLINE_FUNCTIONs on the BGC containers (index p), in
/// the order ELM's Phenology calls them. Where ELM writes the same
/// statement for C, N and P, kELM writes it once on the element base
/// structs (R6a) and calls it per element; the assignments are independent,
/// so the order across elements does not change a result. Literals and the
/// order of operations follow ELM.
///
/// Configuration covered: no crop (iscft is .false. on every natural PFT,
/// so CropPhenology, the crop harvest and every iscft branch are absent),
/// nu_com = 'RD', no FATES. Seasonal-deciduous phenology is ported but not
/// exercised on brazil (B-4).

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

// ELM: shr_const_mod SHR_CONST_TKFRZ
constexpr double PHEN_TKFRZ = 273.15;
// ELM: elm_varcon secspday
constexpr double PHEN_SECSPDAY = 86400.0;

/// PhenolParamsInst, read once.
// kELM-only: ELM PhenologyMod :: PhenolParamsType
struct PhenologyParams {
  double crit_dayl = 0.0;         // ELM: PhenolParamsInst%crit_dayl [s]
  double crit_dayl_stress = 0.0;  // ELM: PhenolParamsInst%crit_dayl_stress [s]
  double cumprec_onset = 0.0;     // ELM: PhenolParamsInst%cumprec_onset [mm]
  double ndays_on = 0.0;          // ELM: PhenolParamsInst%ndays_on [days]
  double ndays_off = 0.0;         // ELM: PhenolParamsInst%ndays_off [days]
  double fstor2tran = 0.0;        // ELM: PhenolParamsInst%fstor2tran [-]
  double crit_onset_fdd = 0.0;    // ELM: PhenolParamsInst%crit_onset_fdd [days]
  double crit_onset_swi = 0.0;    // ELM: PhenolParamsInst%crit_onset_swi [days]
  double soilpsi_on = 0.0;        // ELM: PhenolParamsInst%soilpsi_on [MPa]
  double crit_offset_fdd = 0.0;   // ELM: PhenolParamsInst%crit_offset_fdd [days]
  double crit_offset_swi = 0.0;   // ELM: PhenolParamsInst%crit_offset_swi [days]
  double soilpsi_off = 0.0;       // ELM: PhenolParamsInst%soilpsi_off [MPa]
  double lwtop = 0.0;             // ELM: PhenolParamsInst%lwtop [1/yr]; PhenologyInit divides by 31536000
};

/// The PFT columns phenology, growth respiration and the litter split read.
// kELM-only: ELM veg_vp / pftvarcon, by itype
struct PhenologyPftParams {
  double evergreen = 0.0;     // ELM: veg_vp%evergreen
  double season_decid = 0.0;  // ELM: veg_vp%season_decid
  double stress_decid = 0.0;  // ELM: veg_vp%stress_decid
  double leaf_long = 0.0;     // ELM: veg_vp%leaf_long [yr]
  double froot_long = 0.0;    // ELM: veg_vp%froot_long [yr]
  double lflitcn = 0.0;       // ELM: veg_vp%lflitcn
  double lflitcp = 0.0;       // ELM: veg_vp%lflitcp
  double lf_flab = 0.0;       // ELM: veg_vp%lf_flab
  double lf_fcel = 0.0;       // ELM: veg_vp%lf_fcel
  double lf_flig = 0.0;       // ELM: veg_vp%lf_flig
  double fr_flab = 0.0;       // ELM: veg_vp%fr_flab
  double fr_fcel = 0.0;       // ELM: veg_vp%fr_fcel
  double fr_flig = 0.0;       // ELM: veg_vp%fr_flig
};

// ------------------------------------------------------- element helpers

/// Onset ends: the transfer fluxes and transfer pools go to 0.
// kELM-only: ELM's per-element block inside CNSeasonDecidPhenology / CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void PhenologyOnsetEnd(int p, bool woody, const VegElementState &s, const VegElementFlux &f) {
  f.leaf_xfer_to_leaf(p) = 0.0;
  f.froot_xfer_to_froot(p) = 0.0;
  if (woody) {
    f.livestem_xfer_to_livestem(p) = 0.0;
    f.deadstem_xfer_to_deadstem(p) = 0.0;
    f.livecroot_xfer_to_livecroot(p) = 0.0;
    f.deadcroot_xfer_to_deadcroot(p) = 0.0;
  }
  s.leaf_xfer(p) = 0.0;
  s.froot_xfer(p) = 0.0;
  if (woody) {
    s.livestem_xfer(p) = 0.0;
    s.deadstem_xfer(p) = 0.0;
    s.livecroot_xfer(p) = 0.0;
    s.deadcroot_xfer(p) = 0.0;
  }
}

/// Onset starts: a fraction fstor2tran of storage moves to transfer this step.
// kELM-only: ELM's per-element block inside CNSeasonDecidPhenology / CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void PhenologyOnsetStart(int p, bool woody, double fstor2tran, double dt, const VegElementState &s,
                         const VegElementFlux &f) {
  f.leaf_storage_to_xfer(p) = fstor2tran * s.leaf_storage(p) / dt;
  f.froot_storage_to_xfer(p) = fstor2tran * s.froot_storage(p) / dt;
  if (woody) {
    f.livestem_storage_to_xfer(p) = fstor2tran * s.livestem_storage(p) / dt;
    f.deadstem_storage_to_xfer(p) = fstor2tran * s.deadstem_storage(p) / dt;
    f.livecroot_storage_to_xfer(p) = fstor2tran * s.livecroot_storage(p) / dt;
    f.deadcroot_storage_to_xfer(p) = fstor2tran * s.deadcroot_storage(p) / dt;
  }
}

/// Background transfer: storage to transfer at rate bgtr.
// kELM-only: ELM's per-element block inside CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void PhenologyBackgroundTransfer(int p, bool woody, double bgtr, const VegElementState &s,
                                 const VegElementFlux &f) {
  f.leaf_storage_to_xfer(p) = s.leaf_storage(p) * bgtr;
  f.froot_storage_to_xfer(p) = s.froot_storage(p) * bgtr;
  if (woody) {
    f.livestem_storage_to_xfer(p) = s.livestem_storage(p) * bgtr;
    f.deadstem_storage_to_xfer(p) = s.deadstem_storage(p) * bgtr;
    f.livecroot_storage_to_xfer(p) = s.livecroot_storage(p) * bgtr;
    f.deadcroot_storage_to_xfer(p) = s.deadcroot_storage(p) * bgtr;
  }
}

/// Transfer pools to display pools at rate t1 (onset growth).
// kELM-only: ELM's per-element block inside CNOnsetGrowth
KOKKOS_INLINE_FUNCTION
void PhenologyXferRate(int p, bool woody, double t1, const VegElementState &s, const VegElementFlux &f) {
  f.leaf_xfer_to_leaf(p) = t1 * s.leaf_xfer(p);
  f.froot_xfer_to_froot(p) = t1 * s.froot_xfer(p);
  if (woody) {
    f.livestem_xfer_to_livestem(p) = t1 * s.livestem_xfer(p);
    f.deadstem_xfer_to_deadstem(p) = t1 * s.deadstem_xfer(p);
    f.livecroot_xfer_to_livecroot(p) = t1 * s.livecroot_xfer(p);
    f.deadcroot_xfer_to_deadcroot(p) = t1 * s.deadcroot_xfer(p);
  }
}

/// Transfer pools to display pools in one step (background transfer growth).
// kELM-only: ELM's per-element block inside CNOnsetGrowth
KOKKOS_INLINE_FUNCTION
void PhenologyXferAll(int p, bool woody, double dt, const VegElementState &s, const VegElementFlux &f) {
  f.leaf_xfer_to_leaf(p) = s.leaf_xfer(p) / dt;
  f.froot_xfer_to_froot(p) = s.froot_xfer(p) / dt;
  if (woody) {
    f.livestem_xfer_to_livestem(p) = s.livestem_xfer(p) / dt;
    f.deadstem_xfer_to_deadstem(p) = s.deadstem_xfer(p) / dt;
    f.livecroot_xfer_to_livecroot(p) = s.livecroot_xfer(p) / dt;
    f.deadcroot_xfer_to_deadcroot(p) = s.deadcroot_xfer(p) / dt;
  }
}

// ------------------------------------------------------------- per patch

// ELM: PhenologyMod :: PhenologyClimate (the soil-patch loop; the crop part is absent)
KOKKOS_INLINE_FUNCTION
void PhenologyClimatePatch(int p, const CNStatePatch &cn, double t_ref2m, double fracday, double dayspyr) {
  cn.tempavg_t2m(p) = cn.tempavg_t2m(p) + t_ref2m * (fracday / dayspyr);
}

// ELM: PhenologyMod :: CNEvergreenPhenology
KOKKOS_INLINE_FUNCTION
void CNEvergreenPhenologyPatch(int p, const CNStatePatch &cn, const PhenologyPftParams &pft, double dayspyr) {
  if (pft.evergreen == 1.0) {
    cn.bglfr_leaf(p) = 1.0 / (pft.leaf_long * dayspyr * PHEN_SECSPDAY);
    cn.bglfr_froot(p) = 1.0 / (pft.froot_long * dayspyr * PHEN_SECSPDAY);
    cn.bgtr(p) = 0.0;
    cn.lgsf(p) = 0.0;
  }
}

/// Offset or onset period ends, the part both deciduous habits share.
// kELM-only: the counter blocks ELM repeats in CNSeasonDecidPhenology and CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void PhenologyCounters(int p, const BgcPatchData &pat, bool woody, double dt) {
  const CNStatePatch &cn = pat.cnstate;
  if (cn.offset_flag(p) == 1.0) {
    cn.offset_counter(p) = cn.offset_counter(p) - dt;
    if (cn.offset_counter(p) == 0.0) {
      cn.offset_flag(p) = 0.0;
      cn.offset_counter(p) = 0.0;
      cn.dormant_flag(p) = 1.0;
      cn.days_active(p) = 0.0;
      pat.cf.prev_leafc_to_litter(p) = 0.0;
      pat.cf.prev_frootc_to_litter(p) = 0.0;
    }
  }
  if (cn.onset_flag(p) == 1.0) {
    cn.onset_counter(p) = cn.onset_counter(p) - dt;
    if (cn.onset_counter(p) == 0.0) {
      cn.onset_flag(p) = 0.0;
      cn.onset_counter(p) = 0.0;
      PhenologyOnsetEnd(p, woody, pat.cs.base, pat.cf.base);
      PhenologyOnsetEnd(p, woody, pat.ns.base, pat.nf.base);
      PhenologyOnsetEnd(p, woody, pat.ps.base, pat.pf.base);
    }
  }
}

/// Onset: start the transfer of storage, for C (with growth respiration
/// storage on woody patches), N and P.
// kELM-only: the onset block ELM repeats in CNSeasonDecidPhenology and CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void PhenologyStartOnset(int p, const BgcPatchData &pat, bool woody, const PhenologyParams &ph, double dt) {
  pat.cnstate.onset_counter(p) = ph.ndays_on * PHEN_SECSPDAY;
  PhenologyOnsetStart(p, woody, ph.fstor2tran, dt, pat.cs.base, pat.cf.base);
  if (woody) pat.cf.gresp_storage_to_xfer(p) = ph.fstor2tran * pat.cs.gresp_storage(p) / dt;
  PhenologyOnsetStart(p, woody, ph.fstor2tran, dt, pat.ns.base, pat.nf.base);
  PhenologyOnsetStart(p, woody, ph.fstor2tran, dt, pat.ps.base, pat.pf.base);
}

/// t_soi3 is the column's soil temperature on ELM layer 3; dayl and
/// prev_dayl the gridcell's day length now and at the previous step.
// ELM: PhenologyMod :: CNSeasonDecidPhenology
KOKKOS_INLINE_FUNCTION
void CNSeasonDecidPhenologyPatch(int p, const BgcPatchData &pat, const PhenologyPftParams &pft, bool woody,
                                 const PhenologyParams &ph, double t_soi3, double dayl, double prev_dayl,
                                 double dt, double fracday) {
  if (pft.season_decid != 1.0) return;
  const CNStatePatch &cn = pat.cnstate;
  cn.bglfr_leaf(p) = 0.0;
  cn.bglfr_froot(p) = 0.0;
  cn.bgtr(p) = 0.0;
  cn.lgsf(p) = 0.0;
  const double crit_onset_gdd = Kokkos::exp(4.8 + 0.13 * (cn.annavg_t2m(p) - PHEN_TKFRZ));
  const double ws_flag = (dayl >= prev_dayl) ? 1.0 : 0.0;
  PhenologyCounters(p, pat, woody, dt);
  if (cn.dormant_flag(p) == 1.0) {
    if (cn.onset_gddflag(p) == 0.0 && ws_flag == 1.0) {
      cn.onset_gddflag(p) = 1.0;
      cn.onset_gdd(p) = 0.0;
    }
    if (cn.onset_gddflag(p) == 1.0 && ws_flag == 0.0) {
      cn.onset_gddflag(p) = 0.0;
      cn.onset_gdd(p) = 0.0;
    }
    if (cn.onset_gddflag(p) == 1.0 && t_soi3 > PHEN_TKFRZ) {
      cn.onset_gdd(p) = cn.onset_gdd(p) + (t_soi3 - PHEN_TKFRZ) * fracday;
    }
    if (cn.onset_gdd(p) > crit_onset_gdd) {
      cn.onset_flag(p) = 1.0;
      cn.dormant_flag(p) = 0.0;
      cn.onset_gddflag(p) = 0.0;
      cn.onset_gdd(p) = 0.0;
      PhenologyStartOnset(p, pat, woody, ph, dt);
    }
  } else if (cn.offset_flag(p) == 0.0) {
    if (ws_flag == 0.0 && dayl < ph.crit_dayl) {
      cn.offset_flag(p) = 1.0;
      cn.offset_counter(p) = ph.ndays_off * PHEN_SECSPDAY;
      pat.cf.prev_leafc_to_litter(p) = 0.0;
      pat.cf.prev_frootc_to_litter(p) = 0.0;
    }
  }
}

/// t_soi3 and psi3 are the column's soil temperature and soil water
/// potential on ELM layer 3; prec10 the topounit's 10-day mean
/// precipitation [mm/s].
// ELM: PhenologyMod :: CNStressDecidPhenology
KOKKOS_INLINE_FUNCTION
void CNStressDecidPhenologyPatch(int p, const BgcPatchData &pat, const PhenologyPftParams &pft, bool woody,
                                 const PhenologyParams &ph, double t_soi3, double psi3, double dayl,
                                 double prec10, double dt, double fracday, double dayspyr) {
  if (pft.stress_decid != 1.0) return;
  const CNStatePatch &cn = pat.cnstate;
  const double soilt = t_soi3, psi = psi3;
  const double crit_onset_gdd = Kokkos::exp(4.8 + 0.13 * (cn.annavg_t2m(p) - PHEN_TKFRZ));
  PhenologyCounters(p, pat, woody, dt);
  if (cn.dormant_flag(p) == 1.0) {
    if (cn.onset_gddflag(p) == 0.0 && soilt < PHEN_TKFRZ) cn.onset_fdd(p) = cn.onset_fdd(p) + fracday;
    if (cn.onset_fdd(p) > ph.crit_onset_fdd) {
      cn.onset_gddflag(p) = 1.0;
      cn.onset_fdd(p) = 0.0;
      cn.onset_swi(p) = 0.0;
    }
    if (cn.onset_gddflag(p) == 1.0 && soilt > PHEN_TKFRZ) {
      cn.onset_gdd(p) = cn.onset_gdd(p) + (soilt - PHEN_TKFRZ) * fracday;
    }
    if (psi >= ph.soilpsi_on) cn.onset_swi(p) = cn.onset_swi(p) + fracday;
    if (cn.onset_swi(p) > ph.crit_onset_swi) {
      cn.onset_flag(p) = 1.0;
      if (cn.onset_gddflag(p) == 1.0 && cn.onset_gdd(p) < crit_onset_gdd) cn.onset_flag(p) = 0.0;
    }
    if (cn.onset_flag(p) == 1.0 && dayl <= ph.crit_dayl_stress) {
      cn.onset_flag(p) = 0.0;
    }
    // nu_com == 'RD'
    if (prec10 * 86400.0 * 10.0 < ph.cumprec_onset) {
      cn.onset_flag(p) = 0.0;
    }
    if (cn.onset_flag(p) == 1.0) {
      cn.dormant_flag(p) = 0.0;
      cn.days_active(p) = 0.0;
      cn.onset_gddflag(p) = 0.0;
      cn.onset_fdd(p) = 0.0;
      cn.onset_gdd(p) = 0.0;
      cn.onset_swi(p) = 0.0;
      PhenologyStartOnset(p, pat, woody, ph, dt);
    }
  } else if (cn.offset_flag(p) == 0.0) {
    if (psi <= ph.soilpsi_off) {
      cn.offset_swi(p) = cn.offset_swi(p) + fracday;
      if (cn.offset_swi(p) >= ph.crit_offset_swi && cn.onset_flag(p) == 0.0) cn.offset_flag(p) = 1.0;
    } else if (psi >= ph.soilpsi_on) {
      cn.offset_swi(p) = cn.offset_swi(p) - fracday;
      cn.offset_swi(p) = Kokkos::fmax(cn.offset_swi(p), 0.0);
    }
    if (cn.offset_fdd(p) > 0.0 && soilt > PHEN_TKFRZ) {
      cn.offset_fdd(p) = cn.offset_fdd(p) - fracday;
      cn.offset_fdd(p) = Kokkos::fmax(0.0, cn.offset_fdd(p));
    }
    if (soilt <= PHEN_TKFRZ) {
      cn.offset_fdd(p) = cn.offset_fdd(p) + fracday;
      if (cn.offset_fdd(p) > ph.crit_offset_fdd && cn.onset_flag(p) == 0.0) cn.offset_flag(p) = 1.0;
    }
    if (dayl <= ph.crit_dayl_stress) {
      cn.offset_flag(p) = 1.0;
    }
    if (cn.offset_flag(p) == 1.0) {
      cn.offset_fdd(p) = 0.0;
      cn.offset_swi(p) = 0.0;
      cn.offset_counter(p) = ph.ndays_off * PHEN_SECSPDAY;
      pat.cf.prev_leafc_to_litter(p) = 0.0;
      pat.cf.prev_frootc_to_litter(p) = 0.0;
    }
  }
  if (cn.dormant_flag(p) == 0.0) {
    cn.days_active(p) = cn.days_active(p) + fracday;
  }
  cn.lgsf(p) = Kokkos::fmax(Kokkos::fmin((cn.days_active(p) - dayspyr) / dayspyr, 1.0), 0.0);
  if (cn.offset_flag(p) == 1.0) {
    cn.bglfr_leaf(p) = 0.0;
    cn.bglfr_froot(p) = 0.0;
  } else {
    cn.bglfr_leaf(p) = (1.0 / (pft.leaf_long * dayspyr * PHEN_SECSPDAY)) * cn.lgsf(p);
    cn.bglfr_froot(p) = (1.0 / (pft.froot_long * dayspyr * PHEN_SECSPDAY)) * cn.lgsf(p);
  }
  if (cn.onset_flag(p) == 1.0) {
    cn.bgtr(p) = 0.0;
  } else {
    cn.bgtr(p) = (1.0 / (dayspyr * PHEN_SECSPDAY)) * cn.lgsf(p);
    PhenologyBackgroundTransfer(p, woody, cn.bgtr(p), pat.cs.base, pat.cf.base);
    if (woody) pat.cf.gresp_storage_to_xfer(p) = pat.cs.gresp_storage(p) * cn.bgtr(p);
    PhenologyBackgroundTransfer(p, woody, cn.bgtr(p), pat.ns.base, pat.nf.base);
    PhenologyBackgroundTransfer(p, woody, cn.bgtr(p), pat.ps.base, pat.pf.base);
  }
}

// ELM: PhenologyMod :: CNOnsetGrowth
KOKKOS_INLINE_FUNCTION
/// perennial_crop: use_crop and percrop == 1 (ELM's second t1 = 1/dt test).
void CNOnsetGrowthPatch(int p, const BgcPatchData &pat, bool woody, double dt, bool perennial_crop = false) {
  const CNStatePatch &cn = pat.cnstate;
  if (cn.onset_flag(p) == 1.0) {
    const double t1 = (cn.onset_counter(p) == dt || perennial_crop) ? 1.0 / dt : 2.0 / (cn.onset_counter(p));
    PhenologyXferRate(p, woody, t1, pat.cs.base, pat.cf.base);
    PhenologyXferRate(p, woody, t1, pat.ns.base, pat.nf.base);
    PhenologyXferRate(p, woody, t1, pat.ps.base, pat.pf.base);
  }
  if (cn.bgtr(p) > 0.0) {
    PhenologyXferAll(p, woody, dt, pat.cs.base, pat.cf.base);
    PhenologyXferAll(p, woody, dt, pat.ns.base, pat.nf.base);
    PhenologyXferAll(p, woody, dt, pat.ps.base, pat.pf.base);
  }
}

/// leafcn etc. are the patch's PFT C:N and C:P ratios (AllocPftParams).
// ELM: PhenologyMod :: CNOffsetLitterfall
KOKKOS_INLINE_FUNCTION
void CNOffsetLitterfallPatch(int p, const BgcPatchData &pat, const PhenologyPftParams &pft, double leafcn,
                             double frootcn, double leafcp, double frootcp, double dt) {
  const CNStatePatch &cn = pat.cnstate;
  if (cn.offset_flag(p) != 1.0) return;
  const VegElementFlux &cf = pat.cf.base, &nf = pat.nf.base, &pf = pat.pf.base;
  if (cn.offset_counter(p) == dt) {
    const double t1 = 1.0 / dt;
    // not iscft
    cf.leaf_to_litter(p) = t1 * pat.cs.base.leaf(p) + cf.pool_to_leaf(p);
    cf.froot_to_litter(p) = t1 * pat.cs.base.froot(p) + cf.pool_to_froot(p);
  } else {
    const double t1 = dt * 2.0 / (cn.offset_counter(p) * cn.offset_counter(p));
    cf.leaf_to_litter(p) = pat.cf.prev_leafc_to_litter(p) +
                           t1 * (pat.cs.base.leaf(p) - pat.cf.prev_leafc_to_litter(p) * cn.offset_counter(p));
    cf.froot_to_litter(p) = pat.cf.prev_frootc_to_litter(p) +
                            t1 * (pat.cs.base.froot(p) - pat.cf.prev_frootc_to_litter(p) * cn.offset_counter(p));
  }
  // nu_com == 'RD', not iscft
  nf.leaf_to_litter(p) = cf.leaf_to_litter(p) / pft.lflitcn;
  pat.nf.nutrient.leaf_to_retrans(p) = (cf.leaf_to_litter(p) / leafcn) - nf.leaf_to_litter(p);
  nf.froot_to_litter(p) = cf.froot_to_litter(p) / frootcn;
  pf.leaf_to_litter(p) = cf.leaf_to_litter(p) / pft.lflitcp;
  pat.pf.nutrient.leaf_to_retrans(p) = (cf.leaf_to_litter(p) / leafcp) - pf.leaf_to_litter(p);
  pf.froot_to_litter(p) = cf.froot_to_litter(p) / frootcp;
  pat.cf.prev_leafc_to_litter(p) = cf.leaf_to_litter(p);
  pat.cf.prev_frootc_to_litter(p) = cf.froot_to_litter(p);
}

// ELM: PhenologyMod :: CNBackgroundLitterfall
KOKKOS_INLINE_FUNCTION
void CNBackgroundLitterfallPatch(int p, const BgcPatchData &pat, const PhenologyPftParams &pft, double leafcn,
                                 double frootcn, double leafcp, double frootcp) {
  const CNStatePatch &cn = pat.cnstate;
  if (cn.bglfr_leaf(p) > 0.0) {
    const VegElementFlux &cf = pat.cf.base, &nf = pat.nf.base, &pf = pat.pf.base;
    cf.leaf_to_litter(p) = cn.bglfr_leaf(p) * pat.cs.base.leaf(p);
    cf.froot_to_litter(p) = cn.bglfr_froot(p) * pat.cs.base.froot(p);
    // nu_com == 'RD'
    nf.leaf_to_litter(p) = cf.leaf_to_litter(p) / pft.lflitcn;
    pat.nf.nutrient.leaf_to_retrans(p) = (cf.leaf_to_litter(p) / leafcn) - nf.leaf_to_litter(p);
    nf.froot_to_litter(p) = cf.froot_to_litter(p) / frootcn;
    pf.leaf_to_litter(p) = cf.leaf_to_litter(p) / pft.lflitcp;
    pat.pf.nutrient.leaf_to_retrans(p) = (cf.leaf_to_litter(p) / leafcp) - pf.leaf_to_litter(p);
    pf.froot_to_litter(p) = cf.froot_to_litter(p) / frootcp;
  }
}

/// lwtop is PhenolParamsInst%lwtop / 31536000 [1/s], as PhenologyInit sets it.
// ELM: PhenologyMod :: CNLivewoodTurnover
KOKKOS_INLINE_FUNCTION
void CNLivewoodTurnoverPatch(int p, const BgcPatchData &pat, bool woody, double lwtop, double livewdcn,
                             double deadwdcn, double livewdcp, double deadwdcp) {
  if (!woody) return;
  // nu_com == 'RD'
  double ctovr = pat.cs.base.livestem(p) * lwtop;
  double ntovr = ctovr / livewdcn;
  double ptovr = ctovr / livewdcp;
  pat.cf.base.livestem_to_deadstem(p) = ctovr;
  pat.nf.base.livestem_to_deadstem(p) = ctovr / deadwdcn;
  pat.nf.nutrient.livestem_to_retrans(p) = ntovr - pat.nf.base.livestem_to_deadstem(p);
  pat.pf.base.livestem_to_deadstem(p) = ctovr / deadwdcp;
  pat.pf.nutrient.livestem_to_retrans(p) = ptovr - pat.pf.base.livestem_to_deadstem(p);
  ctovr = pat.cs.base.livecroot(p) * lwtop;
  ntovr = ctovr / livewdcn;
  ptovr = ctovr / livewdcp;
  pat.cf.base.livecroot_to_deadcroot(p) = ctovr;
  pat.nf.base.livecroot_to_deadcroot(p) = ctovr / deadwdcn;
  pat.nf.nutrient.livecroot_to_retrans(p) = ntovr - pat.nf.base.livecroot_to_deadcroot(p);
  pat.pf.base.livecroot_to_deadcroot(p) = ctovr / deadwdcp;
  pat.pf.nutrient.livecroot_to_retrans(p) = ptovr - pat.pf.base.livecroot_to_deadcroot(p);
}

/// One patch's litterfall onto its column's three litter pools, level j,
/// for one element: `litr` is the column's base flux record, `veg` the
/// patch's.
// kELM-only: ELM's per-element statements inside CNLitterToColumn
KOKKOS_INLINE_FUNCTION
void LitterToColumnElement(int c, int j, int p, const PhenologyPftParams &pft, double wt_col, double leaf_prof,
                           double froot_prof, const VegElementFlux &veg, const ColElementFlux &litr) {
  litr.phenology_to_litr_met(c, j) =
      litr.phenology_to_litr_met(c, j) + veg.leaf_to_litter(p) * pft.lf_flab * wt_col * leaf_prof;
  litr.phenology_to_litr_cel(c, j) =
      litr.phenology_to_litr_cel(c, j) + veg.leaf_to_litter(p) * pft.lf_fcel * wt_col * leaf_prof;
  litr.phenology_to_litr_lig(c, j) =
      litr.phenology_to_litr_lig(c, j) + veg.leaf_to_litter(p) * pft.lf_flig * wt_col * leaf_prof;
}
// kELM-only: ELM's per-element fine root statements inside CNLitterToColumn
KOKKOS_INLINE_FUNCTION
void FrootLitterToColumnElement(int c, int j, int p, const PhenologyPftParams &pft, double wt_col,
                                double froot_prof, const VegElementFlux &veg, const ColElementFlux &litr) {
  litr.phenology_to_litr_met(c, j) =
      litr.phenology_to_litr_met(c, j) + veg.froot_to_litter(p) * pft.fr_flab * wt_col * froot_prof;
  litr.phenology_to_litr_cel(c, j) =
      litr.phenology_to_litr_cel(c, j) + veg.froot_to_litter(p) * pft.fr_fcel * wt_col * froot_prof;
  litr.phenology_to_litr_lig(c, j) =
      litr.phenology_to_litr_lig(c, j) + veg.froot_to_litter(p) * pft.fr_flig * wt_col * froot_prof;
}

/// Patch p's contribution to its column c at level j, in ELM's statement
/// order: leaf C, N, P, then fine root C, N, P.
// ELM: PhenologyMod :: CNLitterToColumn (the body of its patch loop)
KOKKOS_INLINE_FUNCTION
void CNLitterToColumnPatch(int c, int j, int p, const BgcPatchData &pat, const BgcColumnData &col,
                           const PhenologyPftParams &pft, double wt_col) {
  const double lp = pat.cnstate.leaf_prof(p, j), fp = pat.cnstate.froot_prof(p, j);
  LitterToColumnElement(c, j, p, pft, wt_col, lp, fp, pat.cf.base, col.cf.base);
  LitterToColumnElement(c, j, p, pft, wt_col, lp, fp, pat.nf.base, col.nf.base);
  LitterToColumnElement(c, j, p, pft, wt_col, lp, fp, pat.pf.base, col.pf.base);
  FrootLitterToColumnElement(c, j, p, pft, wt_col, fp, pat.cf.base, col.cf.base);
  FrootLitterToColumnElement(c, j, p, pft, wt_col, fp, pat.nf.base, col.nf.base);
  FrootLitterToColumnElement(c, j, p, pft, wt_col, fp, pat.pf.base, col.pf.base);
}

}  // namespace KELM

#endif
