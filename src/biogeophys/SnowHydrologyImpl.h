#ifndef KELM_SNOW_HYDROLOGY_IMPL_H
#define KELM_SNOW_HYDROLOGY_IMPL_H

/// @file SnowHydrologyImpl.h
/// Natural-column SnowWater kernel, translated from SnowHydrologyMod.F90.

#include "main/Constants.h"
#include "main/SnowIndexing.h"
#include "data_types/SnowSoilColumnData.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_MathematicalFunctions.hpp>

namespace KELM {

// Snow layer index convention: see main/SnowIndexing.h.

/// Number of aerosol species carried through the snowpack.
constexpr int NAER = 8;
namespace SnowHydroCon {
constexpr double WIMP = 0.05;
constexpr double SSI = 0.033;
}

// ELM: SnowHydrologyMod :: SnowWater
KOKKOS_INLINE_FUNCTION
void SnowWaterColumn(const int c, const SnowSoilColumnData &col,
                     const double dtime) {
  using namespace SnowHydroCon;
  const int snl = col.snl(c);

  if (snl >= 0) {
    col.qflx_snow_melt(c) = col.qflx_snomelt(c);
    col.qflx_top_soil(c) = col.qflx_rain_grnd(c) + col.qflx_snomelt(c);
    if (col.h2osno(c) <= 0.0) {
      col.int_snow(c) = 0.0;
      col.frac_sno(c) = 0.0;
    }
    return;
  }

  const double fse = Kokkos::fmax(col.frac_sno_eff(c), 1.0e-30);
  const int jtop = -snl - 1;

  // Renew the top layer with sublimation/dew and intercepted rainfall.
  double wgdif;
  if (col.do_capsnow(c)) {
    wgdif = col.h2osoi_ice_sno(c, jtop) - fse * col.qflx_sub_snow(c) * dtime;
    col.h2osoi_ice_sno(c, jtop) = Kokkos::fmax(wgdif, 0.0);
    col.h2osoi_liq_sno(c, jtop) += Kokkos::fmin(wgdif, 0.0)
                              - fse * col.qflx_evap_grnd_col(c) * dtime;
  } else {
    wgdif = col.h2osoi_ice_sno(c, jtop) + fse
          * (col.qflx_dew_snow(c) - col.qflx_sub_snow(c)) * dtime;
    col.h2osoi_ice_sno(c, jtop) = Kokkos::fmax(wgdif, 0.0);
    col.h2osoi_liq_sno(c, jtop) += Kokkos::fmin(wgdif, 0.0)
                              + fse * (col.qflx_rain_grnd(c)
                                       + col.qflx_dew_grnd(c)
                                       - col.qflx_evap_grnd_col(c)) * dtime;
  }

  // A negative liquid mass borrows from the layer below, successively, and
  // past the bottom snow layer into the soil. ELM's loop runs
  // j = snl+1 .. 1, adding each deficit to h2osoi_liq(c,j+1): the bottom snow
  // layer's goes to soil layer 1, and soil layer 1, if that leaves it
  // negative, is zeroed and passes it to soil layer 2.
  //
  // The soil now lives in its own array, so the bottom snow layer (j == 0)
  // must not index h2osoi_liq_sno(c, -1). It did, writing one slot before
  // the view: heap corruption on CPU (found with Kokkos bounds checking on
  // urban columns, region05, February) and run-to-run differences on GPU.
  for (int j = jtop; j >= 0; --j) {
    const double deficit = col.h2osoi_liq_sno(c, j);
    if (deficit >= 0.0) break;
    col.h2osoi_liq_sno(c, j) = 0.0;
    if (j > 0) {
      col.h2osoi_liq_sno(c, j - 1) += deficit;
    } else {
      col.h2osoi_liq_soi(c, 0) += deficit;
      const double soil_deficit = col.h2osoi_liq_soi(c, 0);
      if (soil_deficit < 0.0) {
        col.h2osoi_liq_soi(c, 0) = 0.0;
        col.h2osoi_liq_soi(c, 1) += soil_deficit;
      }
    }
  }

  double vol_ice[NLEVSNO] = {};
  double vol_liq[NLEVSNO] = {};
  double eff_porosity[NLEVSNO] = {};
  for (int j = jtop; j >= 0; --j) {
    const double dz = Kokkos::fmax(col.dz_sno(c, j), 1.0e-30);
    vol_ice[j] = Kokkos::fmin(1.0, col.h2osoi_ice_sno(c, j) / (dz * fse * DENICE));
    eff_porosity[j] = 1.0 - vol_ice[j];
    vol_liq[j] = Kokkos::fmin(eff_porosity[j],
        col.h2osoi_liq_sno(c, j) / (dz * fse * DENH2O));
  }

  // Aerosol scavenging travels with the meltwater, species by species, in
  // the same top-to-bottom cascade as the water (ELM SnowHydrologyMod.F90:
  // 320-431). Each species has its own scavenging factor: hydrophillic BC and
  // OC wash out an order of magnitude more readily than hydrophobic, and dust
  // barely at all. Without this the pack only ever GAINS aerosol -- measured
  // on 1x1_glc from a correctly seeded load, the visible albedo drifts 0.007
  // too dark in three days and 0.04-0.06 over a winter.
  //
  // Species order is the shared contract: bcphi, bcpho, ocphi, ocpho, dst1-4.
  constexpr double scvng[NAER] = {0.20, 0.03, 0.20, 0.03,
                                  0.02, 0.02, 0.01, 0.01};

  double qin = 0.0;
  double qout = 0.0;
  double qin_aer[NAER] = {};
  for (int j = jtop; j >= 0; --j) {
    col.h2osoi_liq_sno(c, j) += qin;

    // What washed out of the layer above arrives here before any of it is
    // passed further down.
    double *mss[NAER] = {&col.mss_bcphi(c, j), &col.mss_bcpho(c, j),
                         &col.mss_ocphi(c, j), &col.mss_ocpho(c, j),
                         &col.mss_dst1(c, j),  &col.mss_dst2(c, j),
                         &col.mss_dst3(c, j),  &col.mss_dst4(c, j)};
    for (int q = 0; q < NAER; ++q) *mss[q] += qin_aer[q];

    // vol_liq[j] is NOT recomputed after adding qin. ELM computes vol_liq
    // once, before this loop, from each layer's liquid BEFORE this step's
    // inflow, and its qout uses that value (SnowHydrologyMod.F90: the flow
    // loop adds qin to h2osoi_liq and goes straight to qout). So water
    // arriving from above cannot drain further in the same step. Recomputing
    // here let it: on 1x1_glc at ts 4003, the first melt of the season, the
    // second layer's pre-inflow liquid was under its 1.40 kg holding capacity
    // and ELM kept all 1.59 kg; kELM counted the inflow and passed 0.19 kg on.
    // That was the first snow-layer divergence of the year, and it grew into
    // April's 10-25% top-layer mass gap.
    const double dz = Kokkos::fmax(col.dz_sno(c, j), 1.0e-30);
    qout = Kokkos::fmax(0.0,
        (vol_liq[j] - SSI * eff_porosity[j]) * dz * fse);
    if (j > 0) {
      if (eff_porosity[j] < WIMP || eff_porosity[j - 1] < WIMP) {
        qout = 0.0;
      } else {
        qout = Kokkos::fmin(qout, (1.0 - vol_ice[j - 1] - vol_liq[j - 1])
                             * col.dz_sno(c, j - 1) * fse);
      }
    }
    qout *= 1000.0;
    col.h2osoi_liq_sno(c, j) -= qout;
    qin = qout;

    // ELM's guard: in rare cases a defined snow layer holds no mass at all,
    // and this divides by it.
    const double mss_liqice =
        Kokkos::fmax(col.h2osoi_liq_sno(c, j) + col.h2osoi_ice_sno(c, j),
                     1.0e-30);
    for (int q = 0; q < NAER; ++q) {
      double out = qout * scvng[q] * (*mss[q] / mss_liqice);
      if (out > *mss[q]) out = *mss[q];   // cannot wash out more than is there
      *mss[q] -= out;
      qin_aer[q] = out;
    }
  }

  for (int j = jtop; j >= 0; --j) {
    const double dzmin = col.h2osoi_liq_sno(c, j) / DENH2O
                       + col.h2osoi_ice_sno(c, j) / DENICE;
    col.dz_sno(c, j) = Kokkos::fmax(col.dz_sno(c, j), dzmin);
  }

  col.qflx_snow_melt(c) += qout / dtime;
  col.qflx_top_soil(c) = qout / dtime
                        + (1.0 - col.frac_sno_eff(c)) * col.qflx_rain_grnd(c);
  col.int_snow(c) += col.frac_sno_eff(c)
                   * (col.qflx_dew_snow(c) + col.qflx_dew_grnd(c)
                      + col.qflx_rain_grnd(c)) * dtime;

  // No h2osno/snow_depth resum here: in ELM the unconditional recompute
  // living at what looked like the end of SnowWater (SnowHydrologyMod.F90
  // ~965-995) is actually inside CombineSnowLayers, not SnowWater -- traced
  // by finding ELM's own bulk h2osno stays stale through snowwater_out while
  // the per-layer arrays already carry the renewed mass. SnowLayerCombine-
  // Column below already resums correctly at the matching point; adding one
  // here duplicated it. See plans/STATUS.md, G12.
}

// ELM: SnowHydrologyMod :: SnowCompaction
KOKKOS_INLINE_FUNCTION
void SnowCompactionColumn(const int c, const SnowSoilColumnData &col,
                          const double dtime,
                          const bool soil = true) {   // ELM: col_pp%is_soil .or. is_crop
  constexpr double c2 = 23.0e-3;
  constexpr double c3 = 2.777e-6;
  constexpr double c4 = 0.04;
  constexpr double c5 = 2.0;
  constexpr double dm = 100.0;
  constexpr double eta0 = 9.0e5;
  if (col.snl(c) >= 0) return;

  const double fsno = Kokkos::fmax(col.frac_sno_eff(c), 1.0e-30);
  double burden = 0.0;
  for (int j = -col.snl(c) - 1; j >= 0; --j) {
    const double wx = col.h2osoi_ice_sno(c, j) + col.h2osoi_liq_sno(c, j);
    const double dz = Kokkos::fmax(col.dz_sno(c, j), 1.0e-30);
    const double void_frac = 1.0 - (col.h2osoi_ice_sno(c, j) / DENICE
                                  + col.h2osoi_liq_sno(c, j) / DENH2O) / (fsno * dz);
    if (void_frac > 0.001 && col.h2osoi_ice_sno(c, j) > 0.1) {
      const double bi = col.h2osoi_ice_sno(c, j) / (fsno * dz);
      const double td = TFRZ - col.t_soisno_sno(c, j);
      double ddz1 = -c3 * Kokkos::exp(-c4 * td);
      if (bi > dm) ddz1 *= Kokkos::exp(-46.0e-3 * (bi - dm));
      if (col.h2osoi_liq_sno(c, j) > 0.01 * dz * fsno) ddz1 *= c5;
      const double ddz2 = -(burden + wx / 2.0)
                        * Kokkos::exp(-0.08 * td - c2 * bi) / eta0;
      // Compaction occurring during melt.  ELM runs subgridflag==1 and these
      // are soil columns, so it takes the swe_old/int_snow branch — not the
      // frac_iceold branch, which applies only to non-soil columns.
      double ddz3 = 0.0;
      if (col.imelt(c, ElmSnowSlot(j)) == 1 && !soil) {
        // Non-soil columns (urban): ELM's frac_iceold branch, from the ice
        // fraction at the start of the step (elm_drv_init).
        const double fio = col.frac_iceold(c, ElmSnowSlot(j));
        const double fi = col.h2osoi_ice_sno(c, j) / wx;
        ddz3 = -1.0 / dtime * Kokkos::fmax(0.0, (fio - fi) / fio);
      } else if (col.imelt(c, ElmSnowSlot(j)) == 1) {
        ddz3 = Kokkos::fmax(0.0, Kokkos::fmin(1.0, (col.swe_old(c, ElmSnowSlot(j)) - wx) / wx));
        if ((col.swe_old(c, ElmSnowSlot(j)) - wx) > 0.0) {
          double wsum = 0.0;
          for (int k = 0; k < -col.snl(c); ++k)
            wsum += col.h2osoi_liq_sno(c, k) + col.h2osoi_ice_sno(c, k);
          const double smr = Kokkos::fmin(1.0, wsum / col.int_snow(c));
          const double fsno_melt =
              1.0 - Kokkos::pow(Kokkos::acos(2.0 * smr - 1.0) / RPI, col.n_melt(c));
          ddz3 -= Kokkos::fmax(0.0, (fsno_melt - fsno) / fsno);
        }
        ddz3 = -ddz3 / dtime;
      }
      const double dzmin = (col.h2osoi_ice_sno(c, j) / DENICE
                          + col.h2osoi_liq_sno(c, j) / DENH2O) / fsno;
      col.dz_sno(c, j) = Kokkos::fmax(dz * (1.0 + (ddz1 + ddz2 + ddz3) * dtime), dzmin);
    }
    burden += wx;
  }
}

/// Enthalpy-conserving merge of snow element `l` into element `j`.
/// SnowHydrologyMod.F90, subroutine Combo.
// ELM: SnowHydrologyMod :: Combo
KOKKOS_INLINE_FUNCTION
void SnowCombo(double &dz_j, double &wliq_j, double &wice_j, double &t_j,
               const double dz_l, const double wliq_l, const double wice_l,
               const double t_l) {
  const double dzc   = dz_j + dz_l;
  const double wicec = wice_j + wice_l;
  const double wliqc = wliq_j + wliq_l;
  const double h  = (CPICE * wice_j + CPLIQ * wliq_j) * (t_j - TFRZ) + HFUS * wliq_j;
  const double h2 = (CPICE * wice_l + CPLIQ * wliq_l) * (t_l - TFRZ) + HFUS * wliq_l;
  const double hc = h + h2;
  t_j    = TFRZ + (hc - HFUS * wliqc) / (CPICE * wicec + CPLIQ * wliqc);
  dz_j   = dzc;
  wice_j = wicec;
  wliq_j = wliqc;
}

/// Recompute z and zi over the active snow layers from dz.
// ELM: SnowHydrologyMod :: CombineSnowLayers / DivideSnowLayers (z, zi reset block)
KOKKOS_INLINE_FUNCTION
void SnowResetDepths(const int c, const SnowSoilColumnData &col) {
  // Walks soil-adjacent -> top, which in ELM's z/zi ordering is descending.
  for (int s = 0; s < -col.snl(c); ++s) {
    const int e = ElmSnowSlot(s);
    col.z(c, e)  = col.zi(c, e + 1) - 0.5 * col.dz_sno(c, s);
    col.zi(c, e) = col.zi(c, e + 1) - col.dz_sno(c, s);
  }
}

/// The snow-capping correction of AerosolMasses: on a capped column the top
/// layer's aerosol is scaled by snowmass / (snowmass + qflx_snwcp_ice*dt),
/// so the aerosol leaves with the capped snow and the layer's concentration
/// is held. ELM runs it after the snow layers are rebuilt (AerosolMasses
/// follows HydrologyNoDrainage). A no-op unless do_capsnow: in this project
/// only glacier columns are capped (they cold-start at h2osno_max).
// ELM: AerosolMod :: AerosolMasses (do_capsnow block, use_firn_... off)
KOKKOS_INLINE_FUNCTION
void AerosolMassesCappingColumn(const int c, const SnowSoilColumnData &col,
                                const double qflx_snwcp_ice, const double dtime) {
  const int snl = col.snl(c);
  if (col.do_capsnow(c) == 0 || snl >= 0) return;
  const int top = -snl - 1;   // kELM slot of ELM layer snl+1
  const double snowmass = col.h2osoi_ice_sno(c, top) + col.h2osoi_liq_sno(c, top);
  const double scl = snowmass / (snowmass + qflx_snwcp_ice * dtime);
  col.mss_bcpho(c, top) *= scl;
  col.mss_bcphi(c, top) *= scl;
  col.mss_ocpho(c, top) *= scl;
  col.mss_ocphi(c, top) *= scl;
  col.mss_dst1(c, top)  *= scl;
  col.mss_dst2(c, top)  *= scl;
  col.mss_dst3(c, top)  *= scl;
  col.mss_dst4(c, top)  *= scl;
}

/// AerosolFluxes — ELM AerosolMod.F90:228.
///
/// Deposition of black carbon, organic carbon and four dust bins from the
/// atmosphere into the TOP snow layer. ELM calls it from inside SnowWater
/// (SnowHydrologyMod.F90:439) and says why in its own comment: the deposition
/// goes in after the inter-layer fluxes, "so that some aerosol is in the top
/// layer after deposition, and is not immediately washed out before radiative
/// calculations are done".
///
/// Only the bulk mapping is ported. ELM's `#ifdef MODAL_AER` branch permutes
/// which forc_aer slots are hydrophillic and which hydrophobic; MODAL_AER is
/// not defined in this build (checked in the case's cmake_macros), and
/// porting a branch no configuration here compiles would be code nothing runs
/// -- the class of defect this project keeps finding. If a modal build ever
/// appears, this is where the second mapping goes.
///
/// Note what is NOT here: aerosol scavenging, the transport of aerosol with
/// meltwater between layers (S3). That is a separate and much smaller effect.
/// Deposition is what was missing entirely, and it is what SNICAR needs in
/// order to darken the pack at all.
// ELM: AerosolMod :: AerosolFluxes
KOKKOS_INLINE_FUNCTION
void AerosolFluxesColumn(const int c, const SnowSoilColumnData &col,
                         const double dtime) {
  // ELM's AerosolMasses zeroes mss_* in every INACTIVE snow layer, every
  // step (AerosolMod.F90:154-171), which is what guarantees a slot is clean
  // when it later becomes live. kELM has no AerosolMasses port, so without
  // this a slot keeps whatever aerosol it held when the pack last shrank past
  // it, and CanopyHydrology's new-layer branch -- which sets dz, t_soisno,
  // ice, liq, frac_iceold and snw_rds but NOT the aerosol -- then brings that
  // stale mass back to life. A dead slot going live with old contents is the
  // defect class this project keeps finding; this closes it at the source
  // rather than at each of the paths that create a layer.
  //
  // In H7 the live slots are 0 .. -snl-1, so everything from -snl up is dead.
  for (int j = Kokkos::max(-col.snl(c), 0); j < NLEVSNO; ++j) {
    col.mss_bcphi(c, j) = 0.0;
    col.mss_bcpho(c, j) = 0.0;
    col.mss_ocphi(c, j) = 0.0;
    col.mss_ocpho(c, j) = 0.0;
    col.mss_dst1(c, j) = 0.0;
    col.mss_dst2(c, j) = 0.0;
    col.mss_dst3(c, j) = 0.0;
    col.mss_dst4(c, j) = 0.0;
  }

  // Total deposition fluxes: ELM sets these for EVERY column, snow or not
  // (AerosolMod.F90, the loop over bounds%begc:endc); only the addition to
  // the snow-layer masses below is limited to snow columns. They are
  // diagnostics (history BCDEP/OCDEP/DSTDEP). kELM used to zero them on
  // snow-free columns, which read as zero deposition all summer on 1x1_glc
  // and a 98% error in those fields.
  col.flx_bc_dep(c) = col.forc_aer(c, 0) + col.forc_aer(c, 1) + col.forc_aer(c, 2);
  col.flx_oc_dep(c) = col.forc_aer(c, 3) + col.forc_aer(c, 4) + col.forc_aer(c, 5);
  col.flx_dst_dep(c) = 0.0;
  for (int k = 6; k < 14; ++k) col.flx_dst_dep(c) += col.forc_aer(c, k);

  // ELM's filter_snowc: the MASS goes into snow layers only. A column with no
  // layers has nowhere to put it, and ELM drops it on the floor the same way.
  if (col.snl(c) >= 0) return;

  // Bulk mapping, ELM AerosolMod.F90:326-352. Indices are ELM's minus one.
  const double bc_phidry = col.forc_aer(c, 0);
  const double bc_phodry = col.forc_aer(c, 1);
  const double bc_phiwet = col.forc_aer(c, 2);
  const double oc_phidry = col.forc_aer(c, 3);
  const double oc_phodry = col.forc_aer(c, 4);
  const double oc_phiwet = col.forc_aer(c, 5);

  const double flx_bc_dep_phi = bc_phidry + bc_phiwet;
  const double flx_bc_dep_pho = bc_phodry;
  const double flx_oc_dep_phi = oc_phidry + oc_phiwet;
  const double flx_oc_dep_pho = oc_phodry;

  // Dust: wet and dry of each bin go to the same store, so they are summed
  // here rather than carried apart.
  const double flx_dst_dep_1 = col.forc_aer(c, 6) + col.forc_aer(c, 7);
  const double flx_dst_dep_2 = col.forc_aer(c, 8) + col.forc_aer(c, 9);
  const double flx_dst_dep_3 = col.forc_aer(c, 10) + col.forc_aer(c, 11);
  const double flx_dst_dep_4 = col.forc_aer(c, 12) + col.forc_aer(c, 13);

  // ELM writes mss_*(c, snl(c)+1), its TOP snow layer. In the H7 `_sno`
  // layout slot 0 is soil-adjacent, so the top live layer is -snl-1. Getting
  // this backwards would bury the deposition at the bottom of the pack where
  // it darkens nothing -- the same boundary SnowIndexing.h warns about.
  const int jtop = -col.snl(c) - 1;

  col.mss_bcphi(c, jtop) += flx_bc_dep_phi * dtime;
  col.mss_bcpho(c, jtop) += flx_bc_dep_pho * dtime;
  col.mss_ocphi(c, jtop) += flx_oc_dep_phi * dtime;
  col.mss_ocpho(c, jtop) += flx_oc_dep_pho * dtime;
  col.mss_dst1(c, jtop) += flx_dst_dep_1 * dtime;
  col.mss_dst2(c, jtop) += flx_dst_dep_2 * dtime;
  col.mss_dst3(c, jtop) += flx_dst_dep_3 * dtime;
  col.mss_dst4(c, jtop) += flx_dst_dep_4 * dtime;
}

/// CombineSnowLayers for natural (soil/crop) columns.
/// Aerosol tracers are omitted — SNICAR is not ported.
// ELM: SnowHydrologyMod :: CombineSnowLayers
KOKKOS_INLINE_FUNCTION
void CombineSnowLayersColumn(const int c, const SnowSoilColumnData &col,
                            const double dtime,
                            const bool glacier = false) {  // ELM: lun_pp%itype == istice
  constexpr double dzmin[5] = {0.010, 0.015, 0.025, 0.055, 0.115};
  // ELM zeroes this over filter_snowc (SnowHydrologyMod.F90:874), i.e. only
  // for columns that have snow layers. Zeroing it for every column is the
  // same thing where it matters and safer where it does not: the snow balance
  // is gated on snl < 0, and a column that reaches the check with snl < 0
  // necessarily passed through here, so it never reads a stale value -- but a
  // snow-free column left holding last week's flux is the kind of view this
  // project keeps finding downstream of some later change.
  col.qflx_sl_top_soil(c) = 0.0;
  if (col.snl(c) >= 0) return;

  // ── Drop layers whose ice content has fallen below 0.01 kg/m2 ──
  const int msn_old = col.snl(c);
  for (int j = msn_old + 1; j <= 0; ++j) {
    const int sj = -j;                       // ELM layer j -> kELM slot
    if (col.h2osoi_ice_sno(c, sj) > 0.01) continue;

    // Soil and crop columns push the water into the layer below; for j == 0
    // that layer is the top soil layer.
    // The layer below: another snow slot, or -- when j == 0 -- the top SOIL
    // layer, which now lives in its own array. Keeping the two straight is the
    // whole point of the split; in the old combined layout this was slot
    // NLEVSNO and a single index arithmetic slip crossed the boundary silently.
    const bool into_soil = (j == 0);
    if (into_soil && glacier) {
      // ELM's non-soil branch moves nothing into the column below the snow:
      // the layer's mass leaves the pack here, recorded as qflx_sl_top_soil
      // only by the shift below when layers sit above it.
    } else if (into_soil) {
      // The mass leaving the snowpack for the soil. It is a sink in the snow
      // balance and has no other bookkeeping: h2osno is resummed below over
      // the surviving layers, so without this term the eliminated layer just
      // vanishes from the pack with no matching flux (ELM
      // SnowHydrologyMod.F90:892).
      col.qflx_sl_top_soil(c) =
          (col.h2osoi_liq_sno(c, sj) + col.h2osoi_ice_sno(c, sj)) / dtime;
      col.h2osoi_liq_soi(c, 0) += col.h2osoi_liq_sno(c, sj);
      col.h2osoi_ice_soi(c, 0) += col.h2osoi_ice_sno(c, sj);
    } else {
      col.h2osoi_liq_sno(c, sj - 1) += col.h2osoi_liq_sno(c, sj);
      col.h2osoi_ice_sno(c, sj - 1) += col.h2osoi_ice_sno(c, sj);
      col.dz_sno(c, sj - 1)         += col.dz_sno(c, sj);
    }
    // ELM moves the aerosol load down with the water, but only when the layer
    // below is another snow layer — at j == 0 it is the soil, which carries none.
    if (j != 0) {
      col.mss_bcphi(c, sj - 1) += col.mss_bcphi(c, sj);
      col.mss_bcpho(c, sj - 1) += col.mss_bcpho(c, sj);
      col.mss_ocphi(c, sj - 1) += col.mss_ocphi(c, sj);
      col.mss_ocpho(c, sj - 1) += col.mss_ocpho(c, sj);
      col.mss_dst1(c, sj - 1) += col.mss_dst1(c, sj);
      col.mss_dst2(c, sj - 1) += col.mss_dst2(c, sj);
      col.mss_dst3(c, sj - 1) += col.mss_dst3(c, sj);
      col.mss_dst4(c, sj - 1) += col.mss_dst4(c, sj);
    }

    // Shift everything above this layer down one slot.
    if (j > col.snl(c) + 1 && col.snl(c) < -1) {
      for (int i = j; i >= col.snl(c) + 2; --i) {
        const int si = -i;
        // ELM: a non-soil column records the bottom layer it overwrites.
        if (glacier && i == 0)
          col.qflx_sl_top_soil(c) =
              (col.h2osoi_liq_sno(c, 0) + col.h2osoi_ice_sno(c, 0)) / dtime;
        col.t_soisno_sno(c, si)   = col.t_soisno_sno(c, si + 1);
        col.h2osoi_liq_sno(c, si) = col.h2osoi_liq_sno(c, si + 1);
        col.h2osoi_ice_sno(c, si) = col.h2osoi_ice_sno(c, si + 1);
        col.snw_rds(c, si)    = col.snw_rds(c, si + 1);
        col.dz_sno(c, si)         = col.dz_sno(c, si + 1);
        col.mss_bcphi(c, si) = col.mss_bcphi(c, si + 1);
        col.mss_bcpho(c, si) = col.mss_bcpho(c, si + 1);
        col.mss_ocphi(c, si) = col.mss_ocphi(c, si + 1);
        col.mss_ocpho(c, si) = col.mss_ocpho(c, si + 1);
        col.mss_dst1(c, si) = col.mss_dst1(c, si + 1);
        col.mss_dst2(c, si) = col.mss_dst2(c, si + 1);
        col.mss_dst3(c, si) = col.mss_dst3(c, si + 1);
        col.mss_dst4(c, si) = col.mss_dst4(c, si + 1);
      }
    }
    col.snl(c) = col.snl(c) + 1;
  }

  // ── Column totals over the surviving layers ──
  double h2osno = 0.0, snow_depth = 0.0, zwice = 0.0, zwliq = 0.0;
  for (int sl = 0; sl < -col.snl(c); ++sl) {
    h2osno     += col.h2osoi_ice_sno(c, sl) + col.h2osoi_liq_sno(c, sl);
    snow_depth += col.dz_sno(c, sl);
    zwice      += col.h2osoi_ice_sno(c, sl);
    zwliq      += col.h2osoi_liq_sno(c, sl);
  }
  col.h2osno(c)     = h2osno;
  col.snow_depth(c) = snow_depth;

  // ── Pack too thin or too light to keep as a layer ──
  if (snow_depth > 0.0) {
    const double fsno = col.frac_sno_eff(c);
    if (fsno * snow_depth < 0.01 || h2osno / (fsno * snow_depth) < 50.0) {
      col.snl(c)    = 0;
      h2osno        = zwice;
      col.h2osno(c) = h2osno;
      if (h2osno <= 0.0) { snow_depth = 0.0; col.snow_depth(c) = 0.0; }
      // Liquid ponds on the soil surface.
      for (int q = 0; q < NLEVSNO; ++q) col.mss_bcphi(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_bcpho(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_ocphi(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_ocpho(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_dst1(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_dst2(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_dst3(c, q) = 0.0;
      for (int q = 0; q < NLEVSNO; ++q) col.mss_dst4(c, q) = 0.0;
      col.h2osoi_liq_sno(c, 0) = 0.0;
      // Soil, crop and urban columns take the liquid into soil layer 1; ELM's
      // glacier column discards it (it leaves through qflx_qrgwl, the
      // glacier's water-balance residual).
      if (!glacier) col.h2osoi_liq_soi(c, 0) += zwliq;
    }
  }
  if (col.h2osno(c) <= 0.0) {
    col.snow_depth(c)   = 0.0;
    col.frac_sno(c)     = 0.0;
    col.frac_sno_eff(c) = 0.0;
    col.int_snow(c)     = 0.0;
  }

  // ── Merge layers that are still thinner or lighter than the minimum ──
  if (col.snl(c) < -1) {
    int mssi = 1;
    for (int i = col.snl(c) + 1; i <= 0; ++i) {
      const int si = -i;
      const double fsno = col.frac_sno_eff(c);
      const double wtot = col.h2osoi_ice_sno(c, si) + col.h2osoi_liq_sno(c, si);
      if (fsno * col.dz_sno(c, si) < dzmin[mssi - 1] ||
          wtot / (fsno * col.dz_sno(c, si)) < 50.0) {
        int neibor;
        if (i == col.snl(c) + 1)      neibor = i + 1;  // top node -> below
        else if (i == 0)              neibor = i - 1;  // bottom -> above
        else {
          neibor = i + 1;                              // else thinnest neighbour
          if ((col.dz_sno(c, si + 1) + col.dz_sno(c, si)) <
              (col.dz_sno(c, si - 1) + col.dz_sno(c, si))) neibor = i - 1;
        }
        const int jj = (neibor > i) ? neibor : i;
        const int ll = (neibor > i) ? i : neibor;
        const int sjj = -jj, sll = -ll;

        col.mss_bcphi(c, sjj) += col.mss_bcphi(c, sll);
        col.mss_bcpho(c, sjj) += col.mss_bcpho(c, sll);
        col.mss_ocphi(c, sjj) += col.mss_ocphi(c, sll);
        col.mss_ocpho(c, sjj) += col.mss_ocpho(c, sll);
        col.mss_dst1(c, sjj) += col.mss_dst1(c, sll);
        col.mss_dst2(c, sjj) += col.mss_dst2(c, sll);
        col.mss_dst3(c, sjj) += col.mss_dst3(c, sll);
        col.mss_dst4(c, sjj) += col.mss_dst4(c, sll);

        const double mj = col.h2osoi_liq_sno(c, sjj) + col.h2osoi_ice_sno(c, sjj);
        const double ml = col.h2osoi_liq_sno(c, sll) + col.h2osoi_ice_sno(c, sll);
        col.snw_rds(c, sjj) =
            (col.snw_rds(c, sjj) * mj + col.snw_rds(c, sll) * ml) / (mj + ml);

        double d = col.dz_sno(c, sjj), wl = col.h2osoi_liq_sno(c, sjj),
               wi = col.h2osoi_ice_sno(c, sjj), t = col.t_soisno_sno(c, sjj);
        SnowCombo(d, wl, wi, t, col.dz_sno(c, sll), col.h2osoi_liq_sno(c, sll),
                  col.h2osoi_ice_sno(c, sll), col.t_soisno_sno(c, sll));
        col.dz_sno(c, sjj) = d; col.h2osoi_liq_sno(c, sjj) = wl;
        col.h2osoi_ice_sno(c, sjj) = wi; col.t_soisno_sno(c, sjj) = t;

        // Shift everything above the merged node down one slot.
        if (jj - 1 > col.snl(c) + 1) {
          for (int k = jj - 1; k >= col.snl(c) + 2; --k) {
            const int sk = -k;
            col.t_soisno_sno(c, sk)   = col.t_soisno_sno(c, sk + 1);
            col.h2osoi_ice_sno(c, sk) = col.h2osoi_ice_sno(c, sk + 1);
            col.h2osoi_liq_sno(c, sk) = col.h2osoi_liq_sno(c, sk + 1);
            col.snw_rds(c, sk)    = col.snw_rds(c, sk + 1);
            col.dz_sno(c, sk)         = col.dz_sno(c, sk + 1);
            col.mss_bcphi(c, sk) = col.mss_bcphi(c, sk + 1);
            col.mss_bcpho(c, sk) = col.mss_bcpho(c, sk + 1);
            col.mss_ocphi(c, sk) = col.mss_ocphi(c, sk + 1);
            col.mss_ocpho(c, sk) = col.mss_ocpho(c, sk + 1);
            col.mss_dst1(c, sk) = col.mss_dst1(c, sk + 1);
            col.mss_dst2(c, sk) = col.mss_dst2(c, sk + 1);
            col.mss_dst3(c, sk) = col.mss_dst3(c, sk + 1);
            col.mss_dst4(c, sk) = col.mss_dst4(c, sk + 1);
          }
        }
        col.snl(c) = col.snl(c) + 1;
        if (col.snl(c) >= -1) break;
      } else {
        mssi += 1;
      }
    }
  }

  SnowResetDepths(c, col);
}

/// DivideSnowLayers for natural (non-lake) columns.
// ELM: SnowHydrologyMod :: DivideSnowLayers
KOKKOS_INLINE_FUNCTION
void DivideSnowLayersColumn(const int c, const SnowSoilColumnData &col) {
  if (col.snl(c) >= 0) return;
  const double fsno = col.frac_sno_eff(c);

  // Working arrays are 1-based in ELM; index 0 here is ELM's index 1.
  double dzsno[NLEVSNO] = {}, swice[NLEVSNO] = {}, swliq[NLEVSNO] = {},
         tsno[NLEVSNO] = {}, rds[NLEVSNO] = {};
  // Aerosol species travel with the ice/liquid through every split and cascade.
  double aer[NAER][NLEVSNO] = {};
  int msno = -col.snl(c);
  for (int k = 0; k < msno; ++k) {
    const int sl = -col.snl(c) - 1 - k;
    dzsno[k] = fsno * col.dz_sno(c, sl);
    swice[k] = col.h2osoi_ice_sno(c, sl);
    swliq[k] = col.h2osoi_liq_sno(c, sl);
    tsno[k]  = col.t_soisno_sno(c, sl);
    rds[k]   = col.snw_rds(c, sl);
    aer[0][k] = col.mss_bcphi(c, sl);
    aer[1][k] = col.mss_bcpho(c, sl);
    aer[2][k] = col.mss_ocphi(c, sl);
    aer[3][k] = col.mss_ocpho(c, sl);
    aer[4][k] = col.mss_dst1(c, sl);
    aer[5][k] = col.mss_dst2(c, sl);
    aer[6][k] = col.mss_dst3(c, sl);
    aer[7][k] = col.mss_dst4(c, sl);
  }

  // Split the top layer, then cascade excess thickness downward.
  auto split_even = [&](int a, int b) {
    dzsno[a] *= 0.5; swice[a] *= 0.5; swliq[a] *= 0.5;
    dzsno[b] = dzsno[a]; swice[b] = swice[a]; swliq[b] = swliq[a];
    rds[b] = rds[a];
    for (int q = 0; q < NAER; ++q) { aer[q][a] *= 0.5; aer[q][b] = aer[q][a]; }
  };
  // Move the excess of layer `a` into layer `b`, keeping `a` at `keep`.
  auto cascade = [&](int a, int b, double keep) {
    const double drr = dzsno[a] - keep;
    double propor = drr / dzsno[a];
    const double zwice = propor * swice[a];
    const double zwliq = propor * swliq[a];
    double zaer[NAER];
    for (int q = 0; q < NAER; ++q) zaer[q] = propor * aer[q][a];
    propor = keep / dzsno[a];
    swice[a] *= propor; swliq[a] *= propor; dzsno[a] = keep;
    for (int q = 0; q < NAER; ++q) { aer[q][a] *= propor; aer[q][b] += zaer[q]; }
    // Grain radius of the RECEIVING layer. ELM has two versions of this line
    // (SnowHydrologyMod.F90:1374, :1490, :1608, :1724):
    //
    //   #ifdef MODAL_AER   rds(c,b) = mass-weighted blend of rds(b) and rds(a)
    //   #else              rds(c,b) = rds(c,a)          <- a straight assignment
    //
    // kELM has no MODAL_AER symbol -- it cannot select, so it must hardcode
    // whichever branch the twin actually compiles. MODAL_AER is set only for
    // compsets matching `_ELM%[^_]*BC` (config_component.xml:21); the twin is
    // `1850_DATM%QIA_ELM%SP_...` with ELM_CONFIG_OPTS `-phys elm`, so it is the
    // ASSIGNMENT. This had hardcoded the blend -- the same mistake the aerosol
    // deposition note 330 lines above warns against, and got right.
    //
    // The blend is not a small difference: the transferred sliver is ~1.5% of
    // the receiving layer's mass, so it barely moves rds(b) while ELM replaces
    // it outright. Interior grain radii ran 40-190 um coarse from the first
    // cascade onward (ts 800 of the March probe: kELM [69, 226, 259, 236] vs
    // ELM [71, 74, 74, 74]) -> low albedo -> the March melt excess.
    //
    // If a modal build ever appears, this is the second place that needs the
    // other branch -- see the deposition note for the first.
    rds[b] = rds[a];
    SnowCombo(dzsno[b], swliq[b], swice[b], tsno[b], drr, zwliq, zwice, tsno[a]);
  };

  if (msno == 1 && dzsno[0] > 0.03) {
    msno = 2;
    split_even(0, 1);
    tsno[1] = tsno[0];
  }
  // Each split of layer k+1 is tested only after layer k overflowed its cap
  // and cascaded into k+1, as ELM nests it (SnowHydrologyMod.F90:1396, :1514,
  // :1630). A thin layer k therefore leaves an overfull layer k+1 unsplit.
  if (msno > 1) {
    if (dzsno[0] > 0.02) {
      cascade(0, 1, 0.02);
      if (msno <= 2 && dzsno[1] > 0.07) {
        msno = 3;
        const double dtdz = (tsno[0] - tsno[1]) / ((dzsno[0] + dzsno[1]) / 2.0);
        split_even(1, 2);
        tsno[2] = tsno[1] - dtdz * dzsno[1] / 2.0;
        if (tsno[2] >= TFRZ) tsno[2] = tsno[1];
        else                 tsno[1] = tsno[1] + dtdz * dzsno[1] / 2.0;
      }
    }
  }
  if (msno > 2) {
    if (dzsno[1] > 0.05) {
      cascade(1, 2, 0.05);
      if (msno <= 3 && dzsno[2] > 0.18) {
        msno = 4;
        const double dtdz = (tsno[1] - tsno[2]) / ((dzsno[1] + dzsno[2]) / 2.0);
        split_even(2, 3);
        tsno[3] = tsno[2] - dtdz * dzsno[2] / 2.0;
        if (tsno[3] >= TFRZ) tsno[3] = tsno[2];
        else                 tsno[2] = tsno[2] + dtdz * dzsno[2] / 2.0;
      }
    }
  }
  if (msno > 3) {
    if (dzsno[2] > 0.11) {
      cascade(2, 3, 0.11);
      if (msno <= 4 && dzsno[3] > 0.41) {
        msno = 5;
        const double dtdz = (tsno[2] - tsno[3]) / ((dzsno[2] + dzsno[3]) / 2.0);
        split_even(3, 4);
        tsno[4] = tsno[3] - dtdz * dzsno[3] / 2.0;
        if (tsno[4] >= TFRZ) tsno[4] = tsno[3];
        else                 tsno[3] = tsno[3] + dtdz * dzsno[3] / 2.0;
      }
    }
  }
  if (msno > 4) {
    if (dzsno[3] > 0.23) cascade(3, 4, 0.23);
  }

  col.snl(c) = -msno;
  for (int k = 0; k < msno; ++k) {
    const int sl = -col.snl(c) - 1 - k;
    col.dz_sno(c, sl)         = dzsno[k] / fsno;
    col.h2osoi_ice_sno(c, sl) = swice[k];
    col.h2osoi_liq_sno(c, sl) = swliq[k];
    col.t_soisno_sno(c, sl)   = tsno[k];
    col.snw_rds(c, sl)    = rds[k];
    col.mss_bcphi(c, sl) = aer[0][k];
    col.mss_bcpho(c, sl) = aer[1][k];
    col.mss_ocphi(c, sl) = aer[2][k];
    col.mss_ocpho(c, sl) = aer[3][k];
    col.mss_dst1(c, sl) = aer[4][k];
    col.mss_dst2(c, sl) = aer[5][k];
    col.mss_dst3(c, sl) = aer[6][k];
    col.mss_dst4(c, sl) = aer[7][k];
  }

  SnowResetDepths(c, col);
}

} // namespace KELM

#endif
