/// @file SoilHydrologyImpl.h
/// WaterTable and Drainage — ports of the subroutines of the same names in
/// ELM's `components/elm/src/biogeophys/SoilHydrologyMod.F90`.
///
/// ELM's call sites, which fix where these belong in the timestep:
///   WaterTable  HydrologyNoDrainageMod.F90:290, i.e. after SoilWater and
///               before the snow kernels.
///   Drainage    HydrologyDrainageMod.F90:151, the first thing that module
///               does, hence run at the top of ComputeHydrologyDrainage.
///
/// Configuration assumed, all verified against the ELM twin's own namelist
/// and defaults rather than guessed:
///   use_vsfm = false, use_vichydro = false, use_ocn_lnd_one_way = false,
///   zengdecker_2009_with_var_soil_thick = false (SoilWaterMovementMod.F90:62,
///   only set true under use_var_soil_thick), use_firn_percolation_and_
///   compaction = false (elm_varctl.F90:395 — which is why excess layer-1 ice
///   goes to qflx_snwcp_ice and qflx_ice_runoff_xs is not needed here).
///   origflag/h2osfcflag come from the kELM config scalars.
/// Urban columns are out of scope: these kernels run on the natural
/// hydrology filter only, and ELM's urban branches are separate loops.
/// Irrigation is likewise out of scope (no crop/irrigation in SP mode), so
/// ELM's qflx_grnd_irrig term in the qcharge block is identically zero and
/// is omitted rather than carried as a always-zero view.
///
/// Every ELM loop here is independent per column, and all of ELM's
/// intermediates (jwt, rsub_top, dzmm, xs, fff, ...) are per-column scalars,
/// so each column maps to one Kokkos thread with plain local variables.
#ifndef KELM_SOIL_HYDROLOGY_IMPL_H
#define KELM_SOIL_HYDROLOGY_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SoilHydrologyData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Index of the layer immediately above the water table, ELM's repeated
/// "allow jwt to equal zero when zwt is in top layer" block. Returns a
/// 0-based layer index in [-1, nlevbed-1]; -1 corresponds to ELM's jwt==0
/// (water table inside the top layer).
// ELM: SoilHydrologyMod :: WaterTable / Drainage (jwt block)
KOKKOS_INLINE_FUNCTION
int ComputeJwt(const SoilHydrologyData &d, int c, int nlevbed) {
  int jwt = nlevbed - 1; // ELM: jwt = nlevbed, 1-based
  for (int j = 0; j < nlevbed; ++j) {
    if (d.zwt(c) <= d.zi(c, j + 1)) { // zi is interface *below* layer j
      jwt = j - 1;
      break;
    }
  }
  return jwt;
}

/// Analytical aquifer specific yield, ELM's
///   rous = watsat*(1 - (1 + 1e3*zwt/sucsat)^(-1/bsw)), floored at 0.02.
// ELM: SoilHydrologyMod :: WaterTable / Drainage (rous block)
KOKKOS_INLINE_FUNCTION
double SpecificYield(const SoilHydrologyData &d, int c, int j, double zwt) {
  const double s = d.watsat(c, j) *
                   (1.0 - Kokkos::pow(1.0 + 1.0e3 * zwt / d.sucsat(c, j),
                                      -1.0 / d.bsw(c, j)));
  return Kokkos::fmax(s, 0.02);
}

/// Frost table index: ELM's "first frozen layer with an unfrozen layer above
/// it". Returns a 0-based layer index.
// ELM: SoilHydrologyMod :: WaterTable / Drainage (frost table block)
KOKKOS_INLINE_FUNCTION
int FrostTableIndex(const SoilHydrologyData &d, int c, int nlevbed) {
  int k_frz = (d.t_soisno(c, 0) > TFRZ) ? nlevbed - 1 : 0;
  for (int k = 1; k < nlevbed; ++k) {
    if (d.t_soisno(c, k - 1) > TFRZ && d.t_soisno(c, k) <= TFRZ) {
      k_frz = k;
      break;
    }
  }
  return k_frz;
}

/// Locate the perched water table and write zwt_perched/frost_table.
/// Shared by WaterTable and Drainage, which run the identical block.
/// Returns k_perch so Drainage can reuse it for its drainage loop.
// ELM: SoilHydrologyMod :: WaterTable / Drainage (perched water table block)
KOKKOS_INLINE_FUNCTION
int PerchedWaterTable(const SoilHydrologyData &d, int c, int nlevbed,
                      int k_frz) {
  constexpr double sat_lev = 0.9;
  int k_perch = 0;
  for (int k = k_frz; k >= 0; --k) {
    d.h2osoi_vol(c, k) = d.h2osoi_liq(c, k) / (d.dz(c, k) * DENH2O) +
                         d.h2osoi_ice(c, k) / (d.dz(c, k) * DENICE);
    if (d.h2osoi_vol(c, k) / d.watsat(c, k) <= sat_lev) {
      k_perch = k;
      break;
    }
  }
  // If the frost table is at the bottom, only compute a perched table when
  // that layer is actually frozen.
  if (d.t_soisno(c, k_frz) > TFRZ) k_perch = k_frz;

  if (k_frz > k_perch) {
    const double s1 = (d.h2osoi_liq(c, k_perch) / (d.dz(c, k_perch) * DENH2O) +
                       d.h2osoi_ice(c, k_perch) / (d.dz(c, k_perch) * DENICE)) /
                      d.watsat(c, k_perch);
    const double s2 =
        (d.h2osoi_liq(c, k_perch + 1) / (d.dz(c, k_perch + 1) * DENH2O) +
         d.h2osoi_ice(c, k_perch + 1) / (d.dz(c, k_perch + 1) * DENICE)) /
        d.watsat(c, k_perch + 1);
    const double m = (d.z(c, k_perch + 1) - d.z(c, k_perch)) / (s2 - s1);
    const double b = d.z(c, k_perch + 1) - m * s2;
    d.zwt_perched(c) = Kokkos::fmax(0.0, m * sat_lev + b);
  }
  return k_perch;
}

// ======================================================================
// WaterTable — ELM SoilHydrologyMod.F90:746
// ======================================================================
// ELM: SoilHydrologyMod :: WaterTable
inline void WaterTableColumn(const SoilHydrologyData &d) {
  const double dt = d.dtime;

  Kokkos::parallel_for(
      "WaterTable", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        const int nlevbed = d.nlevbed(c);

        d.qflx_drain(c) = 0.0;
        d.qflx_rsub_sat(c) = 0.0;
        d.qflx_drain_perched(c) = 0.0;

        int jwt = ComputeJwt(d, c, nlevbed);

        // ── qcharge: raise or lower the water table by aquifer recharge ──
        const double rous = SpecificYield(d, c, nlevbed - 1, d.zwt(c));

        if (jwt == nlevbed - 1) {
          // Water table below the soil column: recharge goes to the aquifer.
          d.wa(c) += d.qcharge(c) * dt;
          d.zwt(c) -= (d.qcharge(c) * dt) / 1000.0 / rous;
        } else {
          double qcharge_tot = d.qcharge(c) * dt;
          if (qcharge_tot > 0.0) { // rising water table
            for (int j = jwt + 1; j >= 0; --j) {
              const double s_y = SpecificYield(d, c, j, d.zwt(c));
              double qcharge_layer = Kokkos::fmin(
                  qcharge_tot, s_y * (d.zwt(c) - d.zi(c, j)) * 1.0e3);
              qcharge_layer = Kokkos::fmax(qcharge_layer, 0.0);
              if (s_y > 0.0) d.zwt(c) -= qcharge_layer / s_y / 1000.0;
              qcharge_tot -= qcharge_layer;
              if (qcharge_tot <= 0.0) break;
            }
          } else { // deepening water table
            for (int j = jwt + 1; j < nlevbed; ++j) {
              const double s_y = SpecificYield(d, c, j, d.zwt(c));
              double qcharge_layer = Kokkos::fmax(
                  qcharge_tot, -(s_y * (d.zi(c, j + 1) - d.zwt(c)) * 1.0e3));
              qcharge_layer = Kokkos::fmin(qcharge_layer, 0.0);
              qcharge_tot -= qcharge_layer;
              if (qcharge_tot >= 0.0) {
                d.zwt(c) -= qcharge_layer / s_y / 1000.0;
                break;
              } else {
                d.zwt(c) = d.zi(c, j + 1);
              }
            }
            if (qcharge_tot > 0.0) d.zwt(c) -= qcharge_tot / 1000.0 / rous;
          }
          jwt = ComputeJwt(d, c, nlevbed);
        }

        // ── Frost table and perched water table ──
        const int k_frz = FrostTableIndex(d, c, nlevbed);
        d.frost_table(c) = d.z(c, k_frz);
        d.zwt_perched(c) = d.frost_table(c);

        // ELM skips the perched-table search when the water table sits above
        // a frozen frost table -- but only under origflag == 0.
        const bool wt_above_frost = (d.zwt(c) < d.frost_table(c) &&
                                     d.t_soisno(c, k_frz) <= TFRZ &&
                                     d.origflag == 0);
        if (!wt_above_frost) {
          PerchedWaterTable(d, c, nlevbed, k_frz);
        }

        // ELM's WaterTable ends with a dew/sublimation renewal of layer-1
        // liquid and ice (SoilHydrologyMod.F90:1140-1155). It is not in this
        // kernel because the urban pervious road shares it and renews in
        // UrbanWaterTable; natural columns call RenewTopSoilCondensation
        // right after this (kELMComputeWaterTableNatural).
      });
  Kokkos::fence();
}

// ======================================================================
// Drainage — ELM SoilHydrologyMod.F90:1085
// ======================================================================
// ELM: SoilHydrologyMod :: Drainage
inline void DrainageColumn(const SoilHydrologyData &d) {
  const double dt = d.dtime;
  const double watmin = d.watmin;
  const double pondmx = d.pondmx;

  Kokkos::parallel_for(
      "Drainage", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        const int nlevbed = d.nlevbed(c);

        // ── Layer ice fraction ──
        for (int j = 0; j < nlevbed; ++j) {
          const double vol_ice = Kokkos::fmin(
              d.watsat(c, j), d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));
          d.icefrac(c, j) = Kokkos::fmin(1.0, vol_ice / d.watsat(c, j));
        }

        d.qflx_drain(c) = 0.0;
        d.qflx_lnd2ocn(c) = 0.0;
        d.qflx_rsub_sat(c) = 0.0;
        d.qflx_qrgwl(c) = 0.0;
        double rsub_top = 0.0;

        int jwt = ComputeJwt(d, c, nlevbed);

        const double q_perch_max =
            1.0e-5 * Kokkos::sin(d.topo_slope(c) * (RPI / 180.0));

        const int k_frz = FrostTableIndex(d, c, nlevbed);
        d.frost_table(c) = d.z(c, k_frz);
        d.zwt_perched(c) = d.frost_table(c);
        d.qflx_drain_perched(c) = 0.0;

        const bool wt_above_frost = (d.zwt(c) < d.frost_table(c) &&
                                     d.t_soisno(c, k_frz) <= TFRZ &&
                                     d.origflag == 0);

        if (wt_above_frost) {
          // ── Drainage from the perched saturated region above a frozen
          //    frost table. No topmodel baseflow in this branch. ──
          double wtsub = 0.0;
          double q_perch = 0.0;
          for (int k = jwt + 1; k <= k_frz; ++k) {
            const double dzmm_k = d.dz(c, k) * 1.0e3;
            const double imped = Kokkos::pow(
                10.0, -d.e_ice * (0.5 * (d.icefrac(c, k) +
                                         d.icefrac(c, Kokkos::min(nlevbed - 1,
                                                                  k + 1)))));
            q_perch += imped * d.hksat(c, k) * dzmm_k;
            wtsub += dzmm_k;
          }
          if (wtsub > 0.0) q_perch /= wtsub;

          d.qflx_drain_perched(c) =
              q_perch_max * q_perch * (d.frost_table(c) - d.zwt(c));

          double rsub_top_tot = -d.qflx_drain_perched(c) * dt;
          for (int k = jwt + 1; k <= k_frz; ++k) {
            double rsub_top_layer =
                Kokkos::fmax(rsub_top_tot, -(d.h2osoi_liq(c, k) - watmin));
            rsub_top_layer = Kokkos::fmin(rsub_top_layer, 0.0);
            rsub_top_tot -= rsub_top_layer;
            d.h2osoi_liq(c, k) += rsub_top_layer;
            if (rsub_top_tot >= 0.0) {
              d.zwt(c) -= rsub_top_layer / d.eff_porosity(c, k) / 1000.0;
              break;
            } else {
              d.zwt(c) = d.zi(c, k + 1);
            }
          }
          d.qflx_drain_perched(c) += rsub_top_tot / dt;
          jwt = ComputeJwt(d, c, nlevbed);

        } else {
          // ── Perched table, then topographic baseflow ──
          const int k_perch = PerchedWaterTable(d, c, nlevbed, k_frz);

          if (k_frz > k_perch) {
            double wtsub = 0.0;
            double q_perch = 0.0;
            for (int k = k_perch; k <= k_frz; ++k) {
              const double dzmm_k = d.dz(c, k) * 1.0e3;
              const double imped = Kokkos::pow(
                  10.0, -d.e_ice * (0.5 * (d.icefrac(c, k) +
                                           d.icefrac(c, Kokkos::min(nlevbed - 1,
                                                                    k + 1)))));
              q_perch += imped * d.hksat(c, k) * dzmm_k;
              wtsub += dzmm_k;
            }
            if (wtsub > 0.0) q_perch /= wtsub;

            d.qflx_drain_perched(c) =
                q_perch_max * q_perch * (d.frost_table(c) - d.zwt_perched(c));
            if (d.origflag == 1) d.qflx_drain_perched(c) = 0.0;

            double rsub_top_tot = -d.qflx_drain_perched(c) * dt;
            for (int k = k_perch + 1; k <= k_frz; ++k) {
              double rsub_top_layer =
                  Kokkos::fmax(rsub_top_tot, -(d.h2osoi_liq(c, k) - watmin));
              rsub_top_layer = Kokkos::fmin(rsub_top_layer, 0.0);
              rsub_top_tot -= rsub_top_layer;
              d.h2osoi_liq(c, k) += rsub_top_layer;
              if (rsub_top_tot >= 0.0) {
                d.zwt_perched(c) -=
                    rsub_top_layer / d.eff_porosity(c, k) / 1000.0;
                break;
              } else {
                d.zwt_perched(c) = d.zi(c, k + 1);
              }
            }
            d.qflx_drain_perched(c) += rsub_top_tot / dt;
          } else {
            d.qflx_drain_perched(c) = 0.0;
          }

          // ── Topographic runoff ──
          const double fff = 1.0 / d.hkdepth(c);
          double dzsum = 0.0;
          double icefracsum = 0.0;
          for (int j = Kokkos::max(jwt, 0); j < nlevbed; ++j) {
            const double dzmm_j = d.dz(c, j) * 1.0e3;
            dzsum += dzmm_j;
            icefracsum += d.icefrac(c, j) * dzmm_j;
          }

          double imped;
          double rsub_top_max;
          if (d.origflag == 1) {
            const double e3 = Kokkos::exp(-3.0);
            const double fracice_rsub = Kokkos::fmax(
                0.0, (Kokkos::exp(-3.0 * (1.0 - (icefracsum / dzsum))) - e3) /
                         (1.0 - e3));
            imped = 1.0 - fracice_rsub;
            rsub_top_max = 5.5e-3;
          } else {
            imped = Kokkos::pow(10.0, -d.e_ice * (icefracsum / dzsum));
            rsub_top_max =
                Kokkos::fmin(10.0 * Kokkos::sin((RPI / 180.0) * d.topo_slope(c)),
                             d.rsub_top_globalmax);
          }
          rsub_top = imped * rsub_top_max * Kokkos::exp(-fff * d.zwt(c));

          const double rous = SpecificYield(d, c, nlevbed - 1, d.zwt(c));

          if (jwt == nlevbed - 1) {
            // Water table below the soil column: drain the aquifer, and spill
            // anything past 5000 mm into the bottom layer.
            d.wa(c) -= rsub_top * dt;
            d.zwt(c) += (rsub_top * dt) / 1000.0 / rous;
            d.h2osoi_liq(c, nlevbed - 1) +=
                Kokkos::fmax(0.0, d.wa(c) - 5000.0);
            d.wa(c) = Kokkos::fmin(d.wa(c), 5000.0);
          } else {
            double rsub_top_tot = -rsub_top * dt;
            for (int j = jwt + 1; j < nlevbed; ++j) {
              const double s_y = SpecificYield(d, c, j, d.zwt(c));
              double rsub_top_layer = Kokkos::fmax(
                  rsub_top_tot, -(s_y * (d.zi(c, j + 1) - d.zwt(c)) * 1.0e3));
              rsub_top_layer = Kokkos::fmin(rsub_top_layer, 0.0);
              d.h2osoi_liq(c, j) += rsub_top_layer;
              rsub_top_tot -= rsub_top_layer;
              if (rsub_top_tot >= 0.0) {
                d.zwt(c) -= rsub_top_layer / s_y / 1000.0;
                break;
              } else {
                d.zwt(c) = d.zi(c, j + 1);
              }
            }
            // Residual goes back to the aquifer.
            d.zwt(c) -= rsub_top_tot / 1000.0 / rous;
            d.wa(c) += rsub_top_tot;
            jwt = ComputeJwt(d, c, nlevbed);
          }

          d.zwt(c) = Kokkos::fmax(0.0, d.zwt(c));
          d.zwt(c) = Kokkos::fmin(80.0, d.zwt(c));
        }

        // ── Excess water above saturation cascades upward like a bucket ──
        for (int j = nlevbed - 1; j >= 1; --j) {
          const double dzmm_j = d.dz(c, j) * 1.0e3;
          const double xsi = Kokkos::fmax(
              d.h2osoi_liq(c, j) - d.eff_porosity(c, j) * dzmm_j, 0.0);
          d.h2osoi_liq(c, j) =
              Kokkos::fmin(d.eff_porosity(c, j) * dzmm_j, d.h2osoi_liq(c, j));
          d.h2osoi_liq(c, j - 1) += xsi;
        }

        // ── Layer-1 liquid excess over the ponding limit ──
        const double dzmm_0 = d.dz(c, 0) * 1.0e3;
        double xs1 = Kokkos::fmax(
            Kokkos::fmax(d.h2osoi_liq(c, 0) - watmin, 0.0) -
                Kokkos::fmax(0.0, pondmx + d.watsat(c, 0) * dzmm_0 -
                                      d.h2osoi_ice(c, 0) - watmin),
            0.0);
        d.h2osoi_liq(c, 0) -= xs1;

        const bool urban_c = (d.lun_urbpoi.extent(0) > 0) && d.lun_urbpoi(c) != 0;
        if (urban_c) {
          // ELM: the pervious road holds no surface water; to drainage.
          d.qflx_rsub_sat(c) = xs1 / dt;
        } else if (d.h2osfcflag == 1) {
          // Send it up to surface water rather than to drainage.
          d.h2osfc(c) += xs1;
          d.qflx_rsub_sat(c) = 0.0;
        } else {
          d.qflx_rsub_sat(c) = xs1 / dt;
        }

        // ── Layer-1 ice excess ──
        const double cap =
            Kokkos::fmax(0.0, pondmx + d.watsat(c, 0) * dzmm_0 - d.h2osoi_liq(c, 0));
        const double xs1_ice =
            Kokkos::fmax(Kokkos::fmax(d.h2osoi_ice(c, 0), 0.0) - cap, 0.0);
        d.h2osoi_ice(c, 0) = Kokkos::fmin(cap, d.h2osoi_ice(c, 0));
        // use_firn_percolation_and_compaction is false, so this always lands
        // in snow capping rather than qflx_ice_runoff_xs.
        //
        // Accumulate, as ELM does. This is only correct because SoilFluxes
        // now p2c's the patch-level snow-capping fluxes onto the column each
        // step (SoilFluxesImpl.h, "Pass 7") -- it briefly had to be an
        // assignment instead, while that column slot had no per-step producer
        // and an accumulate would have grown without bound across a run.
        d.qflx_snwcp_ice(c) += xs1_ice / dt;

        // ── Enforce watmin, pulling from the layer below ──
        for (int j = 0; j < nlevbed - 1; ++j) {
          double xs = 0.0;
          if (d.h2osoi_liq(c, j) < watmin) {
            xs = watmin - d.h2osoi_liq(c, j);
            // Deepen the water table if water came from below it.
            if (j == jwt) {
              d.zwt(c) += xs / d.eff_porosity(c, j) / 1000.0;
            }
          }
          d.h2osoi_liq(c, j) += xs;
          d.h2osoi_liq(c, j + 1) -= xs;
        }

        // ── Bottom layer: search upward for the water it still needs ──
        {
          const int j = nlevbed - 1;
          double xs = 0.0;
          if (d.h2osoi_liq(c, j) < watmin) {
            xs = watmin - d.h2osoi_liq(c, j);
            for (int i = nlevbed - 2; i >= 0; --i) {
              const double avail =
                  Kokkos::fmax(d.h2osoi_liq(c, i) - watmin - xs, 0.0);
              if (avail >= xs) {
                d.h2osoi_liq(c, j) += xs;
                d.h2osoi_liq(c, i) -= xs;
                xs = 0.0;
                break;
              } else {
                d.h2osoi_liq(c, j) += avail;
                d.h2osoi_liq(c, i) -= avail;
                xs -= avail;
              }
            }
          }
          // Needed in case there was no water to be found: rather than
          // inventing it from the aquifer, take it back out of drainage.
          d.h2osoi_liq(c, j) += xs;
          rsub_top -= xs / dt;
        }

        d.qflx_drain(c) = d.qflx_rsub_sat(c) + rsub_top;
        d.qflx_qrgwl(c) = d.qflx_snwcp_liq(c);
      });
  Kokkos::fence();
}

// ════════════════════════════════════════════════════════════════════════
// SurfaceRunoff and Infiltration (ELM SoilHydrologyMod), merged here from
// SoilHydrologyImpl.h. Translated from SoilHydrologyMod.F90:
//   SurfaceRunoff — ice fraction, saturated area, surface runoff
//   Infiltration  — effective porosity, infiltration, h2osfc
// Configuration as above, plus: no polygon ground, no hillslope hydrology,
// no variable soil thickness. Config scalars: origflag, e_ice, h2osfcflag,
// use_modified_infil, pc, mu, pondmx_urban.
//
// The passes are separate functions; three drivers compose them:
//   SurfaceRunoffInfiltration       natural (coupled) columns
//   SurfaceRunoffInfiltrationUrban  urban columns
//   SurfaceRunoffInfiltrationMixed  one mixed natural + urban filter, the way
//                                   ELM calls the two subroutines (standalone
//                                   C API and the ELM replay test)
// ════════════════════════════════════════════════════════════════════════

/// ZeroSurfaceRunoffInfiltrationOutputs for one column, for drivers that run
/// the passes of several surfaces in one launch.
KOKKOS_INLINE_FUNCTION
void ZeroSurfaceRunoffInfiltrationColumn(const int c, const SurfaceRunoffInfiltrationData &d) {
  d.qflx_surf(c) = 0.0;
  d.fsat(c) = 0.0;
  d.fcov(c) = 0.0;
  for (int j = 0; j < static_cast<int>(d.fracice.extent(1)); ++j) d.fracice(c, j) = 0.0;
  for (int j = 0; j < static_cast<int>(d.icefrac.extent(1)); ++j) d.icefrac(c, j) = 0.0;
  for (int j = 0; j < static_cast<int>(d.eff_porosity.extent(1)); ++j) d.eff_porosity(c, j) = 0.0;
  d.qflx_infl(c) = 0.0;
  d.qflx_h2osfc_surf(c) = 0.0;
  d.qflx_gross_infl_soil(c) = 0.0;
  d.qflx_gross_evap_soil(c) = 0.0;
}

/// Zero the outputs that a pass may not write for every column.
// kELM-only: workspace reset before SurfaceRunoff / Infiltration
static void ZeroSurfaceRunoffInfiltrationOutputs(SurfaceRunoffInfiltrationData &d) {
  Kokkos::deep_copy(d.qflx_surf, 0.0);
  Kokkos::deep_copy(d.fsat, 0.0);
  Kokkos::deep_copy(d.fcov, 0.0);
  Kokkos::deep_copy(d.fracice, 0.0);
  Kokkos::deep_copy(d.icefrac, 0.0);
  Kokkos::deep_copy(d.eff_porosity, 0.0);
  Kokkos::deep_copy(d.qflx_infl, 0.0);
  Kokkos::deep_copy(d.qflx_h2osfc_surf, 0.0);
  Kokkos::deep_copy(d.qflx_gross_infl_soil, 0.0);
  Kokkos::deep_copy(d.qflx_gross_evap_soil, 0.0);
  Kokkos::fence();
}

/// SurfaceRunoff for one hydrologyc column.
KOKKOS_INLINE_FUNCTION
void SurfaceRunoffColumn(const int c, const SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  const int nlbed = d.nlevbed(c);
  const int g = d.col_gridcell(c);

  // Ice fraction & impermeability per layer
  for (int j = 0; j < nlbed; ++j) {
    const double vol_ice = Kokkos::fmin(d.watsat(c, j),
        d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));

    double icf;
    if (origfl == 1) {
      const double denom = d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
      icf = (denom > 0.0) ? Kokkos::fmin(1.0, d.h2osoi_ice(c, j) / denom) : 0.0;
    } else {
      icf = (d.watsat(c, j) > 0.0) ? Kokkos::fmin(1.0, vol_ice / d.watsat(c, j)) : 0.0;
    }
    d.icefrac(c, j) = icf;

    const double eterm = Kokkos::exp(-3.0 * (1.0 - icf));
    const double exp_neg3 = Kokkos::exp(-3.0);
    d.fracice(c, j) = Kokkos::fmax(0.0,
        (eterm - exp_neg3) / (1.0 - exp_neg3));
  }

  // Saturated fraction
  const double fff = d.fover(g);
  double fsat_c = d.wtfact(c) * Kokkos::exp(-0.5 * fff * d.zwt(c));

  if (d.frost_table(c) <= d.zwt(c)) {
    if (d.frost_table(c) > d.zwt_perched(c)) {
      fsat_c = d.wtfact(c) * Kokkos::exp(-0.5 * fff * d.zwt_perched(c));
    }
  }
  d.fsat(c) = fsat_c;

  double fcov_c;
  if (origfl == 1) {
    fcov_c = (1.0 - d.fracice(c, 0)) * fsat_c + d.fracice(c, 0);
  } else {
    fcov_c = fsat_c;
  }
  d.fcov(c) = fcov_c;

  // Surface runoff
  if (origfl == 1) {
    d.qflx_surf(c) = fcov_c * d.qflx_top_soil(c);
  } else {
    d.qflx_surf(c) = fsat_c * d.qflx_top_soil(c);
  }
}

/// Ice fraction, saturated fraction and surface runoff, hydrologyc filter.
// ELM: SoilHydrologyMod :: SurfaceRunoff
static void SurfaceRunoff(SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  Kokkos::parallel_for("SurfRunNat_Pass1", nfc_h,
      KOKKOS_LAMBDA(const int fc) { SurfaceRunoffColumn(d.filter_hydrologyc(fc), d); });
  Kokkos::fence();
}

/// SurfaceRunoffUrban for one urbanc column.
KOKKOS_INLINE_FUNCTION
void SurfaceRunoffUrbanColumn(const int c, const SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  const int ct = d.ctype(c);

  if (ct == ICOL_ROOF || ct == ICOL_ROAD_IMPERV) {
    if (d.snl(c) < 0) {
      d.qflx_surf(c) = Kokkos::fmax(0.0, d.qflx_top_soil(c));
    } else {
      const double xs = Kokkos::fmax(0.0,
          d.h2osoi_liq(c, 0) / dt + d.qflx_top_soil(c)
          - d.qflx_evap_grnd(c) - d.pondmx_urban / dt);
      if (xs > 0.0) {
        d.h2osoi_liq(c, 0) = d.pondmx_urban;
      } else {
        d.h2osoi_liq(c, 0) = Kokkos::fmax(0.0,
            d.h2osoi_liq(c, 0) +
            (d.qflx_top_soil(c) - d.qflx_evap_grnd(c)) * dt);
      }
      d.qflx_surf(c) = xs;
    }
  } else if (ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL) {
    d.qflx_surf(c) = 0.0;
  }

  // All urban: add flood water flux
  d.qflx_surf(c) = d.qflx_surf(c) + d.qflx_floodc(c);
}

/// Urban surface runoff, urbanc filter: roof and impervious road pond or
/// shed, walls produce none; every urban column adds the flood flux.
// ELM: SoilHydrologyMod :: SurfaceRunoff (urban columns)
static void SurfaceRunoffUrban(SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRunUrb_Runoff", nfc_u,
        KOKKOS_LAMBDA(const int fc) { SurfaceRunoffUrbanColumn(d.filter_urbanc(fc), d); });
    Kokkos::fence();
  }
}

/// Which infiltration branch a column takes. AllSoil is the natural path
/// (every column soil/crop); RoadPerv is the urban path (no soil/crop column);
/// BySoilFlag decides per column, as ELM does on its mixed filter.
enum class InfilMode { AllSoil, BySoilFlag, RoadPerv };

/// Infiltration for one hydrologyc column.
template <InfilMode Mode>
KOKKOS_INLINE_FUNCTION
void InfiltrationColumn(const int c, const SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  const int nlbed = d.nlevbed(c);

  // ── 3a. Update qflx_top_soil ──
  d.qflx_top_soil(c) = d.qflx_top_soil(c)
                      + d.qflx_snow_h2osfc(c)
                      + d.qflx_floodc(c);

  // ── 3b. Recompute eff_porosity and icefrac (Infiltration formula) ──
  for (int j = 0; j < nlbed; ++j) {
    const double vol_ice = Kokkos::fmin(d.watsat(c, j),
        d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));
    d.eff_porosity(c, j) = Kokkos::fmax(0.01, d.watsat(c, j) - vol_ice);
    d.icefrac(c, j) = (d.watsat(c, j) > 0.0)
        ? Kokkos::fmin(1.0, vol_ice / d.watsat(c, j)) : 0.0;
  }

  // ── 3c. Infiltration (soil/crop columns) ──
  if (Mode == InfilMode::AllSoil ||
      (Mode == InfilMode::BySoilFlag && (d.col_is_soil(c) || d.col_is_crop(c)))) {

    // Determine snow fraction and evaporation source
    double fsno, qflx_evap;
    if (d.snl(c) >= 0) {
      fsno = 0.0;
      qflx_evap = d.qflx_evap_grnd(c);
    } else {
      fsno = d.frac_sno_eff(c);
      qflx_evap = d.qflx_ev_soil(c);
    }

    // 1. Partition surface inputs between soil and h2osfc
    const double qts_minus_surf = d.qflx_top_soil(c) - d.qflx_surf(c);
    double qflx_in_soil    = (1.0 - d.frac_h2osfc(c)) * qts_minus_surf;
    double qflx_in_h2osfc  = d.frac_h2osfc(c) * qts_minus_surf;
    d.qflx_gross_infl_soil(c) = (1.0 - d.frac_h2osfc(c)) * qts_minus_surf;

    // 2. Remove evaporation
    qflx_in_soil   -= (1.0 - fsno - d.frac_h2osfc(c)) * qflx_evap;
    qflx_in_h2osfc -= d.frac_h2osfc(c) * d.qflx_ev_h2osfc(c);

    if (qflx_evap > 0.0) {
      d.qflx_gross_evap_soil(c) = (1.0 - fsno - d.frac_h2osfc(c)) * qflx_evap;
    } else {
      d.qflx_gross_evap_soil(c) = 0.0;
      d.qflx_gross_infl_soil(c) += -(1.0 - fsno - d.frac_h2osfc(c)) * qflx_evap;
    }

    // 3. Maximum infiltration rate
    //    qinmax = min over top 3 layers of: hksat * 10^(-e_ice*icefrac),
    //    times (1 - fsat) unless use_modified_infil
    //    (SoilHydrologyMod.F90:530-534). The (1 - fsat) factor was
    //    missing, so qinmax ran 4% high on 1x1_glc's April ponds.
    double qinmax = 1.0e30;
    const int nlayers_qinmax = (nlbed < 3) ? nlbed : 3;
    for (int j = 0; j < nlayers_qinmax; ++j) {
      const double hk_imp = d.hksat(c, j)
          * Kokkos::pow(10.0, -eice * d.icefrac(c, j));
      qinmax = Kokkos::fmin(qinmax, hk_imp);
    }
    if (!d.use_modified_infil) qinmax *= (1.0 - d.fsat(c));

    // 4. Infiltration excess. ELM computes a use_modified_infil-specific
    //    excess and then unconditionally overwrites it with this form
    //    (SoilHydrologyMod.F90:538-554: the rof/ocn branches are off,
    //    so the final else always runs). Matched as ELM executes it.
    double qflx_infl_excess = Kokkos::fmax(0.0,
        qflx_in_soil - (1.0 - d.frac_h2osfc(c)) * qinmax);

    // 5. Soil infiltration and h2osfc run-on
    d.qflx_infl(c) = qflx_in_soil - qflx_infl_excess;
    qflx_in_h2osfc += qflx_infl_excess;
    d.qflx_gross_infl_soil(c) -= qflx_infl_excess;

    // 6. Surface runoff from h2osfc (h2osfcflag == 1)
    if (d.h2osfcflag == 1) {
      const double pc = d.pc_grid.extent(0) > 0 ? d.pc_grid(d.col_gridcell(c)) : d.pc;
      double frac_infclust;
      if (d.use_modified_infil) {
        if (d.frac_h2osfc_act(c) <= pc && d.frac_h2osfc(c) <= pc) {
          frac_infclust = 0.0;
        } else {
          if (d.frac_h2osfc(c) <= pc) {
            frac_infclust = Kokkos::pow(d.frac_h2osfc_act(c) - pc, d.mu);
          } else {
            frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - pc, d.mu);
          }
        }
      } else {
        if (d.frac_h2osfc(c) <= pc) {
          frac_infclust = 0.0;
        } else {
          frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - pc, d.mu);
        }
      }

      // h2osfc surface runoff (skip polygon ground)
      if (d.h2osfc(c) >= d.h2osfc_thresh(c) && d.h2osfcflag != 0) {
        const double k_wet = 1.0 * Kokkos::sin(
            (RPI / 180.0) * d.topo_slope(c));
        d.qflx_h2osfc_surf(c) = k_wet * frac_infclust
            * (d.h2osfc(c) - d.h2osfc_thresh(c));
        d.qflx_h2osfc_surf(c) = Kokkos::fmin(d.qflx_h2osfc_surf(c),
            (d.h2osfc(c) - d.h2osfc_thresh(c)) / dt);
      } else {
        d.qflx_h2osfc_surf(c) = 0.0;
      }

      // Cutoff lower limit
      if (d.qflx_h2osfc_surf(c) < 1.0e-8) {
        d.qflx_h2osfc_surf(c) = 0.0;
      }
    }

    // h2osfcflag == 0 path
    if (d.h2osfcflag == 0) {
      d.qflx_h2osfc_surf(c) = 0.0;
      qflx_in_h2osfc -= qflx_infl_excess;
      d.qflx_surf(c) += qflx_infl_excess;
      qflx_infl_excess = 0.0;
    }

    qflx_in_h2osfc -= d.qflx_h2osfc_surf(c);

    // 7. Update h2osfc
    d.h2osfc(c) = d.h2osfc(c) + qflx_in_h2osfc * dt;

    // 8. Bottom drainage from h2osfc
    double qflx_h2osfc_drain;
    if (d.h2osfc(c) < 0.0) {
      d.qflx_infl(c) += d.h2osfc(c) / dt;
      d.qflx_gross_evap_soil(c) -= d.h2osfc(c) / dt;
      d.h2osfc(c) = 0.0;
      qflx_h2osfc_drain = 0.0;
    } else {
      if (d.use_modified_infil) {
        if (d.frac_h2osfc(c) <= d.fsat(c)) {
          qflx_h2osfc_drain = 0.0;
        } else {
          qflx_h2osfc_drain = Kokkos::fmin(
              (d.frac_h2osfc(c) - d.fsat(c)) * qinmax,
              d.h2osfc(c) / dt);
        }
      } else {
        qflx_h2osfc_drain = Kokkos::fmin(
            d.frac_h2osfc(c) * qinmax,
            d.h2osfc(c) / dt);
      }
    }

    if (d.h2osfcflag == 0) {
      qflx_h2osfc_drain = Kokkos::fmax(0.0, d.h2osfc(c) / dt);
    }

    // 9. Remove drainage from h2osfc, add to infiltration
    d.h2osfc(c) -= qflx_h2osfc_drain * dt;
    d.qflx_infl(c) += qflx_h2osfc_drain;

    // No rof_two_way or ocn_one_way. ELM adds the drainage TWICE:
    // the rof and ocn blocks each have an else that adds it, and with
    // both couplings off both run (SoilHydrologyMod.F90:687, :712).
    // Diagnostic only; matched as ELM computes it.
    d.qflx_gross_infl_soil(c) += 2.0 * qflx_h2osfc_drain;

  } else {
    // ── 3d. Non-soil/crop (urban road_perv) — original CLM4 code ──
    if (d.snl(c) >= 0) {
      d.qflx_infl(c) = d.qflx_top_soil(c) - d.qflx_surf(c)
                      - d.qflx_evap_grnd(c);
      d.qflx_gross_infl_soil(c) = d.qflx_top_soil(c) - d.qflx_surf(c);
      d.qflx_gross_evap_soil(c) = d.qflx_evap_grnd(c);
    } else {
      d.qflx_infl(c) = d.qflx_top_soil(c) - d.qflx_surf(c)
          - (1.0 - d.frac_sno_eff(c)) * d.qflx_ev_soil(c);
      d.qflx_gross_infl_soil(c) = d.qflx_top_soil(c) - d.qflx_surf(c);
      d.qflx_gross_evap_soil(c) = (1.0 - d.frac_sno_eff(c)) * d.qflx_ev_soil(c);
    }
    d.qflx_h2osfc_surf(c) = 0.0;
  }
}

/// qflx_top_soil update, effective porosity, then infiltration: the full
/// soil/crop scheme or ELM's original CLM4 form for pervious road.
// ELM: SoilHydrologyMod :: Infiltration
template <InfilMode Mode>
static void Infiltration(SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  Kokkos::parallel_for("SurfRun_Infil", nfc_h,
      KOKKOS_LAMBDA(const int fc) { InfiltrationColumn<Mode>(d.filter_hydrologyc(fc), d); });
  Kokkos::fence();
}

/// InfiltrationUrbanNonPervious for one urbanc column.
KOKKOS_INLINE_FUNCTION
void InfiltrationUrbanNonPerviousColumn(const int c, const SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  if (d.ctype(c) != ICOL_ROAD_PERV) {
    d.qflx_infl(c) = 0.0;
  }
}

/// Infiltration is zero on every urban column but pervious road.
// ELM: SoilHydrologyMod :: Infiltration (urban block)
static void InfiltrationUrbanNonPervious(SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRunUrb_ZeroInfil", nfc_u,
        KOKKOS_LAMBDA(const int fc) { InfiltrationUrbanNonPerviousColumn(d.filter_urbanc(fc), d); });
    Kokkos::fence();
  }
}

/// Dew and sublimation renew the top soil layer, no-snow columns. Run it
/// after the water table (the natural driver calls it there), not with the
/// infiltration: ELM does it at the end of WaterTable, after the Richards
/// solve, so the solver sees the top layer before the renewal. Run before the
/// solve, it changed the solver's top-layer water and ice (effective porosity)
/// and kELM's soil liquid left ELM's after the first step.
// ELM: SoilHydrologyMod :: WaterTable (condensation renewal block)
inline void RenewTopSoilCondensation(SurfaceRunoffInfiltrationData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;
  (void)nfc_h; (void)nfc_u; (void)dt; (void)origfl; (void)eice;

  // ════════════════════════════════════════════════════════════════════
  // Renew top-soil ice and liquid from dew and sublimation
  // ════════════════════════════════════════════════════════════════════
  //
  // ELM SoilHydrologyMod, "Renew the ice and liquid mass due to
  // condensation", for columns with no snow layers (snl+1 >= 1). Dew is added
  // to the top soil layer and sublimation is taken out of its ICE, capped at
  // the ice available.
  //
  // kELM had no equivalent, so ground evaporation only ever drew on liquid
  // and the top soil layer's ice never changed after the initial freeze --
  // pinned at 1.10057 for all 1488 steps on 1x1_glc while ELM's relaxed from
  // 1.081 to 0.908. ELM keeps liq/(liq+ice) constant at 0.5811 because it
  // removes both; kELM's ratio drifted. That fed soilbeta, which multiplies
  // soil evaporation directly: identical at ts 0, then 1.020x by ts 1 and
  // 1.096x by ts 10, biasing t_grnd (G9).
  Kokkos::parallel_for("SurfRun_DewSublimation", nfc_h,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        if (d.snl(c) < 0) return;            // snow layers handle their own
        const double fh2o = d.frac_h2osfc(c);
        const double dt   = d.dtime;

        d.h2osoi_liq(c, 0) += (1.0 - fh2o) * d.qflx_dew_grnd(c) * dt;
        d.h2osoi_ice(c, 0) += (1.0 - fh2o) * d.qflx_dew_snow(c) * dt;

        if (d.qflx_sub_snow(c) * dt > d.h2osoi_ice(c, 0)) {
          d.qflx_sub_snow(c) = d.h2osoi_ice(c, 0) / dt;
          d.h2osoi_ice(c, 0) = 0.0;
        } else {
          d.h2osoi_ice(c, 0) -= (1.0 - fh2o) * d.qflx_sub_snow(c) * dt;
        }
      });
  Kokkos::fence();
}

/// Natural columns (coupled path). The condensation renewal is not here: it
/// follows the water table (RenewTopSoilCondensation), as in ELM.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration (natural columns)
static void SurfaceRunoffInfiltration(SurfaceRunoffInfiltrationData &d) {
  ZeroSurfaceRunoffInfiltrationOutputs(d);
  SurfaceRunoff(d);
  Infiltration<InfilMode::AllSoil>(d);
}

/// Urban columns: urbanc filter for runoff and the infiltration zeroing,
/// hydrologyc (pervious road) for infiltration.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration (urban columns)
static void SurfaceRunoffInfiltrationUrban(SurfaceRunoffInfiltrationData &d) {
  ZeroSurfaceRunoffInfiltrationOutputs(d);
  SurfaceRunoffUrban(d);
  Infiltration<InfilMode::RoadPerv>(d);
  InfiltrationUrbanNonPervious(d);
}

/// One mixed natural + urban filter, in ELM's order. No condensation
/// renewal: ELM does that in WaterTable, outside these two subroutines.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration (mixed filter)
static void SurfaceRunoffInfiltrationMixed(SurfaceRunoffInfiltrationData &d) {
  ZeroSurfaceRunoffInfiltrationOutputs(d);
  SurfaceRunoff(d);
  SurfaceRunoffUrban(d);
  Infiltration<InfilMode::BySoilFlag>(d);
  InfiltrationUrbanNonPervious(d);
}

} // namespace KELM

#endif // KELM_SOIL_HYDROLOGY_IMPL_H
