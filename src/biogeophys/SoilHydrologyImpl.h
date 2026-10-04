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
///   origflag/h2osfcflag come from the ELMxx config scalars.
/// Urban columns are out of scope: these kernels run on the natural
/// hydrology filter only, and ELM's urban branches are separate loops.
/// Irrigation is likewise out of scope (no crop/irrigation in SP mode), so
/// ELM's qflx_grnd_irrig term in the qcharge block is identically zero and
/// is omitted rather than carried as a always-zero view.
///
/// Every ELM loop here is independent per column, and all of ELM's
/// intermediates (jwt, rsub_top, dzmm, xs, fff, ...) are per-column scalars,
/// so each column maps to one Kokkos thread with plain local variables.
#ifndef ELMXX_SOIL_HYDROLOGY_IMPL_H
#define ELMXX_SOIL_HYDROLOGY_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SoilHydrologyData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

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
        // liquid and ice (SoilHydrologyMod.F90:1039-1058). It is deliberately
        // NOT repeated here: ELMxx already applies exactly that block, with
        // the same frac_h2osfc weighting and the same no-snow-layers guard,
        // in SurfRunInfil's "SurfRun_DewSublimation" pass, where it was added
        // to fix G9. Doing it in both places would double the dew reaching
        // the top soil layer on every step.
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

        if (d.h2osfcflag == 1) {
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

} // namespace ELMXX

#endif // ELMXX_SOIL_HYDROLOGY_IMPL_H
