#ifndef ELMXX_SURFRUNINFL_IMPL_H
#define ELMXX_SURFRUNINFL_IMPL_H

/// @file SurfRunInfilImpl.h
/// Multi-pass SurfaceRunoff + Infiltration kernel for ELMxx.
///
/// Translated from Fortran SoilHydrologyMod.F90:
///   SurfaceRunoff (lines 44-290) — ice fraction, saturated area, surface runoff
///   Infiltration  (lines 293-769) — effective porosity, infiltration, h2osfc
///
/// 4-pass structure:
///   Pass 1: SurfaceRunoff on hydrologyc filter (icefrac, fsat, fcov, qflx_surf)
///   Pass 2: Urban SurfaceRunoff on urbanc filter (overwrite qflx_surf)
///   Pass 3: Update qflx_top_soil + Infiltration on hydrologyc filter
///   Pass 4: Zero qflx_infl for non-pervious urban columns
///
/// Config: origflag, e_ice, h2osfcflag, use_modified_infil, pc, mu, pondmx_urban
///
/// Simplifications for the 2x1_brazil I1850CNPRDCTCBCTOP test case:
///   - No VIC hydrology (use_vichydro = false)
///   - No polygon ground (lun_pp%ispolygon = false)
///   - No hillslope hydrology (use_IM2_hillslope_hydrology = false)
///   - No land-river two-way coupling (use_lnd_rof_two_way = false)
///   - No ocean-land coupling (use_ocn_lnd_one_way = false)
///   - No variable soil thickness (use_var_soil_thick = false)

#include "private/Constants.h"
#include "private/SurfRunInfilData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace ELMXX {

/// Host-level multi-pass SurfaceRunoff + Infiltration function.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration
static void SurfRunInfil(SurfRunInfilData &d) {
  const int nfc_h   = d.numFilterHydro;
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;

  // Zero output arrays that may not be written for all columns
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

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: SurfaceRunoff — ice fraction, saturated fraction, surface runoff
  //     (hydrologyc filter: soil + crop + road_perv columns)
  //
  // Fortran SurfaceRunoff loops:
  //   1. Compute vol_ice, icefrac, fracice per layer
  //   2. Compute fsat (exp decay with water table), fcov
  //   3. Compute qflx_surf = fcov * qflx_top_soil (origflag=1)
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SurfRun_Pass1", nfc_h,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        const int nlbed = d.nlevbed(c);
        const int g = d.col_gridcell(c);

        // ── 1a. Ice fraction & impermeability per layer ──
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

        // ── 1b. Saturated fraction ──
        const double fff = d.fover(g);
        double fsat_c = d.wtfact(c) * Kokkos::exp(-0.5 * fff * d.zwt(c));

        // Perched water table adjustment:
        //   frost_table > zwt → frost deeper than WT → keep fsat
        //   frost_table <= zwt AND frost_table > zwt_perched → use perched WT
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

        // ── 1c. Surface runoff ──
        // (skip polygon ground — not present in test case)
        if (origfl == 1) {
          d.qflx_surf(c) = fcov_c * d.qflx_top_soil(c);
        } else {
          d.qflx_surf(c) = fsat_c * d.qflx_top_soil(c);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Urban SurfaceRunoff — overwrite qflx_surf for urban columns
  //     (urbanc filter)
  //
  // Fortran: roof/imperv → ponding or snow runoff; sunwall/shadewall → 0
  //          All urban: += qflx_floodc
  // ════════════════════════════════════════════════════════════════════

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRun_Urban", nfc_u,
        KOKKOS_LAMBDA(const int fc) {
          const int c = d.filter_urbanc(fc);
          const int ct = d.ctype(c);

          if (ct == ICOL_ROOF || ct == ICOL_ROAD_IMPERV) {
            if (d.snl(c) < 0) {
              // Snow present → all top soil goes to surface runoff
              d.qflx_surf(c) = Kokkos::fmax(0.0, d.qflx_top_soil(c));
            } else {
              // No snow → ponding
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
        });
    Kokkos::fence();
  }

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Update qflx_top_soil + Infiltration
  //     (hydrologyc filter: soil + crop + road_perv columns)
  //
  // Fortran:
  //   a. qflx_top_soil += qflx_snow_h2osfc + qflx_floodc
  //   b. Recompute eff_porosity, icefrac (vol_ice/watsat formula)
  //   c. For soil/crop: full infiltration (partition, qinmax, excess,
  //      h2osfc storage, drainage)
  //   d. For non-soil/crop (road_perv): simpler infiltration
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SurfRun_Infil", nfc_h,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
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
        if (d.col_is_soil(c) || d.col_is_crop(c)) {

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
            double frac_infclust;
            if (d.use_modified_infil) {
              if (d.frac_h2osfc_act(c) <= d.pc && d.frac_h2osfc(c) <= d.pc) {
                frac_infclust = 0.0;
              } else {
                if (d.frac_h2osfc(c) <= d.pc) {
                  frac_infclust = Kokkos::pow(d.frac_h2osfc_act(c) - d.pc, d.mu);
                } else {
                  frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - d.pc, d.mu);
                }
              }
            } else {
              if (d.frac_h2osfc(c) <= d.pc) {
                frac_infclust = 0.0;
              } else {
                frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - d.pc, d.mu);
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
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Zero qflx_infl for non-pervious urban columns
  //     (urbanc filter)
  //
  // Fortran: if (col_pp%itype(c) /= icol_road_perv) qflx_infl = 0
  // ════════════════════════════════════════════════════════════════════

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRun_UrbanInfil", nfc_u,
        KOKKOS_LAMBDA(const int fc) {
          const int c = d.filter_urbanc(fc);
          if (d.ctype(c) != ICOL_ROAD_PERV) {
            d.qflx_infl(c) = 0.0;
          }
        });
    Kokkos::fence();
  }
}

// ======================================================================
// Surface-specific orchestrators (Phase 1 refactoring)
// ======================================================================

/// Natural-only SurfaceRunoff + Infiltration (soil/crop columns).
///
/// All columns in the workspace are natural (ISTSOIL, ISTCROP, ISTWET).
/// No urban branching.  Uses hydrologyc filter to iterate over columns.
/// Equivalent to Pass 1 + Pass 3 (soil/crop path) of the mixed function.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration (hydrologically active columns)
static void SurfRunInfilHydroActive(SurfRunInfilData &d) {
  const int nfc_h   = d.numFilterHydro;
  const double dt   = d.dtime;
  const int origfl  = d.origflag;
  const double eice = d.e_ice;

  // Zero output arrays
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

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: SurfaceRunoff — ice fraction, saturated fraction, runoff
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SurfRunNat_Pass1", nfc_h,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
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
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Infiltration — soil/crop columns only
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SurfRunNat_Infil", nfc_h,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        const int nlbed = d.nlevbed(c);

        // Update qflx_top_soil
        d.qflx_top_soil(c) = d.qflx_top_soil(c)
                            + d.qflx_snow_h2osfc(c)
                            + d.qflx_floodc(c);

        // Recompute eff_porosity and icefrac
        for (int j = 0; j < nlbed; ++j) {
          const double vol_ice = Kokkos::fmin(d.watsat(c, j),
              d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));
          d.eff_porosity(c, j) = Kokkos::fmax(0.01, d.watsat(c, j) - vol_ice);
          d.icefrac(c, j) = (d.watsat(c, j) > 0.0)
              ? Kokkos::fmin(1.0, vol_ice / d.watsat(c, j)) : 0.0;
        }

        // Soil/crop infiltration (always true for natural columns)
        double fsno, qflx_evap;
        if (d.snl(c) >= 0) {
          fsno = 0.0;
          qflx_evap = d.qflx_evap_grnd(c);
        } else {
          fsno = d.frac_sno_eff(c);
          qflx_evap = d.qflx_ev_soil(c);
        }

        // 1. Partition surface inputs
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

        // 3. Maximum infiltration rate -- (1 - fsat) unless
        //    use_modified_infil, as in SurfRunInfil above.
        double qinmax = 1.0e30;
        const int nlayers_qinmax = (nlbed < 3) ? nlbed : 3;
        for (int j = 0; j < nlayers_qinmax; ++j) {
          const double hk_imp = d.hksat(c, j)
              * Kokkos::pow(10.0, -eice * d.icefrac(c, j));
          qinmax = Kokkos::fmin(qinmax, hk_imp);
        }
        if (!d.use_modified_infil) qinmax *= (1.0 - d.fsat(c));

        // 4. Infiltration excess -- ELM's unconditional final form, as in
        //    SurfRunInfil above.
        double qflx_infl_excess = Kokkos::fmax(0.0,
            qflx_in_soil - (1.0 - d.frac_h2osfc(c)) * qinmax);

        // 5. Soil infiltration and h2osfc run-on
        d.qflx_infl(c) = qflx_in_soil - qflx_infl_excess;
        qflx_in_h2osfc += qflx_infl_excess;
        d.qflx_gross_infl_soil(c) -= qflx_infl_excess;

        // 6. Surface runoff from h2osfc (h2osfcflag == 1)
        if (d.h2osfcflag == 1) {
          double frac_infclust;
          if (d.use_modified_infil) {
            if (d.frac_h2osfc_act(c) <= d.pc && d.frac_h2osfc(c) <= d.pc) {
              frac_infclust = 0.0;
            } else {
              if (d.frac_h2osfc(c) <= d.pc) {
                frac_infclust = Kokkos::pow(d.frac_h2osfc_act(c) - d.pc, d.mu);
              } else {
                frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - d.pc, d.mu);
              }
            }
          } else {
            if (d.frac_h2osfc(c) <= d.pc) {
              frac_infclust = 0.0;
            } else {
              frac_infclust = Kokkos::pow(d.frac_h2osfc(c) - d.pc, d.mu);
            }
          }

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
        // Twice, as ELM does -- see SurfRunInfil above.
        d.qflx_gross_infl_soil(c) += 2.0 * qflx_h2osfc_drain;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Renew top-soil ice and liquid from dew and sublimation
  // ════════════════════════════════════════════════════════════════════
  //
  // ELM SoilHydrologyMod, "Renew the ice and liquid mass due to
  // condensation", for columns with no snow layers (snl+1 >= 1). Dew is added
  // to the top soil layer and sublimation is taken out of its ICE, capped at
  // the ice available.
  //
  // ELMxx had no equivalent, so ground evaporation only ever drew on liquid
  // and the top soil layer's ice never changed after the initial freeze --
  // pinned at 1.10057 for all 1488 steps on 1x1_glc while ELM's relaxed from
  // 1.081 to 0.908. ELM keeps liq/(liq+ice) constant at 0.5811 because it
  // removes both; ELMxx's ratio drifted. That fed soilbeta, which multiplies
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

/// Urban-only SurfaceRunoff + Infiltration.
///
/// All columns in the workspace are urban (5 column types:
/// ICOL_ROOF, ICOL_SUNWALL, ICOL_SHADEWALL, ICOL_ROAD_IMPERV,
/// ICOL_ROAD_PERV).  Uses urbanc filter for runoff and qflx_infl
/// zeroing; uses hydrologyc filter for road_perv infiltration.
/// Equivalent to Pass 2 + Pass 3 (road_perv path) + Pass 4.
// ELM: SoilHydrologyMod :: SurfaceRunoff + Infiltration (urban columns)
static void SurfRunInfilUrban(SurfRunInfilData &d) {
  const int nfc_h   = d.numFilterHydro;  // road_perv subset
  const int nfc_u   = d.numFilterUrban;
  const double dt   = d.dtime;

  // Zero output arrays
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

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: Urban SurfaceRunoff — roof/imperv/wall/road logic
  // ════════════════════════════════════════════════════════════════════

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRunUrb_Runoff", nfc_u,
        KOKKOS_LAMBDA(const int fc) {
          const int c = d.filter_urbanc(fc);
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
        });
    Kokkos::fence();
  }

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Road-pervious infiltration (via hydrologyc filter)
  // ════════════════════════════════════════════════════════════════════

  if (nfc_h > 0) {
    Kokkos::parallel_for("SurfRunUrb_Infil", nfc_h,
        KOKKOS_LAMBDA(const int fc) {
          const int c = d.filter_hydrologyc(fc);

          // Update qflx_top_soil
          d.qflx_top_soil(c) = d.qflx_top_soil(c)
                              + d.qflx_snow_h2osfc(c)
                              + d.qflx_floodc(c);

          // Recompute eff_porosity and icefrac
          const int nlbed = d.nlevbed(c);
          for (int j = 0; j < nlbed; ++j) {
            const double vol_ice = Kokkos::fmin(d.watsat(c, j),
                d.h2osoi_ice(c, j) / (d.dz(c, j) * DENICE));
            d.eff_porosity(c, j) = Kokkos::fmax(0.01, d.watsat(c, j) - vol_ice);
            d.icefrac(c, j) = (d.watsat(c, j) > 0.0)
                ? Kokkos::fmin(1.0, vol_ice / d.watsat(c, j)) : 0.0;
          }

          // Road-pervious infiltration (original CLM4 code)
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
        });
    Kokkos::fence();
  }

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Zero qflx_infl for non-pervious urban columns
  // ════════════════════════════════════════════════════════════════════

  if (nfc_u > 0) {
    Kokkos::parallel_for("SurfRunUrb_ZeroInfil", nfc_u,
        KOKKOS_LAMBDA(const int fc) {
          const int c = d.filter_urbanc(fc);
          if (d.ctype(c) != ICOL_ROAD_PERV) {
            d.qflx_infl(c) = 0.0;
          }
        });
    Kokkos::fence();
  }
}

} // namespace ELMXX

#endif // ELMXX_SURFRUNINFL_IMPL_H
