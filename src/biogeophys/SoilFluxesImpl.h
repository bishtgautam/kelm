#ifndef ELMXX_SOIL_FLUXES_IMPL_H
#define ELMXX_SOIL_FLUXES_IMPL_H

/// @file SoilFluxesImpl.h
/// Multi-pass SoilFluxes kernel for ELMxx.
///
/// Translated from ELMpy soil_fluxes.py / Fortran SoilFluxesMod.F90.
///
/// Updates surface fluxes based on new ground temperature: corrects
/// sensible/latent heat fluxes, rescales evaporation when demand exceeds
/// available water, computes ground heat flux, total energy fluxes,
/// outgoing longwave, evaporation/dew partitioning, snow-capping, and
/// soil energy-balance error.
///
/// 2D arrays use the 20-element binary layout:
///   positions [0..4] = snow layers (Fortran j = -4..-0)
///   positions [5..19] = soil layers (Fortran j = 1..15)
///
/// Index conversion: binary_pos = j_fort + NLEVSNO - 1
///   where j_fort ∈ [-NLEVSNO+1 .. NLEVGRND]

#include "main/Constants.h"
#include "biogeophys/SoilFluxesData.h"

#include <Kokkos_Core.hpp>
#include <cmath>

namespace ELMXX {

/// Host-level multi-pass SoilFluxes function.
///
/// This is NOT a per-element KOKKOS_INLINE_FUNCTION — the multi-pass
/// structure with cross-level reduction requires separate parallel_for
/// passes coordinated from the host.
// ELM: SoilFluxesMod :: SoilFluxes
static void SoilFluxes(SoilFluxesData &d) {
  const int nfc = d.numFilterC;
  const int nfp = d.numFilterP;
  const int nc  = d.numCols;
  const int np  = d.numPatches;
  const double dtime = d.dtime;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: Column-level — compute t_grnd0, tinc, egsmax
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlx_ColPass1", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int snl_val = d.snl(c);

        // Top active layer index in 20-element binary layout
        // Fortran: j = snl+1  →  binary_pos = snl + NLEVSNO
        // When snl=0: binary_pos = NLEVSNO (first soil = position 5)
        // When snl<0: e.g. snl=-3 → binary_pos = 2 (third snow layer)
        const int j_top = snl_val + NLEVSNO; // 0-based in binary layout

        // Previous ground temperature
        double t_grnd0_val;
        if (snl_val < 0) {
          const double fse  = d.frac_sno_eff(c);
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = fse * d.tssbef(c, j_top)
                      + (1.0 - fse - fh2o) * d.tssbef(c, NLEVSNO) // first soil
                      + fh2o * d.t_h2osfc_bef(c);
        } else {
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = (1.0 - fh2o) * d.tssbef(c, NLEVSNO)
                      + fh2o * d.t_h2osfc_bef(c);
        }
        d.t_grnd0(c) = t_grnd0_val;
        d.tinc(c) = d.t_grnd(c) - t_grnd0_val;

        // Maximum ground evaporation from top layer
        double egsmax_val = (d.h2osoi_ice(c, j_top) + d.h2osoi_liq(c, j_top)) / dtime;
        if (egsmax_val < 0.0) egsmax_val = 0.0;
        d.egsmax(c) = egsmax_val;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Patch-level — flux correction + accumulate topsoil_evap_tot
  // ════════════════════════════════════════════════════════════════════

  // Zero the accumulator
  Kokkos::parallel_for("SoilFlx_ZeroEvapTot", nc,
      KOKKOS_LAMBDA(const int c) {
        d.topsoil_evap_tot(c) = 0.0;
      });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlx_PatchFluxCorr", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        const int l = d.patch_landunit(p);

        const double tinc_c = d.tinc(c);
        const bool is_urban = (d.urbpoi(l) != 0);

        // Correct fluxes to present soil temperature
        d.eflx_sh_grnd(p) += tinc_c * d.cgrnds(p);
        d.qflx_evap_soi(p) += tinc_c * d.cgrndl(p);

        // For urban: all ground evap goes to snow component
        if (is_urban) {
          d.qflx_ev_snow(p) = d.qflx_evap_soi(p);
          d.qflx_ev_soil(p) = 0.0;
          d.qflx_ev_h2osfc(p) = 0.0;
        } else {
          d.qflx_ev_snow(p) += tinc_c * d.cgrndl(p);
          d.qflx_ev_soil(p) += tinc_c * d.cgrndl(p);
          d.qflx_ev_h2osfc(p) += tinc_c * d.cgrndl(p);
        }

        // Accumulate weighted evaporation to column (atomic for thread safety)
        if (d.patch_active(p)) {
          Kokkos::atomic_add(&d.topsoil_evap_tot(c),
                             d.qflx_evap_soi(p) * d.wtcol(p));
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Column-level — compute egirat
  // ════════════════════════════════════════════════════════════════════

  // Initialize egirat to 1.0 for all columns
  Kokkos::parallel_for("SoilFlx_InitEgirat", nc,
      KOKKOS_LAMBDA(const int c) {
        d.egirat(c) = 1.0;
      });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlx_Egirat", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        if (d.topsoil_evap_tot(c) > d.egsmax(c)) {
          d.egirat(c) = d.egsmax(c) / d.topsoil_evap_tot(c);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Zero patch outputs
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlx_ZeroPatchOut", np,
      KOKKOS_LAMBDA(const int p) {
        d.eflx_sh_tot(p)      = 0.0;
        d.eflx_sh_tot_r(p)    = 0.0;
        d.eflx_sh_tot_u(p)    = 0.0;
        d.eflx_lh_tot(p)      = 0.0;
        d.eflx_lh_tot_r(p)    = 0.0;
        d.eflx_lh_tot_u(p)    = 0.0;
        d.eflx_lh_vege(p)     = 0.0;
        d.eflx_lh_vegt(p)     = 0.0;
        d.eflx_lh_grnd(p)     = 0.0;
        d.eflx_soil_grnd(p)   = 0.0;
        d.eflx_soil_grnd_r(p) = 0.0;
        d.eflx_soil_grnd_u(p) = 0.0;
        d.eflx_lwrad_net_r(p) = 0.0;
        d.eflx_lwrad_out_r(p) = 0.0;
        d.eflx_lwrad_out_u(p) = 0.0;
        d.qflx_evap_tot(p)    = 0.0;
        d.qflx_evap_can(p)    = 0.0;
        d.qflx_evap_grnd(p)   = 0.0;
        d.qflx_sub_snow(p)    = 0.0;
        d.qflx_dew_snow(p)    = 0.0;
        d.qflx_dew_grnd(p)    = 0.0;
        d.errsoi_patch(p)     = 0.0;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 5: Main patch-level computation
  //   - evap limiting, ground heat flux, total fluxes, dew/sublim,
  //     energy balance, outgoing LW
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlx_MainPatch", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        const int l = d.patch_landunit(p);

        const int snl_val = d.snl(c);
        const int j_top = snl_val + NLEVSNO; // binary position of top active layer
        const bool is_urban = (d.urbpoi(l) != 0);
        const bool is_rural = (d.is_on_soil_col(p) != 0) || (d.is_on_crop_col(p) != 0);

        const double fse  = d.frac_sno_eff(c);
        const double fh2o = d.frac_h2osfc(c);
        const double emg_c = d.emg(c);
        const double htvp_c = d.htvp(c);
        const double t_grnd0_c = d.t_grnd0(c);
        const double tinc_c = d.tinc(c);
        const double forc_lw = d.forc_lwrad(c);

        // ── Correct for excess evaporation ──
        if (d.egirat(c) < 1.0) {
          const double save_qflx = d.qflx_evap_soi(p);
          d.qflx_evap_soi(p) *= d.egirat(c);
          d.eflx_sh_grnd(p) += (save_qflx - d.qflx_evap_soi(p)) * htvp_c;
          d.qflx_ev_snow(p) *= d.egirat(c);
          d.qflx_ev_soil(p) *= d.egirat(c);
          d.qflx_ev_h2osfc(p) *= d.egirat(c);
        }

        // ── Ground heat flux ──
        double eflx_lwrad_del = 0.0;

        if (!is_urban) {
          // lw_grnd: weighted average of T^4 at ground surface components
          const double tssbef_top = d.tssbef(c, j_top);
          const double tssbef_soil = d.tssbef(c, NLEVSNO); // first soil layer
          const double t_h2osfc_b = d.t_h2osfc_bef(c);

          double lw_grnd;
          if (snl_val < 0) {
            lw_grnd = fse * tssbef_top * tssbef_top * tssbef_top * tssbef_top
                    + (1.0 - fse - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          } else {
            // no snow: tssbef_top == tssbef_soil, but use weight formula
            lw_grnd = (1.0 - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          }

          // Non-urban ground heat flux (use_finetop_rad=false)
          d.eflx_soil_grnd(p) =
              (1.0 - fse) * d.sabg_soil(p) + fse * d.sabg_snow(p)
              + d.dlrad(p)
              + (1 - d.frac_veg_nosno(p)) * emg_c * forc_lw
              - emg_c * SB * lw_grnd
              - emg_c * SB * t_grnd0_c * t_grnd0_c * t_grnd0_c * (4.0 * tinc_c)
              - (d.eflx_sh_grnd(p) + d.qflx_evap_soi(p) * htvp_c);

          if (is_rural) {
            d.eflx_soil_grnd_r(p) = d.eflx_soil_grnd(p);
          }
        } else {
          // Urban ground heat flux
          eflx_lwrad_del = 4.0 * emg_c * SB * t_grnd0_c * t_grnd0_c * t_grnd0_c * tinc_c;

          d.eflx_soil_grnd(p) =
              d.sabg(p) + d.dlrad(p)
              - d.eflx_lwrad_net(p) - eflx_lwrad_del
              - (d.eflx_sh_grnd(p) + d.qflx_evap_soi(p) * htvp_c
                 + d.qflx_tran_veg(p) * HVAP)
              + d.eflx_wasteheat(p) + d.eflx_heat_from_ac(p) + d.eflx_traffic(p);

          d.eflx_soil_grnd_u(p) = d.eflx_soil_grnd(p);
        }

        // ── Total fluxes ──
        d.eflx_sh_tot(p) = d.eflx_sh_veg(p) + d.eflx_sh_grnd(p);
        d.qflx_evap_tot(p) = d.qflx_evap_veg(p) + d.qflx_evap_soi(p);
        d.eflx_lh_tot(p) = HVAP * d.qflx_evap_veg(p) + htvp_c * d.qflx_evap_soi(p);

        if (is_rural) {
          d.eflx_lh_tot_r(p) = d.eflx_lh_tot(p);
          d.eflx_sh_tot_r(p) = d.eflx_sh_tot(p);
        } else if (is_urban) {
          d.eflx_lh_tot_u(p) = d.eflx_lh_tot(p);
          d.eflx_sh_tot_u(p) = d.eflx_sh_tot(p);
        }

        // ── Evaporation partitioning ──
        const double ev_snow = d.qflx_ev_snow(p);
        const double h2oliq_top = d.h2osoi_liq(c, j_top);
        const double h2oice_top = d.h2osoi_ice(c, j_top);
        const double total_water = h2oliq_top + h2oice_top;

        if (ev_snow >= 0.0) {
          if (total_water > 0.0) {
            double liq_frac = h2oliq_top / total_water;
            d.qflx_evap_grnd(p) = Kokkos::fmax(ev_snow * liq_frac, 0.0);
          } else {
            d.qflx_evap_grnd(p) = 0.0;
          }
          d.qflx_sub_snow(p) = ev_snow - d.qflx_evap_grnd(p);
        } else {
          if (d.t_grnd(c) < TFRZ) {
            d.qflx_dew_snow(p) = Kokkos::fabs(ev_snow);
          } else {
            d.qflx_dew_grnd(p) = Kokkos::fabs(ev_snow);
          }
        }

        // ── Snow capping (use_firn_percolation_and_compaction = false) ──
        if (snl_val < 0 && d.do_capsnow(c) != 0) {
          d.qflx_snwcp_liq(p) += fse * d.qflx_dew_grnd(p);
          d.qflx_snwcp_ice(p) += fse * d.qflx_dew_snow(p);
        }

        // ── History variables ──
        d.qflx_evap_can(p) = d.qflx_evap_veg(p) - d.qflx_tran_veg(p);
        d.eflx_lh_vege(p) = (d.qflx_evap_veg(p) - d.qflx_tran_veg(p)) * HVAP;
        d.eflx_lh_vegt(p) = d.qflx_tran_veg(p) * HVAP;
        d.eflx_lh_grnd(p) = d.qflx_evap_soi(p) * htvp_c;

        // ── Energy balance check ──
        const int col_it = d.col_itype(c);
        const bool is_urb_wr = (col_it == ICOL_SUNWALL ||
                                col_it == ICOL_SHADEWALL ||
                                col_it == ICOL_ROOF);

        double errsoi = d.eflx_soil_grnd(p) - d.xmf(c) - d.xmf_h2osfc(c)
                       - fh2o * (d.t_h2osfc(c) - d.t_h2osfc_bef(c))
                         * (d.c_h2osfc(c) / dtime)
                       + d.eflx_h2osfc_to_snow(c);

        if (is_urb_wr) {
          errsoi += d.eflx_building_heat(c);
        }

        // Snow layer contributions: Fortran j in [snl+1, 0]
        // Binary position = j_fort + NLEVSNO - 1
        // Active when j_fort >= snl+1 and j_fort < 1
        for (int j_fort = -NLEVSNO + 1; j_fort <= 0; ++j_fort) {
          if (j_fort >= snl_val + 1 && j_fort < 1) {
            const int bp = j_fort + NLEVSNO - 1; // binary position
            if (!is_urb_wr) {
              errsoi -= fse * (d.t_soisno(c, bp) - d.tssbef(c, bp))
                           / d.fact(c, bp);
            }
          }
        }

        // Soil layer contributions: Fortran j in [1, NLEVGRND]
        // Binary position = j_fort + NLEVSNO - 1
        for (int j_fort = 1; j_fort <= NLEVGRND; ++j_fort) {
          // Urban wall/roof: only first NLEVURB layers
          if (is_urb_wr && j_fort > NLEVURB) continue;
          const int bp = j_fort + NLEVSNO - 1; // binary position
          errsoi -= (d.t_soisno(c, bp) - d.tssbef(c, bp)) / d.fact(c, bp);
        }

        d.errsoi_patch(p) = errsoi;

        // ── Outgoing longwave radiation ──
        if (!is_urban) {
          // Recompute lw_grnd (same as ground heat flux section)
          const double tssbef_top = d.tssbef(c, j_top);
          const double tssbef_soil = d.tssbef(c, NLEVSNO);
          const double t_h2osfc_b = d.t_h2osfc_bef(c);
          double lw_grnd;
          if (snl_val < 0) {
            lw_grnd = fse * tssbef_top * tssbef_top * tssbef_top * tssbef_top
                    + (1.0 - fse - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          } else {
            lw_grnd = (1.0 - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          }

          // use_finetop_rad = false
          d.eflx_lwrad_out(p) = d.ulrad(p)
              + (1 - d.frac_veg_nosno(p)) * (1.0 - emg_c) * forc_lw
              + (1 - d.frac_veg_nosno(p)) * emg_c * SB * lw_grnd
              + 4.0 * emg_c * SB * t_grnd0_c * t_grnd0_c * t_grnd0_c * tinc_c;

          d.eflx_lwrad_net(p) = d.eflx_lwrad_out(p) - forc_lw;

          if (is_rural) {
            d.eflx_lwrad_net_r(p) = d.eflx_lwrad_out(p) - forc_lw;
            d.eflx_lwrad_out_r(p) = d.eflx_lwrad_out(p);
          }
        } else {
          // Urban: add delta to existing values
          d.eflx_lwrad_out(p) += eflx_lwrad_del;
          d.eflx_lwrad_net(p) += eflx_lwrad_del;
          d.eflx_lwrad_net_u(p) += eflx_lwrad_del;
          d.eflx_lwrad_out_u(p) = d.eflx_lwrad_out(p);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 6: Column-level — p2c for errsoi_col
  // ════════════════════════════════════════════════════════════════════

  // Zero errsoi_col
  Kokkos::parallel_for("SoilFlx_ZeroErrsoiCol", nc,
      KOKKOS_LAMBDA(const int c) {
        d.errsoi_col(c) = 0.0;
      });
  Kokkos::fence();

  // Weighted average: errsoi_col[c] = Σ_p(errsoi_patch[p] * wtcol[p])
  Kokkos::parallel_for("SoilFlx_P2C_Errsoi", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        if (d.patch_active(p)) {
          Kokkos::atomic_add(&d.errsoi_col(c),
                             d.errsoi_patch(p) * d.wtcol(p));
        }
      });
  Kokkos::fence();
}

// ======================================================================
// Surface-specific orchestrators (Phase 1 refactoring)
// ======================================================================

/// Natural-only SoilFluxes (soil/crop/wetland columns & patches).
///
/// All columns in the workspace are natural.  No urban branching:
///   - Evap partitioning: 3-path (snow/soil/h2osfc)
///   - Ground heat flux: emissivity-weighted LW formula
///   - Energy balance: full NLEVGRND loop (no wall/roof limit)
///   - Outgoing LW: full computation from T^4
// ELM: SoilFluxesMod :: SoilFluxes (natural columns)
static void SoilFluxesNatural(SoilFluxesData &d) {
  const int nfc = d.numFilterC;
  const int nfp = d.numFilterP;
  const int nc  = d.numCols;
  const int np  = d.numPatches;
  const double dtime = d.dtime;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: Column-level — t_grnd0, tinc, egsmax
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_ColPass1", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int snl_val = d.snl(c);
        const int j_top = snl_val + NLEVSNO;

        double t_grnd0_val;
        if (snl_val < 0) {
          const double fse  = d.frac_sno_eff(c);
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = fse * d.tssbef(c, j_top)
                      + (1.0 - fse - fh2o) * d.tssbef(c, NLEVSNO)
                      + fh2o * d.t_h2osfc_bef(c);
        } else {
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = (1.0 - fh2o) * d.tssbef(c, NLEVSNO)
                      + fh2o * d.t_h2osfc_bef(c);
        }
        d.t_grnd0(c) = t_grnd0_val;
        d.tinc(c) = d.t_grnd(c) - t_grnd0_val;

        double egsmax_val = (d.h2osoi_ice(c, j_top) + d.h2osoi_liq(c, j_top)) / dtime;
        if (egsmax_val < 0.0) egsmax_val = 0.0;
        d.egsmax(c) = egsmax_val;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Patch-level — flux correction + topsoil_evap_tot
  //         Natural: 3-path evap increment (snow/soil/h2osfc)
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_ZeroEvapTot", nc,
      KOKKOS_LAMBDA(const int c) { d.topsoil_evap_tot(c) = 0.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxNat_PatchFluxCorr", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        const double tinc_c = d.tinc(c);

        d.eflx_sh_grnd(p) += tinc_c * d.cgrnds(p);
        d.qflx_evap_soi(p) += tinc_c * d.cgrndl(p);

        // Natural: 3-path increment
        d.qflx_ev_snow(p) += tinc_c * d.cgrndl(p);
        d.qflx_ev_soil(p) += tinc_c * d.cgrndl(p);
        d.qflx_ev_h2osfc(p) += tinc_c * d.cgrndl(p);
      });
  Kokkos::fence();

  // Patch-to-column sums on a GPU: an atomic_add per patch is correct but
  // adds in whatever order the threads arrive, so the last bits of a column
  // with three or more contributing patches change from cell to cell and run
  // to run, and the perf driver's replica check fails. Instead the first
  // filter entry of each column's run walks the run in filter order and adds
  // the result once. That is the order the serial loop always used, so CPU
  // answers do not change. Patches of a column are contiguous, so a column
  // has one writer; the atomic_add keeps the sum right if a filter ever
  // split a column into two runs. This reads only the filter and
  // patch_column, not col_pfti/col_npfts, which the standalone driver does
  // not set.
  Kokkos::parallel_for("SoilFlxNat_P2C_TopsoilEvap", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int c = d.patch_column(d.filter_nolakep(fp));
        if (fp > 0 && d.patch_column(d.filter_nolakep(fp - 1)) == c) return;
        double sum = 0.0;
        for (int q = fp; q < nfp; ++q) {
          const int p = d.filter_nolakep(q);
          if (d.patch_column(p) != c) break;
          if (d.patch_active(p)) sum += d.qflx_evap_soi(p) * d.wtcol(p);
        }
        Kokkos::atomic_add(&d.topsoil_evap_tot(c), sum);
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Column-level — egirat
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_InitEgirat", nc,
      KOKKOS_LAMBDA(const int c) { d.egirat(c) = 1.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxNat_Egirat", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        if (d.topsoil_evap_tot(c) > d.egsmax(c)) {
          d.egirat(c) = d.egsmax(c) / d.topsoil_evap_tot(c);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Zero patch outputs
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_ZeroPatchOut", np,
      KOKKOS_LAMBDA(const int p) {
        d.eflx_sh_tot(p)      = 0.0;
        d.eflx_lh_tot(p)      = 0.0;
        d.eflx_lh_vege(p)     = 0.0;
        d.eflx_lh_vegt(p)     = 0.0;
        d.eflx_lh_grnd(p)     = 0.0;
        d.eflx_soil_grnd(p)   = 0.0;
        d.qflx_evap_tot(p)    = 0.0;
        d.qflx_evap_can(p)    = 0.0;
        d.qflx_evap_grnd(p)   = 0.0;
        d.qflx_sub_snow(p)    = 0.0;
        d.qflx_dew_snow(p)    = 0.0;
        d.qflx_dew_grnd(p)    = 0.0;
        d.errsoi_patch(p)     = 0.0;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 5: Main patch-level — natural-only physics
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_MainPatch", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);

        const int snl_val = d.snl(c);
        const int j_top = snl_val + NLEVSNO;

        const double fse  = d.frac_sno_eff(c);
        const double fh2o = d.frac_h2osfc(c);
        const double emg_c = d.emg(c);
        const double htvp_c = d.htvp(c);
        const double t_grnd0_c = d.t_grnd0(c);
        const double tinc_c = d.tinc(c);
        const double forc_lw = d.forc_lwrad(c);

        // ── Correct for excess evaporation ──
        if (d.egirat(c) < 1.0) {
          const double save_qflx = d.qflx_evap_soi(p);
          d.qflx_evap_soi(p) *= d.egirat(c);
          d.eflx_sh_grnd(p) += (save_qflx - d.qflx_evap_soi(p)) * htvp_c;
          d.qflx_ev_snow(p) *= d.egirat(c);
          d.qflx_ev_soil(p) *= d.egirat(c);
          d.qflx_ev_h2osfc(p) *= d.egirat(c);
        }

        // ── Ground heat flux (natural) ──
        const double tssbef_top = d.tssbef(c, j_top);
        const double tssbef_soil = d.tssbef(c, NLEVSNO);
        const double t_h2osfc_b = d.t_h2osfc_bef(c);

        double lw_grnd;
        if (snl_val < 0) {
          lw_grnd = fse * tssbef_top * tssbef_top * tssbef_top * tssbef_top
                  + (1.0 - fse - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                  + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
        } else {
          lw_grnd = (1.0 - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                  + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
        }

        d.eflx_soil_grnd(p) =
            (1.0 - fse) * d.sabg_soil(p) + fse * d.sabg_snow(p)
            + d.dlrad(p)
            + (1 - d.frac_veg_nosno(p)) * emg_c * forc_lw
            - emg_c * SB * lw_grnd
            - emg_c * SB * t_grnd0_c * t_grnd0_c * t_grnd0_c * (4.0 * tinc_c)
            - (d.eflx_sh_grnd(p) + d.qflx_evap_soi(p) * htvp_c);


        // ── Total fluxes ──
        d.eflx_sh_tot(p) = d.eflx_sh_veg(p) + d.eflx_sh_grnd(p);
        d.qflx_evap_tot(p) = d.qflx_evap_veg(p) + d.qflx_evap_soi(p);
        d.eflx_lh_tot(p) = HVAP * d.qflx_evap_veg(p) + htvp_c * d.qflx_evap_soi(p);


        // ── Evaporation partitioning ──
        const double ev_snow = d.qflx_ev_snow(p);
        const double h2oliq_top = d.h2osoi_liq(c, j_top);
        const double h2oice_top = d.h2osoi_ice(c, j_top);
        const double total_water = h2oliq_top + h2oice_top;

        if (ev_snow >= 0.0) {
          if (total_water > 0.0) {
            double liq_frac = h2oliq_top / total_water;
            d.qflx_evap_grnd(p) = Kokkos::fmax(ev_snow * liq_frac, 0.0);
          } else {
            d.qflx_evap_grnd(p) = 0.0;
          }
          d.qflx_sub_snow(p) = ev_snow - d.qflx_evap_grnd(p);
        } else {
          if (d.t_grnd(c) < TFRZ) {
            d.qflx_dew_snow(p) = Kokkos::fabs(ev_snow);
          } else {
            d.qflx_dew_grnd(p) = Kokkos::fabs(ev_snow);
          }
        }

        // ── Snow capping ──
        if (snl_val < 0 && d.do_capsnow(c) != 0) {
          d.qflx_snwcp_liq(p) += fse * d.qflx_dew_grnd(p);
          d.qflx_snwcp_ice(p) += fse * d.qflx_dew_snow(p);
        }

        // ── History variables ──
        d.qflx_evap_can(p) = d.qflx_evap_veg(p) - d.qflx_tran_veg(p);
        d.eflx_lh_vege(p) = (d.qflx_evap_veg(p) - d.qflx_tran_veg(p)) * HVAP;
        d.eflx_lh_vegt(p) = d.qflx_tran_veg(p) * HVAP;
        d.eflx_lh_grnd(p) = d.qflx_evap_soi(p) * htvp_c;

        // ── Energy balance check (no wall/roof, full NLEVGRND) ──
        double errsoi = d.eflx_soil_grnd(p) - d.xmf(c) - d.xmf_h2osfc(c)
                       - fh2o * (d.t_h2osfc(c) - d.t_h2osfc_bef(c))
                         * (d.c_h2osfc(c) / dtime)
                       + d.eflx_h2osfc_to_snow(c);

        for (int j_fort = -NLEVSNO + 1; j_fort <= 0; ++j_fort) {
          if (j_fort >= snl_val + 1 && j_fort < 1) {
            const int bp = j_fort + NLEVSNO - 1;
            errsoi -= fse * (d.t_soisno(c, bp) - d.tssbef(c, bp))
                         / d.fact(c, bp);
          }
        }

        for (int j_fort = 1; j_fort <= NLEVGRND; ++j_fort) {
          const int bp = j_fort + NLEVSNO - 1;
          errsoi -= (d.t_soisno(c, bp) - d.tssbef(c, bp)) / d.fact(c, bp);
        }

        d.errsoi_patch(p) = errsoi;

        // ── Outgoing longwave radiation (natural) ──
        {
          double lw_grnd2;
          if (snl_val < 0) {
            lw_grnd2 = fse * tssbef_top * tssbef_top * tssbef_top * tssbef_top
                    + (1.0 - fse - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          } else {
            lw_grnd2 = (1.0 - fh2o) * tssbef_soil * tssbef_soil * tssbef_soil * tssbef_soil
                    + fh2o * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b * t_h2osfc_b;
          }

          d.eflx_lwrad_out(p) = d.ulrad(p)
              + (1 - d.frac_veg_nosno(p)) * (1.0 - emg_c) * forc_lw
              + (1 - d.frac_veg_nosno(p)) * emg_c * SB * lw_grnd2
              + 4.0 * emg_c * SB * t_grnd0_c * t_grnd0_c * t_grnd0_c * tinc_c;

          d.eflx_lwrad_net(p) = d.eflx_lwrad_out(p) - forc_lw;
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 6: Column-level — p2c for errsoi_col
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_ZeroErrsoiCol", nc,
      KOKKOS_LAMBDA(const int c) { d.errsoi_col(c) = 0.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxNat_P2C_Errsoi", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int c = d.patch_column(d.filter_nolakep(fp));
        if (fp > 0 && d.patch_column(d.filter_nolakep(fp - 1)) == c) return;
        double sum = 0.0;
        for (int q = fp; q < nfp; ++q) {
          const int p = d.filter_nolakep(q);
          if (d.patch_column(p) != c) break;
          if (d.patch_active(p)) sum += d.errsoi_patch(p) * d.wtcol(p);
        }
        Kokkos::atomic_add(&d.errsoi_col(c), sum);
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 7: Column-level — p2c, ELMxx's stand-in for elm_drv_patch2col
  //
  // ELM does this in the driver immediately after SoilFluxes and before any
  // hydrology (elm_driver.F90:901 -> elm_drv_patch2col), and the column
  // values are what the hydrology moves water with and what
  // ColWaterBalanceCheck reads as water sinks. Until 2026-09-01 nothing in
  // ELMxx produced them: the patch-level fluxes were computed correctly
  // above, but naturalCol.qflx_snwcp_{ice,liq}_col were written only by
  // ELMxxSet* setters the Fortran side never calls, so a balance check would
  // have reported a spurious imbalance equal to the missing sink.
  //
  // The ground-evaporation family joined them 2026-09-02. It had exactly one
  // producer, ComputeSnowWater, which is only reached when the `snowwater`
  // kernel is active -- and 1x1_brazil does not run it, having no snow. So on
  // brazil qflx_evap_grnd_col and the dew/sublimation trio were zero for the
  // whole run: Infiltration removed no ground evaporation and the
  // dew/sublimation renewal moved nothing, while qflx_evap_tot went on
  // reporting it. The signature was exact -- ERRH2O equalled QSOIL * dtime to
  // five digits in every month of a brazil year, both signs -- because the
  // entire ground-evaporation flux was a reported sink with no matching
  // storage change.
  //
  // ComputeSnowWater still runs the same reduction for its isolated replay
  // (test_snowwater_val drives that kernel alone). In the coupled step it is
  // a recompute of the identical patch values, since nothing between here and
  // SnowWater touches them.
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxNat_ZeroSnwcpCol", nc,
      KOKKOS_LAMBDA(const int c) {
        d.qflx_snwcp_ice_col(c) = 0.0;
        d.qflx_snwcp_liq_col(c) = 0.0;
        d.qflx_evap_tot_col(c) = 0.0;
        d.h2ocan_col(c) = 0.0;
        d.qflx_evap_grnd_col(c) = 0.0;
        d.qflx_sub_snow_col(c) = 0.0;
        d.qflx_dew_snow_col(c) = 0.0;
        d.qflx_dew_grnd_col(c) = 0.0;
        d.qflx_ev_soil_col(c) = 0.0;
        d.qflx_ev_h2osfc_col(c) = 0.0;
      });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxNat_P2C_Snwcp", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int c = d.patch_column(d.filter_nolakep(fp));
        if (fp > 0 && d.patch_column(d.filter_nolakep(fp - 1)) == c) return;
        double snwcp_ice = 0.0, snwcp_liq = 0.0, evap_tot = 0.0, h2ocan = 0.0;
        double evap_grnd = 0.0, sub_snow = 0.0, dew_snow = 0.0, dew_grnd = 0.0;
        double ev_soil = 0.0, ev_h2osfc = 0.0;
        for (int q = fp; q < nfp; ++q) {
          const int p = d.filter_nolakep(q);
          if (d.patch_column(p) != c) break;
          if (!d.patch_active(p) || !(d.wtcol(p) > 0.0)) continue;
          snwcp_ice += d.qflx_snwcp_ice(p) * d.wtcol(p);
          snwcp_liq += d.qflx_snwcp_liq(p) * d.wtcol(p);
          // Same story as the two above, and the one that actually mattered:
          // errh2o subtracts column evaporation, and with no producer here it
          // was subtracting zero -- which is what the first ERRH2O run
          // caught (0.22 mm/step against ELM's 1e-15). ELM p2c's this at
          // elm_driver.F90:1828, in the same block as the snow-capping pair.
          evap_tot += d.qflx_evap_tot(p) * d.wtcol(p);
          // Canopy water, refreshed mid-step. BeginColWaterBalance p2c's it
          // once at the top of the step for begwb; ELM p2c's it AGAIN here
          // (elm_driver.F90:1805) so that endwb -- computed later, in
          // HydrologyDrainage -- sees the canopy as it is now. Without this
          // second refresh endwb carries the start-of-step canopy while
          // qflx_evap_tot carries the current evaporation, and errh2o picks
          // up the whole canopy storage change every step: +/-0.2 mm,
          // oscillating with interception and drip, which is exactly what
          // ERRH2O_MAX/MIN showed before this was added.
          h2ocan += d.h2ocan(p) * d.wtcol(p);
          // The ground-evaporation family. qflx_evap_grnd/sub_snow/dew_snow/
          // dew_grnd are the partition of qflx_ev_snow written a few passes
          // up; qflx_ev_soil/qflx_ev_h2osfc are the surface-specific
          // evaporations after the egirat rescale. Infiltration and the
          // dew/sublimation renewal read the column values, so without these
          // the water they are supposed to move never moves.
          evap_grnd += d.qflx_evap_grnd(p) * d.wtcol(p);
          sub_snow += d.qflx_sub_snow(p) * d.wtcol(p);
          dew_snow += d.qflx_dew_snow(p) * d.wtcol(p);
          dew_grnd += d.qflx_dew_grnd(p) * d.wtcol(p);
          ev_soil += d.qflx_ev_soil(p) * d.wtcol(p);
          ev_h2osfc += d.qflx_ev_h2osfc(p) * d.wtcol(p);
        }
        Kokkos::atomic_add(&d.qflx_snwcp_ice_col(c), snwcp_ice);
        Kokkos::atomic_add(&d.qflx_snwcp_liq_col(c), snwcp_liq);
        Kokkos::atomic_add(&d.qflx_evap_tot_col(c), evap_tot);
        Kokkos::atomic_add(&d.h2ocan_col(c), h2ocan);
        Kokkos::atomic_add(&d.qflx_evap_grnd_col(c), evap_grnd);
        Kokkos::atomic_add(&d.qflx_sub_snow_col(c), sub_snow);
        Kokkos::atomic_add(&d.qflx_dew_snow_col(c), dew_snow);
        Kokkos::atomic_add(&d.qflx_dew_grnd_col(c), dew_grnd);
        Kokkos::atomic_add(&d.qflx_ev_soil_col(c), ev_soil);
        Kokkos::atomic_add(&d.qflx_ev_h2osfc_col(c), ev_h2osfc);
      });
  Kokkos::fence();
}

/// Urban-only SoilFluxes.
///
/// All columns in the workspace are urban (5 column types).
///   - Evap: all ground evap → snow component
///   - Ground heat flux: uses eflx_lwrad_net + anthropogenic heat
///   - Energy balance: NLEVURB limit for walls/roof, building heat
///   - Outgoing LW: add delta to existing values
// ELM: SoilFluxesMod :: SoilFluxes (urban columns)
static void SoilFluxesUrban(SoilFluxesData &d) {
  const int nfc = d.numFilterC;
  const int nfp = d.numFilterP;
  const int nc  = d.numCols;
  const int np  = d.numPatches;
  const double dtime = d.dtime;

  // ════════════════════════════════════════════════════════════════════
  // Pass 1: Column-level — t_grnd0, tinc, egsmax
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_ColPass1", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int snl_val = d.snl(c);
        const int j_top = snl_val + NLEVSNO;

        double t_grnd0_val;
        if (snl_val < 0) {
          const double fse  = d.frac_sno_eff(c);
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = fse * d.tssbef(c, j_top)
                      + (1.0 - fse - fh2o) * d.tssbef(c, NLEVSNO)
                      + fh2o * d.t_h2osfc_bef(c);
        } else {
          const double fh2o = d.frac_h2osfc(c);
          t_grnd0_val = (1.0 - fh2o) * d.tssbef(c, NLEVSNO)
                      + fh2o * d.t_h2osfc_bef(c);
        }
        d.t_grnd0(c) = t_grnd0_val;
        d.tinc(c) = d.t_grnd(c) - t_grnd0_val;

        double egsmax_val = (d.h2osoi_ice(c, j_top) + d.h2osoi_liq(c, j_top)) / dtime;
        if (egsmax_val < 0.0) egsmax_val = 0.0;
        d.egsmax(c) = egsmax_val;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 2: Patch-level — flux correction + topsoil_evap_tot
  //         Urban: all evap → snow component
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_ZeroEvapTot", nc,
      KOKKOS_LAMBDA(const int c) { d.topsoil_evap_tot(c) = 0.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxUrb_PatchFluxCorr", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        const double tinc_c = d.tinc(c);

        d.eflx_sh_grnd(p) += tinc_c * d.cgrnds(p);
        d.qflx_evap_soi(p) += tinc_c * d.cgrndl(p);

        // Urban: all ground evap goes to snow
        d.qflx_ev_snow(p) = d.qflx_evap_soi(p);
        d.qflx_ev_soil(p) = 0.0;
        d.qflx_ev_h2osfc(p) = 0.0;

        if (d.patch_active(p)) {
          Kokkos::atomic_add(&d.topsoil_evap_tot(c),
                             d.qflx_evap_soi(p) * d.wtcol(p));
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 3: Column-level — egirat
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_InitEgirat", nc,
      KOKKOS_LAMBDA(const int c) { d.egirat(c) = 1.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxUrb_Egirat", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        if (d.topsoil_evap_tot(c) > d.egsmax(c)) {
          d.egirat(c) = d.egsmax(c) / d.topsoil_evap_tot(c);
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 4: Zero patch outputs
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_ZeroPatchOut", np,
      KOKKOS_LAMBDA(const int p) {
        d.eflx_sh_tot(p)      = 0.0;
        d.eflx_lh_tot(p)      = 0.0;
        d.eflx_lh_vege(p)     = 0.0;
        d.eflx_lh_vegt(p)     = 0.0;
        d.eflx_lh_grnd(p)     = 0.0;
        d.eflx_soil_grnd(p)   = 0.0;
        d.qflx_evap_tot(p)    = 0.0;
        d.qflx_evap_can(p)    = 0.0;
        d.qflx_evap_grnd(p)   = 0.0;
        d.qflx_sub_snow(p)    = 0.0;
        d.qflx_dew_snow(p)    = 0.0;
        d.qflx_dew_grnd(p)    = 0.0;
        d.errsoi_patch(p)     = 0.0;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 5: Main patch-level — urban-only physics
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_MainPatch", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);

        const int snl_val = d.snl(c);
        const int j_top = snl_val + NLEVSNO;

        const double fse  = d.frac_sno_eff(c);
        const double fh2o = d.frac_h2osfc(c);
        const double emg_c = d.emg(c);
        const double htvp_c = d.htvp(c);
        const double t_grnd0_c = d.t_grnd0(c);
        const double tinc_c = d.tinc(c);

        // ── Correct for excess evaporation ──
        if (d.egirat(c) < 1.0) {
          const double save_qflx = d.qflx_evap_soi(p);
          d.qflx_evap_soi(p) *= d.egirat(c);
          d.eflx_sh_grnd(p) += (save_qflx - d.qflx_evap_soi(p)) * htvp_c;
          d.qflx_ev_snow(p) *= d.egirat(c);
          d.qflx_ev_soil(p) *= d.egirat(c);
          d.qflx_ev_h2osfc(p) *= d.egirat(c);
        }

        // ── Ground heat flux (urban) ──
        const double eflx_lwrad_del = 4.0 * emg_c * SB
            * t_grnd0_c * t_grnd0_c * t_grnd0_c * tinc_c;

        d.eflx_soil_grnd(p) =
            d.sabg(p) + d.dlrad(p)
            - d.eflx_lwrad_net(p) - eflx_lwrad_del
            - (d.eflx_sh_grnd(p) + d.qflx_evap_soi(p) * htvp_c
               + d.qflx_tran_veg(p) * HVAP)
            + d.eflx_wasteheat(p) + d.eflx_heat_from_ac(p) + d.eflx_traffic(p);


        // ── Total fluxes ──
        d.eflx_sh_tot(p) = d.eflx_sh_veg(p) + d.eflx_sh_grnd(p);
        d.qflx_evap_tot(p) = d.qflx_evap_veg(p) + d.qflx_evap_soi(p);
        d.eflx_lh_tot(p) = HVAP * d.qflx_evap_veg(p) + htvp_c * d.qflx_evap_soi(p);


        // ── Evaporation partitioning ──
        const double ev_snow = d.qflx_ev_snow(p);
        const double h2oliq_top = d.h2osoi_liq(c, j_top);
        const double h2oice_top = d.h2osoi_ice(c, j_top);
        const double total_water = h2oliq_top + h2oice_top;

        if (ev_snow >= 0.0) {
          if (total_water > 0.0) {
            double liq_frac = h2oliq_top / total_water;
            d.qflx_evap_grnd(p) = Kokkos::fmax(ev_snow * liq_frac, 0.0);
          } else {
            d.qflx_evap_grnd(p) = 0.0;
          }
          d.qflx_sub_snow(p) = ev_snow - d.qflx_evap_grnd(p);
        } else {
          if (d.t_grnd(c) < TFRZ) {
            d.qflx_dew_snow(p) = Kokkos::fabs(ev_snow);
          } else {
            d.qflx_dew_grnd(p) = Kokkos::fabs(ev_snow);
          }
        }

        // ── Snow capping ──
        if (snl_val < 0 && d.do_capsnow(c) != 0) {
          d.qflx_snwcp_liq(p) += fse * d.qflx_dew_grnd(p);
          d.qflx_snwcp_ice(p) += fse * d.qflx_dew_snow(p);
        }

        // ── History variables ──
        d.qflx_evap_can(p) = d.qflx_evap_veg(p) - d.qflx_tran_veg(p);
        d.eflx_lh_vege(p) = (d.qflx_evap_veg(p) - d.qflx_tran_veg(p)) * HVAP;
        d.eflx_lh_vegt(p) = d.qflx_tran_veg(p) * HVAP;
        d.eflx_lh_grnd(p) = d.qflx_evap_soi(p) * htvp_c;

        // ── Energy balance check (urban layer limits) ──
        const int col_it = d.col_itype(c);
        const bool is_urb_wr = (col_it == ICOL_SUNWALL ||
                                col_it == ICOL_SHADEWALL ||
                                col_it == ICOL_ROOF);

        double errsoi = d.eflx_soil_grnd(p) - d.xmf(c) - d.xmf_h2osfc(c)
                       - fh2o * (d.t_h2osfc(c) - d.t_h2osfc_bef(c))
                         * (d.c_h2osfc(c) / dtime)
                       + d.eflx_h2osfc_to_snow(c);

        if (is_urb_wr) {
          errsoi += d.eflx_building_heat(c);
        }

        // Snow layer contributions (skip for wall/roof)
        for (int j_fort = -NLEVSNO + 1; j_fort <= 0; ++j_fort) {
          if (j_fort >= snl_val + 1 && j_fort < 1) {
            const int bp = j_fort + NLEVSNO - 1;
            if (!is_urb_wr) {
              errsoi -= fse * (d.t_soisno(c, bp) - d.tssbef(c, bp))
                           / d.fact(c, bp);
            }
          }
        }

        // Soil layer contributions (NLEVURB limit for walls/roof)
        for (int j_fort = 1; j_fort <= NLEVGRND; ++j_fort) {
          if (is_urb_wr && j_fort > NLEVURB) continue;
          const int bp = j_fort + NLEVSNO - 1;
          errsoi -= (d.t_soisno(c, bp) - d.tssbef(c, bp)) / d.fact(c, bp);
        }

        d.errsoi_patch(p) = errsoi;

        // ── Outgoing LW (urban: add delta) ──
        d.eflx_lwrad_out(p) += eflx_lwrad_del;
        d.eflx_lwrad_net(p) += eflx_lwrad_del;
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 6: Column-level — p2c for errsoi_col
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("SoilFlxUrb_ZeroErrsoiCol", nc,
      KOKKOS_LAMBDA(const int c) { d.errsoi_col(c) = 0.0; });
  Kokkos::fence();

  Kokkos::parallel_for("SoilFlxUrb_P2C_Errsoi", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        if (d.patch_active(p)) {
          Kokkos::atomic_add(&d.errsoi_col(c),
                             d.errsoi_patch(p) * d.wtcol(p));
        }
      });
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Pass 7: column p2c of the evaporation family, snow capping and canopy
  // water -- the natural variant's Pass 7 (ELM's elm_drv_patch2col), which
  // the coupled urban surface's balance check and hydrology read. Only when
  // the column views exist (the coupled path; no replay calls this).
  // ════════════════════════════════════════════════════════════════════
  if (d.qflx_evap_tot_col.extent(0) == 0) return;
  Kokkos::parallel_for("SoilFlxUrb_ZeroColP2C", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        d.qflx_snwcp_ice_col(c) = 0.0;
        d.qflx_snwcp_liq_col(c) = 0.0;
        d.qflx_evap_tot_col(c) = 0.0;
        d.h2ocan_col(c) = 0.0;
        d.qflx_evap_grnd_col(c) = 0.0;
        d.qflx_sub_snow_col(c) = 0.0;
        d.qflx_dew_snow_col(c) = 0.0;
        d.qflx_dew_grnd_col(c) = 0.0;
        d.qflx_ev_soil_col(c) = 0.0;
        d.qflx_ev_h2osfc_col(c) = 0.0;
      });
  Kokkos::fence();
  Kokkos::parallel_for("SoilFlxUrb_P2C", nfp,
      KOKKOS_LAMBDA(const int fp) {
        const int p = d.filter_nolakep(fp);
        const int c = d.patch_column(p);
        if (d.patch_active(p) && d.wtcol(p) > 0.0) {
          const double w = d.wtcol(p);
          Kokkos::atomic_add(&d.qflx_snwcp_ice_col(c), d.qflx_snwcp_ice(p) * w);
          Kokkos::atomic_add(&d.qflx_snwcp_liq_col(c), d.qflx_snwcp_liq(p) * w);
          Kokkos::atomic_add(&d.qflx_evap_tot_col(c), d.qflx_evap_tot(p) * w);
          Kokkos::atomic_add(&d.h2ocan_col(c), d.h2ocan(p) * w);
          Kokkos::atomic_add(&d.qflx_evap_grnd_col(c), d.qflx_evap_grnd(p) * w);
          Kokkos::atomic_add(&d.qflx_sub_snow_col(c), d.qflx_sub_snow(p) * w);
          Kokkos::atomic_add(&d.qflx_dew_snow_col(c), d.qflx_dew_snow(p) * w);
          Kokkos::atomic_add(&d.qflx_dew_grnd_col(c), d.qflx_dew_grnd(p) * w);
          Kokkos::atomic_add(&d.qflx_ev_soil_col(c), d.qflx_ev_soil(p) * w);
          Kokkos::atomic_add(&d.qflx_ev_h2osfc_col(c), d.qflx_ev_h2osfc(p) * w);
        }
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_SOIL_FLUXES_IMPL_H
