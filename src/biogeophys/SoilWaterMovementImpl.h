/// @file SoilWaterMovementImpl.h
/// Richards-equation soil water transport for natural columns.
///
/// PROVENANCE: adapted from urbanxx's UrbanHydrology.cpp
/// (components/elm/src/external_models/urbanxx), which solves the same
/// equation for the urban pervious-road column. Recorded so a fix to either
/// is checked against the other; nothing else links the two copies.
///
/// The physics is ELM's soilwater_zengdecker2009 (SoilWaterMovementMod.F90):
///   1. ComputeHydraulicProperties  -- hk, smp, eff_porosity, water-table layer
///   2. SetupHydrologyTridiagonal   -- assemble the matrix
///   3. SolveHydrologyTridiagonal   -- Thomas algorithm
///   4. UpdateSoilWater             -- apply dwat, recharge, deficit
/// None of it is urban-specific; a pervious road and a natural soil column
/// solve the same equation.
///
/// ONE DELIBERATE DIVERGENCE, at the root water sink -- see the comment in
/// SetupHydrologyTridiagonal. urbanxx recomputes the root distribution from a
/// uniform root fraction; a vegetated column instead uses RootWaterUpdate's
/// qflx_rootsoi, which already carries the Zeng (1998) profile and btran.

#ifndef KELM_SOIL_WATER_MOVEMENT_IMPL_H
#define KELM_SOIL_WATER_MOVEMENT_IMPL_H

#include "main/Constants.h"
#include "biogeophys/SoilWaterMovementData.h"
#include "biogeophys/SoilWaterMovementFunctions.h"

#include <Kokkos_Core.hpp>

namespace KELM {

// ============================================================================
// Phase 3.1: Preprocessing - Compute Hydraulic Properties
// ============================================================================

// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (hydraulic properties block)
inline void ComputeHydraulicProperties(const SoilWaterData &d) {
  const int ncols = d.numCols;
  const int filt_n = d.numFilter;
  auto filt = d.filter;
  const int nlevbed = NLEVGRND;

  auto h2osoi_liq = d.h2osoi_liq;
  auto h2osoi_ice = d.h2osoi_ice;
  auto h2osoi_vol = d.h2osoi_vol;
  auto eff_porosity = d.eff_porosity;
  auto hk = d.hk;
  auto smp = d.smp;
  auto zwt = d.zwt;
  auto jwt = d.jwt;

  auto watsat = d.watsat;
  auto hksat = d.hksat;
  auto bsw = d.bsw;
  auto sucsat = d.sucsat;
  auto dz = d.dz;
  auto zi = d.zi;

  Kokkos::parallel_for(
      "ComputeHydraulicProperties", (d.numFilter >= 0) ? d.numFilter : ncols,
      KOKKOS_LAMBDA(const int ic) {
        const int c = (filt_n >= 0) ? filt(ic) : ic;
        // Convert water table depth from m to mm
        const double zwtmm = zwt(c) * 1000.0;

        // Find jwt: index of the layer containing the water table.
        // Convention: jwt == NLEVSOI → water table below all
        // hydrologically active layers. Matches the convention used in
        // the water-table code upstream, and expected by
        // SetupHydrologyTridiagonal and UpdateSoilWater.
        jwt(c) = NLEVSOI; // sentinel: water table below soil
        for (int j = 0; j < NLEVSOI; ++j) {
          // zi(c, j+1) = bottom interface of layer j
          if (zwtmm <= zi(c, j + 1) * 1000.0) {
            jwt(c) = j;
            break;
          }
        }

        // Compute properties for each layer
        for (int j = 0; j < nlevbed; ++j) {
          // Compute ice fraction
          const double vol_ice = Kokkos::fmin(
              watsat(c, j), h2osoi_ice(c, j) / (dz(c, j) * DENICE));
          const double icefrac = Kokkos::fmin(1.0, vol_ice / watsat(c, j));

          // Compute volumetric liquid water content
          const double vol_liq = Kokkos::fmax(h2osoi_liq(c, j), 1.0e-6) /
                               (dz(c, j) * DENH2O);

          // Update volumetric water content and effective porosity
          h2osoi_vol(c, j) = vol_liq + vol_ice;
          eff_porosity(c, j) = Kokkos::fmax(0.01, watsat(c, j) - vol_ice);

          // Compute relative saturation for next layer interface
          // (average of current and next layer for interface properties)
          const int j_next = Kokkos::fmin(j + 1, NLEVSOI - 1);
          // Use liquid-only VWC for both layers, matching ELM origflag==0:
          //   vwc_liq(c,j) = max(h2osoi_liq(c,j),1.0e-6_r8)/(dz(c,j)*denh2o)
          const double vol_liq_next =
              Kokkos::fmax(h2osoi_liq(c, j_next), 1.0e-6) /
              (dz(c, j_next) * DENH2O);
          const double s_interface = 0.5 * (vol_liq + vol_liq_next) /
                                   (0.5 * (watsat(c, j) + watsat(c, j_next)));

          // Compute ice impedance for interface
          const double icefrac_next = Kokkos::fmin(
              1.0, Kokkos::fmin(watsat(c, j_next),
                                h2osoi_ice(c, j_next) /
                                    (dz(c, j_next) * DENICE)) /
                       watsat(c, j_next));
          const double imped =
              ComputeIceImpedance(0.5 * (icefrac + icefrac_next));

          // Compute hydraulic conductivity at interface
          hk(c, j) = ComputeHydraulicConductivity(s_interface, hksat(c, j),
                                                  bsw(c, j), imped);
          if (j >= NLEVSOI) {
            hk(c, j) = 0.0; // Hydrologically inactive layers below layer
                            // NLEVSOI
          }

          // Compute soil matric potential at node
          const double s_node = Kokkos::fmax(vol_liq / watsat(c, j), 0.01);
          smp(c, j) =
              ComputeMatricPotential(s_node, sucsat(c, j), bsw(c, j), SMP_MIN);
        }
      });
  Kokkos::fence();
}

/// Volumetric liquid water at the water table when it lies below the soil
/// column: saturated, unless the first layer below the column is frozen. Then it
/// is the liquid water that can coexist with ice at the temperature of the layer
/// holding the water table. Below the deepest layer ELM has no temperature to
/// use and keeps the bottom soil layer's liquid water.
// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (vwc_zwt)
KOKKOS_INLINE_FUNCTION
double AquiferLiquidWater(const SoilWaterData &d, const int c) {
  const int jb = NLEVSOI - 1;  // bottom soil layer
  const double watsat = d.watsat(c, jb);
  if (d.t_soisno(c, NLEVSOI) >= TFRZ) return watsat;

  for (int j = jb; j < NLEVGRND; ++j) {
    if (d.zwt(c) <= d.zi(c, j + 1)) {
      const double t = d.t_soisno(c, j);
      const double sucsat = d.sucsat(c, jb);
      const double smp =
          Kokkos::fmax(sucsat, HFUS * (TFRZ - t) / (GRAV * t) * 1000.0);  // [mm]
      const double vwc = watsat * Kokkos::pow(smp / sucsat, -1.0 / d.bsw(c, jb));
      // Close to freezing, no more than the total water content allows
      return Kokkos::fmin(vwc, 0.5 * (watsat + d.h2osoi_vol(c, jb)));
    }
  }
  return Kokkos::fmax(d.h2osoi_liq(c, jb), 1.0e-6) / (d.dz(c, jb) * DENH2O);
}

// ============================================================================
// Phase 3.2: Build Tridiagonal System
// ============================================================================

// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (tridiagonal setup block)
inline void SetupHydrologyTridiagonal(const SoilWaterData &d, double dtime) {
  const int ncols = d.numCols;
  const int filt_n = d.numFilter;
  auto filt = d.filter;
  const int nlevbed = NLEVSOI;

  auto h2osoi_liq = d.h2osoi_liq;
  auto h2osoi_ice = d.h2osoi_ice;
  auto h2osoi_vol = d.h2osoi_vol;
  auto hk = d.hk;
  auto smp = d.smp;
  auto qflx_infl = d.qflx_infl;
  auto zwt = d.zwt;
  auto jwt = d.jwt;

  auto watsat = d.watsat;
  auto hksat = d.hksat;
  auto bsw = d.bsw;
  auto sucsat = d.sucsat;
  auto dz = d.dz;
  auto zi = d.zi;
  auto Zc = d.zc;

  // Tridiagonal matrix arrays (stored in soil data structure for now)
  auto amx = d.amx;
  auto bmx = d.bmx;
  auto cmx = d.cmx;
  auto rmx = d.rmx;

  Kokkos::parallel_for(
      "SetupHydrologyTridiagonal", (d.numFilter >= 0) ? d.numFilter : ncols,
      KOKKOS_LAMBDA(const int ic) {
        const int c = (filt_n >= 0) ? filt(ic) : ic;
        const double zwtmm = zwt(c) * 1000.0;
        const int jwt_l = jwt(c);

        // Per-layer root water sink for this column [mm/s].
        double qflx_tran[NLEVGRND] = {};

        // Compute equilibrium matric potentials for each layer
        double zq[NLEVGRND + 1];
        for (int j = 0; j < nlevbed; ++j) {
          const double z_top = zi(c, j) * 1000.0;
          const double z_bot = zi(c, j + 1) * 1000.0;

          const double vol_eq = ComputeEquilibriumWaterContent(
              zwtmm, z_top, z_bot, watsat(c, j), sucsat(c, j), bsw(c, j));

          zq[j] = ComputeEquilibriumMatricPotential(
              vol_eq, watsat(c, j), sucsat(c, j), bsw(c, j), SMP_MIN);
        }

        // Aquifer layer (if water table below soil column)
        if (jwt_l == nlevbed) {
          const double z_top = zi(c, nlevbed) * 1000.0;
          double delta_z_zwt = zwtmm - z_top;
          if (delta_z_zwt == 0.0)
            delta_z_zwt = 1.0;

          // Cannot use ComputeEquilibriumWaterContent for aquifer layer since
          // the algorithm here is slightly different than what is used for soil
          // layers
          const double zwt_loc = zwtmm;
          const double watsat_loc = watsat(c, nlevbed - 1);
          const double sucsat_loc = sucsat(c, nlevbed - 1);
          const double bsw_loc = bsw(c, nlevbed - 1);
          const double temp_i = 1.0;
          const double temp_0 = Kokkos::pow(
              (sucsat_loc + zwt_loc - z_top) / sucsat_loc, 1.0 - 1.0 / bsw_loc);
          const double vol_eq1 = -sucsat_loc * watsat_loc /
                               (1.0 - 1.0 / bsw_loc) / (delta_z_zwt) *
                               (temp_i - temp_0);
          const double vol_eq =
              Kokkos::fmin(watsat_loc, Kokkos::fmax(vol_eq1, 0.0));

          zq[nlevbed] = ComputeEquilibriumMatricPotential(
              vol_eq, watsat(c, nlevbed - 1), sucsat(c, nlevbed - 1),
              bsw(c, nlevbed - 1), SMP_MIN);
        }

        // Compute derivatives of hydraulic conductivity and matric potential
        double dhkdw[NLEVGRND];
        double dsmpdw[NLEVGRND];

        for (int j = 0; j < nlevbed; ++j) {
          const double vol_liq = Kokkos::fmax(h2osoi_liq(c, j), 1.0e-6) /
                               (dz(c, j) * DENH2O);
          const int j_next = Kokkos::fmin(j + 1, nlevbed - 1);
          const double vol_liq_next =
              Kokkos::fmax(h2osoi_liq(c, j_next), 1.0e-6) /
              (dz(c, j_next) * DENH2O);

          const double s_interface =
              (vol_liq + vol_liq_next) / (watsat(c, j) + watsat(c, j_next));

          // Compute ice impedance
          const double vol_ice = Kokkos::fmin(
              watsat(c, j), h2osoi_ice(c, j) / (dz(c, j) * DENICE));
          const double icefrac = Kokkos::fmin(1.0, vol_ice / watsat(c, j));
          const double vol_ice_next = Kokkos::fmin(
              watsat(c, j_next),
              h2osoi_ice(c, j_next) / (dz(c, j_next) * DENICE));
          const double icefrac_next =
              Kokkos::fmin(1.0, vol_ice_next / watsat(c, j_next));
          const double imped =
              ComputeIceImpedance(0.5 * (icefrac + icefrac_next));

          // NOTE: 0.5 * (watsat(c, j) + watsat(c, j_next)) is not used
          // to be consistent with code in ELM. It is possible that the 0.5
          // neglected after performing algebraic manupilations in the
          // descrtized equations in ELM, but this needs to be verified.
          dhkdw[j] = ComputeHydraulicConductivityDerivative(
              s_interface, hksat(c, j), bsw(c, j), imped,
              (watsat(c, j) + watsat(c, j_next)));

          dsmpdw[j] =
              ComputeMatricPotentialDerivative(smp(c, j), vol_liq, bsw(c, j));
        }

        // ROOT WATER SINK -- DELIBERATELY NOT THE UPSTREAM FORMULATION.
        //
        // urbanxx recomputes rootr here from a UNIFORM 0.1 root fraction
        // times a moisture-stress factor built from watdry/watopt and the
        // layer temperature. That is the right call for a pervious road,
        // which has no real rooting profile.
        //
        // A vegetated column does. kELM already carries one: kelmRootMod
        // builds rootfr from the Zeng (1998) two-exponential profile and
        // RootWaterUpdate turns it into
        //     qflx_rootsoi(c,j) = rootr_col(c,j) * qflx_tran_veg_col(c)
        // which is exactly the quantity the block below would produce, but
        // from the real profile and with btran's moisture stress already
        // applied. Recomputing it here would silently override that with a
        // uniform profile.
        //
        // Consequence: watdry and watopt are NOT needed by this solver, and
        // are not carried in SoilWaterData.
        for (int j = 0; j < nlevbed; ++j) {
          qflx_tran[j] = d.qflx_rootsoi(c, j);
        }

        // Initialize tridiagonal matrix coefficients for layers below soil
        // column
        for (int j = nlevbed; j < NLEVGRND; ++j) {
          amx(c, j) = 0.0;
          bmx(c, j) = 1.0;
          cmx(c, j) = 0.0;
          rmx(c, j) = 0.0;
        }

        // Layer j=0 (top layer)
        {
          const int j = 0;
          const double den = (Zc(c, j + 1) - Zc(c, j)) * 1000.0;
          const double dzq = zq[j + 1] - zq[j];
          const double num = (smp(c, j + 1) - smp(c, j)) - dzq;

          const double qin = qflx_infl(c);
          const double qout = -hk(c, j) * num / den;

          const double dqodw1 = -(-hk(c, j) * dsmpdw[j] + num * dhkdw[j]) / den;
          const double dqodw2 =
              -(hk(c, j) * dsmpdw[j + 1] + num * dhkdw[j]) / den;

          rmx(c, j) = qin - qout - qflx_tran[j];
          amx(c, j) = 0.0;
          bmx(c, j) = dz(c, j) * 1000.0 / dtime + dqodw1;
          cmx(c, j) = dqodw2;
        }

        // Interior layers j=1 to nlevbed-2
        for (int j = 1; j < nlevbed - 1; ++j) {
          // Inflow from above
          double den = (Zc(c, j) - Zc(c, j - 1)) * 1000.0;
          double dzq = zq[j] - zq[j - 1];
          double num = (smp(c, j) - smp(c, j - 1)) - dzq;

          const double qin = -hk(c, j - 1) * num / den;
          const double dqidw0 =
              -(-hk(c, j - 1) * dsmpdw[j - 1] + num * dhkdw[j - 1]) / den;
          const double dqidw1 =
              -(hk(c, j - 1) * dsmpdw[j] + num * dhkdw[j - 1]) / den;

          // Outflow to below
          den = (Zc(c, j + 1) - Zc(c, j)) * 1000.0;
          dzq = zq[j + 1] - zq[j];
          num = (smp(c, j + 1) - smp(c, j)) - dzq;

          const double qout = -hk(c, j) * num / den;
          const double dqodw1 = -(-hk(c, j) * dsmpdw[j] + num * dhkdw[j]) / den;
          const double dqodw2 =
              -(hk(c, j) * dsmpdw[j + 1] + num * dhkdw[j]) / den;

          rmx(c, j) = qin - qout - qflx_tran[j];
          amx(c, j) = -dqidw0;
          bmx(c, j) = dz(c, j) * 1000.0 / dtime - dqidw1 + dqodw1;
          cmx(c, j) = dqodw2;
        }

        // Bottom layer j=nlevbed-1
        {
          const int j = nlevbed - 1;
          if (nlevbed > jwt_l) {
            // Water table is in soil column - zero flow bottom boundary
            double den = (Zc(c, j) - Zc(c, j - 1)) * 1000.0;
            double dzq = zq[j] - zq[j - 1];
            double num = (smp(c, j) - smp(c, j - 1)) - dzq;

            const double qin = -hk(c, j - 1) * num / den;
            const double dqidw0 =
                -(-hk(c, j - 1) * dsmpdw[j - 1] + num * dhkdw[j - 1]) / den;
            const double dqidw1 =
                -(hk(c, j - 1) * dsmpdw[j] + num * dhkdw[j - 1]) / den;

            const double qout = 0.0;
            const double dqodw1 = 0.0;

            rmx(c, j) = qin - qout - qflx_tran[j];
            amx(c, j) = -dqidw0;
            bmx(c, j) = dz(c, j) * 1000.0 / dtime - dqidw1 + dqodw1;
            cmx(c, j) = 0.0;

            // Aquifer layer is hydrologically inactive
            rmx(c, j + 1) = 0.0;
            amx(c, j + 1) = 0.0;
            bmx(c, j + 1) = dz(c, j) * 1000.0 / dtime;
            cmx(c, j + 1) = 0.0;

          } else {
            // Water table below soil column - include aquifer layer
            // Bottom soil layer
            double den = (Zc(c, j) - Zc(c, j - 1)) * 1000.0;
            double dzq = zq[j] - zq[j - 1];
            double num = (smp(c, j) - smp(c, j - 1)) - dzq;

            const double qin = -hk(c, j - 1) * num / den;
            const double dqidw0 =
                -(-hk(c, j - 1) * dsmpdw[j - 1] + num * dhkdw[j - 1]) / den;
            const double dqidw1 =
                -(hk(c, j - 1) * dsmpdw[j] + num * dhkdw[j - 1]) / den;

            // Compute aquifer layer properties
            const double vwc_zwt = AquiferLiquidWater(d, c);
            const double vol_liq = Kokkos::fmax(h2osoi_liq(c, j), 1.0e-6) /
                                 (dz(c, j) * DENH2O);
            const double s_aquifer =
                Kokkos::fmax(0.5 * (vwc_zwt + vol_liq) / watsat(c, j), 0.01);
            const double smp_aquifer = ComputeMatricPotential(
                s_aquifer, sucsat(c, j), bsw(c, j), SMP_MIN);
            const double dsmpdw_aquifer = ComputeMatricPotentialDerivative(
                smp_aquifer, s_aquifer * watsat(c, j), bsw(c, j));

            const double zmm_aquifer = 0.5 * (zwtmm + Zc(c, j) * 1000.0);
            den = (zmm_aquifer - Zc(c, j) * 1000.0);
            dzq = zq[j + 1] - zq[j];
            num = (smp_aquifer - smp(c, j)) - dzq;

            const double qout = -hk(c, j) * num / den;
            const double dqodw1 = -(-hk(c, j) * dsmpdw[j] + num * dhkdw[j]) / den;
            const double dqodw2 =
                -(hk(c, j) * dsmpdw_aquifer + num * dhkdw[j]) / den;

            rmx(c, j) = qin - qout - qflx_tran[j];
            amx(c, j) = -dqidw0;
            bmx(c, j) = dz(c, j) * 1000.0 / dtime - dqidw1 + dqodw1;
            cmx(c, j) = dqodw2;

            // Aquifer layer
            const double qin_aquifer = qout;
            const double dqidw0_aquifer =
                -(-hk(c, j) * dsmpdw[j] + num * dhkdw[j]) / den;
            const double dqidw1_aquifer =
                -(hk(c, j) * dsmpdw_aquifer + num * dhkdw[j]) / den;

            const double qout_aquifer = 0.0; // Zero-flow bottom boundary
            const double dqodw1_aquifer = 0.0;

            const double dzmm_aquifer = zwtmm - Zc(c, j) * 1000.0;
            rmx(c, j + 1) = qin_aquifer - qout_aquifer;
            amx(c, j + 1) = -dqidw0_aquifer;
            bmx(c, j + 1) =
                dzmm_aquifer / dtime - dqidw1_aquifer + dqodw1_aquifer;
            cmx(c, j + 1) = 0.0;
          }
        }
      });
  Kokkos::fence();
}

// ============================================================================
// Phase 3.3: Solve Tridiagonal System
// ============================================================================

// ELM: TridiagonalMod :: Tridiagonal_sr (called from soilwater_zengdecker2009)
inline void SolveHydrologyTridiagonal(const SoilWaterData &d) {
  const int ncols = d.numCols;
  const int filt_n = d.numFilter;
  auto filt = d.filter;
  const int nlevbed = NLEVGRND;

  auto jwt = d.jwt;
  auto amx = d.amx;
  auto bmx = d.bmx;
  auto cmx = d.cmx;
  auto rmx = d.rmx;
  auto dwat = d.dwat;

  Kokkos::parallel_for(
      "SolveHydrologyTridiagonal", (d.numFilter >= 0) ? d.numFilter : ncols,
      KOKKOS_LAMBDA(const int ic) {
        const int c = (filt_n >= 0) ? filt(ic) : ic;
        // Determine number of active layers (including aquifer if needed)
        const int nlayers = NLEVGRND;

        // Extract local arrays for this landunit
        double a_local[NLEVGRND];
        double b_local[NLEVGRND];
        double c_local[NLEVGRND];
        double r_local[NLEVGRND];
        double x_local[NLEVGRND];

        for (int j = 0; j < nlayers; ++j) {
          a_local[j] = amx(c, j);
          b_local[j] = bmx(c, j);
          c_local[j] = cmx(c, j);
          r_local[j] = rmx(c, j);
        }

        // Solve tridiagonal system using Thomas algorithm
        // Solves: a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = r[i]
        double cp[NLEVGRND]; // Modified upper diagonal
        double rp[NLEVGRND]; // Modified right-hand side

        // Forward elimination
        cp[0] = c_local[0] / b_local[0];
        rp[0] = r_local[0] / b_local[0];

        for (int i = 1; i < nlayers; i++) {
          const double denom = b_local[i] - a_local[i] * cp[i - 1];
          cp[i] = c_local[i] / denom;
          rp[i] = (r_local[i] - a_local[i] * rp[i - 1]) / denom;
        }

        // Back substitution
        x_local[nlayers - 1] = rp[nlayers - 1];
        for (int i = nlayers - 2; i >= 0; i--) {
          x_local[i] = rp[i] - cp[i] * x_local[i + 1];
        }

        // Store solution
        for (int j = 0; j < nlayers; ++j) {
          dwat(c, j) = x_local[j];
        }
      });
  Kokkos::fence();
}

// ============================================================================
// Phase 3.4: Update State
// ============================================================================

// ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (state update block)
inline void UpdateSoilWater(const SoilWaterData &d, double dtime) {
  const int ncols = d.numCols;
  const int filt_n = d.numFilter;
  auto filt = d.filter;
  const int nlevbed = NLEVSOI;

  auto h2osoi_liq = d.h2osoi_liq;
  auto h2osoi_ice = d.h2osoi_ice;
  auto h2osoi_vol = d.h2osoi_vol;
  auto qcharge = d.qcharge;
  auto qflx_deficit = d.qflx_deficit;
  auto jwt = d.jwt;
  auto zwt = d.zwt;
  auto hk = d.hk;
  auto smp = d.smp;

  auto watsat = d.watsat;
  auto hksat = d.hksat;
  auto bsw = d.bsw;
  auto sucsat = d.sucsat;
  auto dz = d.dz;
  auto Zc = d.zc;
  auto zi = d.zi;
  auto dwat = d.dwat;

  Kokkos::parallel_for(
      "UpdateSoilWater", (d.numFilter >= 0) ? d.numFilter : ncols,
      KOKKOS_LAMBDA(const int ic) {
        const int c = (filt_n >= 0) ? filt(ic) : ic;
        const double zwtmm = zwt(c) * 1000.0;
        const int jwt_l = jwt(c);

        // Compute equilibrium matric potentials for each layer
        double zq[NLEVGRND + 1];
        for (int j = 0; j < nlevbed; ++j) {
          const double z_top = zi(c, j) * 1000.0;
          const double z_bot = zi(c, j + 1) * 1000.0;

          const double vol_eq = ComputeEquilibriumWaterContent(
              zwtmm, z_top, z_bot, watsat(c, j), sucsat(c, j), bsw(c, j));

          zq[j] = ComputeEquilibriumMatricPotential(
              vol_eq, watsat(c, j), sucsat(c, j), bsw(c, j), SMP_MIN);
        }

        // Aquifer layer (if water table below soil column)
        if (jwt_l == nlevbed) {
          const double z_top = zi(c, nlevbed) * 1000.0;
          double delta_z_zwt = zwtmm - z_top;
          if (delta_z_zwt == 0.0)
            delta_z_zwt = 1.0;

          // Cannot use ComputeEquilibriumWaterContent for aquifer layer since
          // the algorithm here is slightly different than what is used for soil
          // layers
          const double zwt_loc = zwtmm;
          const double watsat_loc = watsat(c, nlevbed - 1);
          const double sucsat_loc = sucsat(c, nlevbed - 1);
          const double bsw_loc = bsw(c, nlevbed - 1);
          const double temp_i = 1.0;
          const double temp_0 = Kokkos::pow(
              (sucsat_loc + zwt_loc - z_top) / sucsat_loc, 1.0 - 1.0 / bsw_loc);
          const double vol_eq1 = -sucsat_loc * watsat_loc /
                               (1.0 - 1.0 / bsw_loc) / (delta_z_zwt) *
                               (temp_i - temp_0);
          const double vol_eq =
              Kokkos::fmin(watsat_loc, Kokkos::fmax(vol_eq1, 0.0));

          zq[nlevbed] = ComputeEquilibriumMatricPotential(
              vol_eq, watsat(c, nlevbed - 1), sucsat(c, nlevbed - 1),
              bsw(c, nlevbed - 1), SMP_MIN);
        }

        // Update liquid water content for soil layers
        for (int j = 0; j < nlevbed; ++j) {
          h2osoi_liq(c, j) += dwat(c, j) * dz(c, j) * 1000.0;
        }

        // Compute aquifer recharge rate
        if (jwt_l < nlevbed) {
          // Water table is in soil column (layer jwt_l, 0-based).
          // ELM: jwt(c)+1 (1-based) == jwt_l (0-based).
          const double wh_zwt = 0.0; // At water table: smp = -sucsat and zq =
                                   // -sucsat, so wh_zwt = 0

          // Compute hydraulic conductivity at jwt layer (0-based: jwt_l)
          // ELM: h2osoi_vol(c, jwt(c)+1) where jwt(c)+1 is 1-based = 0-based
          // jwt_l
          const double s_node =
              Kokkos::fmax(h2osoi_vol(c, jwt_l) / watsat(c, jwt_l), 0.01);
          const double s1 = Kokkos::fmin(1.0, s_node);

          // ELM: imped(c, jwt(c)+1), the impedance at the interface below the
          // layer: the mean ice fraction of that layer and the next one
          const auto icefrac = [&](const int j) {
            const double vol_ice = Kokkos::fmin(
                watsat(c, j), h2osoi_ice(c, j) / (dz(c, j) * DENICE));
            return Kokkos::fmin(1.0, vol_ice / watsat(c, j));
          };
          const int j_next = jwt_l + 1 < nlevbed ? jwt_l + 1 : nlevbed - 1;
          const double imped =
              ComputeIceImpedance(0.5 * (icefrac(jwt_l) + icefrac(j_next)));

          const double ka = imped * hksat(c, jwt_l) *
                          Kokkos::pow(s1, 2.0 * bsw(c, jwt_l) + 3.0);

          // ELM: smp(c, max(1, jwt(c))) 1-based = smp(c, max(0, jwt_l-1))
          // 0-based
          const int jwt_max = Kokkos::fmax(0, jwt_l - 1);
          const double smp1 = Kokkos::fmax(SMP_MIN, smp(c, jwt_max));
          const int index = Kokkos::fmax(0, jwt_l - 1);
          const double wh = smp1 - zq[index];

          // Compute recharge rate.
          // ELM: zwt - z(c, jwt(c)) where z(c, jwt(c)) (1-based) = Zc(c,
          // jwt_l-1) (0-based).
          if (jwt_l == 0) {
            qcharge(c) = -ka * (wh_zwt - wh) / ((zwt(c) + 1.e-3) * 1000.0);
          } else {
            qcharge(c) = -ka * (wh_zwt - wh) /
                         ((zwt(c) - Zc(c, jwt_l - 1)) * 1000.0 * 2.0);
          }

          // Limit qcharge for numerical stability
          qcharge(c) = Kokkos::fmax(-10.0 / dtime, qcharge(c));
          qcharge(c) = Kokkos::fmin(10.0 / dtime, qcharge(c));

        } else {
          // Water table below soil column - compute from aquifer layer
          qcharge(c) = dwat(c, nlevbed) *
                       (zwt(c) * 1000.0 - Zc(c, nlevbed - 1) * 1000.0) / dtime;
        }
        // Check for negative water content and compute deficit
        qflx_deficit(c) = 0.0;
        for (int j = 0; j < nlevbed; ++j) {
          if (h2osoi_liq(c, j) < 0.0) {
            qflx_deficit(c) -= h2osoi_liq(c, j) / dtime;
          }
        }
      });
  Kokkos::fence();
}

// ============================================================================
// Internal wrapper for time-stepping integration
// ============================================================================

} // namespace KELM

#endif // KELM_SOIL_WATER_MOVEMENT_IMPL_H
