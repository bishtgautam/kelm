#ifndef KELM_ROOT_WATER_UPDATE_IMPL_H
#define KELM_ROOT_WATER_UPDATE_IMPL_H

/// @file RootWaterUpdateImpl.h
/// RootWaterUpdate kernel for kELM.
///
/// Translated from Fortran SoilWaterMovementMod.F90:
///   Compute_EffecRootFrac_And_VertTranSink_Default (lines 1142-1260)
///
/// Aggregates patch-level root fractions to column level:
///   rootr_col(c,j) = Σ_p [ rootr_patch(p,j) * qflx_tran_veg_patch(p) * wtcol(p) ]
///                  / Σ_p [ qflx_tran_veg_patch(p) * wtcol(p) ]
///
///   qflx_rootsoi(c,j) = rootr_col(c,j) * qflx_tran_veg_col(c)
///
/// Single pass: parallel_for over hydrologyc filter. Within each column,
/// sequential loop over its patches (max_patch_per_col is small, typically ≤17).

#include "main/Constants.h"
#include "biogeophys/RootWaterUpdateData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Host-level RootWaterUpdate function.
// ELM: SoilWaterMovementMod :: Compute_EffecRootFrac_And_VertTranSink_Default
static void RootWaterUpdate(RootWaterUpdateData &d) {
  const int nfc = d.numFilterC;

  // Zero outputs
  Kokkos::deep_copy(d.rootr_col, 0.0);
  Kokkos::deep_copy(d.qflx_rootsoi, 0.0);
  Kokkos::fence();

  // ════════════════════════════════════════════════════════════════════
  // Single pass: aggregate patch rootr → column rootr, compute qflx_rootsoi
  //
  // For each column, loop over its patches (sequential within column).
  // This is safe because each column's patches are disjoint.
  //
  // Fortran logic:
  //   1. Accumulate rootr_col(c,j) += rootr_patch(p,j) * tran(p) * wt(p)
  //      Accumulate temp(c)        += tran(p) * wt(p)
  //   2. Normalize: rootr_col(c,j) /= temp(c) if temp != 0
  //   3. qflx_rootsoi(c,j) = rootr_col(c,j) * qflx_tran_veg_col(c)
  // ════════════════════════════════════════════════════════════════════

  Kokkos::parallel_for("RootWaterUpdate", nfc,
      KOKKOS_LAMBDA(const int fc) {
        const int c      = d.filter_hydrologyc(fc);
        const int nlbed  = d.nlevbed(c);
        const int np     = d.npfts(c);
        const int p0     = d.pfti(c);  // 0-based first patch index

        // Zero column accumulators
        for (int j = 0; j < nlbed; ++j) {
          d.rootr_col(c, j) = 0.0;
        }
        double temp = 0.0;

        // Accumulate over patches
        for (int pi = 0; pi < np; ++pi) {
          const int p = p0 + pi;
          if (!d.patch_active(p)) continue;

          const double tran_wt = d.qflx_tran_veg_patch(p) * d.patch_wtcol(p);
          for (int j = 0; j < nlbed; ++j) {
            d.rootr_col(c, j) += d.rootr_patch(p, j) * tran_wt;
          }
          temp += tran_wt;
        }

        // Normalize and compute qflx_rootsoi
        for (int j = 0; j < nlbed; ++j) {
          if (temp != 0.0) {
            d.rootr_col(c, j) /= temp;
          }
          d.qflx_rootsoi(c, j) = d.rootr_col(c, j) * d.qflx_tran_veg_col(c);
        }
      });
  Kokkos::fence();
}

/// The same outputs under plant hydraulics: each patch takes up water in
/// proportion to the potential difference between soil and root, so a layer
/// can also gain water. smp is the previous step's: ELM calls this before
/// its soil water solve.
// ELM: SoilWaterMovementMod :: Compute_EffecRootFrac_And_VertTranSink_HydStress
static void RootWaterUpdateHydStress(RootWaterUpdateData &d) {
  Kokkos::deep_copy(d.rootr_col, 0.0);
  Kokkos::deep_copy(d.qflx_rootsoi, 0.0);
  Kokkos::fence();
  Kokkos::parallel_for("RootWaterUpdateHydStress", d.numFilterC,
      KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_hydrologyc(fc);
        double total = 0.0;
        for (int j = 0; j < NLEVSOI; ++j) {
          const double grav2 = d.z(c, j) * 1000.0;
          double sink = 0.0;
          for (int p = d.pfti(c); p < d.pfti(c) + d.npfts(c); ++p) {
            if (d.patch_active(p) && d.frac_veg_nosno(p) > 0 && d.patch_wtcol(p) > 0.0)
              sink += d.k_soil_root(p, j) *
                      (d.smp(c, j) - d.vegwp(p, NVEGWCS - 1) - grav2) *
                      d.patch_wtcol(p);
          }
          d.qflx_rootsoi(c, j) = sink;
          total += sink;
        }
        if (total > 0.0)
          for (int j = 0; j < NLEVSOI; ++j)
            d.rootr_col(c, j) = d.qflx_rootsoi(c, j) / total;
      });
  Kokkos::fence();
}

} // namespace KELM

#endif // KELM_ROOT_WATER_UPDATE_IMPL_H
