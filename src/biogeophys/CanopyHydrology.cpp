/// @file CanopyHydrology.cpp
/// Kokkos parallel_for launches for CanopyHydrology (non-urban).
///
/// Orchestrates the four kernels defined in CanopyHydrologyImpl.h:
///   1. CanopyInterceptionPatch — patch-level interception
///   2. p2c reduction           — weighted average of patch ground fluxes
///   3. CanopyHydrologyColumn   — column-level snow/SWE/frac_sno
///   4. FracWetPatch            — patch-level wet/dry fractions
///   5. FracH2OSfcColumn        — column-level surface water fraction
///
/// Invoked from the C API via kELMComputeCanopyHydrology().

#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "biogeophys/CanopyHydrologyImpl.h"
#include "biogeophys/IrrigationImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Launch the full CanopyHydrology physics sequence over all natural-vegetation
/// columns and patches.
///
/// @param elm   Top-level kELM model object
/// @param dtime Timestep length [s]
// ELM: CanopyHydrologyMod :: CanopyHydrology (driver)
void ComputeCanopyHydrology(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime) {
  const int nPatches = s.np;
  const int nColumns = s.nc;
  const auto col   = s.col;
  const auto patch = s.patch;

  // ── Step 1: Patch-level canopy interception ─────────────────────────
  // With irrigation (crop surface, C6) the water reaches the ground as rain,
  // after the canopy, before the capping split (ELM's order).
  if (s.crop != nullptr) {
    const CropPatchData crop = *s.crop;
    const bool irrigate = elm.irrigate;
    const Real f_surf = elm.irrigFSurf, f_grd = elm.irrigFGrd;
    Kokkos::parallel_for(
        "CanopyInterceptionIrrig", nPatches,
        KOKKOS_LAMBDA(const int p) {
          const Real irr = IrrigationApplyPatch(p, patch, crop, irrigate, f_surf, f_grd);
          CanopyInterceptionPatch(p, col, patch, dtime, irr);
        });
  } else {
    Kokkos::parallel_for(
        "CanopyInterception", nPatches,
        KOKKOS_LAMBDA(const int p) {
          CanopyInterceptionPatch(p, col, patch, dtime);
        });
  }
  Kokkos::fence();

  // ── Step 2: p2c weighted average for ground precipitation ───────────
  // Zero column-level accumulators
  Kokkos::parallel_for(
      "ZeroColFluxes", nColumns,
      KOKKOS_LAMBDA(const int c) {
        col.snowsoil.qflx_snow_grnd(c) = 0.0;
        col.snowsoil.qflx_rain_grnd(c) = 0.0;
        col.qflx_prec_grnd_col(c) = 0.0;
        col.qflx_surf_irrig_col(c) = 0.0;
        col.qflx_grnd_irrig_col(c) = 0.0;
        col.qflx_irrig(c) = 0.0;
      });
  Kokkos::fence();

  // Weighted accumulation: the first patch of each column's run sums the run
  // in patch order and adds it once, so the result does not depend on thread
  // order (see SoilFluxesNatural).
  Kokkos::parallel_for(
      "P2C_GroundFluxes", nPatches,
      KOKKOS_LAMBDA(const int p0) {
        const int c = patch.patch_column(p0);
        if (p0 > 0 && patch.patch_column(p0 - 1) == c) return;
        Real snow_grnd = 0.0, rain_grnd = 0.0, prec_grnd = 0.0;
        Real surf_irrig = 0.0, grnd_irrig = 0.0, irrig = 0.0;
        for (int p = p0; p < nPatches && patch.patch_column(p) == c; ++p) {
          const Real wt = patch.wtcol(p);
          snow_grnd += patch.qflx_snow_grnd_patch(p) * wt;
          rain_grnd += patch.qflx_rain_grnd_patch(p) * wt;
          prec_grnd += patch.qflx_prec_grnd(p) * wt;
          surf_irrig += patch.qflx_surf_irrig_patch(p) * wt;
          grnd_irrig += patch.qflx_grnd_irrig_patch(p) * wt;
          irrig += patch.qflx_irrig_patch(p) * wt;
        }
        // Irrigation (C6): ELM p2c's the surface and ground parts here and
        // qflx_irrig in elm_drv_patch2col, later in the same step from the
        // same patch value. Zero on natural columns.
        Kokkos::atomic_add(&col.qflx_surf_irrig_col(c), surf_irrig);
        Kokkos::atomic_add(&col.qflx_grnd_irrig_col(c), grnd_irrig);
        Kokkos::atomic_add(&col.qflx_irrig(c), irrig);
        Kokkos::atomic_add(&col.snowsoil.qflx_snow_grnd(c), snow_grnd);
        Kokkos::atomic_add(&col.snowsoil.qflx_rain_grnd(c), rain_grnd);
        // ELM p2c's this one in elm_drv_patch2col (elm_driver.F90:2002)
        // rather than here, but it is the same weighted average of the same
        // patch flux taken later in the same step, and doing it alongside its
        // two siblings keeps the three from drifting apart. Consumed by the
        // snow balance's do_capsnow branch.
        Kokkos::atomic_add(&col.qflx_prec_grnd_col(c), prec_grnd);
      });
  Kokkos::fence();

  // ── Step 3: Column-level snow/SWE/frac_sno update ──────────────────
  Kokkos::parallel_for(
      "CanopyHydrologyColumn", nColumns,
      KOKKOS_LAMBDA(const int c) {
        CanopyHydrologyColumn(c, col.snowsoil, dtime, /*urbpoi=*/false,
                              /*glacier=*/col.lun_itype(c) == ISTICE);
      });
  Kokkos::fence();

  // ── Step 4: Patch-level wet/dry canopy fractions ────────────────────
  Kokkos::parallel_for(
      "FracWet", nPatches,
      KOKKOS_LAMBDA(const int p) {
        FracWetPatch(p, patch);
      });
  Kokkos::fence();

  // ── Step 5: Column-level surface water fraction ─────────────────────
  Kokkos::parallel_for(
      "FracH2OSfc", nColumns,
      KOKKOS_LAMBDA(const int c) {
        FracH2OSfcColumn(c, col);
      });
  Kokkos::fence();
}

} // namespace KELM
