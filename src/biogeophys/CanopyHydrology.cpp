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
/// Invoked from the C API via ELMxxComputeCanopyHydrology().

#include "main/ELMImpl.h"
#include "biogeophys/CanopyHydrologyImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch the full CanopyHydrology physics sequence over all natural-vegetation
/// columns and patches.
///
/// @param elm   Top-level ELMxx model object
/// @param dtime Timestep length [s]
// ELM: CanopyHydrologyMod :: CanopyHydrology (driver)
void ComputeCanopyHydrology(_p_ELMxx &elm, const Real dtime) {
  const int nPatches = elm.numNaturalPatches;
  const int nColumns = elm.numNaturalColumns;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;

  // ── Step 1: Patch-level canopy interception ─────────────────────────
  Kokkos::parallel_for(
      "CanopyInterception", nPatches,
      KOKKOS_LAMBDA(const int p) {
        CanopyInterceptionPatch(p, col, patch, dtime);
      });
  Kokkos::fence();

  // ── Step 2: p2c weighted average for ground precipitation ───────────
  // Zero column-level accumulators
  Kokkos::parallel_for(
      "ZeroColFluxes", nColumns,
      KOKKOS_LAMBDA(const int c) {
        col.snowsoil.qflx_snow_grnd(c) = 0.0;
        col.snowsoil.qflx_rain_grnd(c) = 0.0;
        col.qflx_prec_grnd_col(c) = 0.0;
      });
  Kokkos::fence();

  // Weighted accumulation: each patch contributes to its parent column
  // using atomic_add (multiple patches may share the same column).
  Kokkos::parallel_for(
      "P2C_GroundFluxes", nPatches,
      KOKKOS_LAMBDA(const int p) {
        const int c = patch.patch_column(p);
        const Real wt = patch.wtcol(p);
        Kokkos::atomic_add(&col.snowsoil.qflx_snow_grnd(c),
                           patch.qflx_snow_grnd_patch(p) * wt);
        Kokkos::atomic_add(&col.snowsoil.qflx_rain_grnd(c),
                           patch.qflx_rain_grnd_patch(p) * wt);
        // ELM p2c's this one in elm_drv_patch2col (elm_driver.F90:2002)
        // rather than here, but it is the same weighted average of the same
        // patch flux taken later in the same step, and doing it alongside its
        // two siblings keeps the three from drifting apart. Consumed by the
        // snow balance's do_capsnow branch.
        Kokkos::atomic_add(&col.qflx_prec_grnd_col(c),
                           patch.qflx_prec_grnd(p) * wt);
      });
  Kokkos::fence();

  // ── Step 3: Column-level snow/SWE/frac_sno update ──────────────────
  Kokkos::parallel_for(
      "CanopyHydrologyColumn", nColumns,
      KOKKOS_LAMBDA(const int c) {
        CanopyHydrologyColumn(c, col.snowsoil, dtime);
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

} // namespace ELMXX
