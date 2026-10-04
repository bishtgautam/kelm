/// @file CanopyTemperature.cpp
/// Kokkos parallel_for launches for CanopyTemperature (non-urban).
///
/// Two kernels:
///   1. CanopyTemperatureColumn — column-level (t_ssbef, soilbeta, t_grnd,
///      QSat humidity, emg, htvp, z0mg, thv/zii)
///   2. CanopyTemperaturePatch — patch-level (z0m, displa, zero fluxes,
///      emv, z0mv, forcing heights, thm)
///
/// Invoked from the C API via ELMxxComputeCanopyTemperature().

#include "private/ELMImpl.h"
#include "private/CanopyTemperatureImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Launch the full CanopyTemperature physics sequence over all natural-
/// vegetation columns and patches.
// ELM: CanopyTemperatureMod :: CanopyTemperature (driver)
void ComputeCanopyTemperature(_p_ELMxx &elm) {
  const int nColumns = elm.numNaturalColumns;
  const int nPatches = elm.numNaturalPatches;
  const auto col   = elm.naturalCol;
  const auto patch = elm.naturalPatch;
  const auto z0mr  = elm.z0mr_pft;
  const auto displ = elm.displar_pft;

  // ── Step 1: Column-level computations ───────────────────────────────
  Kokkos::parallel_for(
      "CanopyTemperatureColumn", nColumns,
      KOKKOS_LAMBDA(const int c) {
        CanopyTemperatureColumn(c, col);
      });
  Kokkos::fence();

  // ── Step 2: Patch-level computations ────────────────────────────────
  Kokkos::parallel_for(
      "CanopyTemperaturePatch", nPatches,
      KOKKOS_LAMBDA(const int p) {
        CanopyTemperaturePatch(p, col, patch, z0mr, displ);
      });
  Kokkos::fence();
}

} // namespace ELMXX
