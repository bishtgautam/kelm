/// @file CanopySunShadeFractionsImpl.h
/// Per-patch CanopySunShadeFractions kernel for natural-vegetation patches.
///
/// Translates the non-urban, nlevcan=1 path of ELM
/// SurfaceRadiationMod.F90::CanopySunShadeFractions / ELMpy
/// canopy_sun_shade_fractions.py into a KOKKOS_INLINE_FUNCTION kernel.
///
/// Computes:
///   (1) absorbed PAR for sunlit leaves per canopy layer
///   (2) absorbed PAR for shaded leaves per canopy layer
///   (3) sunlit leaf area (total and per layer)
///   (4) shaded leaf area (total and per layer)
///   (5) sunlit fraction of canopy
///
/// Because nlevcan = 1, all per-layer arrays are 1D scalars per patch.
///
/// Reference: components/elm/src/biogeophys/SurfaceRadiationMod.F90
/// ELMpy:     elmpy/biogeophys/canopy_sun_shade_fractions.py

#ifndef ELMXX_CANOPY_SUN_SHADE_FRACTIONS_IMPL_H
#define ELMXX_CANOPY_SUN_SHADE_FRACTIONS_IMPL_H

#include "utils/DataTypes.h"
#include "data_types/NaturalPatchData.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ========================================================================
// CanopySunShadeFractionsPatch — per-patch sunlit/shaded LAI & PAR
// ========================================================================

/// Compute sunlit/shaded LAI fractions and absorbed PAR for a single
/// non-urban natural-vegetation patch (nlevcan = 1 big-leaf model).
///
/// @param p     0-based patch index
/// @param patch Patch-level data (reads inputs, writes 7 output fields)
///
/// All patches are assumed non-urban (natural-vegetation columns in the
/// ELMxx design exclude urban and lake).
// ELM: SurfaceRadiationMod :: CanopySunShadeFractions
KOKKOS_INLINE_FUNCTION
void CanopySunShadeFractionsPatch(
    const int p,
    const NaturalPatchData &patch) {

  // If no active canopy layer, zero all outputs and return.
  if (patch.nrad(p) < 1) {
    patch.parsun_z(p) = 0.0;
    patch.parsha_z(p) = 0.0;
    patch.laisun_z(p) = 0.0;
    patch.laisha_z(p) = 0.0;
    patch.laisun(p)   = 0.0;
    patch.laisha(p)   = 0.0;
    patch.fsun(p)     = 0.0;
    return;
  }

  // Layer-level sunlit/shaded LAI (nlevcan=1: single layer = total)
  const Real laisun_z_val = patch.tlai_z(p) * patch.fsun_z(p);
  const Real laisha_z_val = patch.tlai_z(p) * (1.0 - patch.fsun_z(p));

  // Canopy totals (= layer values when nlevcan = 1)
  patch.laisun_z(p) = laisun_z_val;
  patch.laisha_z(p) = laisha_z_val;
  patch.laisun(p)   = laisun_z_val;
  patch.laisha(p)   = laisha_z_val;

  // Sunlit fraction of canopy: laisun / elai (0 if elai == 0)
  const Real elai_val = patch.elai(p);
  patch.fsun(p) = (elai_val > 0.0) ? (laisun_z_val / elai_val) : 0.0;

  // Absorbed PAR for sunlit and shaded leaves [W/m²]
  // forc_solad/forc_solai are (P, 2) — band 0 is PAR (VIS)
  const Real solad_par = patch.forc_solad(p, 0);
  const Real solai_par = patch.forc_solai(p, 0);

  patch.parsun_z(p) = solad_par * patch.fabd_sun_z(p)
                     + solai_par * patch.fabi_sun_z(p);
  patch.parsha_z(p) = solad_par * patch.fabd_sha_z(p)
                     + solai_par * patch.fabi_sha_z(p);
}

} // namespace ELMXX

#endif // ELMXX_CANOPY_SUN_SHADE_FRACTIONS_IMPL_H
