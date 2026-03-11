#ifndef ELMXX_ROOT_WATER_UPDATE_DATA_H
#define ELMXX_ROOT_WATER_UPDATE_DATA_H

/// @file RootWaterUpdateData.h
/// Kokkos view struct for the RootWaterUpdate kernel I/O.
///
/// Translated from Fortran SoilWaterMovementMod.F90:
///   Compute_EffecRootFrac_And_VertTranSink_Default (lines 1142-1260)
///
/// Aggregates patch-level root fractions to column level, weighted by
/// transpiration, then computes qflx_rootsoi = rootr_col * qflx_tran_veg_col.
///
/// Uses patch→column scatter-add (sequential per column in parallel_for).

#include "private/Constants.h"
#include "private/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

// ── Kokkos view type aliases for RootWaterUpdate ────────────────────
// Use MemLayout (from DataTypes.h) for consistency with the rest of the
// codebase.  Without it the views default to LayoutRight on CPU, which
// mismatches the LayoutLeft data sent through the C-API.

#define ROOTWU_DECLARE_VIEW(TYPE, DIM, NAME) \
  Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace> NAME

#define ROOTWU_ALLOCATE_VIEW(TYPE, DIM, NAME, ...) \
  NAME = Kokkos::View<TYPE DIM, MemLayout, Kokkos::DefaultExecutionSpace>( \
      Kokkos::view_alloc(Kokkos::WithoutInitializing, #NAME), __VA_ARGS__)

/// Data for the RootWaterUpdate kernel.
struct RootWaterUpdateData {
  int numCols;       ///< total columns
  int numPatches;    ///< total patches
  int numFilterC;    ///< length of hydrologyc filter

  // ══════════════════════════════════════════════════════════════════
  // Column metadata (nc)
  // ══════════════════════════════════════════════════════════════════

  ROOTWU_DECLARE_VIEW(int, *, nlevbed);   // layers to bedrock
  ROOTWU_DECLARE_VIEW(int, *, npfts);     // patches per column
  ROOTWU_DECLARE_VIEW(int, *, pfti);      // first patch index (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Patch-level inputs
  // ══════════════════════════════════════════════════════════════════

  ROOTWU_DECLARE_VIEW(double, **, rootr_patch);         // [np, NLEVGRND] root fraction
  ROOTWU_DECLARE_VIEW(double, *, qflx_tran_veg_patch);  // [np] transpiration per patch [mm/s]
  ROOTWU_DECLARE_VIEW(double, *, patch_wtcol);           // [np] patch weight on column
  ROOTWU_DECLARE_VIEW(int, *, patch_active);             // [np] 0/1

  // ══════════════════════════════════════════════════════════════════
  // Column-level inputs
  // ══════════════════════════════════════════════════════════════════

  ROOTWU_DECLARE_VIEW(double, *, qflx_tran_veg_col);    // [nc] column transpiration [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Filter
  // ══════════════════════════════════════════════════════════════════

  ROOTWU_DECLARE_VIEW(int, *, filter_hydrologyc);        // [nfc] 0-based

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  ROOTWU_DECLARE_VIEW(double, **, rootr_col);    // [nc, NLEVGRND] column root fraction
  ROOTWU_DECLARE_VIEW(double, **, qflx_rootsoi); // [nc, NLEVGRND] root water exchange [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Constructors
  // ══════════════════════════════════════════════════════════════════

  RootWaterUpdateData()
      : numCols(0), numPatches(0), numFilterC(0) {}

  explicit RootWaterUpdateData(int nc, int np, int nfc)
      : numCols(nc), numPatches(np), numFilterC(nfc) {

    // ── Column metadata ──
    ROOTWU_ALLOCATE_VIEW(int, *, nlevbed, nc);
    ROOTWU_ALLOCATE_VIEW(int, *, npfts, nc);
    ROOTWU_ALLOCATE_VIEW(int, *, pfti, nc);

    // ── Patch inputs ──
    ROOTWU_ALLOCATE_VIEW(double, **, rootr_patch, np, NLEVGRND);
    ROOTWU_ALLOCATE_VIEW(double, *, qflx_tran_veg_patch, np);
    ROOTWU_ALLOCATE_VIEW(double, *, patch_wtcol, np);
    ROOTWU_ALLOCATE_VIEW(int, *, patch_active, np);

    // ── Column inputs ──
    ROOTWU_ALLOCATE_VIEW(double, *, qflx_tran_veg_col, nc);

    // ── Filter ──
    ROOTWU_ALLOCATE_VIEW(int, *, filter_hydrologyc, nfc);

    // ── Outputs ──
    ROOTWU_ALLOCATE_VIEW(double, **, rootr_col, nc, NLEVGRND);
    ROOTWU_ALLOCATE_VIEW(double, **, qflx_rootsoi, nc, NLEVGRND);
  }
};

#undef ROOTWU_DECLARE_VIEW
#undef ROOTWU_ALLOCATE_VIEW

} // namespace ELMXX

#endif // ELMXX_ROOT_WATER_UPDATE_DATA_H
