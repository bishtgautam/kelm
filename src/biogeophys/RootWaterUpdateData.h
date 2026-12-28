#ifndef KELM_ROOT_WATER_UPDATE_DATA_H
#define KELM_ROOT_WATER_UPDATE_DATA_H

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

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Data for the RootWaterUpdate kernel.
struct RootWaterUpdateData {
  int numCols;       ///< total columns
  int numPatches;    ///< total patches
  int numFilterC;    ///< length of hydrologyc filter

  // ══════════════════════════════════════════════════════════════════
  // Column metadata (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, nlevbed);   // layers to bedrock
  DECLARE_DEVICE_VIEW(1DI4, npfts);     // patches per column
  DECLARE_DEVICE_VIEW(1DI4, pfti);      // first patch index (0-based)

  // ══════════════════════════════════════════════════════════════════
  // Patch-level inputs
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, rootr_patch);         // [np, NLEVGRND] root fraction
  DECLARE_DEVICE_VIEW(1DR8, qflx_tran_veg_patch);  // [np] transpiration per patch [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, patch_wtcol);           // [np] patch weight on column
  DECLARE_DEVICE_VIEW(1DI4, patch_active);             // [np] 0/1

  // ══════════════════════════════════════════════════════════════════
  // Plant hydraulics only (RootWaterUpdateHydStress); else unallocated
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, k_soil_root);    // ELM: soilstate_vars%k_soil_root_patch — [np, NLEVSOI] soil-to-root conductance [1/s]
  DECLARE_DEVICE_VIEW(2DR8, vegwp);          // ELM: canopystate_vars%vegwp_patch — [np, NVEGWCS] plant water potential [mm]
  DECLARE_DEVICE_VIEW(1DI4, frac_veg_nosno); // ELM: canopystate_vars%frac_veg_nosno_patch — [np] 0/1: exposed vegetation
  DECLARE_DEVICE_VIEW(2DR8, smp);            // ELM: soilstate_vars%smp_l_col — [nc, >=NLEVSOI] soil matric potential [mm]
  DECLARE_DEVICE_VIEW(2DR8, z);              // ELM: col_pp%z — [nc, >=NLEVSOI] soil layer node depth [m]

  // ══════════════════════════════════════════════════════════════════
  // Column-level inputs
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, qflx_tran_veg_col);    // [nc] column transpiration [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Filter
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, filter_hydrologyc);        // [nfc] 0-based

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, rootr_col);    // [nc, NLEVGRND] column root fraction
  DECLARE_DEVICE_VIEW(2DR8, qflx_rootsoi); // [nc, NLEVGRND] root water exchange [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Constructors
  // ══════════════════════════════════════════════════════════════════

  RootWaterUpdateData()
      : numCols(0), numPatches(0), numFilterC(0) {}

  explicit RootWaterUpdateData(int nc, int np, int nfc)
      : numCols(nc), numPatches(np), numFilterC(nfc) {

    // ── Column metadata ──
    ALLOCATE_DEVICE_VIEW_UNINIT(nlevbed, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(npfts, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(pfti, Array1DI4, nc)

    // ── Patch inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(rootr_patch, Array2DR8, np, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_tran_veg_patch, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(patch_wtcol, Array1DR8, np)
    ALLOCATE_DEVICE_VIEW_UNINIT(patch_active, Array1DI4, np)

    // ── Column inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_tran_veg_col, Array1DR8, nc)

    // ── Filter ──
    ALLOCATE_DEVICE_VIEW_UNINIT(filter_hydrologyc, Array1DI4, nfc)

    // ── Outputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(rootr_col, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_rootsoi, Array2DR8, nc, NLEVGRND)
  }
};

} // namespace KELM

#endif // KELM_ROOT_WATER_UPDATE_DATA_H
