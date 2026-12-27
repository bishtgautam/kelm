/// @file SoilMoistStressData.h
/// View-aliasing struct for the root water stress kernel.
#ifndef KELM_SOIL_MOIST_STRESS_DATA_H
#define KELM_SOIL_MOIST_STRESS_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Inputs and outputs of ELM's calc_root_moist_stress_clm45default.
///
/// Every view is aliased from the natural column/patch; the struct owns
/// nothing, so the kernel writes straight into model state.
struct RootStressData {
  int numPatches = 0;
  double tc_stress = 0.0;   ///< critical soil temperature offset [C]
  double btran0 = 0.0;      ///< threshold below which rootr is zeroed
  bool hydrstress = false;  ///< ELM: use_hydrstress — leave btran and rootr at 0, btran2 as ever

  // -- patch topology --
  DECLARE_DEVICE_VIEW(1DI4, patch_column);
  DECLARE_DEVICE_VIEW(1DI4, patch_itype);
  DECLARE_DEVICE_VIEW(1DI4,   frac_veg_nosno);

  // -- per-patch parameters --
  DECLARE_DEVICE_VIEW(2DReal, rootfr);
  DECLARE_DEVICE_VIEW(1DReal, smpsc);
  DECLARE_DEVICE_VIEW(1DReal, smpso);

  // -- column soil state, soil-only (C, NLEVGRND) --
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq);
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice);
  DECLARE_DEVICE_VIEW(2DReal, dz);
  /// NLEVTOT layout (snow slots 0..NLEVSNO-1, then soil), indexed j+NLEVSNO.
  DECLARE_DEVICE_VIEW(2DReal, t_soisno);
  DECLARE_DEVICE_VIEW(2DReal, watsat);
  DECLARE_DEVICE_VIEW(2DReal, bsw);
  DECLARE_DEVICE_VIEW(2DReal, sucsat);
  DECLARE_DEVICE_VIEW(1DI4,   nlevbed);

  // -- outputs --
  DECLARE_DEVICE_VIEW(2DReal, rootr);
  DECLARE_DEVICE_VIEW(1DReal, btran);

  // -- BGC mode only (B7a): left unallocated in SP, and then not computed --
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol);  // ELM: col_ws%h2osoi_vol (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(1DReal, btran2);      // ELM: energyflux_vars%btran2_patch — stress from total, not liquid, water
};

} // namespace KELM

#endif // KELM_SOIL_MOIST_STRESS_DATA_H
