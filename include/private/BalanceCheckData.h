/// @file BalanceCheckData.h
/// Aliased view for ELM's BalanceCheckMod.F90.
///
/// Only `BeginColWaterBalance` is ported so far. It is a prerequisite for the
/// balance check proper, and it fixes an existing defect on its own: ELMxx's
/// `endwb` (HydrologyDrainageImpl.h) reads `naturalCol.h2ocan_col`, which had
/// no producer -- written only by an `ELMxxSet*` setter the Fortran side never
/// calls -- so the water inventory was silently missing its canopy term while
/// the real canopy water sat in `naturalPatch.h2ocan`. ELM fills that column
/// view by p2c inside BeginColWaterBalance itself
/// (BalanceCheckMod.F90:93-95), so porting this routine supplies it.
#ifndef ELMXX_BALANCE_CHECK_DATA_H
#define ELMXX_BALANCE_CHECK_DATA_H

#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

struct BalanceCheckData {
  int numCols;
  int numFilterC; ///< length of the nolakec filter

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec)
  DECLARE_DEVICE_VIEW(1DI4, ctype)
  DECLARE_DEVICE_VIEW(1DI4, col_npfts)
  DECLARE_DEVICE_VIEW(1DI4, col_pfti)

  // Patch-level canopy water and the weights that reduce it onto its column.
  DECLARE_DEVICE_VIEW(1DReal, h2ocan)
  DECLARE_DEVICE_VIEW(1DReal, wtcol)

  // Column-level inventory
  DECLARE_DEVICE_VIEW(1DReal, h2ocan_col)
  DECLARE_DEVICE_VIEW(1DReal, h2osno)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)
  DECLARE_DEVICE_VIEW(1DReal, wa)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)
  DECLARE_DEVICE_VIEW(1DReal, total_plant_stored_h2o)

  DECLARE_DEVICE_VIEW(1DReal, begwb)
};

} // namespace ELMXX

#endif // ELMXX_BALANCE_CHECK_DATA_H
