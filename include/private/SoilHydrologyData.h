/// @file SoilHydrologyData.h
/// Aliased view for the WaterTable and Drainage kernels — ELM's
/// SoilHydrologyMod.F90 subroutines of the same names.
///
/// These two were the last unported pieces of ELM's soil hydrology. Without
/// them nothing in ELMxx ever wrote `zwt`, so the water table stayed frozen
/// at its initialization value for an entire run, `fsat`/`fcov` froze with it
/// (SurfRunInfil computes fsat = wtfact*exp(-0.5*fff*zwt)), and no
/// subsurface drainage was produced at all.
///
/// Every view here aliases persistent naturalCol state — nothing is a fresh
/// allocation, so this struct is built per call and thrown away.
#ifndef ELMXX_SOIL_HYDROLOGY_DATA_H
#define ELMXX_SOIL_HYDROLOGY_DATA_H

#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

struct SoilHydrologyData {
  int numCols;      ///< total natural columns
  int numFilterC;   ///< length of the hydrology filter
  double dtime;     ///< timestep [s]

  // --- Config (see ELMImpl.h for provenance) ---
  int origflag;
  int h2osfcflag;
  double e_ice;
  double watmin;   ///< minimum soil moisture [mm] (elm_varcon)
  double pondmx;   ///< ponding depth [mm] (elm_varcon)
  double rsub_top_globalmax;

  DECLARE_DEVICE_VIEW(1DI4, filter_hydrologyc)
  DECLARE_DEVICE_VIEW(1DI4, nlevbed)
  DECLARE_DEVICE_VIEW(1DI4, snl)
  // NOTE: deliberately no `jwt` here. ELM's WaterTable/Drainage each compute
  // jwt locally as "layer above the water table"; ELMxx's persistent
  // naturalCol.jwt is owned by SoilWater and uses the *other* convention
  // ("layer containing the water table", sentinel NLEVSOI). Writing it from
  // here would corrupt SoilWater on the following step.

  // Geometry
  DECLARE_DEVICE_VIEW(2DReal, dz)
  DECLARE_DEVICE_VIEW(2DReal, z)
  DECLARE_DEVICE_VIEW(2DReal, zi)

  // Soil properties
  DECLARE_DEVICE_VIEW(2DReal, watsat)
  DECLARE_DEVICE_VIEW(2DReal, sucsat)
  DECLARE_DEVICE_VIEW(2DReal, bsw)
  DECLARE_DEVICE_VIEW(2DReal, hksat)
  DECLARE_DEVICE_VIEW(2DReal, eff_porosity)
  DECLARE_DEVICE_VIEW(1DReal, hkdepth)
  DECLARE_DEVICE_VIEW(1DReal, topo_slope)

  // Prognostic state this kernel updates
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_vol)
  DECLARE_DEVICE_VIEW(2DReal, icefrac)
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)
  DECLARE_DEVICE_VIEW(1DReal, zwt)
  DECLARE_DEVICE_VIEW(1DReal, zwt_perched)
  DECLARE_DEVICE_VIEW(1DReal, frost_table)
  DECLARE_DEVICE_VIEW(1DReal, wa)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)

  // Fluxes
  DECLARE_DEVICE_VIEW(1DReal, qcharge)
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_grnd)
  DECLARE_DEVICE_VIEW(1DReal, qflx_dew_snow)
  DECLARE_DEVICE_VIEW(1DReal, qflx_sub_snow)
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain)
  DECLARE_DEVICE_VIEW(1DReal, qflx_drain_perched)
  DECLARE_DEVICE_VIEW(1DReal, qflx_rsub_sat)
  DECLARE_DEVICE_VIEW(1DReal, qflx_lnd2ocn)
  DECLARE_DEVICE_VIEW(1DReal, qflx_qrgwl)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_ice)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snwcp_liq)
};

} // namespace ELMXX

#endif // ELMXX_SOIL_HYDROLOGY_DATA_H
