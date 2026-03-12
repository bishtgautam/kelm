#ifndef ELMXX_URBAN_COLUMN_DATA_H
#define ELMXX_URBAN_COLUMN_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// Persistent per-column state for urban columns participating in shared
/// natural/urban kernels.
///
/// This is intentionally separate from `UrbanData`, which remains the home for
/// urban-only landunit physics. The fields below are the initial hydrology and
/// bookkeeping subset needed to start moving shared kernels off standalone
/// scratch workspaces.
struct UrbanColumnData {
  int numColumns = 0;

  // Column metadata
  DECLARE_DEVICE_VIEW(1DI4, ctype)
  DECLARE_DEVICE_VIEW(1DI4, lun_itype)
  DECLARE_DEVICE_VIEW(1DI4, lun_urbpoi)
  DECLARE_DEVICE_VIEW(1DI4, col_is_soil)
  DECLARE_DEVICE_VIEW(1DI4, col_is_crop)
  DECLARE_DEVICE_VIEW(1DI4, col_active)
  DECLARE_DEVICE_VIEW(1DI4, col_topounit)
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell)
  DECLARE_DEVICE_VIEW(1DI4, snl)
  DECLARE_DEVICE_VIEW(1DI4, nlevbed)
  DECLARE_DEVICE_VIEW(1DI4, do_capsnow)
  DECLARE_DEVICE_VIEW(1DI4, col_npfts)
  DECLARE_DEVICE_VIEW(1DI4, col_pfti)

  // Column soil state (NLEVTOT-sized for SoilFluxes, NLEVGRND-sized _soi
  // variants for SurfRunInfil / HydrologyDrainage)
  DECLARE_DEVICE_VIEW(2DR8, dz)
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq)
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice)
  DECLARE_DEVICE_VIEW(2DR8, t_soisno)
  DECLARE_DEVICE_VIEW(2DR8, tssbef)
  DECLARE_DEVICE_VIEW(2DR8, fact)
  DECLARE_DEVICE_VIEW(2DR8, dz_soi)
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq_soi)
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice_soi)
  DECLARE_DEVICE_VIEW(2DR8, watsat_soi)
  DECLARE_DEVICE_VIEW(2DR8, hksat)

  // Column hydrology state
  DECLARE_DEVICE_VIEW(1DR8, h2ocan)
  DECLARE_DEVICE_VIEW(1DR8, h2osno)
  DECLARE_DEVICE_VIEW(1DR8, h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, wa)
  DECLARE_DEVICE_VIEW(1DR8, begwb)
  DECLARE_DEVICE_VIEW(1DR8, total_plant_stored_h2o)
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_liq_depth_intg)
  DECLARE_DEVICE_VIEW(1DR8, h2osoi_ice_depth_intg)
  DECLARE_DEVICE_VIEW(1DR8, wtfact)
  DECLARE_DEVICE_VIEW(1DR8, zwt)
  DECLARE_DEVICE_VIEW(1DR8, zwt_perched)
  DECLARE_DEVICE_VIEW(1DR8, frost_table)
  DECLARE_DEVICE_VIEW(1DR8, h2osfc_thresh)
  DECLARE_DEVICE_VIEW(1DR8, topo_slope)
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc_act)
  DECLARE_DEVICE_VIEW(1DR8, frac_sno_eff)

  // Column thermal / SoilFluxes state
  DECLARE_DEVICE_VIEW(1DR8, frac_sno)
  DECLARE_DEVICE_VIEW(1DR8, t_grnd)
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, t_h2osfc_bef)
  DECLARE_DEVICE_VIEW(1DR8, emg)
  DECLARE_DEVICE_VIEW(1DR8, htvp)
  DECLARE_DEVICE_VIEW(1DR8, xmf)
  DECLARE_DEVICE_VIEW(1DR8, xmf_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, c_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, eflx_building_heat)
  DECLARE_DEVICE_VIEW(1DR8, eflx_h2osfc_to_snow)
  DECLARE_DEVICE_VIEW(1DR8, forc_lwrad_col)
  DECLARE_DEVICE_VIEW(1DR8, errsoi_col)

  // Flux inputs and in/out state
  DECLARE_DEVICE_VIEW(1DR8, qflx_top_soil)
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_grnd)
  DECLARE_DEVICE_VIEW(1DR8, qflx_floodc)
  DECLARE_DEVICE_VIEW(1DR8, qflx_snow_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_soil)
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_h2osfc)
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_tot)
  DECLARE_DEVICE_VIEW(1DR8, qflx_irrig)
  DECLARE_DEVICE_VIEW(1DR8, f_surf_col)
  DECLARE_DEVICE_VIEW(1DR8, qflx_drain)
  DECLARE_DEVICE_VIEW(1DR8, qflx_drain_perched)
  DECLARE_DEVICE_VIEW(1DR8, qflx_surf)
  DECLARE_DEVICE_VIEW(1DR8, qflx_h2osfc_surf)
  DECLARE_DEVICE_VIEW(1DR8, qflx_infl)
  DECLARE_DEVICE_VIEW(1DR8, qflx_rsub_sat)
  DECLARE_DEVICE_VIEW(1DR8, qflx_lnd2ocn)
  DECLARE_DEVICE_VIEW(1DR8, qflx_qrgwl)
  DECLARE_DEVICE_VIEW(1DR8, qflx_snwcp_ice)

  // Outputs
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_vol)
  DECLARE_DEVICE_VIEW(2DR8, fracice)
  DECLARE_DEVICE_VIEW(2DR8, icefrac)
  DECLARE_DEVICE_VIEW(2DR8, eff_porosity)
  DECLARE_DEVICE_VIEW(1DR8, endwb)
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff)
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff_u)
  DECLARE_DEVICE_VIEW(1DR8, qflx_runoff_r)
  DECLARE_DEVICE_VIEW(1DR8, qflx_glcice_frz)
  DECLARE_DEVICE_VIEW(1DR8, qflx_irr_demand)
  DECLARE_DEVICE_VIEW(1DR8, fsat)
  DECLARE_DEVICE_VIEW(1DR8, fcov)
  DECLARE_DEVICE_VIEW(1DR8, qflx_gross_infl_soil)
  DECLARE_DEVICE_VIEW(1DR8, qflx_gross_evap_soil)

  UrbanColumnData() = default;

  explicit UrbanColumnData(int num_columns) : numColumns(num_columns) {
    if (num_columns <= 0) return;

    ALLOCATE_DEVICE_VIEW(ctype, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(lun_itype, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(lun_urbpoi, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_is_soil, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_is_crop, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_active, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_topounit, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_gridcell, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(snl, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(nlevbed, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(do_capsnow, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_npfts, Array1DI4, num_columns)
    ALLOCATE_DEVICE_VIEW(col_pfti, Array1DI4, num_columns)

    ALLOCATE_DEVICE_VIEW(dz, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_soisno, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(tssbef, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(fact, Array2DR8, num_columns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz_soi, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_soi, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_soi, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(watsat_soi, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(hksat, Array2DR8, num_columns, NLEVGRND)

    ALLOCATE_DEVICE_VIEW(h2ocan, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(h2osno, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(wa, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(begwb, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(total_plant_stored_h2o, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq_depth_intg, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice_depth_intg, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(wtfact, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(zwt, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(zwt_perched, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(frost_table, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(h2osfc_thresh, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(topo_slope, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc_act, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(frac_sno_eff, Array1DR8, num_columns)

    ALLOCATE_DEVICE_VIEW(frac_sno, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(t_grnd, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(t_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(t_h2osfc_bef, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(emg, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(htvp, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(xmf, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(xmf_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(c_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(eflx_building_heat, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(eflx_h2osfc_to_snow, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(forc_lwrad_col, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(errsoi_col, Array1DR8, num_columns)

    ALLOCATE_DEVICE_VIEW(qflx_top_soil, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_grnd, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_floodc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_irrig, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(f_surf_col, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_drain, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_drain_perched, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_surf, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_h2osfc_surf, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_infl, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_rsub_sat, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_lnd2ocn, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_qrgwl, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_snwcp_ice, Array1DR8, num_columns)

    ALLOCATE_DEVICE_VIEW(h2osoi_vol, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(fracice, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(icefrac, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(eff_porosity, Array2DR8, num_columns, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(endwb, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_u, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_runoff_r, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_glcice_frz, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_irr_demand, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(fsat, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(fcov, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_gross_infl_soil, Array1DR8, num_columns)
    ALLOCATE_DEVICE_VIEW(qflx_gross_evap_soil, Array1DR8, num_columns)
  }
};

} // namespace ELMXX

#endif // ELMXX_URBAN_COLUMN_DATA_H
