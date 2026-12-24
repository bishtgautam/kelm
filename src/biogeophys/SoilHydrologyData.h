/// @file SoilHydrologyData.h
/// Aliased view for the WaterTable and Drainage kernels — ELM's
/// SoilHydrologyMod.F90 subroutines of the same names.
///
/// These two were the last unported pieces of ELM's soil hydrology. Without
/// them nothing in kELM ever wrote `zwt`, so the water table stayed frozen
/// at its initialization value for an entire run, `fsat`/`fcov` froze with it
/// (SurfaceRunoffInfiltration computes fsat = wtfact*exp(-0.5*fff*zwt)), and no
/// subsurface drainage was produced at all.
///
/// Every view here aliases persistent naturalCol state — nothing is a fresh
/// allocation, so this struct is built per call and thrown away.
#ifndef KELM_SOIL_HYDROLOGY_DATA_H
#define KELM_SOIL_HYDROLOGY_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace KELM {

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
  DECLARE_DEVICE_VIEW(1DI4, lun_urbpoi)   // ELM: lun_pp%urbpoi -- Drainage's urban branch (optional)
  // NOTE: deliberately no `jwt` here. ELM's WaterTable/Drainage each compute
  // jwt locally as "layer above the water table"; kELM's persistent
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

/// SurfaceRunoff + Infiltration (ELM SoilHydrologyMod), merged here from
/// SurfaceRunoffInfiltrationData.h. Column-level with two filters (hydrologyc, urbanc).
/// Column-level data for the combined SurfaceRunoff + Infiltration kernel.
struct SurfaceRunoffInfiltrationData {
  int numCols;          ///< total columns in domain
  int numGridcells;     ///< total gridcells (for fover indexing)
  int numFilterHydro;   ///< length of hydrologyc filter
  int numFilterUrban;   ///< length of urbanc filter

  // ── Config scalars ────────────────────────────────────────────────
  int    origflag;           ///< 0 or 1: original CLM formulation flag
  int    h2osfcflag;         ///< 0 or 1: h2osfc scheme flag
  double e_ice;              ///< ice impedance exponent (typically 6.0)
  double pc;                 ///< threshold for h2osfc outflow, used when pc_grid is not set
  double mu;                 ///< h2osfc outflow exponent (typically 0.5)
  double dtime;              ///< timestep [s]
  double pondmx_urban;       ///< urban ponding limit [mm]
  bool   use_modified_infil; ///< modified infiltration scheme

  // ══════════════════════════════════════════════════════════════════
  // Column metadata (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, ctype);          // column type code
  DECLARE_DEVICE_VIEW(1DI4, col_gridcell);   // column→gridcell (0-based)
  DECLARE_DEVICE_VIEW(1DI4, snl);            // minus number of snow layers
  DECLARE_DEVICE_VIEW(1DI4, nlevbed);        // layers to bedrock
  DECLARE_DEVICE_VIEW(1DI4, col_is_soil);    // 0/1
  DECLARE_DEVICE_VIEW(1DI4, col_is_crop);    // 0/1

  // ══════════════════════════════════════════════════════════════════
  // Column 2D soil arrays (nc, NLEVGRND)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(2DR8, dz);          // layer thickness [m]
  DECLARE_DEVICE_VIEW(2DR8, watsat);       // porosity [-]
  DECLARE_DEVICE_VIEW(2DR8, hksat);        // saturated hydraulic conductivity [mm/s]
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_liq);   // liquid water [kg/m²] — modified for urban
  DECLARE_DEVICE_VIEW(2DR8, h2osoi_ice);   // ice [kg/m²]

  // ══════════════════════════════════════════════════════════════════
  // Column 1D state (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, wtfact);         // max saturated fraction [-]
  DECLARE_DEVICE_VIEW(1DR8, zwt);            // water table depth [m]
  DECLARE_DEVICE_VIEW(1DR8, zwt_perched);    // perched water table depth [m]
  DECLARE_DEVICE_VIEW(1DR8, frost_table);    // frost table depth [m]
  DECLARE_DEVICE_VIEW(1DR8, h2osfc_thresh);  // h2osfc threshold [mm]
  DECLARE_DEVICE_VIEW(1DR8, topo_slope);     // topographic slope [degrees]
  DECLARE_DEVICE_VIEW(1DR8, h2osfc);         // surface water [mm] — in/out
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc);    // fraction of h2osfc [-]
  DECLARE_DEVICE_VIEW(1DR8, frac_h2osfc_act);// actual fraction (pre-snow adj) [-]
  DECLARE_DEVICE_VIEW(1DR8, frac_sno_eff);   // effective snow fraction [-]

  // ══════════════════════════════════════════════════════════════════
  // Flux inputs (nc)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, qflx_top_soil);   // net water input [mm/s] — in/out
  DECLARE_DEVICE_VIEW(1DR8, qflx_evap_grnd);  // ground evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_sub_snow);   // sublimation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_snow);   // dew as ice [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_dew_grnd);   // dew as liquid [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_floodc);     // column flood flux [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_snow_h2osfc); // snow→h2osfc flux [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_soil);    // soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_ev_h2osfc);  // h2osfc evaporation [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Gridcell level (ng)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, fover);  // [ng] decay factor for saturation fraction
  DECLARE_DEVICE_VIEW(1DR8, pc_grid);  // [ng] threshold for h2osfc outflow (ELM pc_grid); optional

  // ══════════════════════════════════════════════════════════════════
  // Filters (variable length)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DI4, filter_hydrologyc);  // [nfc_h] 0-based
  DECLARE_DEVICE_VIEW(1DI4, filter_urbanc);      // [nfc_u] 0-based

  // ══════════════════════════════════════════════════════════════════
  // Outputs (nc unless noted)
  // ══════════════════════════════════════════════════════════════════

  DECLARE_DEVICE_VIEW(1DR8, qflx_surf);            // surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, fsat);                 // saturated fraction [-]
  DECLARE_DEVICE_VIEW(1DR8, fcov);                 // fractional impermeable area [-]
  DECLARE_DEVICE_VIEW(2DR8, fracice);             // [nc, NLEVGRND] frac impermeability [-]
  DECLARE_DEVICE_VIEW(2DR8, icefrac);             // [nc, NLEVGRND] ice fraction [-]
  DECLARE_DEVICE_VIEW(2DR8, eff_porosity);        // [nc, NLEVGRND] effective porosity [-]
  DECLARE_DEVICE_VIEW(1DR8, qflx_infl);           // infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_h2osfc_surf);    // h2osfc surface runoff [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_gross_infl_soil); // gross infiltration [mm/s]
  DECLARE_DEVICE_VIEW(1DR8, qflx_gross_evap_soil); // gross evaporation [mm/s]

  // ══════════════════════════════════════════════════════════════════
  // Constructors
  // ══════════════════════════════════════════════════════════════════

  SurfaceRunoffInfiltrationData()
      : numCols(0), numGridcells(0), numFilterHydro(0), numFilterUrban(0),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(0.0), pondmx_urban(1.0), use_modified_infil(false) {}

  explicit SurfaceRunoffInfiltrationData(int nc, int ng, int nfc_h, int nfc_u, double dt)
      : numCols(nc), numGridcells(ng),
        numFilterHydro(nfc_h), numFilterUrban(nfc_u),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(dt), pondmx_urban(1.0), use_modified_infil(false) {

    // ── Column metadata ──
    ALLOCATE_DEVICE_VIEW_UNINIT(ctype, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_gridcell, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(snl, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(nlevbed, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_soil, Array1DI4, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(col_is_crop, Array1DI4, nc)

    // ── 2D soil arrays ──
    ALLOCATE_DEVICE_VIEW_UNINIT(dz, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(watsat, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(hksat, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_liq, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osoi_ice, Array2DR8, nc, NLEVGRND)

    // ── 1D state ──
    ALLOCATE_DEVICE_VIEW_UNINIT(wtfact, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(zwt, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(zwt_perched, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frost_table, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osfc_thresh, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(topo_slope, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_h2osfc_act, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(frac_sno_eff, Array1DR8, nc)

    // ── Flux inputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_top_soil, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_evap_grnd, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_floodc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_snow_h2osfc, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_ev_soil, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_ev_h2osfc, Array1DR8, nc)

    // ── Gridcell level ──
    ALLOCATE_DEVICE_VIEW_UNINIT(fover, Array1DR8, ng)

    // ── Filters ──
    ALLOCATE_DEVICE_VIEW_UNINIT(filter_hydrologyc, Array1DI4, nfc_h)
    if (nfc_u > 0)
      ALLOCATE_DEVICE_VIEW_UNINIT(filter_urbanc, Array1DI4, nfc_u)

    // ── Outputs ──
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_surf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(fsat, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(fcov, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(fracice, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(icefrac, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(eff_porosity, Array2DR8, nc, NLEVGRND)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_infl, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_h2osfc_surf, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_gross_infl_soil, Array1DR8, nc)
    ALLOCATE_DEVICE_VIEW_UNINIT(qflx_gross_evap_soil, Array1DR8, nc)
  }
};


} // namespace KELM

#endif // KELM_SOIL_HYDROLOGY_DATA_H
