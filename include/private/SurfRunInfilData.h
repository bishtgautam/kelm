#ifndef ELMXX_SURFRUNINFL_DATA_H
#define ELMXX_SURFRUNINFL_DATA_H

/// @file SurfRunInfilData.h
/// Kokkos view struct for the combined SurfaceRunoff + Infiltration kernel.
///
/// Column-level with two filters (hydrologyc, urbanc).
/// Combines SurfaceRunoff (Fortran SoilHydrologyMod.F90:44-290) and
/// Infiltration (SoilHydrologyMod.F90:293-769) into a single kernel.
///
/// 2D soil arrays use NLEVGRND-element second dimension.
/// Fortran layer j=1..15 maps to C++ index [0..14].
///
/// Config defaults for the 2x1_brazil I1850CNPRDCTCBCTOP case:
///   origflag=1, e_ice=6.0, h2osfcflag=1, use_modified_infil=false (ELM default),
///   pc=0.5, mu=0.5, pondmx_urban=10.0, dtime=1800.0

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {


/// Column-level data for the combined SurfaceRunoff + Infiltration kernel.
struct SurfRunInfilData {
  int numCols;          ///< total columns in domain
  int numGridcells;     ///< total gridcells (for fover indexing)
  int numFilterHydro;   ///< length of hydrologyc filter
  int numFilterUrban;   ///< length of urbanc filter

  // ── Config scalars ────────────────────────────────────────────────
  int    origflag;           ///< 0 or 1: original CLM formulation flag
  int    h2osfcflag;         ///< 0 or 1: h2osfc scheme flag
  double e_ice;              ///< ice impedance exponent (typically 6.0)
  double pc;                 ///< threshold for h2osfc outflow (typically 0.5)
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

  SurfRunInfilData()
      : numCols(0), numGridcells(0), numFilterHydro(0), numFilterUrban(0),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(0.0), pondmx_urban(10.0), use_modified_infil(false) {}

  explicit SurfRunInfilData(int nc, int ng, int nfc_h, int nfc_u, double dt)
      : numCols(nc), numGridcells(ng),
        numFilterHydro(nfc_h), numFilterUrban(nfc_u),
        origflag(1), h2osfcflag(1), e_ice(6.0), pc(0.5), mu(0.5),
        dtime(dt), pondmx_urban(10.0), use_modified_infil(false) {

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


} // namespace ELMXX

#endif // ELMXX_SURFRUNINFL_DATA_H
