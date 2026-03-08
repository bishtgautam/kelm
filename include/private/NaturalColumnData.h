#ifndef ELMXX_NATURAL_COLUMN_DATA_H
#define ELMXX_NATURAL_COLUMN_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// Column-level Kokkos::View storage for natural-vegetation columns.
///
/// All arrays are indexed 0:numColumns (dense, no filter indirection).
/// 1-D arrays have shape (C,); 2-D arrays have shape (C, numBands) or
/// (C, numSnowLayers).  Views are allocated and zero-initialized in the
/// constructor.
///
/// Phase 1 fields cover SurfaceRadiation inputs and outputs.
/// Additional fields will be added as later physics modules are ported.
///
/// Fortran cross-reference (ELM SurfaceRadiationMod.F90):
///   ELMxx field        → Fortran access              → Declared in
///   snl                  col_pp%snl                     ColumnType.F90
///   snow_depth           col_ws%snow_depth               ColumnDataType.F90
///   frac_sno             col_ws%frac_sno                 ColumnDataType.F90
///   albgrd               surfalb_vars%albgrd_col         SurfaceAlbedoType.F90
///   albgri               surfalb_vars%albgri_col         SurfaceAlbedoType.F90
///   albsod               surfalb_vars%albsod_col         SurfaceAlbedoType.F90
///   albsoi               surfalb_vars%albsoi_col         SurfaceAlbedoType.F90
///   albsnd_hst           surfalb_vars%albsnd_hst_col     SurfaceAlbedoType.F90
///   albsni_hst           surfalb_vars%albsni_hst_col     SurfaceAlbedoType.F90
///   flx_absdv            surfalb_vars%flx_absdv_col      SurfaceAlbedoType.F90
///   flx_absdn            surfalb_vars%flx_absdn_col      SurfaceAlbedoType.F90
///   flx_absiv            surfalb_vars%flx_absiv_col      SurfaceAlbedoType.F90
///   flx_absin            surfalb_vars%flx_absin_col      SurfaceAlbedoType.F90
///   sub_surf_abs_SW      solarabs_vars%sub_surf_abs_SW_col  SolarAbsorbedType.F90
struct NaturalColumnData {

  // ── SurfaceRadiation inputs ──────────────────────────────────────────

  // Snow state
  DECLARE_DEVICE_VIEW(1DI4, snl)            // col_pp%snl — negative snow layer count
  DECLARE_DEVICE_VIEW(1DReal, snow_depth)   // col_ws%snow_depth — [m]
  DECLARE_DEVICE_VIEW(1DReal, frac_sno)     // col_ws%frac_sno — [0–1]

  // Ground albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albgrd)       // surfalb_vars%albgrd_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albgri)       // surfalb_vars%albgri_col — diffuse (C, 2)

  // Soil albedo (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsod)       // surfalb_vars%albsod_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsoi)       // surfalb_vars%albsoi_col — diffuse (C, 2)

  // Snow albedo for history (2 bands: VIS, NIR)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, albsnd_hst)   // surfalb_vars%albsnd_hst_col — direct (C, 2)
  DECLARE_DEVICE_VIEW(2DReal, albsni_hst)   // surfalb_vars%albsni_hst_col — diffuse (C, 2)

  // SNICAR absorption factors (C, NLEVSNO+1)  [surfalb_type]
  DECLARE_DEVICE_VIEW(2DReal, flx_absdv)    // surfalb_vars%flx_absdv_col — direct VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absdn)    // surfalb_vars%flx_absdn_col — direct NIR
  DECLARE_DEVICE_VIEW(2DReal, flx_absiv)    // surfalb_vars%flx_absiv_col — diffuse VIS
  DECLARE_DEVICE_VIEW(2DReal, flx_absin)    // surfalb_vars%flx_absin_col — diffuse NIR

  // ── SurfaceRadiation outputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, sub_surf_abs_SW) // solarabs_vars%sub_surf_abs_SW_col

  // ── CanopyHydrology inputs ───────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, h2osno)          // col_ws%h2osno — snow water [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, int_snow)        // col_ws%int_snow — integrated snowfall [mm] (in/out)
  DECLARE_DEVICE_VIEW(1DReal, h2osfc)          // col_ws%h2osfc — surface water [mm] (input)
  DECLARE_DEVICE_VIEW(1DReal, micro_sigma)     // col_pp%micro_sigma — microtopography σ [m]
  DECLARE_DEVICE_VIEW(1DReal, n_melt)          // col_pp%n_melt — SCA shape parameter
  DECLARE_DEVICE_VIEW(1DReal, t_grnd)          // col_es%t_grnd — ground temperature [K]
  DECLARE_DEVICE_VIEW(1DI4,   do_capsnow)      // col_ws%do_capsnow — cap-snow flag (0/1)
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_melt)  // col_wf%qflx_snow_melt — snowmelt [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_t_col)      // top_as%tbot via column — atm temp [K] (for bifall)

  // ── CanopyHydrology outputs ──────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, frac_sno_eff)    // col_ws%frac_sno_eff — effective snow fraction
  DECLARE_DEVICE_VIEW(1DReal, frac_h2osfc)     // col_ws%frac_h2osfc — surface water fraction
  DECLARE_DEVICE_VIEW(1DReal, qflx_rain_grnd)  // col_wf%qflx_rain_grnd — rain on ground (col) [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_snow_grnd)  // col_wf%qflx_snow_grnd — snow on ground (col) [mm/s]

  // ── CanopyTemperature inputs ─────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc)        // col_es%t_h2osfc — surface water temperature [K]
  DECLARE_DEVICE_VIEW(2DReal, t_soisno)        // col_es%t_soisno — soil/snow temperature [K] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_liq)      // col_ws%h2osoi_liq — soil liquid water [kg/m²] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, h2osoi_ice)      // col_ws%h2osoi_ice — soil ice water [kg/m²] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, dz)              // col_pp%dz — layer thickness [m] (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(2DReal, watsat)          // col_pp%watsat — saturated vol water content (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, watfc)           // col_pp%watfc — field capacity water content (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, sucsat)          // col_pp%sucsat — saturated matric potential [mm] (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, bsw)             // col_pp%bsw — Clapp-Hornberger "b" parameter (C, NLEVSOI)
  DECLARE_DEVICE_VIEW(1DReal, smpmin)          // col_pp%smpmin — minimum allowed matric potential [mm]
  DECLARE_DEVICE_VIEW(1DReal, forc_pbot_col)   // top_as%pbot via column — pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forc_q_col)      // top_as%qbot via column — humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forc_th_col)     // top_as%thbot via column — pot. temperature [K]

  // ── CanopyTemperature outputs ────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, emg)             // col_es%emg — ground emissivity [-]
  DECLARE_DEVICE_VIEW(1DReal, htvp)            // col_es%htvp — latent heat vap/sub [J/kg]
  DECLARE_DEVICE_VIEW(1DReal, zii)             // col_es%zii — convective boundary height [m]
  DECLARE_DEVICE_VIEW(1DReal, z0mg)            // col_es%z0mg — ground roughness, momentum [m]
  DECLARE_DEVICE_VIEW(1DReal, z0hg)            // col_es%z0hg — ground roughness, sens heat [m]
  DECLARE_DEVICE_VIEW(1DReal, z0qg)            // col_es%z0qg — ground roughness, lat heat [m]
  DECLARE_DEVICE_VIEW(1DReal, qg)              // col_es%qg — ground specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_snow)         // col_es%qg_snow — snow surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_soil)         // col_es%qg_soil — soil surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, qg_h2osfc)       // col_es%qg_h2osfc — h2osfc surface humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, dqgdT)           // col_es%dqgdT — d(qg)/dT [1/K]
  DECLARE_DEVICE_VIEW(1DReal, soilalpha)       // col_es%soilalpha — humidity reduction factor [-]
  DECLARE_DEVICE_VIEW(1DReal, soilbeta)        // col_es%soilbeta — evap beta factor [-]
  DECLARE_DEVICE_VIEW(2DReal, t_ssbef)         // col_es%t_ssbef — saved temperatures (C, NLEVTOT)
  DECLARE_DEVICE_VIEW(1DReal, t_h2osfc_bef)    // col_es%t_h2osfc_bef — saved h2osfc temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, thv)             // col_es%thv — virtual potential temperature [K]

  // ── BareGroundFluxes inputs (column-level forcing) ───────────────────

  DECLARE_DEVICE_VIEW(1DReal, forc_u_col)      // top_af%ubot via column — zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_v_col)      // top_af%vbot via column — meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forc_rho_col)    // top_as%rhobot via column — air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, ugust_col)        // top_as%ugust via column — gustiness [m/s]

  // ── BareGroundFluxes outputs (column-level) ──────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, ram1)             // frictionvel_vars%ram1_col — aero resistance [s/m]
  DECLARE_DEVICE_VIEW(1DReal, taux)             // energyflux_vars%taux_col — zonal wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, tauy)             // energyflux_vars%tauy_col — merid. wind stress [kg/m/s²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_grnd)    // energyflux_vars%eflx_sh_grnd_col — ground SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_tot_col) // energyflux_vars%eflx_sh_tot_col — total SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_snow)    // energyflux_vars%eflx_sh_snow_col — snow SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_soil)    // energyflux_vars%eflx_sh_soil_col — soil SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, eflx_sh_h2osfc)  // energyflux_vars%eflx_sh_h2osfc_col — h2osfc SH [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_soi)   // waterflux_vars%qflx_evap_soi_col — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_evap_tot_col) // waterflux_vars%qflx_evap_tot_col — total evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_snow)    // waterflux_vars%qflx_ev_snow_col — snow evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_soil)    // waterflux_vars%qflx_ev_soil_col — soil evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflx_ev_h2osfc)  // waterflux_vars%qflx_ev_h2osfc_col — h2osfc evap [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, dlrad)            // energyflux_vars%dlrad_col — downward LW below canopy [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, ulrad)            // energyflux_vars%ulrad_col — upward LW above surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, cgrnds_col)       // energyflux_vars%cgrnds_col — d(SH)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrndl_col)       // energyflux_vars%cgrndl_col — d(LH)/dT [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrnd_col)        // energyflux_vars%cgrnd_col — d(E)/dT [W/m²/K]

  // ── Constructor ──────────────────────────────────────────────────────

  NaturalColumnData() = default;

  explicit NaturalColumnData(int numColumns) {
    const int nBands    = NUMRAD;            // VIS, NIR
    const int nSnowLyr  = NLEVSNO + 1;      // top layer + snow layers

    // Snow state
    ALLOCATE_DEVICE_VIEW_INT(snl, Array1DI4, numColumns)
    ALLOCATE_DEVICE_VIEW(snow_depth, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_sno,   Array1DReal, numColumns)

    // Ground albedo
    ALLOCATE_DEVICE_VIEW(albgrd, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albgri, Array2DReal, numColumns, nBands)

    // Soil albedo
    ALLOCATE_DEVICE_VIEW(albsod, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsoi, Array2DReal, numColumns, nBands)

    // Snow albedo
    ALLOCATE_DEVICE_VIEW(albsnd_hst, Array2DReal, numColumns, nBands)
    ALLOCATE_DEVICE_VIEW(albsni_hst, Array2DReal, numColumns, nBands)

    // SNICAR absorption
    ALLOCATE_DEVICE_VIEW(flx_absdv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absdn, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absiv, Array2DReal, numColumns, nSnowLyr)
    ALLOCATE_DEVICE_VIEW(flx_absin, Array2DReal, numColumns, nSnowLyr)

    // Outputs
    ALLOCATE_DEVICE_VIEW(sub_surf_abs_SW, Array1DReal, numColumns)

    // CanopyHydrology inputs
    ALLOCATE_DEVICE_VIEW(h2osno,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(int_snow,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(h2osfc,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(micro_sigma,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(n_melt,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_grnd,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW_INT(do_capsnow, Array1DI4,   numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_melt, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_t_col,     Array1DReal, numColumns)

    // CanopyHydrology outputs
    ALLOCATE_DEVICE_VIEW(frac_sno_eff,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(frac_h2osfc,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_rain_grnd, Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_snow_grnd, Array1DReal, numColumns)

    // CanopyTemperature inputs
    ALLOCATE_DEVICE_VIEW(t_h2osfc,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_soisno,       Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_liq,     Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(h2osoi_ice,     Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(dz,             Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(watsat,         Array2DReal, numColumns, NLEVSOI)
    ALLOCATE_DEVICE_VIEW(watfc,          Array2DReal, numColumns, NLEVSOI)
    ALLOCATE_DEVICE_VIEW(sucsat,         Array2DReal, numColumns, NLEVSOI)
    ALLOCATE_DEVICE_VIEW(bsw,            Array2DReal, numColumns, NLEVSOI)
    ALLOCATE_DEVICE_VIEW(smpmin,         Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_pbot_col,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_q_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_th_col,    Array1DReal, numColumns)

    // CanopyTemperature outputs
    ALLOCATE_DEVICE_VIEW(emg,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(htvp,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(zii,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0mg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0hg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(z0qg,           Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_snow,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_soil,        Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qg_h2osfc,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(dqgdT,          Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(soilalpha,      Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(soilbeta,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(t_ssbef,        Array2DReal, numColumns, NLEVTOT)
    ALLOCATE_DEVICE_VIEW(t_h2osfc_bef,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(thv,            Array1DReal, numColumns)

    // BareGroundFluxes inputs
    ALLOCATE_DEVICE_VIEW(forc_u_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_v_col,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(forc_rho_col,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(ugust_col,      Array1DReal, numColumns)

    // BareGroundFluxes outputs
    ALLOCATE_DEVICE_VIEW(ram1,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(taux,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(tauy,             Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_sh_grnd,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_sh_tot_col,  Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_sh_snow,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_sh_soil,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(eflx_sh_h2osfc,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_soi,    Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_evap_tot_col,Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_snow,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_soil,     Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(qflx_ev_h2osfc,   Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(dlrad,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(ulrad,            Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(cgrnds_col,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(cgrndl_col,       Array1DReal, numColumns)
    ALLOCATE_DEVICE_VIEW(cgrnd_col,        Array1DReal, numColumns)
  }
};

} // namespace ELMXX

#endif // ELMXX_NATURAL_COLUMN_DATA_H
