#ifndef ELMXX_URBAN_DATA_H
#define ELMXX_URBAN_DATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

namespace ELMXX {

/// View factors describing the 2-D canyon geometry for radiation exchange.
///
/// All arrays are 1-D, indexed by urban landunit (0:numLandunits).
/// Computed from canyon height-to-width ratio (H/W) during initialisation:
///   skyFromRoad       = sqrt(H/W² + 1) − H/W
///   wallFromRoad      = 0.5 × (1 − skyFromRoad)
///   skyFromWall       = (0.5(H/W + 1 − sqrt(H/W² + 1))) / (H/W)
///   roadFromWall      = skyFromWall          (reciprocity)
///   otherWallFromWall = 1 − skyFromWall − roadFromWall
///
/// Consistency constraints:
///   skyFromRoad + 2 × wallFromRoad = 1
///   skyFromWall + roadFromWall + otherWallFromWall = 1
///
/// Fortran cross-reference (UrbanParamsType.F90):
///   ELMxx field          → Fortran variable
///   skyFromRoad            urbanparams_vars%vf_sr
///   skyFromWall            urbanparams_vars%vf_sw
///   wallFromRoad           urbanparams_vars%vf_wr
///   roadFromWall           urbanparams_vars%vf_rw
///   otherWallFromWall      urbanparams_vars%vf_ww
struct UrbanViewFactors {
  DECLARE_DEVICE_VIEW(1DReal, skyFromRoad)        // vf_sr(l)
  DECLARE_DEVICE_VIEW(1DReal, skyFromWall)        // vf_sw(l)
  DECLARE_DEVICE_VIEW(1DReal, wallFromRoad)       // vf_wr(l)
  DECLARE_DEVICE_VIEW(1DReal, roadFromWall)       // vf_rw(l)
  DECLARE_DEVICE_VIEW(1DReal, otherWallFromWall)  // vf_ww(l)

  UrbanViewFactors() = default;

  explicit UrbanViewFactors(int numLandunits) {
    ALLOCATE_DEVICE_VIEW(skyFromRoad,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(skyFromWall,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(wallFromRoad,      Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(roadFromWall,      Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(otherWallFromWall, Array1DReal, numLandunits)
  }
};

/// Radiation data for one urban surface type (roof, wall, or road).
///
/// Inputs are set per-timestep before calling UrbanRadiation.
/// Outputs are written by the UrbanRadiation kernel.
///
/// SW absorption factors (sabsDir, sabsDif) are pre-computed by the
/// upstream UrbanAlbedo module for each band (VIS, NIR).  The
/// UrbanRadiation kernel simply does: sabg = Σ_band (sabsDir·solad +
/// sabsDif·solai).
///
/// LW outputs (netLongwave, upwardLongwave) are computed by the
/// iterative multi-reflection algorithm.
struct UrbanSurfaceRadData {

  // ── Inputs ─────────────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, emissivity)     // effective (snow-blended) emissivity (L)
  DECLARE_DEVICE_VIEW(1DReal, temperature)    // effective surface temperature [K] (L)

  // SW absorption factors: (numLandunits, NUMRAD)
  // Pre-computed by UrbanAlbedo; band 0=VIS, 1=NIR
  DECLARE_DEVICE_VIEW(2DReal, sabsDir)        // sabs_*_dir_lun(l, ib)
  DECLARE_DEVICE_VIEW(2DReal, sabsDif)        // sabs_*_dif_lun(l, ib)

  // ── Outputs — Radiation ────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, netLongwave)    // lwnet per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, upwardLongwave) // lwup per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg)           // absorbed shortwave [W/m²] (scalar sum)
  DECLARE_DEVICE_VIEW(1DReal, fsa)            // total absorbed solar = sabg (urban: no veg)
  DECLARE_DEVICE_VIEW(1DReal, fsa_u)          // urban-specific absorbed solar = fsa

  // ── Outputs — Fluxes (written by UrbanFluxes kernel) ──────────────

  DECLARE_DEVICE_VIEW(1DReal, cgrnds)         // dSH/dT derivative [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, cgrndl)         // dLH/dT derivative [W/m²/K]
  DECLARE_DEVICE_VIEW(1DReal, eflxShGrnd)     // sensible heat flux [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, qflxEvapSoil)   // soil evaporation [mm/s]
  DECLARE_DEVICE_VIEW(1DReal, qflxTranEvap)   // transpiration/evap [mm/s]

  // ── Constructor ────────────────────────────────────────────────────

  UrbanSurfaceRadData() = default;

  explicit UrbanSurfaceRadData(int numLandunits) {
    const int nBands = NUMRAD;  // VIS, NIR

    // Inputs
    ALLOCATE_DEVICE_VIEW(emissivity,  Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(temperature, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabsDir,     Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(sabsDif,     Array2DReal, numLandunits, nBands)

    // Outputs — Radiation
    ALLOCATE_DEVICE_VIEW(netLongwave,    Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(upwardLongwave, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabg,           Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa,            Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa_u,          Array1DReal, numLandunits)

    // Outputs — Fluxes
    ALLOCATE_DEVICE_VIEW(cgrnds,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(cgrndl,       Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(eflxShGrnd,   Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(qflxEvapSoil, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(qflxTranEvap, Array1DReal, numLandunits)
  }
};

/// Urban landunit-level data for the UrbanRadiation kernel.
///
/// All arrays use the leading dimension 0:numLandunits (dense, no filter
/// indirection), following URBANxx's per-surface-type memory architecture.
/// The five urban surface types (roof, sunlit wall, shaded wall, impervious
/// road, pervious road) each have their own `UrbanSurfaceRadData`, avoiding
/// the Fortran column-type dispatch pattern entirely.
///
/// Phase 2 fields cover UrbanRadiation inputs and outputs only.
/// Later phases (UrbanFluxes, SoilTemperature) will extend the surface
/// structs or add additional fields.
///
/// Fortran cross-reference (UrbanRadiationMod.F90):
///   ELMxx field          → Fortran variable
///   canyonHWR              lun_pp%canyon_hwr
///   wtRoadPerv             lun_pp%wtroad_perv
///   forcLwDown             top_af%forc_lwrad (at landunit level)
///   forcSolad              top_af%forc_solad (at landunit level)
///   forcSolai              top_af%forc_solai (at landunit level)
///   fracSnoRoof            col_ws%frac_sno (roof column)
///   fracSnoImproad         col_ws%frac_sno (improad column)
///   fracSnoPerroad         col_ws%frac_sno (perroad column)
struct UrbanData {

  int numLandunits;

  // ── Canyon geometry ────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, canyonHWR)    // height-to-width ratio (L)
  DECLARE_DEVICE_VIEW(1DReal, wtRoadPerv)   // fraction of road that is pervious (L)

  // ── View factors ───────────────────────────────────────────────────

  UrbanViewFactors viewFactors;

  // ── Atmospheric forcing (per landunit) ─────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, forcLwDown)   // downwelling longwave [W/m²] (L)
  DECLARE_DEVICE_VIEW(2DReal, forcSolad)    // direct beam [W/m²] (L, NUMRAD)
  DECLARE_DEVICE_VIEW(2DReal, forcSolai)    // diffuse [W/m²] (L, NUMRAD)

  // ── Per-surface radiation data (5 surface types) ───────────────────

  UrbanSurfaceRadData roof;
  UrbanSurfaceRadData sunlitWall;
  UrbanSurfaceRadData shadedWall;
  UrbanSurfaceRadData imperviousRoad;
  UrbanSurfaceRadData perviousRoad;

  // ── Snow fraction (needed for emissivity blending) ─────────────────
  // em_effective = em_base * (1 - frac_sno) + SNOEM * frac_sno
  // Walls have no snow cover in ELM.

  DECLARE_DEVICE_VIEW(1DReal, fracSnoRoof)     // col_ws%frac_sno for roof (L)
  DECLARE_DEVICE_VIEW(1DReal, fracSnoImproad)  // col_ws%frac_sno for impervious road (L)
  DECLARE_DEVICE_VIEW(1DReal, fracSnoPerroad)  // col_ws%frac_sno for pervious road (L)

  // ── Atmospheric forcing for fluxes (per landunit) ──────────────────

  DECLARE_DEVICE_VIEW(1DReal, forcT)     // air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forcTh)    // potential temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, forcQ)     // specific humidity [kg/kg]
  DECLARE_DEVICE_VIEW(1DReal, forcPbot)  // surface pressure [Pa]
  DECLARE_DEVICE_VIEW(1DReal, forcRho)   // air density [kg/m³]
  DECLARE_DEVICE_VIEW(1DReal, forcU)     // zonal wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forcV)     // meridional wind [m/s]
  DECLARE_DEVICE_VIEW(1DReal, forcHgtU)  // wind measurement height [m]
  DECLARE_DEVICE_VIEW(1DReal, forcHgtT)  // temperature measurement height [m]

  // ── Urban geometry for fluxes ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, z0Town)          // roughness length [m]
  DECLARE_DEVICE_VIEW(1DReal, zDTown)          // displacement height [m]
  DECLARE_DEVICE_VIEW(1DReal, htRoof)          // roof height [m]
  DECLARE_DEVICE_VIEW(1DReal, wtRoof)          // roof area fraction [-]
  DECLARE_DEVICE_VIEW(1DReal, windHgtCanyon)   // canyon wind measurement height [m]

  // ── Per-surface wet fractions ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, fwetRoof)        // fraction wet for roof [-]
  DECLARE_DEVICE_VIEW(1DReal, fwetImproad)     // fraction wet for impervious road [-]

  // ── Canyon air state (in/out) ──────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, taf)    // canyon air temperature [K]
  DECLARE_DEVICE_VIEW(1DReal, qaf)    // canyon air specific humidity [kg/kg]

  // ── Landunit-level flux outputs ────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, ustarUrban)  // friction velocity [m/s]

  // ── Constructor ────────────────────────────────────────────────────

  UrbanData() : numLandunits(0) {}

  explicit UrbanData(int nLandunits)
      : numLandunits(nLandunits),
        viewFactors(nLandunits),
        roof(nLandunits),
        sunlitWall(nLandunits),
        shadedWall(nLandunits),
        imperviousRoad(nLandunits),
        perviousRoad(nLandunits) {

    const int nBands = NUMRAD;  // VIS, NIR

    // Canyon geometry
    ALLOCATE_DEVICE_VIEW(canyonHWR,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(wtRoadPerv, Array1DReal, nLandunits)

    // Atmospheric forcing
    ALLOCATE_DEVICE_VIEW(forcLwDown, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcSolad,  Array2DReal, nLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(forcSolai,  Array2DReal, nLandunits, nBands)

    // Snow fractions
    ALLOCATE_DEVICE_VIEW(fracSnoRoof,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fracSnoImproad, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fracSnoPerroad, Array1DReal, nLandunits)

    // Atmospheric forcing for fluxes
    ALLOCATE_DEVICE_VIEW(forcT,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcTh,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcQ,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcPbot,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcRho,   Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcU,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcV,     Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcHgtU,  Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(forcHgtT,  Array1DReal, nLandunits)

    // Urban geometry for fluxes
    ALLOCATE_DEVICE_VIEW(z0Town,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(zDTown,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(htRoof,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(wtRoof,        Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(windHgtCanyon, Array1DReal, nLandunits)

    // Wet fractions
    ALLOCATE_DEVICE_VIEW(fwetRoof,    Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(fwetImproad, Array1DReal, nLandunits)

    // Canyon air state
    ALLOCATE_DEVICE_VIEW(taf, Array1DReal, nLandunits)
    ALLOCATE_DEVICE_VIEW(qaf, Array1DReal, nLandunits)

    // Flux outputs
    ALLOCATE_DEVICE_VIEW(ustarUrban, Array1DReal, nLandunits)
  }
};

} // namespace ELMXX

#endif // ELMXX_URBAN_DATA_H
