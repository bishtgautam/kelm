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

  // ── Outputs ────────────────────────────────────────────────────────

  DECLARE_DEVICE_VIEW(1DReal, netLongwave)    // lwnet per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, upwardLongwave) // lwup per surface [W/m²]
  DECLARE_DEVICE_VIEW(1DReal, sabg)           // absorbed shortwave [W/m²] (scalar sum)
  DECLARE_DEVICE_VIEW(1DReal, fsa)            // total absorbed solar = sabg (urban: no veg)
  DECLARE_DEVICE_VIEW(1DReal, fsa_u)          // urban-specific absorbed solar = fsa

  // ── Constructor ────────────────────────────────────────────────────

  UrbanSurfaceRadData() = default;

  explicit UrbanSurfaceRadData(int numLandunits) {
    const int nBands = NUMRAD;  // VIS, NIR

    // Inputs
    ALLOCATE_DEVICE_VIEW(emissivity,  Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(temperature, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabsDir,     Array2DReal, numLandunits, nBands)
    ALLOCATE_DEVICE_VIEW(sabsDif,     Array2DReal, numLandunits, nBands)

    // Outputs
    ALLOCATE_DEVICE_VIEW(netLongwave,    Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(upwardLongwave, Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(sabg,           Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa,            Array1DReal, numLandunits)
    ALLOCATE_DEVICE_VIEW(fsa_u,          Array1DReal, numLandunits)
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
  }
};

} // namespace ELMXX

#endif // ELMXX_URBAN_DATA_H
