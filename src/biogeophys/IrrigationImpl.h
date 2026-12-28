/// @file IrrigationImpl.h
/// ELM's one-way irrigation (crop plan C6): the demand CanopyFluxes
/// computes and the application CanopyHydrology makes. Crop patches only:
/// the state (n_irrig_steps_left, irrig_rate) lives in CropPatchData.
///
/// Reference: components/elm/src/biogeophys/CanopyFluxesMod.F90 (the block
/// after calc_root_moist_stress) and CanopyHydrologyMod.F90 (the patch loop,
/// after the throughfall).
#ifndef KELM_IRRIGATION_IMPL_H
#define KELM_IRRIGATION_IMPL_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// ELM's irrigation timing constants (CanopyFluxesMod parameters).
constexpr int  IRRIG_START_TIME   = 86400 / 4;  // ELM: irrig_start_time — 6 AM local [s]
constexpr int  IRRIG_LENGTH       = 86400 / 6;  // ELM: irrig_length — 4 hours [s]
constexpr Real IRRIG_MIN_LAI      = 0.0;        // ELM: irrig_min_lai
constexpr Real IRRIG_BTRAN_THRESH = 0.999999;   // ELM: irrig_btran_thresh

/// ELM: irrig_nsteps_per_day = ((irrig_length + (dtime - 1))/dtime), with
/// dtime an integer there.
KOKKOS_INLINE_FUNCTION int IrrigNstepsPerDay(const int dtime) {
  return (IRRIG_LENGTH + (dtime - 1)) / dtime;
}

/// Fortran modulo for integers (the result takes the divisor's sign).
// kELM-only: Fortran intrinsic modulo
KOKKOS_INLINE_FUNCTION int FortranModulo(const int a, const int p) {
  const int r = a % p;
  return (r != 0 && ((r < 0) != (p < 0))) ? r + p : r;
}

/// The irrigation demand of one vegetated crop patch: at local 06:00, if
/// the patch is irrigated, leafed and stressed, restart the day's
/// irrigation and set its rate from the root-zone deficit, layer by layer
/// down to the first frozen one. `time` is ELM's secs_curr (the step's END
/// time of day). Called for frac_veg_nosno != 0 patches only (ELM's
/// filterp). btran is this step's (root stress runs first).
// ELM: CanopyFluxesMod :: CanopyFluxes (irrigation demand block)
KOKKOS_INLINE_FUNCTION
void IrrigationDemandPatch(const int p, const NaturalColumnData &col,
                           const NaturalPatchData &patch, const CropPatchData &crop,
                           const int time, const int dtime, const Real firrig) {
  if (!(crop.irrigated(p) == 1 && patch.elai(p) > IRRIG_MIN_LAI &&
        patch.btran(p) < IRRIG_BTRAN_THRESH))
    return;
  const int local_time = FortranModulo(time + crop.irrig_tz_offset(p), 86400);
  const int since_start = FortranModulo(local_time - IRRIG_START_TIME, 86400);
  if (!(since_start < dtime)) return;
  const int nsteps = IrrigNstepsPerDay(dtime);
  crop.n_irrig_steps_left(p) = nsteps;
  Real rate = 0.0;
  const int c = patch.patch_column(p);
  const Real smpso = patch.smpso(p);
  for (int j = 0; j < NLEVGRND; ++j) {
    if (col.thermal.t_soisno_soi(c, j) <= TFRZ) break;   // ELM: frozen_soil
    if (patch.rootfr(p, j) > 0.0) {
      // ELM's eff_porosity here is CanopyFluxes' own recompute
      // (calc_effective_soilporosity): no 0.01 floor, unlike hydrology's.
      const Real dz = col.thermal.dz_soi(c, j);
      const Real watsat = col.watsat_soi(c, j);
      const Real vol_ice = Kokkos::fmin(watsat, col.snowsoil.h2osoi_ice_soi(c, j) / (DENICE * dz));
      const Real eff_por = watsat - vol_ice;
      // ELM: (-smpso/sucsat)**(-1/bsw)
      const Real vol_liq_so =
          eff_por * Kokkos::pow(-smpso / col.sucsat(c, j), -1.0 / col.bsw(c, j));
      const Real h2osoi_liq_so = vol_liq_so * DENH2O * dz;
      const Real h2osoi_liq_sat = eff_por * DENH2O * dz;
      const Real deficit = Kokkos::fmax(
          (h2osoi_liq_so + firrig * (h2osoi_liq_sat - h2osoi_liq_so)) -
              col.snowsoil.h2osoi_liq_soi(c, j),
          0.0);
      rate = rate + deficit / (static_cast<Real>(dtime) * nsteps);
    }
  }
  crop.irrig_rate(p) = rate;
}

/// The irrigation one crop patch applies this step: irrig_rate while steps
/// remain. Returns the water added to the ground rain (ELM's
/// qflx_real_irrig; 0 when irrigate is off) and stores the patch fluxes.
// ELM: CanopyHydrologyMod :: CanopyHydrology (irrigation block, tw_irr = .false.)
KOKKOS_INLINE_FUNCTION
Real IrrigationApplyPatch(const int p, const NaturalPatchData &patch,
                          const CropPatchData &crop, const bool irrigate,
                          const Real f_surf, const Real f_grd) {
  Real qflx_irrig = 0.0;
  if (crop.n_irrig_steps_left(p) > 0) {
    qflx_irrig = crop.irrig_rate(p);
    crop.n_irrig_steps_left(p) -= 1;
  }
  patch.qflx_irrig_patch(p) = qflx_irrig;
  Real surf = 0.0, grnd = 0.0;
  if (irrigate) {
    surf = f_surf * qflx_irrig;
    grnd = f_grd * qflx_irrig;
  }
  const Real real = surf + grnd;
  patch.qflx_surf_irrig_patch(p) = surf;
  patch.qflx_grnd_irrig_patch(p) = grnd;
  patch.qflx_real_irrig_patch(p) = real;
  return real;
}

} // namespace KELM

#endif // KELM_IRRIGATION_IMPL_H
