/// Natural-column SnowWater orchestration.

#include "main/ELMImpl.h"
#include "main/ColumnSurface.h"
#include "biogeophys/SnowHydrologyImpl.h"

#include <Kokkos_Core.hpp>

namespace KELM {
// ELM: SnowHydrologyMod :: SnowWater (driver)
void ComputeSnowWater(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime) {
  const auto col = s.col;
  const auto patch = s.patch;
  const int nc = s.nc;
  const int np = s.np;

  Kokkos::parallel_for("SnowWater_zero_column_fluxes", nc,
      KOKKOS_LAMBDA(const int c) {
        col.snowsoil.qflx_sub_snow(c) = 0.0;
        col.snowsoil.qflx_dew_snow(c) = 0.0;
        col.snowsoil.qflx_dew_grnd(c) = 0.0;
        col.snowsoil.qflx_evap_grnd_col(c) = 0.0;
      });
  Kokkos::fence();

  Kokkos::parallel_for("SnowWater_patch_to_column_fluxes", np,
      KOKKOS_LAMBDA(const int p0) {
        // One writer per column, in patch order (see SoilFluxesNatural).
        const int c = patch.patch_column(p0);
        if (p0 > 0 && patch.patch_column(p0 - 1) == c) return;
        Real sub_snow = 0.0, dew_snow = 0.0, dew_grnd = 0.0, evap_grnd = 0.0;
        for (int p = p0; p < np && patch.patch_column(p) == c; ++p) {
          const Real wt = patch.wtcol(p);
          sub_snow += patch.qflx_sub_snow(p) * wt;
          dew_snow += patch.qflx_dew_snow(p) * wt;
          dew_grnd += patch.qflx_dew_grnd(p) * wt;
          evap_grnd += patch.qflx_evap_grnd(p) * wt;
        }
        Kokkos::atomic_add(&col.snowsoil.qflx_sub_snow(c), sub_snow);
        Kokkos::atomic_add(&col.snowsoil.qflx_dew_snow(c), dew_snow);
        Kokkos::atomic_add(&col.snowsoil.qflx_dew_grnd(c), dew_grnd);
        Kokkos::atomic_add(&col.snowsoil.qflx_evap_grnd_col(c), evap_grnd);
      });
  Kokkos::fence();

  Kokkos::parallel_for("SnowWater", nc, KOKKOS_LAMBDA(const int c) {
    SnowWaterColumn(c, col.snowsoil, dtime);
  });
  Kokkos::fence();

  // Aerosol deposition into the top snow layer. ELM calls AerosolFluxes from
  // inside SnowWater (SnowHydrologyMod.F90:439), after the layer water update,
  // so the deposition lands on the layer SNICAR will see this step.
  const bool modal_aer = elm.modalAer;
  Kokkos::parallel_for("AerosolFluxes", nc, KOKKOS_LAMBDA(const int c) {
        AerosolFluxesColumn(c, col.snowsoil, modal_aer, dtime);
      });
  Kokkos::fence();
}

// ELM: SnowHydrologyMod :: SnowCompaction (driver)
void ComputeSnowCompaction(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime) {
  const auto col = s.col;
  Kokkos::parallel_for("SnowCompaction", s.nc,
      KOKKOS_LAMBDA(const int c) {
        SnowCompactionColumn(c, col.snowsoil, dtime,
                             /*soil=*/col.lun_itype(c) != ISTICE);
      });
  Kokkos::fence();
}

// ELM: SnowHydrologyMod :: CombineSnowLayers + DivideSnowLayers (driver)
void ComputeSnowLayers(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime) {
  const auto col = s.col;
  const bool modal_aer = elm.modalAer;
  Kokkos::parallel_for("SnowLayerCombineDivide", s.nc,
      KOKKOS_LAMBDA(const int c) {
        CombineSnowLayersColumn(c, col.snowsoil, dtime,
                                /*glacier=*/col.lun_itype(c) == ISTICE);
        DivideSnowLayersColumn(c, col.snowsoil, modal_aer);
        AerosolMassesCappingColumn(c, col.snowsoil, col.qflx_snwcp_ice_col(c), dtime);
      });
  Kokkos::fence();
}
} // namespace KELM
