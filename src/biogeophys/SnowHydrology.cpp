/// Natural-column SnowWater orchestration.

#include "main/ELMImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {
// ELM: SnowHydrologyMod :: SnowWater (driver)
void ComputeSnowWater(_p_ELMxx &elm, const Real dtime) {
  const auto col = elm.naturalCol;
  const auto patch = elm.naturalPatch;
  const int nc = elm.numNaturalColumns;
  const int np = elm.numNaturalPatches;

  Kokkos::parallel_for("SnowWater_zero_column_fluxes", nc,
      KOKKOS_LAMBDA(const int c) {
        col.snowsoil.qflx_sub_snow(c) = 0.0;
        col.snowsoil.qflx_dew_snow(c) = 0.0;
        col.snowsoil.qflx_dew_grnd(c) = 0.0;
        col.snowsoil.qflx_evap_grnd_col(c) = 0.0;
      });
  Kokkos::fence();

  Kokkos::parallel_for("SnowWater_patch_to_column_fluxes", np,
      KOKKOS_LAMBDA(const int p) {
        const int c = patch.patch_column(p);
        const Real wt = patch.wtcol(p);
        Kokkos::atomic_add(&col.snowsoil.qflx_sub_snow(c), patch.qflx_sub_snow(p) * wt);
        Kokkos::atomic_add(&col.snowsoil.qflx_dew_snow(c), patch.qflx_dew_snow(p) * wt);
        Kokkos::atomic_add(&col.snowsoil.qflx_dew_grnd(c), patch.qflx_dew_grnd(p) * wt);
        Kokkos::atomic_add(&col.snowsoil.qflx_evap_grnd_col(c), patch.qflx_evap_grnd(p) * wt);
      });
  Kokkos::fence();

  Kokkos::parallel_for("SnowWater", nc, KOKKOS_LAMBDA(const int c) {
    SnowWaterColumn(c, col.snowsoil, dtime);
  });
  Kokkos::fence();

  // Aerosol deposition into the top snow layer. ELM calls AerosolFluxes from
  // inside SnowWater (SnowHydrologyMod.F90:439), after the layer water update,
  // so the deposition lands on the layer SNICAR will see this step.
  Kokkos::parallel_for("AerosolFluxes", nc, KOKKOS_LAMBDA(const int c) {
        AerosolFluxesColumn(c, col.snowsoil, dtime);
      });
  Kokkos::fence();
}

// ELM: SnowHydrologyMod :: SnowCompaction (driver)
void ComputeSnowCompaction(_p_ELMxx &elm, const Real dtime) {
  const auto col = elm.naturalCol;
  Kokkos::parallel_for("SnowCompaction", elm.numNaturalColumns,
      KOKKOS_LAMBDA(const int c) { SnowCompactionColumn(c, col.snowsoil, dtime); });
  Kokkos::fence();
}

// ELM: SnowHydrologyMod :: CombineSnowLayers + DivideSnowLayers (driver)
void ComputeSnowLayers(_p_ELMxx &elm, const Real dtime) {
  const auto col = elm.naturalCol;
  Kokkos::parallel_for("SnowLayerCombineDivide", elm.numNaturalColumns,
      KOKKOS_LAMBDA(const int c) {
        CombineSnowLayersColumn(c, col.snowsoil, dtime);
        DivideSnowLayersColumn(c, col.snowsoil);
      });
  Kokkos::fence();
}
} // namespace ELMXX
