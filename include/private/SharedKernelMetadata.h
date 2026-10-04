#ifndef ELMXX_SHARED_KERNEL_METADATA_H
#define ELMXX_SHARED_KERNEL_METADATA_H

#include "private/Constants.h"
#include "private/DataTypes.h"
#include "private/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// Shared metadata used by surface-specific wrappers for common kernels.
///
/// This struct owns cross-level forcing and active filter arrays that do not
/// belong to a single surface-specific persistent state struct. It is intended
/// to live on `_p_ELMxx` and replace the metadata currently hidden inside the
/// standalone kernel workspaces.
struct SharedKernelMetadata {
  int numTopounits = 0;
  int numGridcells = 0;
  int numFilterNoLakeC = 0;
  int numFilterNoLakeP = 0;
  int numFilterHydrologyC = 0;
  int numFilterUrbanC = 0;

  DECLARE_DEVICE_VIEW(1DR8, forc_rain) // ELM: top_af%rain
  DECLARE_DEVICE_VIEW(1DR8, forc_snow) // ELM: top_af%snow
  DECLARE_DEVICE_VIEW(1DR8, qflx_floodg) // ELM: atm2lnd_vars%forc_flood_grc
  DECLARE_DEVICE_VIEW(1DR8, fover) // ELM: soilhydrology_vars%fover

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec) // ELM: filter%nolakec
  DECLARE_DEVICE_VIEW(1DI4, filter_nolakep) // ELM: filter%nolakep
  DECLARE_DEVICE_VIEW(1DI4, filter_hydrologyc) // ELM: filter%hydrologyc
  DECLARE_DEVICE_VIEW(1DI4, filter_urbanc) // ELM: filter%urbanc

  // SoilFluxes landunit-level flag (set externally)
  DECLARE_DEVICE_VIEW(1DI4, urbpoi) // ELM: lun_pp%urbpoi

  // SoilFluxes internal temporaries (allocated per natural column count)
  DECLARE_DEVICE_VIEW(1DR8, t_grnd0) // ELM: SoilFluxes local t_grnd0
  DECLARE_DEVICE_VIEW(1DR8, tinc) // ELM: SoilFluxes local tinc
  DECLARE_DEVICE_VIEW(1DR8, egsmax) // ELM: SoilFluxes local egsmax
  DECLARE_DEVICE_VIEW(1DR8, topsoil_evap_tot) // ELM: SoilFluxes local topsoil_evap_tot
  DECLARE_DEVICE_VIEW(1DR8, egirat) // ELM: SoilFluxes local egirat

  // SoilTemperature temporaries (allocated per natural column count, P1 layers)
  DECLARE_DEVICE_VIEW(2DR8, fact_out) // ELM: col_es%fact
  DECLARE_DEVICE_VIEW(2DR8, fn_out) // ELM: SoilTemperature local fn

  SharedKernelMetadata() = default;

  SharedKernelMetadata(int num_topounits, int num_gridcells,
                       int num_filter_nolakec, int num_filter_nolakep,
                       int num_filter_hydrologyc, int num_filter_urbanc)
      : numTopounits(num_topounits),
        numGridcells(num_gridcells),
        numFilterNoLakeC(num_filter_nolakec),
        numFilterNoLakeP(num_filter_nolakep),
        numFilterHydrologyC(num_filter_hydrologyc),
        numFilterUrbanC(num_filter_urbanc) {
    if (num_topounits > 0) {
      ALLOCATE_DEVICE_VIEW_UNINIT(forc_rain, Array1DR8, num_topounits)
      ALLOCATE_DEVICE_VIEW_UNINIT(forc_snow, Array1DR8, num_topounits)
    }
    if (num_gridcells > 0) {
      ALLOCATE_DEVICE_VIEW_UNINIT(qflx_floodg, Array1DR8, num_gridcells)
      ALLOCATE_DEVICE_VIEW_UNINIT(fover, Array1DR8, num_gridcells)
    }
    if (num_filter_nolakec > 0)
      ALLOCATE_DEVICE_VIEW_UNINIT(filter_nolakec, Array1DI4, num_filter_nolakec)
    if (num_filter_nolakep > 0)
      ALLOCATE_DEVICE_VIEW_UNINIT(filter_nolakep, Array1DI4, num_filter_nolakep)
    if (num_filter_hydrologyc > 0)
      ALLOCATE_DEVICE_VIEW_UNINIT(filter_hydrologyc, Array1DI4, num_filter_hydrologyc)
    if (num_filter_urbanc > 0)
      ALLOCATE_DEVICE_VIEW_UNINIT(filter_urbanc, Array1DI4, num_filter_urbanc)
  }

  /// Allocate kernel-internal temporaries for the given column and landunit
  /// counts. Called once when shared kernels are first configured.
  void EnsureKernelTemporaries(int numCols, int numLandunits) {
    if (fact_out.extent(0) == 0 && numCols > 0) {
      ALLOCATE_DEVICE_VIEW_UNINIT(t_grnd0,          Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(tinc,             Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(egsmax,           Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(topsoil_evap_tot, Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(egirat,           Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(fact_out, Array2DR8, numCols, NLEVTOT_P1)
      ALLOCATE_DEVICE_VIEW_UNINIT(fn_out,   Array2DR8, numCols, NLEVTOT_P1)
    }
    if (urbpoi.extent(0) == 0 && numLandunits > 0) {
      ALLOCATE_DEVICE_VIEW_UNINIT(urbpoi, Array1DI4, numLandunits)
    }
  }
};

} // namespace ELMXX

#endif // ELMXX_SHARED_KERNEL_METADATA_H
