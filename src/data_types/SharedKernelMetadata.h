#ifndef ELMXX_SHARED_KERNEL_METADATA_H
#define ELMXX_SHARED_KERNEL_METADATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

/// The natural surface's kernel metadata: cell-level forcing (shared with the
/// urban surface, which indexes it by cell), the natural active filters and
/// the natural column kernels' scratch. The urban surface has its own
/// filters and scratch (urbanAux).
struct SharedKernelMetadata {
  int numTopounits = 0;
  int numGridcells = 0;
  int numFilterNoLakeC = 0;
  int numFilterNoLakeP = 0;
  int numFilterHydrologyC = 0;

  DECLARE_DEVICE_VIEW(1DR8, forc_rain) // ELM: top_af%rain
  DECLARE_DEVICE_VIEW(1DR8, forc_snow) // ELM: top_af%snow
  DECLARE_DEVICE_VIEW(1DR8, qflx_floodg) // ELM: atm2lnd_vars%forc_flood_grc
  DECLARE_DEVICE_VIEW(1DR8, fover) // ELM: soilhydrology_vars%fover

  DECLARE_DEVICE_VIEW(1DI4, filter_nolakec) // ELM: filter%nolakec
  DECLARE_DEVICE_VIEW(1DI4, filter_nolakep) // ELM: filter%nolakep
  DECLARE_DEVICE_VIEW(1DI4, filter_hydrologyc) // ELM: filter%hydrologyc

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
                       int num_filter_hydrologyc)
      : numTopounits(num_topounits),
        numGridcells(num_gridcells),
        numFilterNoLakeC(num_filter_nolakec),
        numFilterNoLakeP(num_filter_nolakep),
        numFilterHydrologyC(num_filter_hydrologyc) {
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
  }

  /// Allocate kernel-internal temporaries for the given column count.
  /// Called once when shared kernels are first configured.
  void EnsureKernelTemporaries(int numCols) {
    if (fact_out.extent(0) == 0 && numCols > 0) {
      ALLOCATE_DEVICE_VIEW_UNINIT(t_grnd0,          Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(tinc,             Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(egsmax,           Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(topsoil_evap_tot, Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(egirat,           Array1DR8, numCols)
      ALLOCATE_DEVICE_VIEW_UNINIT(fact_out, Array2DR8, numCols, NLEVTOT_P1)
      ALLOCATE_DEVICE_VIEW_UNINIT(fn_out,   Array2DR8, numCols, NLEVTOT_P1)
    }
  }
};

} // namespace ELMXX

#endif // ELMXX_SHARED_KERNEL_METADATA_H
