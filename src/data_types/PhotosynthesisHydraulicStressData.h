#ifndef KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_DATA_H
#define KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_DATA_H

#include "main/Constants.h"
#include "utils/DataTypes.h"
#include "utils/KokkosViewMacros.h"

namespace KELM {

/// What plant hydraulics (ELM: use_hydrstress) adds to a patch. Allocated by
/// kELMSetUseHydrStress only, so without it neither memory nor the restart
/// file changes. Embedded as member `phs` of NaturalPatchData, so it goes
/// with the soil surface when crop is swapped in.
///
/// vegwp changes only where CanopyFluxes runs, so a leafless patch, or one of
/// zero area under transient land use, keeps its value, as in ELM.
struct PhsPatchData {
  DECLARE_DEVICE_VIEW(2DReal, vegwp)        // ELM: canopystate_vars%vegwp_patch — water potential: sunlit, shaded leaf, xylem, root [mm] (P, NVEGWCS)
  DECLARE_DEVICE_VIEW(2DReal, k_soil_root)  // ELM: soilstate_vars%k_soil_root_patch — soil-to-root conductance [1/s] (P, NLEVSOI)
  DECLARE_DEVICE_VIEW(2DReal, kmax)         // ELM: params_inst%kmax — plant segment maximum conductance [1/s] (P, NVEGWCS)
  DECLARE_DEVICE_VIEW(2DReal, psi50)        // ELM: params_inst%psi50 — potential at 50% loss of conductance [mm] (P, NVEGWCS)
  DECLARE_DEVICE_VIEW(2DReal, ck)           // ELM: params_inst%ck — vulnerability curve shape [-] (P, NVEGWCS)
  DECLARE_DEVICE_VIEW(1DReal, krmax)        // ELM: params_inst%krmax — root segment maximum conductance [1/s]
  DECLARE_DEVICE_VIEW(1DReal, froot_leaf)   // ELM: veg_vp%froot_leaf — new fine root C per new leaf C [gC/gC]

  void Allocate(int n) {
    ALLOCATE_DEVICE_VIEW(vegwp,       Array2DReal, n, NVEGWCS)
    ALLOCATE_DEVICE_VIEW(k_soil_root, Array2DReal, n, NLEVSOI)
    ALLOCATE_DEVICE_VIEW(kmax,        Array2DReal, n, NVEGWCS)
    ALLOCATE_DEVICE_VIEW(psi50,       Array2DReal, n, NVEGWCS)
    ALLOCATE_DEVICE_VIEW(ck,          Array2DReal, n, NVEGWCS)
    ALLOCATE_DEVICE_VIEW(krmax,       Array1DReal, n)
    ALLOCATE_DEVICE_VIEW(froot_leaf,  Array1DReal, n)
  }
};

/// What it adds to a column: the last soil water solve's profiles, which the
/// next step's canopy and root sink read before the solve runs again.
struct PhsColumnData {
  DECLARE_DEVICE_VIEW(2DReal, smp_l)  // ELM: soilstate_vars%smp_l_col — matric potential [mm] (C, NLEVGRND)
  DECLARE_DEVICE_VIEW(2DReal, hk_l)   // ELM: soilstate_vars%hk_l_col — hydraulic conductivity [mm/s] (C, NLEVGRND)

  void Allocate(int n) {
    ALLOCATE_DEVICE_VIEW(smp_l, Array2DReal, n, NLEVGRND)
    ALLOCATE_DEVICE_VIEW(hk_l,  Array2DReal, n, NLEVGRND)
  }
};

} // namespace KELM

#endif // KELM_PHOTOSYNTHESIS_HYDRAULIC_STRESS_DATA_H
