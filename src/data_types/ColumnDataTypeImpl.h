#ifndef KELM_COLUMN_DATA_TYPE_IMPL_H
#define KELM_COLUMN_DATA_TYPE_IMPL_H

/// @file ColumnDataTypeImpl.h
/// Summary routines of ELM's ColumnDataType that BGC calls mid-step,
/// kELM BGC plan B4 group (g).

#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Litter and soil respiration totals. Under CTC, pools 1-3 are litter, 4 is
/// CWD and 5-8 are soil (ELM pool numbers, as cascade_donor_pool holds them).
// ELM: ColumnDataType :: col_cf_summary_for_ch4 (one column)
KOKKOS_INLINE_FUNCTION
void ColCfSummaryForCh4Column(int c, int nlevdecomp, int ntrans, const DecompCascadeCon &con,
                              const Array1DReal &dzsoi_decomp, const ColCarbonFlux &cf) {
  cf.somhr(c) = 0.0;
  cf.lithr(c) = 0.0;
  for (int k = 0; k < ntrans; ++k) cf.decomp_cascade_hr(c, k) = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) cf.hr_vr(c, j) = 0.0;
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j)
      cf.decomp_cascade_hr(c, k) = cf.decomp_cascade_hr(c, k) + cf.decomp_cascade_hr_vr(c, j, k) * dzsoi_decomp(j);
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k];
    if (d <= 3 || con.is_cwd[d]) cf.lithr(c) = cf.lithr(c) + cf.decomp_cascade_hr(c, k);
  }
  for (int k = 0; k < ntrans; ++k) {
    const int d = con.cascade_donor_pool[k];
    if (d >= 5) cf.somhr(c) = cf.somhr(c) + cf.decomp_cascade_hr(c, k);
  }
  for (int k = 0; k < ntrans; ++k)
    for (int j = 0; j < nlevdecomp; ++j) cf.hr_vr(c, j) = cf.hr_vr(c, j) + cf.decomp_cascade_hr_vr(c, j, k);
}

}  // namespace KELM

#endif
