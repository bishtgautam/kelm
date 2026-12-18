#ifndef KELM_ANNUAL_UPDATE_IMPL_H
#define KELM_ANNUAL_UPDATE_IMPL_H

/// @file AnnualUpdateImpl.h
/// The once-a-year rollover of the running sums (ELM AnnualUpdateMod),
/// kELM BGC plan B4 group (i).

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Column c with patches k0 .. k0+np-1. ELM tests the first soil column's
/// counter for the whole clump; every column's counter advances by dt each
/// step, so testing column c's own is the same decision.
// ELM: AnnualUpdateMod :: AnnualUpdate (one column)
KOKKOS_INLINE_FUNCTION
void AnnualUpdateColumn(int c, int k0, int np, const BgcPatchData &pat, const BgcColumnData &col,
                        const Array1DReal &wtcol, double dt, double dayspyr) {
  const CNStateColumn &cc = col.cnstate;
  const CNStatePatch &cp = pat.cnstate;
  constexpr double secspday = 86400.0;  // ELM: elm_varcon secspday
  cc.annsum_counter(c) = cc.annsum_counter(c) + dt;
  if (cc.annsum_counter(c) >= dayspyr * secspday) {
    for (int p = k0; p < k0 + np; ++p) {
      cp.annsum_potential_gpp(p) = cp.tempsum_potential_gpp(p);
      cp.tempsum_potential_gpp(p) = 0.0;
      cp.annmax_retransn(p) = cp.tempmax_retransn(p);
      cp.tempmax_retransn(p) = 0.0;
      cp.annmax_retransp(p) = cp.tempmax_retransp(p);
      cp.tempmax_retransp(p) = 0.0;
      cp.annavg_t2m(p) = cp.tempavg_t2m(p);
      cp.tempavg_t2m(p) = 0.0;
      pat.cf.annsum_npp(p) = pat.cf.tempsum_npp(p) * dt;
      pat.cf.tempsum_npp(p) = 0.0;
    }
    // subgridAveMod :: p2c_1d_filter
    double a = 0.0;
    for (int p = k0; p < k0 + np; ++p)
      if (wtcol(p) > 0) a = a + pat.cf.annsum_npp(p) * wtcol(p);
    col.cf.annsum_npp(c) = a;
    double t = 0.0;
    for (int p = k0; p < k0 + np; ++p)
      if (wtcol(p) > 0) t = t + cp.annavg_t2m(p) * wtcol(p);
    cc.annavg_t2m(c) = t;
  }
  if (cc.annsum_counter(c) >= dayspyr * secspday) cc.annsum_counter(c) = 0.0;
}

}  // namespace KELM

#endif
