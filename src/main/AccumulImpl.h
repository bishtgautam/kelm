/// @file AccumulImpl.h
/// ELM's running-mean accumulator: accumulMod :: update_accum_field_sl,
/// accum_type 'runmean' (B7a), for the BGC accumulators -- the topounit
/// 10- and 60-day precipitation means (PREC10D, PREC60D) that phenology and
/// fire read. extract_accum_field returns the value as is.
///
///   accper = min(nstep, period);  val = ((accper-1)*val + field)/accper
///
/// with period in steps (ELM's accum_period -N days -> N*86400/dtime).
/// ELM's driver updates the accumulators only when nstep > 0 (elm_driver,
/// "Update accumulators"); at nstep 0 this returns val unchanged.
#ifndef KELM_ACCUMUL_IMPL_H
#define KELM_ACCUMUL_IMPL_H

#include <Kokkos_Core.hpp>

namespace KELM {

// ELM: accumulMod :: update_accum_field_sl (runmean)
KOKKOS_INLINE_FUNCTION double RunMeanUpdate(double val, double field, int nstep, int period) {
  if (nstep <= 0) return val;  // ELM: elm_driver skips UpdateAccVars at nstep 0
  const int accper = (nstep < period) ? nstep : period;
  return ((accper - 1) * val + field) / accper;
}

} // namespace KELM

#endif // KELM_ACCUMUL_IMPL_H
