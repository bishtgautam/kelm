#ifndef KELM_PHOSPHORUS_DYNAMICS_IMPL_H
#define KELM_PHOSPHORUS_DYNAMICS_IMPL_H

/// @file PhosphorusDynamicsImpl.h
/// Phosphorus deposition (ELM PhosphorusDynamicsMod; nu_com = 'RD', so
/// no weathering or biochemical mineralization) (kELM BGC plan, B4 group (a)). Scalar
/// KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by test_bgc_val
/// (boundaries bgc_s0 -> bgc_s1).

#include "main/Constants.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// Phosphorus deposition onto one column (every column, not only soil).
// ELM: PhosphorusDynamicsMod :: PhosphorusDeposition
KOKKOS_INLINE_FUNCTION
double PhosphorusDepositionColumn(double forc_pdep) { return forc_pdep; }

}  // namespace KELM

#endif
