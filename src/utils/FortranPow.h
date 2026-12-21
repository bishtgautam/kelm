#ifndef KELM_UTILS_FORTRAN_POW_H
#define KELM_UTILS_FORTRAN_POW_H

#include <Kokkos_Core.hpp>

// kELM-only: Fortran's integer powers, rounded as gfortran rounds them.
// gfortran evaluates x**3 as (x*x)*x and x**4 as (x*x)*(x*x), as one factor
// of the expression. Writing a*x*x*x*x instead multiplies left to right and
// rounds differently, an ULP that is enough to flip a t_grnd < tfrz branch.
namespace KELM {

KOKKOS_INLINE_FUNCTION double ElmPow3(const double x) { return (x * x) * x; }

KOKKOS_INLINE_FUNCTION double ElmPow4(const double x) {
  const double x2 = x * x;
  return x2 * x2;
}

} // namespace KELM

#endif
