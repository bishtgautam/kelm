! Fortran preprocessor macros for kELM library.
! Include with: #include "finclude/kELMFortranMacros.h"

#define kELMCallA(func) \
  call func ;\
  if (status /= KELM_SUCCESS) call kELMError(mpi_rank, __LINE__, status)
