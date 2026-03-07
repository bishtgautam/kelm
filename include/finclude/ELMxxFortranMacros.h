! Fortran preprocessor macros for ELMxx library.
! Include with: #include "finclude/ELMxxFortranMacros.h"

#define ELMxxCallA(func) \
  call func ;\
  if (status /= ELMXX_SUCCESS) call ELMxxError(mpi_rank, __LINE__, status)
