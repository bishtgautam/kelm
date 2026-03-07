#ifndef ELMXX_MACROS_H
#define ELMXX_MACROS_H

/// @file ELMxxMacros.h
/// Error-checking macro for ELMxx C API calls.

#include <stdio.h>
#include <stdlib.h>

/// Call an ELMxx function and abort on failure.
///
/// Usage (C/C++):
///   ELMxxCall(ELMxxCreate(nc, np, &state, &ierr), &ierr);
#define ELMxxCall(func, ierr_ptr)                                              \
  do {                                                                         \
    func;                                                                      \
    if (*(ierr_ptr) != ELMXX_SUCCESS) {                                        \
      fprintf(stderr, "ELMxxCall failed at %s:%d  (error code %d)\n",          \
              __FILE__, __LINE__, (int)*(ierr_ptr));                            \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)

#endif /* ELMXX_MACROS_H */
