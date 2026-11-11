#ifndef KELM_MACROS_H
#define KELM_MACROS_H

/// @file kELMMacros.h
/// Error-checking macro for kELM C API calls.

#include <stdio.h>
#include <stdlib.h>

/// Call an kELM function and abort on failure.
///
/// Usage (C/C++):
///   kELMCall(kELMCreate(nc, np, &state, &ierr), &ierr);
#define kELMCall(func, ierr_ptr)                                              \
  do {                                                                         \
    func;                                                                      \
    if (*(ierr_ptr) != KELM_SUCCESS) {                                        \
      fprintf(stderr, "kELMCall failed at %s:%d  (error code %d)\n",          \
              __FILE__, __LINE__, (int)*(ierr_ptr));                            \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)

#endif /* KELM_MACROS_H */
