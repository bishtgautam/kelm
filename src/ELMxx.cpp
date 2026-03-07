/// @file ELMxx.cpp
/// C API implementation for the ELMxx library.

#include "ELMxx.h"
#include "private/DataTypes.h"
#include "private/ELMImpl.h"
#include "private/GetViewHelpers.h"
#include "private/SetViewHelpers.h"
#include "private/Validation.h"

// The public opaque handle points to the internal implementation struct.
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

extern "C" {

void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
                 ELMxxType *elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numNaturalColumns <= 0 || numNaturalPatches <= 0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    *elm = new _p_ELMxx(numNaturalColumns, numNaturalPatches);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxDestroy(ELMxxType *elm, ELMxxErrorCode *status) {
  if (elm == nullptr || *elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    delete *elm;
    *elm = nullptr;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // extern "C"
