/// @file ELMxx.cpp
/// C API implementation for the ELMxx library.

#include "ELMxx.h"
#include "private/DataTypes.h"
#include "private/ELMStateImpl.h"

// The public opaque handle points to the internal implementation struct.
struct _p_ELMState : public ELMXX::_p_ELMState {
  using ELMXX::_p_ELMState::_p_ELMState;
};

extern "C" {

void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
                 ELMxxState *state, ELMxxErrorCode *status) {
  if (state == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numNaturalColumns <= 0 || numNaturalPatches <= 0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    *state = new _p_ELMState(numNaturalColumns, numNaturalPatches);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxDestroy(ELMxxState *state, ELMxxErrorCode *status) {
  if (state == nullptr || *state == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    delete *state;
    *state = nullptr;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

} // extern "C"
