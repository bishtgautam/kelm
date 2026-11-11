#ifndef KELM_VALIDATION_H
#define KELM_VALIDATION_H

#include "kELM.h"

/// Inline validation helpers to reduce boilerplate in C API setters/getters.
/// Follows URBANxx's UrbanValidation.h pattern.

namespace KELM {

/// Validate handle + status pointer.
static inline bool ValidateInputs(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

/// Validate handle + data pointer + status pointer.
static inline bool ValidateInputsWithData(kELMType elm, const void *data,
                                          kELMErrorCode *status) {
  if (elm == nullptr || data == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

/// Validate handle + data pointer + size array + status pointer.
static inline bool ValidateInputsWithSize(kELMType elm, const void *data,
                                          const int *size,
                                          kELMErrorCode *status) {
  if (elm == nullptr || data == nullptr || size == nullptr ||
      status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

} // namespace KELM

#endif // KELM_VALIDATION_H
