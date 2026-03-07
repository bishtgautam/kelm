#ifndef ELMXX_VALIDATION_H
#define ELMXX_VALIDATION_H

#include "ELMxx.h"

/// Inline validation helpers to reduce boilerplate in C API setters/getters.
/// Follows URBANxx's UrbanValidation.h pattern.

namespace ELMXX {

/// Validate handle + status pointer.
static inline bool ValidateInputs(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

/// Validate handle + data pointer + status pointer.
static inline bool ValidateInputsWithData(ELMxxType elm, const void *data,
                                          ELMxxErrorCode *status) {
  if (elm == nullptr || data == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

/// Validate handle + data pointer + size array + status pointer.
static inline bool ValidateInputsWithSize(ELMxxType elm, const void *data,
                                          const int *size,
                                          ELMxxErrorCode *status) {
  if (elm == nullptr || data == nullptr || size == nullptr ||
      status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return false;
  }
  return true;
}

} // namespace ELMXX

#endif // ELMXX_VALIDATION_H
