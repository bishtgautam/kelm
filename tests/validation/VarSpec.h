/// @file VarSpec.h
/// Table-driven variable specs and helpers for data-driven validation tests.
///
/// Defines lightweight structs that pair a DiagnosticReader variable name with
/// its C-API setter/getter function pointer. Combined with set_*() and
/// compare_*() free functions, this eliminates the per-variable ceremony
/// (extract → set/get → assert) that dominates validation test files.

#ifndef KELM_VARSPEC_H
#define KELM_VARSPEC_H

#include "utils/DiagnosticReader.h"
#include "kELM.h"
#include "TestUtils.h"
#include <gtest/gtest.h>
#include <initializer_list>
#include <map>
#include <string>
#include <vector>

namespace kelm {

// ── Function-pointer type aliases ──────────────────────────────────────

/// 1D double setter: (elm, values, length, status)
using Setter1D = void (*)(kELMType, const double *, int, kELMErrorCode *);

/// 2D double setter: (elm, values, size[2], status)
using Setter2D = void (*)(kELMType, const double *, const int[2],
                          kELMErrorCode *);

/// 1D int setter: (elm, values, length, status)
using SetterInt = void (*)(kELMType, const int *, int, kELMErrorCode *);

/// 1D double getter: (elm, values, length, status)
using Getter1D = void (*)(kELMType, double *, int, kELMErrorCode *);

/// 2D double getter: (elm, values, size[2], status)
using Getter2D = void (*)(kELMType, double *, const int[2],
                          kELMErrorCode *);

/// 1D int getter: (elm, values, length, status)
using GetterInt = void (*)(kELMType, int *, int, kELMErrorCode *);

// ── Spec structs ───────────────────────────────────────────────────────

/// Pairs a diagnostic-reader variable name with a 1D double setter/getter.
struct Var1D {
  const char *name;
  Setter1D setter;
};

/// Pairs a diagnostic-reader variable name with a 2D double setter/getter.
struct Var2D {
  const char *name;
  Setter2D setter;
};

/// Pairs a diagnostic-reader variable name with a 1D int setter.
struct VarInt {
  const char *name;
  SetterInt setter;
};

/// Pairs a diagnostic-reader variable name with a 1D double getter.
struct Out1D {
  const char *name;
  Getter1D getter;
};

/// Pairs a diagnostic-reader variable name with a 2D double getter.
struct Out2D {
  const char *name;
  Getter2D getter;
};

/// Pairs a diagnostic-reader variable name with a 1D int getter.
struct OutInt {
  const char *name;
  GetterInt getter;
};

// ── Type alias for DiagnosticReader record maps ────────────────────────

using RecordMap = std::map<std::string, const DiagRecord *>;

} // namespace kelm

#endif // KELM_VARSPEC_H
