/// @file Restart.cpp
/// Restart field registry: every piece of persistent state, by name, with a
/// copy-in/copy-out C API the Fortran restart writer iterates generically.
///
/// Design (plan, Stage 6, 2026-10-04): write ALL persistent state, not a
/// curated list, and let the 10-day vs 5+5-day bit-for-bit test prove
/// nothing is missing. The static part of the list -- every device view in
/// the state containers -- is generated from their headers by
/// tools/gen_restart_registry.py into RestartRegistry.inc, and a CTest fails
/// if the two drift. The active history accumulators are appended at query
/// time, so a mid-month restart reproduces that month's h0.
///
/// Every accessor resolves the view through the model at CALL time, never a
/// stored handle: some containers (shared, lakeState, lakeCol) are
/// reallocated after ELMxxCreate, and a captured View would keep pointing at
/// the old allocation.
///
/// Data crosses as a flat host double buffer in row-major order
/// (buf[i*n2 + j] = v(i, j)), independent of the views' memory layout.
/// Integers cross as doubles, which is exact for I4.

#include "ELMxx.h"
#include "main/ELMImpl.h"
#include "utils/Validation.h"

#include <Kokkos_Core.hpp>

#include <cstring>
#include <functional>
#include <string>
#include <type_traits>
#include <vector>

// The opaque C handle's concrete type, as every translation unit spells it
// (ELMxx.cpp, History.cpp).
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

namespace {

using ELMXX::Real;

struct RestartField {
  std::string name;
  int kind = ELMXX_RESTART_KIND_TOPO; // ELMxxRestartKind: what the leading index runs over
  // n1, n2 (n2 = 0 for rank 1); both 0 when the view is not allocated.
  std::function<void(_p_ELMxx &, int &, int &)> extents;
  std::function<void(_p_ELMxx &, double *)> get;
  std::function<void(_p_ELMxx &, const double *)> set;
};

template <class V> void Extents(const V &v, int &n1, int &n2) {
  if (v.data() == nullptr || v.size() == 0) { n1 = 0; n2 = 0; return; }
  n1 = static_cast<int>(v.extent(0));
  n2 = (V::rank == 2) ? static_cast<int>(v.extent(1)) : 0;
}

template <class V> void CopyOut(const V &v, double *buf) {
  if (v.data() == nullptr || v.size() == 0) return;
  auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), v);
  if constexpr (V::rank == 1) {
    for (size_t i = 0; i < h.extent(0); ++i) buf[i] = static_cast<double>(h(i));
  } else {
    const size_t n2 = h.extent(1);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j) buf[i * n2 + j] = static_cast<double>(h(i, j));
  }
}

template <class V> void CopyIn(const V &v, const double *buf) {
  if (v.data() == nullptr || v.size() == 0) return;
  using T = typename V::non_const_value_type;
  auto h = Kokkos::create_mirror_view(Kokkos::HostSpace(), v);
  if constexpr (V::rank == 1) {
    for (size_t i = 0; i < h.extent(0); ++i) h(i) = static_cast<T>(buf[i]);
  } else {
    const size_t n2 = h.extent(1);
    for (size_t i = 0; i < h.extent(0); ++i)
      for (size_t j = 0; j < n2; ++j) h(i, j) = static_cast<T>(buf[i * n2 + j]);
  }
  Kokkos::deep_copy(v, h);
}

/// One field from an accessor `f(elm) -> View&`.
template <class F> RestartField Make(const char *name, int kind, F f) {
  using V = std::decay_t<decltype(f(std::declval<_p_ELMxx &>()))>;
  static_assert(V::rank == 1 || V::rank == 2,
                "restart registry handles rank-1 and rank-2 views only");
  RestartField r;
  r.name = name;
  r.kind = kind;
  r.extents = [f](_p_ELMxx &e, int &n1, int &n2) { Extents(f(e), n1, n2); };
  r.get = [f](_p_ELMxx &e, double *buf) { CopyOut(f(e), buf); };
  r.set = [f](_p_ELMxx &e, const double *buf) { CopyIn(f(e), buf); };
  return r;
}

const std::vector<RestartField> &StaticFields() {
  static const std::vector<RestartField> fields = [] {
    std::vector<RestartField> v;
#define ELMXX_RESTART_FIELD(NAME, PATH, KIND)                                  \
  v.push_back(Make(NAME, ELMXX_RESTART_KIND_##KIND,                            \
                   [](_p_ELMxx &e) -> auto & { return e.PATH; }));
#include "RestartRegistry.inc"
#undef ELMXX_RESTART_FIELD
    return v;
  }();
  return fields;
}

/// The full list for this model right now is the static containers, then one
/// "hist:<NAME>" accumulator per active history field, in activation order.
/// Field indices run over that list; it is never materialized (a copy of the
/// static part per call made every lookup O(registry), and the per-step
/// urban trace makes hundreds of lookups a step).
int FieldCount(_p_ELMxx &elm) {
  return static_cast<int>(StaticFields().size() + elm.hist.active.size());
}

/// The h-th active history accumulator as a registry field.
RestartField HistField(_p_ELMxx &elm, size_t h) {
  const size_t k = elm.hist.active[h];
  RestartField r;
  r.name = "hist:" + elm.hist.masterlist[k].name;
  r.kind = ELMXX_RESTART_KIND_CELL;
  // A multi-level accumulator is the rank-2 (cell, level) hbuf2d.
  if (elm.hist.masterlist[k].nlev > 0) {
    r.extents = [k](_p_ELMxx &e, int &n1, int &n2) {
      Extents(e.hist.masterlist[k].hbuf2d, n1, n2);
    };
    r.get = [k](_p_ELMxx &e, double *buf) { CopyOut(e.hist.masterlist[k].hbuf2d, buf); };
    r.set = [k](_p_ELMxx &e, const double *buf) { CopyIn(e.hist.masterlist[k].hbuf2d, buf); };
    return r;
  }
  r.extents = [k](_p_ELMxx &e, int &n1, int &n2) {
    Extents(e.hist.masterlist[k].hbuf, n1, n2);
  };
  r.get = [k](_p_ELMxx &e, double *buf) { CopyOut(e.hist.masterlist[k].hbuf, buf); };
  r.set = [k](_p_ELMxx &e, const double *buf) { CopyIn(e.hist.masterlist[k].hbuf, buf); };
  return r;
}

/// Field i, or nullptr when out of range. A history accumulator is built into
/// `scratch`; a static field is returned in place.
const RestartField *FieldAt(_p_ELMxx &elm, int i, RestartField &scratch) {
  const auto &st = StaticFields();
  const int ns = static_cast<int>(st.size());
  if (i >= 0 && i < ns) return &st[i];
  const int h = i - ns;
  if (h >= 0 && h < static_cast<int>(elm.hist.active.size())) {
    scratch = HistField(elm, static_cast<size_t>(h));
    return &scratch;
  }
  return nullptr;
}

} // namespace

extern "C" {

void ELMxxRestartFieldCount(ELMxxType elm, int *count, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, count, status)) return;
  try {
    *count = FieldCount(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxRestartFieldInfo(ELMxxType elm, int i, char *name, int namelen,
                           int *n1, int *n2, int *kind, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, name, status)) return;
  if (n1 == nullptr || n2 == nullptr || kind == nullptr) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    f->extents(*elm, *n1, *n2);
    *kind = f->kind;
    if (namelen > 0) {
      std::strncpy(name, f->name.c_str(), namelen - 1);
      name[namelen - 1] = '\0';
    }
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxRestartFieldFind(ELMxxType elm, const char *name, int *index,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, index, status)) return;
  if (name == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  try {
    const auto &st = StaticFields();
    for (size_t k = 0; k < st.size(); ++k) {
      if (st[k].name == name) {
        *index = static_cast<int>(k);
        *status = ELMXX_SUCCESS;
        return;
      }
    }
    for (size_t h = 0; h < elm->hist.active.size(); ++h) {
      if ("hist:" + elm->hist.masterlist[elm->hist.active[h]].name == name) {
        *index = static_cast<int>(st.size() + h);
        *status = ELMXX_SUCCESS;
        return;
      }
    }
    *index = -1;
    *status = ELMXX_ERR_INVALID_ARGUMENT;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxRestartFieldGet(ELMxxType elm, int i, double *buf, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    int n1 = 0, n2 = 0;
    f->extents(*elm, n1, n2);
    if (length != n1 * (n2 > 0 ? n2 : 1)) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    f->get(*elm, buf);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxRestartFieldSet(ELMxxType elm, int i, const double *buf, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, buf, status)) return;
  try {
    RestartField scratch;
    const RestartField *f = FieldAt(*elm, i, scratch);
    if (f == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    int n1 = 0, n2 = 0;
    f->extents(*elm, n1, n2);
    if (length != n1 * (n2 > 0 ? n2 : 1)) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    f->set(*elm, buf);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

int ELMxxHistoryGetNacs(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return 0;
  }
  *status = ELMXX_SUCCESS;
  return elm->hist.nacs;
}

void ELMxxHistorySetNacs(ELMxxType elm, int nacs, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->hist.nacs = nacs;
  *status = ELMXX_SUCCESS;
}

} // extern "C"
