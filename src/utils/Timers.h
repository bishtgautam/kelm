/// @file Timers.h
/// Timers for the C++ side of ELMxx.
///
/// ELMxx-only: ELM's timers are Fortran (perf_mod t_startf/t_stopf), and the
/// ELMxx Fortran driver keeps those names for each step (canflux, hbuf, ...),
/// so both models' timing files line up. These timers break those steps down
/// further, from inside the C++ that the Fortran timer can only see as one
/// call.
///
/// Inside E3SM they go through Pacer (share/pacer), in its integrated mode:
/// GPTL is the driver's, so the timers carry the component's "l:" prefix and
/// land in the same e3sm_timing files as ELM's. Outside E3SM (the standalone
/// tests and drivers) there is no Pacer and every call is a no-op.
///
/// A timer is active when its level is at most the level given to
/// TimersInitialize, and never before that call. Level 0 (the namelist
/// default) leaves them all off, so a production run pays one integer compare
/// per timer. Every active timer fences Kokkos on start and stop: kernels
/// launch asynchronously on a GPU, and without the fence a timer measures the
/// launch, not the kernel.
///
/// Levels:
///   1  the launches and phases inside one Fortran-timed step
///   2  finer pieces (per history field group, per surface, ...)
///
/// Use the scoped form, which stops on every exit from the scope:
///
///   void ComputeCanopyFluxes(...) {
///     ELMXX_TIMER("ELMxx::CanopyFluxes::Patch", 1);
///     Kokkos::parallel_for(...);
///   }

#pragma once

#include <mpi.h>

namespace ELMXX {

/// Turn the timers on at the given level (0 leaves them off). Call once,
/// after the host model has initialised GPTL. Returns false if the timers
/// could not be turned on (no Pacer in this build, or GPTL not initialised);
/// ELMxx then runs untimed.
bool TimersInitialize(MPI_Comm comm, int level);

/// Turn the timers off. Safe to call when they were never on.
void TimersFinalize();

/// True when a timer at this level would run.
bool TimerActive(int level);

void TimerStart(const char *name, int level);
void TimerStop(const char *name, int level);

/// Starts on construction, stops on destruction. The name must outlive the
/// object: pass a string literal.
class ScopedTimer {
public:
  ScopedTimer(const char *name, int level) : name_(name), level_(level) {
    TimerStart(name_, level_);
  }
  ~ScopedTimer() { TimerStop(name_, level_); }
  ScopedTimer(const ScopedTimer &) = delete;
  ScopedTimer &operator=(const ScopedTimer &) = delete;

private:
  const char *name_;
  int level_;
};

} // namespace ELMXX

#define ELMXX_TIMER_CAT2(a, b) a##b
#define ELMXX_TIMER_CAT(a, b) ELMXX_TIMER_CAT2(a, b)
/// Time the rest of the enclosing scope.
#define ELMXX_TIMER(name, level) \
  ::ELMXX::ScopedTimer ELMXX_TIMER_CAT(elmxxScopedTimer_, __LINE__)(name, level)
