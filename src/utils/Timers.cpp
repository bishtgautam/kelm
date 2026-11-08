/// @file Timers.cpp
/// ELMxx-only: see Timers.h.

#include "utils/Timers.h"

#ifdef ELMXX_HAVE_PACER
#include "Pacer.h"
#endif

#include <iostream>

namespace ELMXX {

namespace {
/// Highest active level; 0 until TimersInitialize turns the timers on.
int activeLevel = 0;
} // namespace

bool TimersInitialize(MPI_Comm comm, int level) {
  activeLevel = 0;
  if (level <= 0) return true;
#ifdef ELMXX_HAVE_PACER
  if (!Pacer::initialize(comm, Pacer::PACER_INTEGRATED)) {
    std::cerr << "[ELMxx] Pacer could not start; the C++ timers stay off.\n";
    return false;
  }
  Pacer::setTimingLevel(level);
  Pacer::enableAutoFence();
  activeLevel = level;
  return true;
#else
  (void)comm;
  return false;
#endif
}

void TimersFinalize() {
  // Pacer::finalize would also finalise GPTL, which belongs to the driver in
  // integrated mode: only stop timing here.
  activeLevel = 0;
}

bool TimerActive(int level) { return level >= 1 && level <= activeLevel; }

void TimerStart(const char *name, int level) {
  if (!TimerActive(level)) return;
#ifdef ELMXX_HAVE_PACER
  Pacer::start(name, level);
#else
  (void)name;
#endif
}

void TimerStop(const char *name, int level) {
  if (!TimerActive(level)) return;
#ifdef ELMXX_HAVE_PACER
  Pacer::stop(name, level);
#else
  (void)name;
#endif
}

} // namespace ELMXX

extern "C" {

int ELMxxTimersInitialize(int fcomm, int level) {
  const bool ok = ELMXX::TimersInitialize(MPI_Comm_f2c(fcomm), level);
  return (ok && ELMXX::TimerActive(1)) ? 1 : 0;
}

void ELMxxTimersFinalize(void) { ELMXX::TimersFinalize(); }

} // extern "C"
