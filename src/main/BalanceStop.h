#ifndef KELM_BALANCE_STOP_H
#define KELM_BALANCE_STOP_H

#include <kELM.h>

namespace KELM {

struct _p_kELM;

/// After the step's balance checks: each error's largest value over the
/// active columns or patches of every surface, against ELM's warning and stop
/// limits. True when the run must stop (a stop limit exceeded, nstep > 2).
bool BalanceStop(_p_kELM &e, const kELMStepInputs &in);

} // namespace KELM

#endif // KELM_BALANCE_STOP_H
