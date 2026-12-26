#ifndef KELM_DYN_SUBGRID_DRIVER_H
#define KELM_DYN_SUBGRID_DRIVER_H

namespace KELM {

struct _p_kELM;

/// Start of the step: the weights of the clock month/day/tod, the flags and
/// copies that follow them, and the water flux of the change over dtime.
void DynSubgridBegin(_p_kELM &e, int month, int day, int tod, double dtime);

/// End of the step, after phenology and before SurfaceAlbedo: inactive
/// patches get their state back, and history its runoff.
void DynSubgridRestoreInactive(_p_kELM &e);

/// History.cpp: point QFLX_LIQ_DYNBAL and QRUNOFF at the transient fields.
void HistoryEnableDynPft(_p_kELM &e);

/// BgcHistory.cpp: register the BGC fields only transient land use fills.
void RegisterBgcHistoryDynPft(_p_kELM &e);

} // namespace KELM

#endif // KELM_DYN_SUBGRID_DRIVER_H
