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

/// Transient crop areas (dynCropDriver.cpp), called by DynSubgridBegin in
/// this order: the cell's water, ice and heat on the old weights; the weights
/// the host set, their flags, and the state of new columns; the fluxes the
/// change leaves.
void DynCropBegin(_p_kELM &e);
void DynCropWeights(_p_kELM &e);
void DynCropFinal(_p_kELM &e, double dtime);

/// Save (after every weight-change stage) or give back (before SurfaceAlbedo)
/// the restarted state of the crop columns and patches without area.
// kELM-only: ELM's filters skip an inactive column
void DynCropKeepInactive(_p_kELM &e, bool save);

/// Add the step's weights to the open history record's sums.
void DynCropHistWeights(_p_kELM &e);

/// Restart.cpp: list those fields, and allocate their copies.
void BuildCropKeep(_p_kELM &e);

/// History.cpp: point QFLX_LIQ_DYNBAL and QRUNOFF at the transient fields
/// (with crop areas, the three *_DYNBAL fields at the cell's).
void HistoryEnableDynPft(_p_kELM &e);

/// BgcHistory.cpp: register the BGC fields only transient land use fills.
void RegisterBgcHistoryDynPft(_p_kELM &e);

} // namespace KELM

#endif // KELM_DYN_SUBGRID_DRIVER_H
