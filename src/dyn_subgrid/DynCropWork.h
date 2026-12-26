#ifndef KELM_DYN_CROP_WORK_H
#define KELM_DYN_CROP_WORK_H

/// @file DynCropWork.h
/// Transient crop areas: everything but the weights in force (DynCropData).
/// Set by the host or formed within a step; not a registry container.
// kELM-only: ELM keeps natural and crop columns in one array

#include "data_types/BgcElementData.h"
#include "data_types/DynPftBgcData.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>
#include <string>

namespace KELM {

/// One restarted field of the crop surface, by raw pointer and element strides
/// (Restart.cpp). Exactly one of r and i is set.
struct RestartRawField {
  Real *r;
  int *i;
  long s0, s1, s2;
  int n1, n2, n3;
  long offset;  // of the field's copy, in elements
};

/// What an inactive crop column keeps over a step: a copy of every restarted
/// field of the crop columns and patches (ELM's filters skip the column).
struct DynCropKeep {
  bool built = false;
  int ncolf = 0, npchf = 0;                 // fields per column, per patch
  Kokkos::View<RestartRawField *> col, pch;
  Kokkos::View<double *> copy;
};

struct DynCropWork {
  bool on = false;       // allocated: crop with transient land use
  bool weightsSet = false;

  // The weights the host asks for; the step moves to them.
  Array1DReal wt_nat_next, wt_crop_next;
  // The weights before the step's change.
  Array1DReal wt_nat_old, wt_crop_old;  // ELM: column_state_updater%cwtgcell_old

  // Every crop column by natural column (one per cell), active or not:
  // crop_idx(crop_ptr(c) .. crop_ptr(c+1)-1), in ELM's column order.
  Array1DI4 crop_ptr, crop_idx;

  // The cell's stores and what the change of areas moves, by natural column.
  Array1DReal liq, ice, heat;     // ELM: dynConsBiogeophysMod this%liq1, ice1, heat1 (then liq2, ice2, heat2)
  Array1DReal qflx_liq_dynbal;    // ELM: grc_wf%qflx_liq_dynbal [mm/s]
  Array1DReal qflx_ice_dynbal;    // ELM: grc_wf%qflx_ice_dynbal [mm/s]
  Array1DReal eflx_dynbal;        // ELM: grc_ef%eflx_dynbal [W/m2]

  // C, N, P: the crop columns' weight-change fluxes (their seed is not used:
  // the cell's is the natural column's), and what crop adds to them.
  DynPftBgcColumnData bgcColumn;
  Array1DReal prod1_gain_c;  // ELM: col_cf%dwt_crop_productc_gain
  Array1DReal prod1_gain_n;  // ELM: col_nf%dwt_crop_productn_gain
  Array1DReal prod1_gain_p;  // ELM: col_pf%dwt_crop_productp_gain
  Array1DReal conv_c, conv_n, conv_p;  // ELM: grc_cf%dwt_conv_cflux, grc_nf%dwt_conv_nflux, grc_pf%dwt_conv_pflux

  DynCropKeep keep;

  DynCropWork() = default;
  DynCropWork(int nnat, int ncrop, int nlevdecomp_full)
      : on(true), bgcColumn(ncrop, nlevdecomp_full) {
    auto nat = [&](Array1DReal &v, const char *name) { v = Array1DReal(std::string(name), nnat); };
    auto crop = [&](Array1DReal &v, const char *name) { v = Array1DReal(std::string(name), ncrop); };
    nat(wt_nat_next, "dyncrop_wt_nat_next");
    crop(wt_crop_next, "dyncrop_wt_crop_next");
    nat(wt_nat_old, "dyncrop_wt_nat_old");
    crop(wt_crop_old, "dyncrop_wt_crop_old");
    crop_ptr = Array1DI4("dyncrop_crop_ptr", nnat + 1);
    crop_idx = Array1DI4("dyncrop_crop_idx", ncrop);
    nat(liq, "dyncrop_liq");
    nat(ice, "dyncrop_ice");
    nat(heat, "dyncrop_heat");
    nat(qflx_liq_dynbal, "dyncrop_qflx_liq_dynbal");
    nat(qflx_ice_dynbal, "dyncrop_qflx_ice_dynbal");
    nat(eflx_dynbal, "dyncrop_eflx_dynbal");
    crop(prod1_gain_c, "dyncrop_prod1_gain_c");
    crop(prod1_gain_n, "dyncrop_prod1_gain_n");
    crop(prod1_gain_p, "dyncrop_prod1_gain_p");
    nat(conv_c, "dyncrop_conv_c");
    nat(conv_n, "dyncrop_conv_n");
    nat(conv_p, "dyncrop_conv_p");
  }
};

} // namespace KELM

#endif // KELM_DYN_CROP_WORK_H
