/// @file BgcInputsGather.h
/// Filling BgcInputs, the BGC drivers' view of the biophysics (B7a).
///
/// ELM's BGC reads the biophysics instances in place (col_es, soilstate_vars,
/// top_as, ...). kELM's BGC drivers read one record, BgcInputs, indexed by
/// natural column and patch (B-13). GatherBgcInputs copies the natural
/// containers, the cell forcing and the BGC biophysics state into it, at the
/// point of the step where ELM's BGC would read them.
///
/// Why a copy, not aliases. The layered views do not line up: kELM keeps
/// snow and soil apart, its snow index reversed (SnowIndexing.h), and the
/// combined NLEVTOT views are stale mirrors; the forcing is per cell; ELM's
/// rhbot, windbot, po2bot and pco2bot are derived on import, which kELM does
/// not do. The 1-D views could be aliased, but a natural container that is
/// re-assigned after the aliasing would leave BGC reading a dead view. The
/// copy is a few hundred values per column.
///
/// Not gathered here, because BGC-mode kernels write them into BgcInputs
/// directly: btran2 (RootStress), soilpsi, wf, wf2 and t_soi17cm
/// (HydrologyNoDrainageCN). Not gathered: the host forcing streams
/// forc_ndep, forc_pdep, forc_hdm and forc_lnfm, which the host writes into
/// BgcInputs before each step (kELMSetBgcCellForcing, B7d).
#ifndef KELM_BGC_INPUTS_GATHER_H
#define KELM_BGC_INPUTS_GATHER_H

#include "biogeochem/EcosystemDynData.h"
#include "data_types/BgcColumnData.h"
#include "data_types/CellData.h"
#include "data_types/NaturalColumnData.h"
#include "data_types/NaturalPatchData.h"

namespace KELM {

/// ELM's relative humidity of the forcing, top_as%rhbot [%]
/// (lnd_import_export: saturation vapour pressure over water above TFRZ and
/// over ice below, Flatau et al. 1992 polynomials in degrees C clamped to
/// +-50).
// ELM: lnd_import_export :: lnd_import (rhbot)
KOKKOS_INLINE_FUNCTION double ForcingRelativeHumidity(double tbot, double qbot, double pbot) {
  constexpr double a0 = 6.107799961, a1 = 4.436518521e-01, a2 = 1.428945805e-02,
                   a3 = 2.650648471e-04, a4 = 3.031240396e-06, a5 = 2.034080948e-08,
                   a6 = 6.136820929e-11;
  constexpr double b0 = 6.109177956, b1 = 5.034698970e-01, b2 = 1.886013408e-02,
                   b3 = 4.176223716e-04, b4 = 5.824720280e-06, b5 = 4.838803174e-08,
                   b6 = 1.838826904e-10;
  const double t = Kokkos::fmin(50.0, Kokkos::fmax(-50.0, tbot - TFRZ));  // ELM: tdc
  const double e = (tbot > TFRZ)
                       ? 100.0 * (a0 + t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * (a5 + t * a6))))))
                       : 100.0 * (b0 + t * (b1 + t * (b2 + t * (b3 + t * (b4 + t * (b5 + t * b6))))));
  const double qsat = 0.622 * e / (pbot - 0.378 * e);
  return 100.0 * (qbot / qsat);
}

/// Copy the biophysics BGC reads into `in`. `co2_ppmv` is the step's
/// atmospheric CO2 (kELMStepInputs::co2_ppmv), from which ELM forms pco2bot.
// kELM-only: ELM's BGC reads the biophysics instances in place
void GatherBgcInputs(const BgcInputs &in, const NaturalColumnData &col,
                     const NaturalPatchData &pat, const CellData &cell,
                     const BgcColumnData &bgcCol, double co2_ppmv);

} // namespace KELM

#endif // KELM_BGC_INPUTS_GATHER_H
