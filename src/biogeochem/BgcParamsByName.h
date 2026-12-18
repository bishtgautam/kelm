/// @file BgcParamsByName.h
/// Set the BGC parameters (BgcParams) one ELM name at a time (B7c).
///
/// The names are ELM's in-memory names, as instrumented ELM records them at
/// bgc_init: `phen%crit_dayl` (PhenolParamsInst), `vp%leafcn` (veg_vp, by
/// PFT; `pft%leafcn`, pftvarcon, is the same array), `share%Q10_hr`
/// (ParamsShareInst), `soc%smax` (soilordercon, by soil order 0:), ... The
/// host reads each from the file ELM reads it from (paramfile, fsoilordercon,
/// the namelist) and derives it as ELM does; the replay tests set the
/// recorded values through the same names, so a name the kernels need and
/// this file does not map is caught there.
///
/// kELM-only: ELM spreads these over many parameter instances and module
/// variables, each with its own reader.
#ifndef KELM_BGC_PARAMS_BY_NAME_H
#define KELM_BGC_PARAMS_BY_NAME_H

#include "biogeochem/EcosystemDynData.h"

#include <string>
#include <vector>

namespace KELM {

/// Outcome of SetBgcParam.
enum BgcParamStatus { BGC_PARAM_OK = 0, BGC_PARAM_UNKNOWN = 1, BGC_PARAM_SIZE = 2 };

/// Set the parameter ELM calls `name` from v[0..n). A per-PFT array is
/// indexed by ELM's PFT index 0:mxpft (entries past the table's size are
/// dropped; a short array leaves the rest as they were). A level array
/// (zsoi, dzsoi_decomp: nlevdecomp_full; zisoi: + 1) must be exactly sized.
/// A per-soil-order array is indexed 0:nsoilorder.
/// A logical or integer is passed as a double (nonzero is true).
BgcParamStatus SetBgcParam(BgcParams &p, const std::string &name, const double *v, int n);

/// After the last SetBgcParam: the settings ELM derives rather than reads
/// (decomp_cascade_con's floating-ratio and cwd flags).
void FinishBgcParams(BgcParams &p);

/// Every name SetBgcParam takes, for the host's check that it set them all.
std::vector<std::string> BgcParamNames();

} // namespace KELM

#endif // KELM_BGC_PARAMS_BY_NAME_H
