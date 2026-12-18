#ifndef KELM_PHOSPHORUS_STATE_UPDATE3_IMPL_H
#define KELM_PHOSPHORUS_STATE_UPDATE3_IMPL_H

/// @file PhosphorusStateUpdate3Impl.h
/// Phosphorus state update from mineralization, the mineral-P transforms,
/// leaching and fire (ELM PhosphorusStateUpdate3Mod), kELM BGC plan B4
/// group (h). nu_com = 'RD' (Langmuir equilibrium between solution and
/// labile P), no BeTR, no erosion, no ECA_Pconst_RGspin.

#include "biogeochem/NitrogenStateUpdate3Impl.h"
#include "biogeochem/PhosphorusDynamicsImpl.h"
#include "biogeochem/SoilLittDecompImpl.h"
#include "data_types/BgcColumnData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

/// gfortran folds x**2._r8 into x*x.
// ELM: PhosphorusStateUpdate3Mod :: PhosphorusStateUpdate3 (the column loops)
KOKKOS_INLINE_FUNCTION
void PhosphorusStateUpdate3Column(int c, int nlevdecomp, int npools, int ntrans, const DecompCascadeCon &con,
                                  int isoilorder, const SoilorderConParams &so, double dt,
                                  const ColPhosphorusState &ps, const ColPhosphorusFlux &pf, const CNStateColumn &cn) {
  const Array3DReal &dpp = ps.base.decomp_pools_vr;
  const double smax_c = so.smax[isoilorder];
  const double ks_sorption_c = so.ks_sorption[isoilorder];
  for (int j = 0; j < nlevdecomp; ++j) {
    double flux_mineralization = 0.0;
    for (int k = 0; k < ntrans; ++k) {
      if (con.cascade_receiver_pool[k] != 0)
        flux_mineralization = flux_mineralization - pf.nutrient.decomp_cascade_smin_flux_vr(c, j, k) * dt;
      else
        flux_mineralization = flux_mineralization + pf.nutrient.decomp_cascade_smin_flux_vr(c, j, k) * dt;
    }
    flux_mineralization = flux_mineralization + pf.biochem_pmin_vr(c, j) * dt;

    const double p2l = pf.primp_to_labilep_vr(c, j), s2l = pf.secondp_to_labilep_vr(c, j);
    const double sup = pf.nutrient.supplement_to_smin_vr(c, j), upt = pf.nutrient.smin_to_plant_vr(c, j);
    const double l2s = pf.labilep_to_secondp_vr(c, j), lea = pf.sminp_leached_vr(c, j);
    const double temp_solutionp = ps.solutionp_vr(c, j);
    const double net = flux_mineralization + p2l * dt + s2l * dt + sup * dt - upt * dt - l2s * dt - lea * dt;
    const double rate = flux_mineralization / dt + p2l + s2l + sup - upt - l2s - lea;
    const double k_old = ks_sorption_c + temp_solutionp;
    const double a_old = (smax_c * ks_sorption_c) / (k_old * k_old);
    ps.solutionp_vr(c, j) = ps.solutionp_vr(c, j) + net / (1.0 + a_old);
    ps.labilep_vr(c, j) = ps.labilep_vr(c, j) + a_old * net / (1.0 + a_old);
    const double k_new = ks_sorption_c + ps.solutionp_vr(c, j);
    pf.desorb_to_solutionp_vr(c, j) = rate / (1.0 + (smax_c * ks_sorption_c) / (k_new * k_new));
    pf.adsorb_to_labilep_vr(c, j) = a_old * rate / (1.0 + a_old);
  }
  for (int j = 0; j < nlevdecomp; ++j)
    for (int l = 0; l < npools; ++l) dpp(c, j, l) = dpp(c, j, l) - pf.biochem_pmin_ppools_vr(c, j, l) * dt;
  for (int j = 0; j < nlevdecomp; ++j) {
    ps.secondp_vr_prev(c, j) = ps.secondp_vr(c, j);
    ps.occlp_vr_prev(c, j) = ps.occlp_vr(c, j);
    ps.primp_vr_prev(c, j) = ps.primp_vr(c, j);
    ps.secondp_vr(c, j) =
        ps.secondp_vr(c, j) +
        (pf.labilep_to_secondp_vr(c, j) - pf.secondp_to_labilep_vr(c, j) - pf.secondp_to_occlp_vr(c, j)) * dt;
    ps.occlp_vr(c, j) = ps.occlp_vr(c, j) + (pf.secondp_to_occlp_vr(c, j)) * dt;
    ps.primp_vr(c, j) = ps.primp_vr(c, j) - (pf.primp_to_labilep_vr(c, j)) * dt +
                        pf.nutrient.dep_to_smin(c) * dt * cn.pdep_prof(c, j);
    ps.secondp_vr_cur(c, j) = ps.secondp_vr(c, j);
    ps.occlp_vr_cur(c, j) = ps.occlp_vr(c, j);
    ps.primp_vr_cur(c, j) = ps.primp_vr(c, j);
  }
  StateUpdate3Column(c, nlevdecomp, dt, ps.base, pf.base);
}

}  // namespace KELM

#endif
