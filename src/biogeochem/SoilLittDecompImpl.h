#ifndef KELM_SOIL_LITT_DECOMP_IMPL_H
#define KELM_SOIL_LITT_DECOMP_IMPL_H

/// @file SoilLittDecompImpl.h
/// Litter and SOM decomposition fluxes of the CN (CTC) cascade (ELM
/// SoilLittDecompMod :: SoilLittDecompAlloc, and SoilLittDecompAlloc2's
/// column sums), kELM BGC plan B4 group (c).
///
/// ELM's subroutine runs in three parts: the potential fluxes, then
/// nitrif_denitrif and Allocation2_ResolveNPLimit (which set fpi_vr and
/// fpi_p_vr), then the actual fluxes. kELM ports the first and last parts
/// as two kernels, so the two calls between them can be ported on their
/// own. Each is a scalar KOKKOS_INLINE_FUNCTION per soil column, graded by
/// test_bgc_val (bgc_s2 -> bgc_s3).
///
/// Configuration covered: nu_com = 'RD' (the ECA soil-flux sums are not
/// ported) and use_lch4 (fphr). Literals and their order follow ELM.
///
/// Layouts, per column, 0-based:
///   - pool arrays [j * DECOMP_CN_NPOOLS + (l - 1)], l the ELM pool index
///     1..8 (l1 l2 l3 cwd s1 s2 s3 s4) and j the decomposing layer;
///   - transition arrays [j * DECOMP_CN_NTRANS + k], k the ELM transition
///     index minus 1 (l1s1 l2s2 l3s3 s1s2 s2s3 s3s4 s4atm cwdl2 cwdl3);
///   - layer arrays [j].

#include <Kokkos_Core.hpp>

#include "biogeochem/DecompCascadeCNImpl.h"

namespace KELM {

constexpr int DECOMP_CN_NTRANS = 9;  // ELM: elm_varpar ndecomp_cascade_transitions (CN cascade, no ECA)

/// The cascade's fixed structure, indexed as ELM's 0:ndecomp_pools arrays
/// (slot 0 is the atmosphere, ELM's i_atm).
struct DecompCascadeCon {
  int cascade_donor_pool[DECOMP_CN_NTRANS];     // ELM: decomp_cascade_con%cascade_donor_pool
  int cascade_receiver_pool[DECOMP_CN_NTRANS];  // ELM: decomp_cascade_con%cascade_receiver_pool
  double initial_cn_ratio[DECOMP_CN_NPOOLS + 1];  // ELM: decomp_cascade_con%initial_cn_ratio
  double initial_cp_ratio[DECOMP_CN_NPOOLS + 1];  // ELM: decomp_cascade_con%initial_cp_ratio
  bool floating_cn_ratio_decomp_pools[DECOMP_CN_NPOOLS + 1];  // ELM: decomp_cascade_con%floating_cn_ratio_decomp_pools
  bool floating_cp_ratio_decomp_pools[DECOMP_CN_NPOOLS + 1];  // ELM: decomp_cascade_con%floating_cp_ratio_decomp_pools
  bool is_cwd[DECOMP_CN_NPOOLS + 1];                          // ELM: decomp_cascade_con%is_cwd
};

/// ELM's CTC flags (DecompCascadeCNMod :: init_decompcascade_cn): litter and
/// CWD float in C:N, soil pools are fixed; every pool but the atmosphere
/// floats in C:P; pool 4 is CWD. The integer and ratio arrays are recorded
/// (bgc_init:dcc%), the logical ones are not, so they are set here.
// kELM-only: ELM sets these in init_decompcascade_cn with the rest of decomp_cascade_con
KOKKOS_INLINE_FUNCTION
void SetDecompCascadeFlagsCN(DecompCascadeCon &con) {
  for (int l = 0; l <= DECOMP_CN_NPOOLS; ++l) {
    con.floating_cn_ratio_decomp_pools[l] = (l >= 1 && l <= 4);
    con.floating_cp_ratio_decomp_pools[l] = (l >= 1);
    con.is_cwd[l] = (l == 4);
  }
}

constexpr int DECOMP_I_ATM = 0;  // ELM: SoilLittDecompMod i_atm

/// Potential decomposition fluxes and immobilization of one soil column
/// (the part of SoilLittDecompAlloc before nitrif_denitrif).
///
/// Inputs: decomp_cpools/npools/ppools_vr, decomp_k (pool arrays),
/// rf_decomp_cascade, pathfrac_decomp_cascade (transition arrays).
/// Outputs: pmnf/pmpf_decomp_cascade, p_decomp_cpool_loss (transition
/// arrays), cn/cp_decomp_pools (pool arrays, ELM locals kept for the
/// actual-flux part), potential_immob_vr, potential_immob_p_vr,
/// gross_nmin_vr, gross_pmin_vr, phr_vr (layer arrays).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (potential fluxes, before nitrif_denitrif)
KOKKOS_INLINE_FUNCTION
void SoilLittDecompAllocPotentialColumn(
    const DecompCascadeCon &con, int nlevdecomp, const double *decomp_cpools_vr,
    const double *decomp_npools_vr, const double *decomp_ppools_vr, const double *decomp_k,
    const double *rf_decomp_cascade, const double *pathfrac_decomp_cascade,
    double *pmnf_decomp_cascade, double *pmpf_decomp_cascade, double *p_decomp_cpool_loss,
    double *cn_decomp_pools, double *cp_decomp_pools, double *potential_immob_vr,
    double *potential_immob_p_vr, double *gross_nmin_vr, double *gross_pmin_vr,
    double *phr_vr) {
  constexpr int NP = DECOMP_CN_NPOOLS, NT = DECOMP_CN_NTRANS;
  for (int j = 0; j < nlevdecomp; ++j) {
    for (int k = 0; k < NT; ++k) {
      p_decomp_cpool_loss[j * NT + k] = 0.0;
      pmnf_decomp_cascade[j * NT + k] = 0.0;
      pmpf_decomp_cascade[j * NT + k] = 0.0;
    }
    // ELM leaves a floating ratio unset (a stale local) where the pool is
    // empty; every use of it is guarded by the same test, so 0 is safe.
    double cp_new[NP + 1];  // ELM: local cp_decomp_pools_new
    for (int l = 1; l <= NP; ++l) {
      const int q = j * NP + (l - 1);
      if (con.floating_cn_ratio_decomp_pools[l]) {
        cn_decomp_pools[q] = 0.0;
        if (decomp_npools_vr[q] > 0.0) cn_decomp_pools[q] = decomp_cpools_vr[q] / decomp_npools_vr[q];
      } else {
        cn_decomp_pools[q] = con.initial_cn_ratio[l];
      }
      if (con.floating_cp_ratio_decomp_pools[l]) {
        cp_decomp_pools[q] = 0.0;
        if (decomp_ppools_vr[q] > 0.0) cp_decomp_pools[q] = decomp_cpools_vr[q] / decomp_ppools_vr[q];
      } else {
        cp_decomp_pools[q] = con.initial_cp_ratio[l];
      }
      cp_new[l] = con.initial_cp_ratio[l];
    }
    for (int k = 0; k < NT; ++k) {
      const int t = j * NT + k;
      const int dn = con.cascade_donor_pool[k], rc = con.cascade_receiver_pool[k];
      const int qd = j * NP + (dn - 1), qr = j * NP + (rc - 1);
      if (decomp_cpools_vr[qd] > 0.0 && decomp_k[qd] > 0.0) {
        p_decomp_cpool_loss[t] = decomp_cpools_vr[qd] * decomp_k[qd] * pathfrac_decomp_cascade[t];
        if (!con.floating_cn_ratio_decomp_pools[rc]) {
          if (rc != DECOMP_I_ATM) {
            double ratio = 0.0;
            if (decomp_npools_vr[qd] > 0.0) ratio = cn_decomp_pools[qr] / cn_decomp_pools[qd];
            pmnf_decomp_cascade[t] =
                (p_decomp_cpool_loss[t] * (1.0 - rf_decomp_cascade[t] - ratio) / cn_decomp_pools[qr]);
          } else {
            pmnf_decomp_cascade[t] = -p_decomp_cpool_loss[t] / cn_decomp_pools[qd];
          }
        } else {
          pmnf_decomp_cascade[t] = 0.0;
        }
        if (!con.is_cwd[rc]) {
          if (rc != DECOMP_I_ATM) {
            double ratio = 0.0;
            if (decomp_ppools_vr[qd] > 0.0) ratio = cp_new[rc] / cp_decomp_pools[qd];
            pmpf_decomp_cascade[t] =
                (p_decomp_cpool_loss[t] * (1.0 - rf_decomp_cascade[t] - ratio) / cp_new[rc]);
          } else {
            if (decomp_ppools_vr[qd] > 0.0)
              pmpf_decomp_cascade[t] = -p_decomp_cpool_loss[t] / cp_decomp_pools[qd];
          }
        } else {
          pmpf_decomp_cascade[t] = 0.0;
        }
      }
    }
    double immob = 0.0, immob_p = 0.0;  // ELM: locals immob, immob_p
    gross_nmin_vr[j] = 0.0;
    gross_pmin_vr[j] = 0.0;
    for (int k = 0; k < NT; ++k) {
      const int t = j * NT + k;
      if (pmnf_decomp_cascade[t] > 0.0) immob = immob + pmnf_decomp_cascade[t];
      else gross_nmin_vr[j] = gross_nmin_vr[j] - pmnf_decomp_cascade[t];
      if (pmpf_decomp_cascade[t] > 0.0) immob_p = immob_p + pmpf_decomp_cascade[t];
      else gross_pmin_vr[j] = gross_pmin_vr[j] - pmpf_decomp_cascade[t];
    }
    potential_immob_vr[j] = immob;
    potential_immob_p_vr[j] = immob_p;
    phr_vr[j] = 0.0;
    for (int k = 0; k < NT; ++k)
      phr_vr[j] = phr_vr[j] + rf_decomp_cascade[j * NT + k] * p_decomp_cpool_loss[j * NT + k];
  }
}

/// Actual decomposition fluxes of one soil column, after the plant and
/// heterotroph competition (the part of SoilLittDecompAlloc after
/// Allocation2_ResolveNPLimit).
///
/// Inputs: the potential part's outputs, fpi_vr and fpi_p_vr (layer arrays,
/// from Allocation2), phr_vr and w_scalar (layer arrays). In and out:
/// p_decomp_cpool_loss, pmnf/pmpf_decomp_cascade (scaled by the
/// limitation), net_nmin_vr and net_pmin_vr (ELM accumulates onto their
/// incoming values, which CNZero has set). Outputs: decomp_cascade_hr_vr,
/// decomp_cascade_ctransfer_vr, decomp_cascade_n/ptransfer_vr,
/// decomp_cascade_sminn/sminp_flux_vr (transition arrays), gross_nmin_vr,
/// gross_pmin_vr and fphr (layer arrays).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc (actual fluxes, after Allocation2_ResolveNPLimit)
KOKKOS_INLINE_FUNCTION
void SoilLittDecompAllocActualColumn(
    const DecompCascadeCon &con, int nlevdecomp, const double *decomp_cpools_vr,
    const double *decomp_npools_vr, const double *decomp_ppools_vr,
    const double *rf_decomp_cascade, const double *cn_decomp_pools,
    const double *cp_decomp_pools, const double *fpi_vr, const double *fpi_p_vr,
    const double *phr_vr, const double *w_scalar, double *p_decomp_cpool_loss,
    double *pmnf_decomp_cascade, double *pmpf_decomp_cascade, double *decomp_cascade_hr_vr,
    double *decomp_cascade_ctransfer_vr, double *decomp_cascade_ntransfer_vr,
    double *decomp_cascade_ptransfer_vr, double *decomp_cascade_sminn_flux_vr,
    double *decomp_cascade_sminp_flux_vr, double *net_nmin_vr, double *net_pmin_vr,
    double *gross_nmin_vr, double *gross_pmin_vr, double *fphr) {
  constexpr int NP = DECOMP_CN_NPOOLS, NT = DECOMP_CN_NTRANS;
  for (int j = 0; j < nlevdecomp; ++j) {
    for (int k = 0; k < NT; ++k) {
      const int t = j * NT + k;
      const int dn = con.cascade_donor_pool[k], rc = con.cascade_receiver_pool[k];
      const int qd = j * NP + (dn - 1);
      decomp_cascade_hr_vr[t] = 0.0;
      decomp_cascade_ctransfer_vr[t] = 0.0;
      decomp_cascade_ptransfer_vr[t] = 0.0;
      decomp_cascade_ntransfer_vr[t] = 0.0;
      decomp_cascade_sminn_flux_vr[t] = 0.0;
      decomp_cascade_sminp_flux_vr[t] = 0.0;
      if (decomp_cpools_vr[qd] > 0.0) {
        if (pmnf_decomp_cascade[t] > 0.0 && pmpf_decomp_cascade[t] > 0.0) {
          const double f = Kokkos::fmin(fpi_vr[j], fpi_p_vr[j]);
          p_decomp_cpool_loss[t] = p_decomp_cpool_loss[t] * f;
          pmnf_decomp_cascade[t] = pmnf_decomp_cascade[t] * f;
          pmpf_decomp_cascade[t] = pmpf_decomp_cascade[t] * f;
        } else if (pmnf_decomp_cascade[t] > 0.0 && pmpf_decomp_cascade[t] <= 0.0) {
          p_decomp_cpool_loss[t] = p_decomp_cpool_loss[t] * fpi_vr[j];
          pmnf_decomp_cascade[t] = pmnf_decomp_cascade[t] * fpi_vr[j];
          pmpf_decomp_cascade[t] = pmpf_decomp_cascade[t] * fpi_vr[j];
        } else if (pmnf_decomp_cascade[t] <= 0.0 && pmpf_decomp_cascade[t] > 0.0) {
          p_decomp_cpool_loss[t] = p_decomp_cpool_loss[t] * fpi_p_vr[j];
          pmnf_decomp_cascade[t] = pmnf_decomp_cascade[t] * fpi_p_vr[j];
          pmpf_decomp_cascade[t] = pmpf_decomp_cascade[t] * fpi_p_vr[j];
        }
        decomp_cascade_hr_vr[t] = rf_decomp_cascade[t] * p_decomp_cpool_loss[t];
        decomp_cascade_ctransfer_vr[t] = (1.0 - rf_decomp_cascade[t]) * p_decomp_cpool_loss[t];
        if (decomp_npools_vr[qd] > 0.0 && rc != DECOMP_I_ATM)
          decomp_cascade_ntransfer_vr[t] = p_decomp_cpool_loss[t] / cn_decomp_pools[qd];
        else
          decomp_cascade_ntransfer_vr[t] = 0.0;
        if (decomp_ppools_vr[qd] > 0.0 && rc != DECOMP_I_ATM)
          decomp_cascade_ptransfer_vr[t] = p_decomp_cpool_loss[t] / cp_decomp_pools[qd];
        else
          decomp_cascade_ptransfer_vr[t] = 0.0;
        if (rc != 0) {
          decomp_cascade_sminn_flux_vr[t] = pmnf_decomp_cascade[t];
          decomp_cascade_sminp_flux_vr[t] = pmpf_decomp_cascade[t];
        } else {
          decomp_cascade_sminn_flux_vr[t] = -pmnf_decomp_cascade[t];
          decomp_cascade_sminp_flux_vr[t] = -pmpf_decomp_cascade[t];
        }
        net_nmin_vr[j] = net_nmin_vr[j] - pmnf_decomp_cascade[t];
        net_pmin_vr[j] = net_pmin_vr[j] - pmpf_decomp_cascade[t];
      }
    }
    // nu_com == 'RD'
    gross_nmin_vr[j] = 0.0;
    gross_pmin_vr[j] = 0.0;
    for (int k = 0; k < NT; ++k) {
      const int t = j * NT + k;
      if (pmnf_decomp_cascade[t] <= 0.0) gross_nmin_vr[j] = gross_nmin_vr[j] - 1.0 * pmnf_decomp_cascade[t];
      if (pmpf_decomp_cascade[t] <= 0.0) gross_pmin_vr[j] = gross_pmin_vr[j] - 1.0 * pmpf_decomp_cascade[t];
    }
    // use_lch4
    double hrsum = 0.0;  // ELM: local hrsum
    for (int k = 0; k < NT; ++k)
      hrsum = hrsum + rf_decomp_cascade[j * NT + k] * p_decomp_cpool_loss[j * NT + k];
    if (phr_vr[j] > 0.0) {
      fphr[j] = hrsum / phr_vr[j] * w_scalar[j];
      fphr[j] = Kokkos::fmax(fphr[j], 0.01);
    } else {
      fphr[j] = 1.0;
    }
  }
}

/// Column net and gross mineralization: SoilLittDecompAlloc2's closing
/// sums of the layer fluxes over dzsoi_decomp (after phase 3).
// ELM: SoilLittDecompMod :: SoilLittDecompAlloc2 (the column sums)
KOKKOS_INLINE_FUNCTION
void SoilLittDecompAlloc2SumsColumn(int nlevdecomp, const double *dzsoi_decomp,
                                    const double *net_nmin_vr, const double *gross_nmin_vr,
                                    const double *net_pmin_vr, const double *gross_pmin_vr,
                                    double &net_nmin, double &gross_nmin, double &net_pmin,
                                    double &gross_pmin) {
  net_nmin = 0.0;
  gross_nmin = 0.0;
  net_pmin = 0.0;
  gross_pmin = 0.0;
  for (int j = 0; j < nlevdecomp; ++j) {
    net_nmin = net_nmin + net_nmin_vr[j] * dzsoi_decomp[j];
    gross_nmin = gross_nmin + gross_nmin_vr[j] * dzsoi_decomp[j];
    net_pmin = net_pmin + net_pmin_vr[j] * dzsoi_decomp[j];
    gross_pmin = gross_pmin + gross_pmin_vr[j] * dzsoi_decomp[j];
  }
}

}  // namespace KELM

#endif  // KELM_SOIL_LITT_DECOMP_IMPL_H
