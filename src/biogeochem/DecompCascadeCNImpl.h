#ifndef KELM_DECOMP_CASCADE_CN_IMPL_H
#define KELM_DECOMP_CASCADE_CN_IMPL_H

/// @file DecompCascadeCNImpl.h
/// Decomposition rate constants of the CN (CTC) cascade (ELM
/// DecompCascadeCNMod), kELM BGC plan B4 group (b).
///
/// A scalar KOKKOS_INLINE_FUNCTION per soil column on ELM's own inputs,
/// graded by test_bgc_val (bgc_s1 -> bgc_s2). Literals and their order
/// follow ELM.
///
/// Configuration covered: use_vertsoilc (nlevdecomp > 1; the single-level
/// branch is not ported), use_lch4 with anoxia, both anoxia_wtsat settings,
/// spinup_state 0 and 1. ELM's AD spinup is year-gated here:
///   - year < 20: scalaravg is reset to 0 at every step;
///   - 20 <= year < 40: scalaravg accumulates layer 4's combined scalar,
///     scaled so 20 years sum to its mean;
///   - year >= 40 (or normal mode): scalaravg is set to 1 if layer 4's is
///     below 1e-3, and in AD mode each pool with spinup_factor > 1 has its
///     rate divided by scalaravg.
/// ELM also refreshes decomp_cascade_con%decomp_k_pools (PFLOTRAN only);
/// kELM does not keep it.

#include <Kokkos_Core.hpp>

namespace KELM {

constexpr int DECOMP_CN_NPOOLS = 8;  // ELM: elm_varpar ndecomp_pools for the CN cascade

/// Parameters of decomp_rate_constants_cn, read once.
struct DecompRateParamsCN {
  double k_l1, k_l2, k_l3, k_s1, k_s2, k_s3, k_s4, k_frag;  // ELM: DecompCNParamsInst%k_*_cn [1/day]
  double minpsi;                    // ELM: DecompCNParamsInst%minpsi_cn [MPa]
  double q10;                       // ELM: ParamsShareInst%Q10_hr
  double froz_q10;                  // ELM: ParamsShareInst%froz_q10
  double decomp_depth_efolding;     // ELM: ParamsShareInst%decomp_depth_efolding [m]
  double mino2lim;                  // ELM: ParamsShareInst%mino2lim
  double spinup_vector[DECOMP_CN_NPOOLS];  // ELM: DecompCNParamsInst%spinup_vector, order l1 l2 l3 s1 s2 s3 s4 cwd
  double spinup_factor[DECOMP_CN_NPOOLS];  // ELM: decomp_cascade_con%spinup_factor, by pool (l1 l2 l3 cwd s1 s2 s3 s4)
  bool anoxia;                      // ELM: elm_varctl anoxia
  bool anoxia_wtsat;                // ELM: SharedParamsMod anoxia_wtsat
};

// ELM: shr_const_mod SHR_CONST_TKFRZ
constexpr double DECOMP_TKFRZ = 273.15;

/// Rate constants of one soil column on its nlevdecomp layers.
///
/// Per-layer arrays are on ELM's soil layers 1..nlevdecomp, 0-based here:
/// t_soi (t_soisno), sucsat, soilpsi, o2stress_unsat/sat, zsoi. Outputs are
/// t_scalar, w_scalar, o_scalar (nlevdecomp) and decomp_k[j * 8 + k] with
/// k in ELM's pool order (l1 l2 l3 cwd s1 s2 s3 s4). scalaravg is
/// cnstate_vars%scalaravg_col's row (nlevdecomp_full entries), in and out.
// ELM: DecompCascadeCNMod :: decomp_rate_constants_cn
KOKKOS_INLINE_FUNCTION
void DecompRateConstantsCNColumn(const DecompRateParamsCN &p, int spinup_state, int year,
                                 double dt, int nlevdecomp, int nlevdecomp_full,
                                 const double *t_soi, const double *sucsat,
                                 const double *soilpsi, const double *o2stress_unsat,
                                 const double *o2stress_sat, double finundated,
                                 const double *zsoi, double *t_scalar, double *w_scalar,
                                 double *o_scalar, double *scalaravg, double *decomp_k) {
  const double dtd = dt / 86400.0;  // ELM: secspday
  double k_l1 = 1.0 - Kokkos::exp(-p.k_l1 * dtd);
  double k_l2 = 1.0 - Kokkos::exp(-p.k_l2 * dtd);
  double k_l3 = 1.0 - Kokkos::exp(-p.k_l3 * dtd);
  double k_s1 = 1.0 - Kokkos::exp(-p.k_s1 * dtd);
  double k_s2 = 1.0 - Kokkos::exp(-p.k_s2 * dtd);
  double k_s3 = 1.0 - Kokkos::exp(-p.k_s3 * dtd);
  double k_s4 = 1.0 - Kokkos::exp(-p.k_s4 * dtd);
  double k_frag = 1.0 - Kokkos::exp(-p.k_frag * dtd);
  if (spinup_state == 1) {
    k_l1 = k_l1 * p.spinup_vector[0];
    k_l2 = k_l2 * p.spinup_vector[1];
    k_l3 = k_l3 * p.spinup_vector[2];
    k_s1 = k_s1 * p.spinup_vector[3];
    k_s2 = k_s2 * p.spinup_vector[4];
    k_s3 = k_s3 * p.spinup_vector[5];
    k_s4 = k_s4 * p.spinup_vector[6];
    k_frag = k_frag * p.spinup_vector[7];
  }

  for (int j = 0; j < nlevdecomp; ++j) {
    if (t_soi[j] >= DECOMP_TKFRZ) {
      t_scalar[j] = Kokkos::pow(p.q10, (t_soi[j] - (DECOMP_TKFRZ + 25.0)) / 10.0);
    } else {
      t_scalar[j] = Kokkos::pow(p.q10, -25.0 / 10.0) *
                    Kokkos::pow(p.froz_q10, (t_soi[j] - DECOMP_TKFRZ) / 10.0);
    }
  }
  for (int j = 0; j < nlevdecomp; ++j) {
    const double maxpsi = sucsat[j] * (-9.8e-6);
    const double psi = Kokkos::fmin(soilpsi[j], maxpsi);
    if (psi > p.minpsi) {
      w_scalar[j] = (Kokkos::log(p.minpsi / psi) / Kokkos::log(p.minpsi / maxpsi));
    } else {
      w_scalar[j] = 0.0;
    }
    if (p.anoxia_wtsat && t_soi[j] > DECOMP_TKFRZ) {
      w_scalar[j] = w_scalar[j] * (1.0 - finundated) + finundated;
    }
  }
  for (int j = 0; j < nlevdecomp; ++j) {
    if (p.anoxia) {
      if (!p.anoxia_wtsat) {
        o_scalar[j] = Kokkos::fmax(o2stress_unsat[j], p.mino2lim);
      } else {
        o_scalar[j] = Kokkos::fmax(o2stress_unsat[j], p.mino2lim) * (1.0 - finundated) +
                      Kokkos::fmax(o2stress_sat[j], p.mino2lim) * finundated;
      }
    } else {
      o_scalar[j] = 1.0;
    }
  }

  // depth_scalar is a local in ELM; layer 4 (index 3) feeds scalaravg.
  auto depth_scalar = [&](int j) { return Kokkos::exp(-zsoi[j] / p.decomp_depth_efolding); };

  if (year < 20 && spinup_state == 1) {
    for (int j = 0; j < nlevdecomp_full; ++j) scalaravg[j] = 0.0;
  } else if (year < 40 && spinup_state == 1) {
    const double add =
        (t_scalar[3] * w_scalar[3] * o_scalar[3] * depth_scalar(3)) * dt / (86400.0 * 365.0 * 20.0);
    for (int j = 0; j < nlevdecomp_full; ++j) scalaravg[j] = scalaravg[j] + add;
  } else {
    if (scalaravg[3] < 1.0e-3) {
      for (int j = 0; j < nlevdecomp_full; ++j) scalaravg[j] = 1.0;
    }
  }

  // Pool order l1 l2 l3 cwd s1 s2 s3 s4 (ELM i_litr1..3 = 1..3, i_cwd = 4,
  // i_soil1..4 = 5..8).
  for (int j = 0; j < nlevdecomp; ++j) {
    const double ds = depth_scalar(j);
    double *k = decomp_k + j * DECOMP_CN_NPOOLS;
    k[0] = k_l1 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[1] = k_l2 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[2] = k_l3 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[4] = k_s1 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[5] = k_s2 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[6] = k_s3 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[7] = k_s4 * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
    k[3] = k_frag * t_scalar[j] * w_scalar[j] * ds * o_scalar[j] / dt;
  }

  if (spinup_state == 1 && year >= 40) {
    for (int j = 0; j < nlevdecomp; ++j) {
      double *k = decomp_k + j * DECOMP_CN_NPOOLS;
      for (int q = 0; q < DECOMP_CN_NPOOLS; ++q) {
        if (p.spinup_factor[q] > 1.0) k[q] = k[q] / scalaravg[j];
      }
    }
  }
}

}  // namespace KELM

#endif
