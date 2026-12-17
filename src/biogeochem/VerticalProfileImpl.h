#ifndef KELM_VERTICAL_PROFILE_IMPL_H
#define KELM_VERTICAL_PROFILE_IMPL_H

/// @file VerticalProfileImpl.h
/// Vertical profiles of C/N/P inputs to the soil (ELM VerticalProfileMod ::
/// decomp_vertprofiles), kELM BGC plan B4 group (b).
///
/// Scalar KOKKOS_INLINE_FUNCTIONs on ELM's own inputs, graded by
/// test_bgc_val (bgc_s1 -> bgc_s2). Configuration covered: use_vertsoilc,
/// no FATES; all three rooting-profile switches. Arrays are on ELM's
/// decomposition layers 1..nlevdecomp, 0-based, except zisoi, which keeps
/// ELM's level 0 at index 0 (zisoi[j] is ELM zisoi(j)).

#include <Kokkos_Core.hpp>
#include <cfloat>

namespace KELM {

constexpr int VP_NOVEG = 0;  // ELM: pftvarcon noveg

struct VertProfileParams {
  double surfprof_exp;               // ELM: VerticalProfileMod surfprof_exp [1/m]
  double rootprof_exp;               // ELM: VerticalProfileMod rootprof_exp [1/m]
  bool exponential_rooting_profile;  // ELM: VerticalProfileMod exponential_rooting_profile
  bool pftspecific_rootingprofile;   // ELM: VerticalProfileMod pftspecific_rootingprofile
};

/// ELM's surface_prof local: exp(-surfprof_exp z) / dz on each layer.
// ELM: VerticalProfileMod :: decomp_vertprofiles (surface_prof)
KOKKOS_INLINE_FUNCTION
double VertProfileSurface(const VertProfileParams &p, double zsoi, double dzsoi_decomp) {
  return Kokkos::exp(-p.surfprof_exp * zsoi) / dzsoi_decomp;
}

/// One soil patch: its input root fraction (cinput_rootfr, nlevdecomp) and
/// leaf, fine-root, coarse-root and stem profiles. The profiles are zeroed
/// on all nlevdecomp_full layers first, as ELM does.
// ELM: VerticalProfileMod :: decomp_vertprofiles (patch loops)
KOKKOS_INLINE_FUNCTION
void DecompVertProfilesPatch(const VertProfileParams &p, int itype, double rootprof_beta,
                             int nlevbed, int altmax_lastyear_indx, int nlevdecomp,
                             int nlevdecomp_full, const double *zsoi, const double *zisoi,
                             const double *dzsoi_decomp, const double *rootfr,
                             double *cinput_rootfr, double *leaf_prof, double *froot_prof,
                             double *croot_prof, double *stem_prof) {
  for (int j = 0; j < nlevdecomp_full; ++j) {
    leaf_prof[j] = 0.0;
    froot_prof[j] = 0.0;
    croot_prof[j] = 0.0;
    stem_prof[j] = 0.0;
  }
  for (int j = 0; j < nlevdecomp; ++j) cinput_rootfr[j] = 0.0;

  if (p.exponential_rooting_profile) {
    if (!p.pftspecific_rootingprofile) {
      for (int j = 0; j < nlevdecomp; ++j)
        cinput_rootfr[j] = Kokkos::exp(-p.rootprof_exp * zsoi[j]) / dzsoi_decomp[j];
    } else {
      double rootfr_tot = 0.0;
      if (itype != VP_NOVEG) {
        for (int j = 0; j < nlevdecomp; ++j) {
          if (j + 1 <= nlevbed) {
            cinput_rootfr[j] = (Kokkos::pow(rootprof_beta, zisoi[j] * 100.0) -
                                Kokkos::pow(rootprof_beta, zisoi[j + 1] * 100.0)) /
                               dzsoi_decomp[j];
            rootfr_tot = rootfr_tot + cinput_rootfr[j] * dzsoi_decomp[j];
          } else {
            cinput_rootfr[j] = 0.0;
          }
        }
        if (nlevbed < nlevdecomp) {
          for (int j = 0; j < nlevbed; ++j) cinput_rootfr[j] = cinput_rootfr[j] / rootfr_tot;
        }
      } else {
        cinput_rootfr[0] = 1.0 / dzsoi_decomp[0];
      }
    }
  } else {
    for (int j = 0; j < nlevdecomp; ++j) cinput_rootfr[j] = rootfr[j] / dzsoi_decomp[j];
  }

  const int jmax = Kokkos::min(Kokkos::max(altmax_lastyear_indx, 1), nlevdecomp);
  double rootfr_tot = 0.0;
  double surface_prof_tot = 0.0;
  for (int j = 0; j < jmax; ++j) {
    const double sp = VertProfileSurface(p, zsoi[j], dzsoi_decomp[j]);
    rootfr_tot = rootfr_tot + cinput_rootfr[j] * dzsoi_decomp[j];
    if (nlevbed < nlevdecomp) {
      surface_prof_tot = surface_prof_tot +
          Kokkos::exp(Kokkos::log(sp) * zisoi[nlevdecomp] / zisoi[nlevbed]) * dzsoi_decomp[j];
    } else {
      surface_prof_tot = surface_prof_tot + sp * dzsoi_decomp[j];
    }
  }
  constexpr double smallparameter = DBL_MIN;  // ELM: tiny(1._r8)
  if (altmax_lastyear_indx > 0 && rootfr_tot > smallparameter &&
      surface_prof_tot > smallparameter) {
    for (int j = 0; j < jmax; ++j) {
      froot_prof[j] = cinput_rootfr[j] / rootfr_tot;
      croot_prof[j] = cinput_rootfr[j] / rootfr_tot;
      if (j + 1 <= nlevbed) {
        const double sp = VertProfileSurface(p, zsoi[j], dzsoi_decomp[j]);
        if (nlevbed < nlevdecomp) {
          leaf_prof[j] =
              Kokkos::exp(Kokkos::log(sp) * zisoi[nlevdecomp] / zisoi[nlevbed]) / surface_prof_tot;
          stem_prof[j] =
              Kokkos::exp(Kokkos::log(sp) * zisoi[nlevdecomp] / zisoi[nlevbed]) / surface_prof_tot;
        } else {
          leaf_prof[j] = sp / surface_prof_tot;
          stem_prof[j] = sp / surface_prof_tot;
        }
      }
    }
  } else {
    froot_prof[0] = 1.0 / dzsoi_decomp[0];
    croot_prof[0] = 1.0 / dzsoi_decomp[0];
    leaf_prof[0] = 1.0 / dzsoi_decomp[0];
    stem_prof[0] = 1.0 / dzsoi_decomp[0];
  }
}

/// One soil column: N fixation, N deposition and P deposition profiles from
/// the column's input root fraction, col_cinput_rootfr = sum over the
/// column's patches, in patch order, of cinput_rootfr * wtcol. Zeroed on all
/// nlevdecomp_full layers first.
// ELM: VerticalProfileMod :: decomp_vertprofiles (column loop, non-FATES)
KOKKOS_INLINE_FUNCTION
void DecompVertProfilesColumn(const VertProfileParams &p, int nlevbed, int altmax_lastyear_indx,
                              int nlevdecomp, int nlevdecomp_full, const double *zsoi,
                              const double *dzsoi_decomp, const double *col_cinput_rootfr,
                              double *nfixation_prof, double *ndep_prof, double *pdep_prof) {
  for (int j = 0; j < nlevdecomp_full; ++j) {
    nfixation_prof[j] = 0.0;
    ndep_prof[j] = 0.0;
    pdep_prof[j] = 0.0;
  }
  const int alt_ind = Kokkos::min(Kokkos::max(altmax_lastyear_indx, 1), nlevdecomp);
  double rootfr_tot = 0.0;
  double surface_prof_tot = 0.0;
  for (int j = 0; j < Kokkos::min(alt_ind, nlevbed); ++j) {
    rootfr_tot = rootfr_tot + col_cinput_rootfr[j] * dzsoi_decomp[j];
    surface_prof_tot = surface_prof_tot + VertProfileSurface(p, zsoi[j], dzsoi_decomp[j]) * dzsoi_decomp[j];
  }
  constexpr double smallparameter = DBL_MIN;  // ELM: tiny(1._r8)
  if (altmax_lastyear_indx > 0 && rootfr_tot > smallparameter &&
      surface_prof_tot > smallparameter) {
    for (int j = 0; j < alt_ind; ++j) {
      nfixation_prof[j] = col_cinput_rootfr[j] / rootfr_tot;
      if (j + 1 <= nlevbed) {
        const double sp = VertProfileSurface(p, zsoi[j], dzsoi_decomp[j]);
        ndep_prof[j] = sp / surface_prof_tot;
        pdep_prof[j] = sp / surface_prof_tot;
      }
    }
  } else {
    nfixation_prof[0] = 1.0 / dzsoi_decomp[0];
    ndep_prof[0] = 1.0 / dzsoi_decomp[0];
    pdep_prof[0] = 1.0 / dzsoi_decomp[0];
  }
}

}  // namespace KELM

#endif
