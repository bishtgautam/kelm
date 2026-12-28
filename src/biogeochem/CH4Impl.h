// CH4Impl.h
// ELM: ch4Mod :: CH4, ch4_annualupdate, get_jwt, ch4_prod, ch4_oxid,
// ch4_aere, SiteOxAere, ch4_ebul, ch4_tran; TridiagonalMod :: Tridiagonal
//
// The methane model on natural soil columns, one column at a time, both
// fractions (unsaturated, then inundated) in ELM's order. Local arrays are
// indexed by ELM level (0 = the atmosphere/surface node, 1..nlevsoi soil).
//
// Supported configuration only: CN (no FATES), use_vertsoilc (nlevdecomp
// > 1, so ELM's nlevdecomp == 1 branches and the rootfr_col p2c are not
// ported), ch4offline, allowlakeprod false (lake columns are outside the
// BGC containers), usephfact false (pH not ported). The remaining CH4varcon
// switches are parameters. ELM's endrun calls become counts the driver
// returns; its diagnostics-only writes are dropped. ch4co2f, ch4prodg and
// nem are gridcell sums (c2g) and are not ported.
#pragma once

#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "main/Constants.h"
#include "utils/DataTypes.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace ch4 {
// ELM: ch4Mod rgasLatm [L.atm/mol/K]
constexpr double RGASLATM = 0.0821;
// ELM: elm_varcon catomw [g/mol]
constexpr double CATOMW = 12.011;
// The constant tables are local to functions: under CUDA a namespace-scope
// constexpr array lives in host memory and device code cannot index it.
// ELM: elm_varcon c_h_inv (CH4, O2, CO2) [K]
KOKKOS_INLINE_FUNCTION
double CHInv(int s) {
  constexpr double C_H_INV[3] = {1600.0, 1500.0, 2400.0};
  return C_H_INV[s];
}
// ELM: elm_varcon kh_theta [L.atm/mol]
KOKKOS_INLINE_FUNCTION
double KhTheta(int s) {
  constexpr double KH_THETA[3] = {714.29, 769.23, 29.4};
  return KH_THETA[s];
}
// ELM: elm_varcon kh_tbase [K]
constexpr double KH_TBASE = 298.0;
// ELM: elm_varcon d_con_w [cm2/s] (x 1e-9 later)
KOKKOS_INLINE_FUNCTION
double DConW(int s, int k) {
  constexpr double D_CON_W[3][3] = {
      {0.9798, 0.02986, 0.0004381}, {1.172, 0.03443, 0.0005048}, {0.939, 0.02671, 0.0004095}};
  return D_CON_W[s][k];
}
// ELM: elm_varcon d_con_g [cm2/s]
KOKKOS_INLINE_FUNCTION
double DConG(int s, int k) {
  constexpr double D_CON_G[3][2] = {{0.1875, 0.0013}, {0.1759, 0.00117}, {0.1325, 0.0009}};
  return D_CON_G[s][k];
}
// ELM: ch4_tran / SiteOxAere local smallnumber
constexpr double SMALLNUMBER = 1.e-12;
// ELM: ch4_tran local smallparameter = tiny(1._r8)
constexpr double SMALLPARAMETER = 2.2250738585072014e-308;
// ELM: pftvarcon noveg
constexpr int NOVEG = 0;
// local arrays: ELM levels 0..nlevsoi
constexpr int NL = NLEVGRND + 1;
}  // namespace ch4

/// CH4ParamsInst, the CH4varcon switches and the shared parameters CH4 reads.
// kELM-only: ELM ch4Mod CH4ParamsType, CH4varcon, ParamsShareInst
struct CH4Params {
  int nlevsoi = NLEVSOI;           // ELM: elm_varpar nlevsoi
  double q10ch4 = 0.0;             // ELM: CH4ParamsInst%q10ch4
  double q10ch4base = 0.0;         // ELM: CH4ParamsInst%q10ch4base [K]
  double f_ch4 = 0.0;              // ELM: CH4ParamsInst%f_ch4
  double rootlitfrac = 0.0;        // ELM: CH4ParamsInst%rootlitfrac
  double cnscalefactor = 0.0;      // ELM: CH4ParamsInst%cnscalefactor
  double redoxlag = 0.0;           // ELM: CH4ParamsInst%redoxlag [days]
  double redoxlag_vertical = 0.0;  // ELM: CH4ParamsInst%redoxlag_vertical [days]
  double oxinhib = 0.0;            // ELM: CH4ParamsInst%oxinhib [m3/mol]
  double vmax_ch4_oxid = 0.0;      // ELM: CH4ParamsInst%vmax_ch4_oxid [mol/m3-w/s]
  double k_m = 0.0;                // ELM: CH4ParamsInst%k_m [mol/m3-w]
  double q10_ch4oxid = 0.0;        // ELM: CH4ParamsInst%q10_ch4oxid
  double smp_crit = 0.0;           // ELM: CH4ParamsInst%smp_crit [mm]
  double k_m_o2 = 0.0;             // ELM: CH4ParamsInst%k_m_o2 [mol/m3-w]
  double k_m_unsat = 0.0;          // ELM: CH4ParamsInst%k_m_unsat [mol/m3-w]
  double vmax_oxid_unsat = 0.0;    // ELM: CH4ParamsInst%vmax_oxid_unsat [mol/m3-w/s]
  double aereoxid = 0.0;           // ELM: CH4ParamsInst%aereoxid
  double scale_factor_aere = 0.0;  // ELM: CH4ParamsInst%scale_factor_aere
  double nongrassporosratio = 0.0; // ELM: CH4ParamsInst%nongrassporosratio
  double unsat_aere_ratio = 0.0;   // ELM: CH4ParamsInst%unsat_aere_ratio
  double porosmin = 0.0;           // ELM: CH4ParamsInst%porosmin
  double rob = 0.0;                // ELM: CH4ParamsInst%rob
  double vgc_max = 0.0;            // ELM: CH4ParamsInst%vgc_max
  double satpow = 0.0;             // ELM: CH4ParamsInst%satpow
  double scale_factor_gasdiff = 0.0;  // ELM: CH4ParamsInst%scale_factor_gasdiff
  double scale_factor_liqdiff = 0.0;  // ELM: CH4ParamsInst%scale_factor_liqdiff
  double capthick = 0.0;           // ELM: CH4ParamsInst%capthick [mm]
  double f_sat = 0.0;              // ELM: CH4ParamsInst%f_sat
  double qflxlagd = 0.0;           // ELM: CH4ParamsInst%qflxlagd [days]
  double highlatfact = 0.0;        // ELM: CH4ParamsInst%highlatfact
  double atmch4 = 0.0;             // ELM: CH4ParamsInst%atmch4 [mol/mol]
  double mino2lim = 0.0;           // ELM: ParamsShareInst%mino2lim
  double organic_max = 0.0;        // ELM: ParamsShareInst%organic_max [kg/m3]
  bool anoxia = true;              // ELM: elm_varctl anoxia
  bool fin_use_fsat = false;       // ELM: CH4varcon fin_use_fsat
  bool use_aereoxid_prog = true;   // ELM: CH4varcon use_aereoxid_prog
  bool transpirationloss = true;   // ELM: CH4varcon transpirationloss
  bool usefrootc = false;          // ELM: CH4varcon usefrootc
  bool ch4rmcnlim = false;         // ELM: CH4varcon ch4rmcnlim
  bool anoxicmicrosites = false;   // ELM: CH4varcon anoxicmicrosites
  bool ch4frzout = false;          // ELM: CH4varcon ch4frzout
};

/// The PFT columns CH4 reads.
// kELM-only: ELM veg_vp / pftvarcon, by itype
struct CH4PftParams {
  double graminoid = 0.0;  // ELM: veg_vp%graminoid
  double crop = 0.0;       // ELM: veg_vp%crop
};

/// The soil-column geometry, the forcing and the biophysical state one
/// column of CH4 reads, gathered by the driver. Soil arrays are indexed
/// by ELM level (index 0 unused unless noted).
// kELM-only: ELM reads these through associate
struct CH4ColumnIn {
  double z[ch4::NL];             // ELM: col_pp%z [m]
  double zi[ch4::NL];            // ELM: col_pp%zi(0:) [m]
  double dz[ch4::NL];            // ELM: col_pp%dz [m]
  double t_soisno[ch4::NL];      // ELM: col_es%t_soisno [K]
  double h2osoi_vol[ch4::NL];    // ELM: col_ws%h2osoi_vol
  double h2osoi_liq[ch4::NL];    // ELM: col_ws%h2osoi_liq [kg/m2]
  double h2osoi_ice[ch4::NL];    // ELM: col_ws%h2osoi_ice [kg/m2]
  double watsat[ch4::NL];        // ELM: soilstate_vars%watsat_col
  double bsw[ch4::NL];           // ELM: soilstate_vars%bsw_col
  double cellorg[ch4::NL];       // ELM: soilstate_vars%cellorg_col [kg/m3]
  double smp_l[ch4::NL];         // ELM: soilstate_vars%smp_l_col [mm]
  int snl;                       // ELM: col_pp%snl
  double t_soisno_sno_elm[NLEVSNO];   // ELM: col_es%t_soisno(-4:0), slot j+4
  double h2osoi_ice_sno_elm[NLEVSNO]; // ELM: col_ws%h2osoi_ice(-4:0), slot j+4
  double h2osoi_liq_sno_elm[NLEVSNO]; // ELM: col_ws%h2osoi_liq(-4:0), slot j+4
  double dz_sno_elm[NLEVSNO];         // ELM: col_pp%dz(-4:0), slot j+4
  double t_grnd, t_h2osfc, frac_h2osfc, h2osfc;  // ELM: col_es, col_ws
  double forc_pbot, forc_t;      // ELM: top_as%pbot, top_as%tbot
  double c_atm[3];               // ELM: ch4_vars%c_atm_grc (CH4, O2, CO2) [mol/m3]
};

// ---------------------------------------------------------------- helpers

/// Henry's-law gas/liquid partition, ELM's (4.12)/(4.21) Wania form.
// kELM-only: the k_h_cc expression ELM repeats in ch4_oxid, SiteOxAere, ch4_ebul and ch4_tran
KOKKOS_INLINE_FUNCTION
double CH4KhCC(int s, double t) {
  const double k_h_inv = Kokkos::exp(-ch4::CHInv(s) * (1.0 / t - 1.0 / ch4::KH_TBASE) + Kokkos::log(ch4::KhTheta(s)));
  return t / k_h_inv * ch4::RGASLATM;
}

/// The liquid diffusivity polynomial of gas s at t_c (deg C), before 1e-9.
// kELM-only: the d_con_w polynomial ELM repeats in ch4_tran
KOKKOS_INLINE_FUNCTION
double CH4DConW(int s, double t_c) {
  return ch4::DConW(s, 0) + ch4::DConW(s, 1) * t_c + ch4::DConW(s, 2) * (t_c * t_c);
}

/// ELM: TridiagonalMod :: Tridiagonal, one column, levels lbj..ubj, jtop = lbj.
KOKKOS_INLINE_FUNCTION
void CH4Tridiagonal(int lbj, int ubj, const double *a, const double *b, const double *c, const double *r, double *u) {
  double gam[ch4::NL];
  double bet = b[lbj];
  for (int j = lbj; j <= ubj; ++j) {
    if (j == lbj) {
      u[j] = r[j] / bet;
    } else {
      gam[j] = c[j - 1] / bet;
      bet = b[j] - a[j] * gam[j];
      u[j] = (r[j] - a[j] * u[j - 1]) / bet;
    }
  }
  for (int j = ubj - 1; j >= lbj; --j) u[j] = u[j] - gam[j + 1] * u[j + 1];
}

/// ELM: ch4Mod :: get_jwt (one column): the level above the water table.
KOKKOS_INLINE_FUNCTION
int CH4GetJwt(const CH4ColumnIn &x, double f_sat, int nlevsoi) {
  int perch = nlevsoi;
  for (int j = nlevsoi; j >= 1; --j)
    if (x.t_soisno[j] < TFRZ && x.h2osoi_vol[j] > f_sat * x.watsat[j]) perch = j - 1;
  int jwt = perch;
  for (int j = perch; j >= 2; --j) {
    if (x.h2osoi_vol[j] > f_sat * x.watsat[j] && x.h2osoi_vol[j - 1] < f_sat * x.watsat[j - 1]) {
      jwt = j - 1;
      break;
    }
  }
  if (jwt == perch && x.h2osoi_vol[1] > f_sat * x.watsat[1]) jwt = 0;
  return jwt;
}

// ------------------------------------------------------------ ch4_annualupdate

/// ELM: ch4Mod :: ch4_annualupdate (one column and its patches). `newrun`
/// is ELM's flag over all columns (any annsum_counter at spval).
KOKKOS_INLINE_FUNCTION
void CH4AnnualUpdateColumn(int c, int k0, int np, bool newrun, double dt, double dayspyr, const CH4Vars &m,
                           const VegCarbonFlux &vcf, double somhr) {
  const double secsperyear = dayspyr * SECSPDAY;
  if (m.annsum_counter(c) == SPVAL) {
    m.annsum_counter(c) = 0.0;
    m.tempavg_somhr(c) = 0.0;
    m.tempavg_finrw(c) = 0.0;
  }
  m.annsum_counter(c) = m.annsum_counter(c) + dt;
  for (int p = k0; p < k0 + np; ++p) {
    if (newrun || vcf.tempavg_agnpp(p) == SPVAL) {
      vcf.tempavg_agnpp(p) = 0.0;
      vcf.tempavg_bgnpp(p) = 0.0;
    }
  }
  if (m.annsum_counter(c) >= secsperyear) {
    m.annavg_somhr(c) = m.tempavg_somhr(c);
    m.tempavg_somhr(c) = 0.0;
    if (m.annavg_somhr(c) > 0.0) {
      m.annavg_finrw(c) = m.tempavg_finrw(c) / m.annavg_somhr(c);
    } else {
      m.annavg_finrw(c) = 0.0;
    }
    m.tempavg_finrw(c) = 0.0;
  } else {
    m.tempavg_somhr(c) = m.tempavg_somhr(c) + dt / secsperyear * somhr;
    m.tempavg_finrw(c) = m.tempavg_finrw(c) + dt / secsperyear * m.finundated(c) * somhr;
  }
  for (int p = k0; p < k0 + np; ++p) {
    if (m.annsum_counter(c) >= secsperyear) {
      vcf.annavg_agnpp(p) = vcf.tempavg_agnpp(p);
      vcf.tempavg_agnpp(p) = 0.0;
      vcf.annavg_bgnpp(p) = vcf.tempavg_bgnpp(p);
      vcf.tempavg_bgnpp(p) = 0.0;
    } else {
      vcf.tempavg_agnpp(p) = vcf.tempavg_agnpp(p) + dt / secsperyear * vcf.agnpp(p);
      vcf.tempavg_bgnpp(p) = vcf.tempavg_bgnpp(p) + dt / secsperyear * vcf.bgnpp(p);
    }
  }
  if (m.annsum_counter(c) >= secsperyear) m.annsum_counter(c) = 0.0;
}

// ---------------------------------------------------------------- ch4_prod

/// ELM: ch4Mod :: ch4_prod (one column, one fraction).
KOKKOS_INLINE_FUNCTION
void CH4ProdColumn(int c, int k0, int np, int jwt, int sat, const CH4Params &q, int nlevdecomp, int nlevdecomp_full,
                   const CH4ColumnIn &x, const Array1DI4 &itype, const Array1DReal &wtcol, const Array2DReal &rootfr,
                   const VegCarbonFlux &vcf, const ColCarbonFlux &ccf, const ColNitrogenFlux &cnf, const CH4Vars &m,
                   const CH4VarsSat &f) {
  const int nlevsoi = q.nlevsoi;
  double rr_vr[ch4::NL];
  for (int j = 1; j <= nlevsoi; ++j) rr_vr[j] = 0.0;
  for (int p = k0; p < k0 + np; ++p)
    if (wtcol(p) > 0.0 && itype(p) != ch4::NOVEG)
      for (int j = 1; j <= nlevsoi; ++j) rr_vr[j] = rr_vr[j] + vcf.rr(p) * rootfr(p, j - 1) * wtcol(p);

  double partition_z = 1.0;
  double base_decomp = 0.0;
  for (int j = 1; j <= nlevsoi; ++j) {
    const double somhr = ccf.somhr(c), lithr = ccf.lithr(c);
    base_decomp = (somhr + lithr) / ch4::CATOMW;
    if (sat == 1) {
      m.sif(c) = 1.0;
      if (!q.anoxia) {
        if (m.annavg_finrw(c) != SPVAL) {
          const double seasonalfin = Kokkos::fmax(m.finundated(c) - m.annavg_finrw(c), 0.0);
          if (seasonalfin > 0.0) {
            m.sif(c) = (m.annavg_finrw(c) + q.mino2lim * seasonalfin) / m.finundated(c);
            base_decomp = base_decomp * m.sif(c);
          }
        }
      }
    }
    base_decomp = base_decomp * q.cnscalefactor;

    if ((somhr + lithr) > 0.0) {
      partition_z = ccf.hr_vr(c, j - 1) * x.dz[j] / (somhr + lithr);
    } else {
      partition_z = 1.0;
    }

    const double t_fact_ch4 = Kokkos::pow(q.q10ch4, (x.t_soisno[j] - q.q10ch4base) / 10.0);
    double f_ch4_adj = q.f_ch4 * t_fact_ch4;
    if (q.ch4rmcnlim) {
      if (j > nlevdecomp) {
        if (ccf.fphr(c, 0) > 0.0) f_ch4_adj = f_ch4_adj / ccf.fphr(c, 0);
      } else {
        if (ccf.fphr(c, j - 1) > 0.0) f_ch4_adj = f_ch4_adj / ccf.fphr(c, j - 1);
      }
    }
    if (sat == 1 && m.finundated_lag(c) < m.finundated(c)) {
      f_ch4_adj = f_ch4_adj * m.finundated_lag(c) / m.finundated(c);
    } else if (sat == 0 && j > jwt) {
      f_ch4_adj = f_ch4_adj * m.layer_sat_lag(c, j - 1);
    }
    f_ch4_adj = Kokkos::fmin(f_ch4_adj, 0.5);

    f.o2_decomp_depth(c, j - 1) = base_decomp * partition_z / x.dz[j];
    if (q.anoxia) {
      if (j > nlevdecomp) {
        if (ccf.o_scalar(c, 0) > 0.0) f.o2_decomp_depth(c, j - 1) = f.o2_decomp_depth(c, j - 1) / ccf.o_scalar(c, 0);
      } else {
        if (ccf.o_scalar(c, j - 1) > 0.0)
          f.o2_decomp_depth(c, j - 1) = f.o2_decomp_depth(c, j - 1) / ccf.o_scalar(c, j - 1);
      }
    }
    f.o2_decomp_depth(c, j - 1) = f.o2_decomp_depth(c, j - 1) + rr_vr[j] / ch4::CATOMW / x.dz[j];
    if (j <= nlevdecomp_full) f.o2_decomp_depth(c, j - 1) = f.o2_decomp_depth(c, j - 1) + cnf.pot_f_nit_vr(c, j - 1) * 2.0 / 14.0;

    if (j > jwt) {
      f.ch4_prod_depth(c, j - 1) = f_ch4_adj * base_decomp * partition_z / x.dz[j];
    } else if (q.anoxicmicrosites) {
      f.ch4_prod_depth(c, j - 1) =
          f_ch4_adj * base_decomp * partition_z / x.dz[j] / (1.0 + q.oxinhib * f.conc_o2(c, j - 1));
    } else {
      f.ch4_prod_depth(c, j - 1) = 0.0;
    }
  }
}

// ---------------------------------------------------------------- ch4_oxid

/// ELM: ch4Mod :: ch4_oxid (one column, one fraction).
KOKKOS_INLINE_FUNCTION
void CH4OxidColumn(int c, int jwt, int sat, const CH4Params &q, const CH4ColumnIn &x, const CH4VarsSat &f) {
  const double t0 = TFRZ + 12.0;
  for (int j = 1; j <= q.nlevsoi; ++j) {
    double k_m_eff, vmax_eff;
    if (sat == 1 || j > jwt) {
      k_m_eff = q.k_m;
      vmax_eff = q.vmax_ch4_oxid;
    } else {
      k_m_eff = q.k_m_unsat;
      vmax_eff = q.vmax_oxid_unsat;
    }
    const double porevol = Kokkos::fmax(x.watsat[j] - x.h2osoi_vol[j], 0.0);
    const double h2osoi_vol_min = Kokkos::fmin(x.watsat[j], x.h2osoi_vol[j]);
    double smp_fact;
    if (j <= jwt && x.smp_l[j] < 0.0) {
      smp_fact = Kokkos::exp(-x.smp_l[j] / q.smp_crit);
    } else {
      smp_fact = 1.0;
    }
    double conc_ch4_rel, conc_o2_rel;
    if (j <= jwt) {
      double k_h_cc = CH4KhCC(0, x.t_soisno[j]);
      conc_ch4_rel = f.conc_ch4(c, j - 1) / (h2osoi_vol_min + porevol / k_h_cc);
      k_h_cc = CH4KhCC(1, x.t_soisno[j]);
      conc_o2_rel = f.conc_o2(c, j - 1) / (h2osoi_vol_min + porevol / k_h_cc);
    } else {
      conc_ch4_rel = f.conc_ch4(c, j - 1) / x.watsat[j];
      conc_o2_rel = f.conc_o2(c, j - 1) / x.watsat[j];
    }
    double oxid_a = vmax_eff * h2osoi_vol_min * conc_ch4_rel / (k_m_eff + conc_ch4_rel) * conc_o2_rel /
                    (q.k_m_o2 + conc_o2_rel) * Kokkos::pow(q.q10_ch4oxid, (x.t_soisno[j] - t0) / 10.0) * smp_fact;
    if (x.t_soisno[j] <= TFRZ) oxid_a = 0.0;
    f.ch4_oxid_depth(c, j - 1) = oxid_a;
    f.o2_oxid_depth(c, j - 1) = f.ch4_oxid_depth(c, j - 1) * 2.0;
  }
}

// ---------------------------------------------------------------- ch4_aere

/// ELM: ch4Mod :: SiteOxAere (one patch). poros_tiller is modified in
/// place across layers, as in ELM.
KOKKOS_INLINE_FUNCTION
void CH4SiteOxAere(bool is_vegetated, const CH4Params &q, const CH4ColumnIn &x, const CH4VarsSat &f, int c, int p,
                   const Array2DReal &rootr, double qflx_tran_veg, int jwt, double annsum_npp, double annavg_agnpp,
                   double annavg_bgnpp, double elai, double frootc, double poros_tiller, const Array2DReal &rootfr,
                   double grnd_ch4_cond, int sat, double *tranloss, double *aere, double *oxaere) {
  const double smallnumber = ch4::SMALLNUMBER;
  const double diffus_aere = ch4::DConG(0, 0) * 1.e-4;
  for (int j = 1; j <= q.nlevsoi; ++j) {
    const double t = x.t_soisno[j];
    if (q.transpirationloss && is_vegetated) {
      const double h2osoi_vol_min = Kokkos::fmin(x.watsat[j], x.h2osoi_vol[j]);
      const double k_h_cc = CH4KhCC(0, t);
      const double conc_ch4_wat = f.conc_ch4(c, j - 1) / ((x.watsat[j] - h2osoi_vol_min) / k_h_cc + h2osoi_vol_min);
      tranloss[j] = conc_ch4_wat * rootr(p, j - 1) * qflx_tran_veg / x.dz[j] / 1000.0;
      tranloss[j] = Kokkos::fmax(tranloss[j], 0.0);
    } else {
      tranloss[j] = 0.0;
    }
    if (j > jwt && t > TFRZ && is_vegetated) {
      double anpp = annsum_npp;
      anpp = Kokkos::fmax(anpp, 0.0);
      double nppratio;
      if (annavg_agnpp != SPVAL && annavg_bgnpp != SPVAL && annavg_agnpp > 0.0 && annavg_bgnpp > 0.0) {
        nppratio = annavg_bgnpp / (annavg_agnpp + annavg_bgnpp);
      } else {
        nppratio = 0.5;
      }
      double m_tiller;
      if (q.usefrootc) {
        m_tiller = frootc;
      } else {
        m_tiller = anpp * nppratio * elai;
      }
      const double n_tiller = m_tiller / 0.22;
      if (sat == 0) poros_tiller = poros_tiller * q.unsat_aere_ratio;
      poros_tiller = Kokkos::fmax(poros_tiller, q.porosmin);
      // gfortran folds 2.9e-3_r8**2._r8 to the product
      const double area_tiller = q.scale_factor_aere * n_tiller * poros_tiller * RPI * (2.9e-3 * 2.9e-3);
      double k_h_cc = CH4KhCC(0, t);
      double aerecond = area_tiller * rootfr(p, j - 1) * diffus_aere / (x.z[j] * q.rob);
      aerecond = 1.0 / (1.0 / (aerecond + smallnumber) + 1.0 / (grnd_ch4_cond + smallnumber));
      aere[j] = aerecond * (f.conc_ch4(c, j - 1) / x.watsat[j] / k_h_cc - x.c_atm[0]) / x.dz[j];
      aere[j] = Kokkos::fmax(aere[j], 0.0);
      k_h_cc = CH4KhCC(1, t);
      const double oxdiffus = diffus_aere * ch4::DConG(1, 0) / ch4::DConG(0, 0);
      aerecond = area_tiller * rootfr(p, j - 1) * oxdiffus / (x.z[j] * q.rob);
      aerecond = 1.0 / (1.0 / (aerecond + smallnumber) + 1.0 / (grnd_ch4_cond + smallnumber));
      oxaere[j] = -aerecond * (f.conc_o2(c, j - 1) / x.watsat[j] / k_h_cc - x.c_atm[1]) / x.dz[j];
      oxaere[j] = Kokkos::fmax(oxaere[j], 0.0);
      if (!q.use_aereoxid_prog) oxaere[j] = 0.0;
    } else {
      aere[j] = 0.0;
      oxaere[j] = 0.0;
    }
  }
}

/// ELM: ch4Mod :: ch4_aere (one column, one fraction).
KOKKOS_INLINE_FUNCTION
void CH4AereColumn(int c, int k0, int np, int jwt, int sat, double dt, const CH4Params &q, const CH4ColumnIn &x,
                   const Array1DI4 &itype, const Array1DReal &wtcol, const Kokkos::View<CH4PftParams *> &pft,
                   const Array2DReal &rootr, const Array1DReal &qflx_tran_veg, const Array2DReal &rootfr,
                   const Array1DReal &grnd_ch4_cond, const VegCarbonFlux &vcf, const Array1DReal &frootc,
                   const Array1DReal &elai, const CH4VarsSat &f) {
  for (int j = 1; j <= q.nlevsoi; ++j) {
    f.ch4_aere_depth(c, j - 1) = 0.0;
    f.ch4_tran_depth(c, j - 1) = 0.0;
    f.o2_aere_depth(c, j - 1) = 0.0;
  }
  for (int p = k0; p < k0 + np; ++p) {
    const bool is_vegetated = itype(p) != ch4::NOVEG;
    double poros_tiller;
    if (pft(itype(p)).graminoid == 1.0 || pft(itype(p)).crop == 1.0) {
      poros_tiller = 0.3;
    } else {
      poros_tiller = 0.3 * q.nongrassporosratio;
    }
    double tranloss[ch4::NL], aere[ch4::NL], oxaere[ch4::NL];
    CH4SiteOxAere(is_vegetated, q, x, f, c, p, rootr, qflx_tran_veg(p), jwt, vcf.annsum_npp(p), vcf.annavg_agnpp(p),
                  vcf.annavg_bgnpp(p), elai(p), frootc(p), poros_tiller, rootfr, grnd_ch4_cond(p), sat, tranloss, aere,
                  oxaere);
    for (int j = 1; j <= q.nlevsoi; ++j) {
      const double aeretran =
          Kokkos::fmin(aere[j] + tranloss[j], f.conc_ch4(c, j - 1) / dt + f.ch4_prod_depth(c, j - 1));
      f.ch4_aere_depth(c, j - 1) = f.ch4_aere_depth(c, j - 1) + aeretran * wtcol(p);
      f.ch4_tran_depth(c, j - 1) = f.ch4_tran_depth(c, j - 1) + Kokkos::fmin(tranloss[j], aeretran) * wtcol(p);
      f.o2_aere_depth(c, j - 1) = f.o2_aere_depth(c, j - 1) + oxaere[j] * wtcol(p);
    }
  }
}

// ---------------------------------------------------------------- ch4_ebul

/// ELM: ch4Mod :: ch4_ebul (one column, one fraction).
KOKKOS_INLINE_FUNCTION
void CH4EbulColumn(int c, int jwt, int sat, double dt, const CH4Params &q, const CH4ColumnIn &x, const CH4VarsSat &f) {
  const double bubble_f = 0.57;
  const double vgc_min = q.vgc_max;
  const double ebul_timescale = dt;
  const double rgasm = RGAS / 1000.0;
  for (int j = 1; j <= q.nlevsoi; ++j) {
    const double t = x.t_soisno[j];
    if (j > jwt && t > TFRZ) {
      const double k_h_inv =
          Kokkos::exp(-ch4::CHInv(0) * (1.0 / t - 1.0 / ch4::KH_TBASE) + Kokkos::log(ch4::KhTheta(0)));
      const double k_h = 1.0 / k_h_inv;
      const double k_h_cc = t * k_h * ch4::RGASLATM;
      double pressure = x.forc_pbot + DENH2O * GRAV * (x.z[j] - x.zi[jwt]);
      if (sat == 1 && x.frac_h2osfc > 0.0)
        pressure = pressure + DENH2O * GRAV * x.h2osfc / 1000.0 / x.frac_h2osfc;
      const double vgc = f.conc_ch4(c, j - 1) / x.watsat[j] / k_h_cc * rgasm * t / pressure;
      if (vgc > q.vgc_max * bubble_f) {
        f.ch4_ebul_depth(c, j - 1) = (vgc - vgc_min * bubble_f) * f.conc_ch4(c, j - 1) / ebul_timescale;
      } else {
        f.ch4_ebul_depth(c, j - 1) = 0.0;
      }
    } else {
      f.ch4_ebul_depth(c, j - 1) = 0.0;
    }
  }
}

// ---------------------------------------------------------------- ch4_tran

/// ELM: ch4Mod :: ch4_tran (one column, one fraction). Returns the number
/// of ELM endrun conditions met (competition errors).
KOKKOS_INLINE_FUNCTION
int CH4TranColumn(int c, int jwt, int sat, double dt, const CH4Params &q, const CH4ColumnIn &x,
                  const Array1DReal &grnd_ch4_cond, const CH4VarsSat &f) {
  const int nlevsoi = q.nlevsoi;
  const double dtime_ch4 = dt;
  const double smallnumber = ch4::SMALLNUMBER;
  int nerr = 0;

  // competition for CH4 and O2
  for (int j = 1; j <= nlevsoi; ++j) {
    const int i = j - 1;
    double o2demand = f.o2_decomp_depth(c, i) + f.o2_oxid_depth(c, i);
    if (o2demand > ch4::SMALLPARAMETER) {
      f.o2stress(c, i) = Kokkos::fmin((f.conc_o2(c, i) / dt + f.o2_aere_depth(c, i)) / o2demand, 1.0);
    } else {
      f.o2stress(c, i) = 1.0;
    }
    double ch4demand = f.ch4_oxid_depth(c, i) + f.ch4_aere_depth(c, i) + f.ch4_ebul_depth(c, i);
    if (ch4demand > ch4::SMALLPARAMETER) {
      f.ch4stress(c, i) = Kokkos::fmin((f.conc_ch4(c, i) / dt + f.ch4_prod_depth(c, i)) / ch4demand, 1.0);
    } else {
      f.ch4stress(c, i) = 1.0;
    }
    if (f.o2stress(c, i) < 1.0 || f.ch4stress(c, i) < 1.0) {
      if (f.ch4stress(c, i) <= f.o2stress(c, i)) {
        if (f.o2stress(c, i) < 1.0) {
          o2demand = f.o2_decomp_depth(c, i);
          if (o2demand > 0.0) {
            f.o2stress(c, i) = Kokkos::fmin(
                (f.conc_o2(c, i) / dt + f.o2_aere_depth(c, i) - f.ch4stress(c, i) * f.o2_oxid_depth(c, i)) / o2demand,
                1.0);
          } else {
            f.o2stress(c, i) = 1.0;
          }
        }
        f.ch4_oxid_depth(c, i) = f.ch4_oxid_depth(c, i) * f.ch4stress(c, i);
        f.o2_oxid_depth(c, i) = f.o2_oxid_depth(c, i) * f.ch4stress(c, i);
      } else {
        if (f.ch4stress(c, i) < 1.0) {
          ch4demand = f.ch4_aere_depth(c, i) + f.ch4_ebul_depth(c, i);
          if (ch4demand > 0.0) {
            f.ch4stress(c, i) = Kokkos::fmin(
                (f.conc_ch4(c, i) / dt + f.ch4_prod_depth(c, i) - f.o2stress(c, i) * f.ch4_oxid_depth(c, i)) /
                    ch4demand,
                1.0);
          } else {
            f.ch4stress(c, i) = 1.0;
          }
        }
        f.ch4_oxid_depth(c, i) = f.ch4_oxid_depth(c, i) * f.o2stress(c, i);
        f.o2_oxid_depth(c, i) = f.o2_oxid_depth(c, i) * f.o2stress(c, i);
      }
    }
    f.ch4_aere_depth(c, i) = f.ch4_aere_depth(c, i) * f.ch4stress(c, i);
    f.ch4_ebul_depth(c, i) = f.ch4_ebul_depth(c, i) * f.ch4stress(c, i);
    f.o2_decomp_depth(c, i) = f.o2_decomp_depth(c, i) * f.o2stress(c, i);
  }

  for (int j = 1; j <= nlevsoi; ++j) {
    if (j == 1) f.ch4_ebul_total(c) = 0.0;
    f.ch4_ebul_total(c) = f.ch4_ebul_total(c) + f.ch4_ebul_depth(c, j - 1) * x.dz[j];
  }

  double k_h_cc[ch4::NL][2];
  for (int j = 0; j <= nlevsoi; ++j)
    for (int s = 0; s < 2; ++s) k_h_cc[j][s] = CH4KhCC(s, j == 0 ? x.t_grnd : x.t_soisno[j]);

  double source[ch4::NL][2], conc_ch4_bef[ch4::NL];
  for (int j = 1; j <= nlevsoi; ++j) {
    const int i = j - 1;
    if (!q.use_aereoxid_prog) {
      f.ch4_oxid_depth(c, i) = f.ch4_oxid_depth(c, i) + q.aereoxid * f.ch4_aere_depth(c, i);
      f.ch4_aere_depth(c, i) = f.ch4_aere_depth(c, i) - q.aereoxid * f.ch4_aere_depth(c, i);
    }
    source[j][0] = f.ch4_prod_depth(c, i) - f.ch4_oxid_depth(c, i) - f.ch4_aere_depth(c, i) - f.ch4_ebul_depth(c, i);
    if (source[j][0] + f.conc_ch4(c, i) / dt < -1.e-12) {
      ++nerr;
    } else if (f.ch4stress(c, i) < 1.0 && source[j][0] + f.conc_ch4(c, i) / dt > 1.e-12) {
      ++nerr;
    }
    source[j][1] = -f.o2_oxid_depth(c, i) - f.o2_decomp_depth(c, i) + f.o2_aere_depth(c, i);
    if (source[j][1] + f.conc_o2(c, i) / dt < -1.e-12) {
      ++nerr;
    } else if (f.o2stress(c, i) < 1.0 && source[j][1] + f.conc_o2(c, i) / dt > 1.e-12) {
      ++nerr;
    }
    conc_ch4_bef[j] = f.conc_ch4(c, i);
  }

  for (int j = 1; j <= nlevsoi; ++j) {
    if (j == 1) f.ch4_surf_aere(c) = 0.0;
    f.ch4_surf_aere(c) = f.ch4_surf_aere(c) + f.ch4_aere_depth(c, j - 1) * x.dz[j];
  }
  if (jwt != 0) source[jwt][0] = source[jwt][0] + f.ch4_ebul_total(c) / x.dz[jwt];

  double conc_ch4_rel[ch4::NL], conc_o2_rel[ch4::NL], epsilon_t[ch4::NL][2];
  for (int j = 0; j <= nlevsoi; ++j) {
    if (j == 0) {
      conc_ch4_rel[j] = x.c_atm[0];
      conc_o2_rel[j] = x.c_atm[1];
    } else {
      const double h2osoi_vol_min = Kokkos::fmin(x.watsat[j], x.h2osoi_vol[j]);
      double liqfrac;
      if (q.ch4frzout) {
        liqfrac = Kokkos::fmax(0.05, (x.h2osoi_liq[j] / DENH2O + smallnumber) /
                                         (x.h2osoi_liq[j] / DENH2O + x.h2osoi_ice[j] / DENICE + smallnumber));
      } else {
        liqfrac = 1.0;
      }
      if (j <= jwt) {
        for (int s = 0; s < 2; ++s) epsilon_t[j][s] = x.watsat[j] - (1.0 - k_h_cc[j][s]) * h2osoi_vol_min * liqfrac;
      } else {
        for (int s = 0; s < 2; ++s) epsilon_t[j][s] = x.watsat[j] * liqfrac;
      }
      conc_ch4_rel[j] = f.conc_ch4(c, j - 1) / epsilon_t[j][0];
      conc_o2_rel[j] = f.conc_o2(c, j - 1) / epsilon_t[j][1];
    }
  }

  double spec_grnd_cond[2];
  double diffus[ch4::NL], dm1_zm1[ch4::NL], dp1_zp1[ch4::NL];
  double at[ch4::NL], bt[ch4::NL], ct[ch4::NL], rt[ch4::NL];
  double conc_ch4_rel_old[ch4::NL];
  const double organic_max = q.organic_max;
  for (int s = 0; s < 2; ++s) {
    // the snow and ponded-water resistance of the surface boundary
    double snowres = 0.0;
    for (int j = -NLEVSNO + 1; j <= 0; ++j) {
      if (j == -NLEVSNO + 1) {
        if (grnd_ch4_cond(c) < smallnumber && s == 0) grnd_ch4_cond(c) = smallnumber;
        snowres = 0.0;
      }
      if (j >= x.snl + 1) {
        const int k = j + NLEVSNO - 1;
        const double t_soisno_c = x.t_soisno_sno_elm[k] - TFRZ;
        const double icefrac = x.h2osoi_ice_sno_elm[k] / DENICE / x.dz_sno_elm[k];
        const double waterfrac = x.h2osoi_liq_sno_elm[k] / DENH2O / x.dz_sno_elm[k];
        const double airfrac = Kokkos::fmax(1.0 - icefrac - waterfrac, 0.0);
        double snowdiff;
        if (airfrac > 0.05) {
          const double f_a = airfrac / (airfrac + waterfrac);
          snowdiff = (ch4::DConG(s, 0) + ch4::DConG(s, 1) * t_soisno_c) * 1.e-4 * Kokkos::pow(f_a, 10.0 / 3.0) /
                     ((airfrac + waterfrac) * (airfrac + waterfrac)) * q.scale_factor_gasdiff;
        } else {
          const double eps = waterfrac;
          snowdiff = Kokkos::pow(eps, q.satpow) * CH4DConW(s, t_soisno_c) * 1.e-9 * q.scale_factor_liqdiff;
        }
        snowdiff = Kokkos::fmax(snowdiff, smallnumber);
        snowres = snowres + x.dz_sno_elm[k] / snowdiff;
      }
      if (j == 0) {
        double pondres = 0.0;
        if (x.snl == 0 && x.h2osoi_vol[1] > x.watsat[1]) {
          const double t_soisno_c = x.t_soisno[1] - TFRZ;
          double ponddiff;
          if (x.t_soisno[1] <= TFRZ) {
            ponddiff = CH4DConW(s, t_soisno_c) * 1.e-9 * (x.h2osoi_liq[1] / DENH2O + smallnumber) /
                       (x.h2osoi_liq[1] / DENH2O + x.h2osoi_ice[1] / DENICE + smallnumber) * q.scale_factor_liqdiff;
          } else {
            ponddiff = CH4DConW(s, t_soisno_c) * 1.e-9 * q.scale_factor_liqdiff;
          }
          const double pondz = x.dz[1] * (x.h2osoi_vol[1] - x.watsat[1]);
          pondres = pondz / ponddiff;
        }
        if (sat == 1 && x.frac_h2osfc > 0.0 && x.t_h2osfc >= TFRZ) {
          const double t_soisno_c = x.t_h2osfc - TFRZ;
          const double ponddiff = CH4DConW(s, t_soisno_c) * 1.e-9 * q.scale_factor_liqdiff;
          const double pondz = x.h2osfc / 1000.0 / x.frac_h2osfc;
          pondres = pondres + pondz / ponddiff;
        } else if (sat == 1 && x.frac_h2osfc > 0.0) {
          if (x.h2osfc / x.frac_h2osfc > q.capthick) pondres = 1 / smallnumber;
        }
        spec_grnd_cond[s] = 1.0 / (1.0 / grnd_ch4_cond(c) + snowres + pondres);
      }
    }

    // soil diffusivity
    for (int j = 1; j <= nlevsoi; ++j) {
      const double t_soisno_c = x.t_soisno[j] - TFRZ;
      if (j <= jwt) {
        const double h2osoi_vol_min = Kokkos::fmin(x.watsat[j], x.h2osoi_vol[j]);
        const double f_a = 1.0 - h2osoi_vol_min / x.watsat[j];
        const double eps = x.watsat[j] - h2osoi_vol_min;
        double om_frac;
        if (organic_max > 0.0) {
          om_frac = Kokkos::fmin(x.cellorg[j] / organic_max, 1.0);
        } else {
          om_frac = 1.0;
        }
        // gfortran folds x**2._r8 to x*x
        diffus[j] = (ch4::DConG(s, 0) + ch4::DConG(s, 1) * t_soisno_c) * 1.e-4 *
                    (om_frac * Kokkos::pow(f_a, 10.0 / 3.0) / (x.watsat[j] * x.watsat[j]) +
                     (1.0 - om_frac) * (eps * eps) * Kokkos::pow(f_a, 3.0 / x.bsw[j])) *
                    q.scale_factor_gasdiff;
      } else {
        const double eps = x.watsat[j];
        diffus[j] = Kokkos::pow(eps, q.satpow) * CH4DConW(s, t_soisno_c) * 1.e-9 * q.scale_factor_liqdiff;
        if (x.t_soisno[j] <= TFRZ) {
          diffus[j] = diffus[j] * (x.h2osoi_liq[j] / DENH2O + smallnumber) /
                      (x.h2osoi_liq[j] / DENH2O + x.h2osoi_ice[j] / DENICE + smallnumber);
        }
      }
      diffus[j] = Kokkos::fmax(diffus[j], smallnumber);
    }

    // interface conductances
    for (int j = 1; j <= nlevsoi; ++j) {
      const double *dz = x.dz;
      if (j == 1 && j != jwt && j != jwt + 1) {
        dm1_zm1[j] = 1.0 / (1.0 / spec_grnd_cond[s] + dz[j] / (diffus[j] * 2.0));
        dp1_zp1[j] = 2.0 / (dz[j] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j == 1 && j == jwt) {
        dm1_zm1[j] = 1.0 / (1.0 / spec_grnd_cond[s] + dz[j] / (diffus[j] * 2.0));
        dp1_zp1[j] = 2.0 / (dz[j] * k_h_cc[j][s] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j == 1) {
        dm1_zm1[j] = 1.0 / (k_h_cc[j - 1][s] / spec_grnd_cond[s] + dz[j] / (diffus[j] * 2.0));
        dp1_zp1[j] = 2.0 / (dz[j] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j <= nlevsoi - 1 && j != jwt && j != jwt + 1) {
        dm1_zm1[j] = 2.0 / (dz[j] / diffus[j] + dz[j - 1] / diffus[j - 1]);
        dp1_zp1[j] = 2.0 / (dz[j] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j <= nlevsoi - 1 && j == jwt) {
        dm1_zm1[j] = 2.0 / (dz[j] / diffus[j] + dz[j - 1] / diffus[j - 1]);
        dp1_zp1[j] = 2.0 / (dz[j] * k_h_cc[j][s] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j <= nlevsoi - 1) {
        dm1_zm1[j] = 2.0 / (dz[j] / diffus[j] + dz[j - 1] * k_h_cc[j - 1][s] / diffus[j - 1]);
        dp1_zp1[j] = 2.0 / (dz[j] / diffus[j] + dz[j + 1] / diffus[j + 1]);
      } else if (j != jwt + 1) {
        dm1_zm1[j] = 2.0 / (dz[j] / diffus[j] + dz[j - 1] / diffus[j - 1]);
      } else {
        dm1_zm1[j] = 2.0 / (dz[j] / diffus[j] + dz[j - 1] * k_h_cc[j - 1][s] / diffus[j - 1]);
      }
    }

    // Crank-Nicolson matrix
    for (int j = 0; j <= nlevsoi; ++j) {
      conc_ch4_rel_old[j] = conc_ch4_rel[j];
      const double dzj = j > 0 ? x.dz[j] : 0.0;
      if (j == 0) {
        at[j] = 0.0;
        bt[j] = 1.0;
        ct[j] = 0.0;
        rt[j] = x.c_atm[s];
      } else if (j < nlevsoi && j == jwt) {
        at[j] = -0.5 / dzj * dm1_zm1[j];
        bt[j] = epsilon_t[j][s] / dtime_ch4 + 0.5 / dzj * (dp1_zp1[j] * k_h_cc[j][s] + dm1_zm1[j]);
        ct[j] = -0.5 / dzj * dp1_zp1[j];
      } else if (j < nlevsoi && j == jwt + 1) {
        at[j] = -0.5 / dzj * dm1_zm1[j] * k_h_cc[j - 1][s];
        bt[j] = epsilon_t[j][s] / dtime_ch4 + 0.5 / dzj * (dp1_zp1[j] + dm1_zm1[j]);
        ct[j] = -0.5 / dzj * dp1_zp1[j];
      } else if (j < nlevsoi) {
        at[j] = -0.5 / dzj * dm1_zm1[j];
        bt[j] = epsilon_t[j][s] / dtime_ch4 + 0.5 / dzj * (dp1_zp1[j] + dm1_zm1[j]);
        ct[j] = -0.5 / dzj * dp1_zp1[j];
      } else if (j == nlevsoi && j == jwt + 1) {
        at[j] = -0.5 / dzj * dm1_zm1[j] * k_h_cc[j - 1][s];
        bt[j] = epsilon_t[j][s] / dtime_ch4 + 0.5 / dzj * dm1_zm1[j];
        ct[j] = 0.0;
      } else {
        at[j] = -0.5 / dzj * dm1_zm1[j];
        bt[j] = epsilon_t[j][s] / dtime_ch4 + 0.5 / dzj * dm1_zm1[j];
        ct[j] = 0.0;
      }
    }

    double *conc_rel = s == 0 ? conc_ch4_rel : conc_o2_rel;
    for (int j = 1; j <= nlevsoi; ++j) {
      const double source_old = source[j][s];
      const double epsilon_t_old = epsilon_t[j][s];
      const double dzj = x.dz[j];
      if (j < nlevsoi && j == jwt) {
        rt[j] = epsilon_t_old / dtime_ch4 * conc_rel[j] +
                0.5 / dzj *
                    (dp1_zp1[j] * (conc_rel[j + 1] - conc_rel[j] * k_h_cc[j][s]) -
                     dm1_zm1[j] * (conc_rel[j] - conc_rel[j - 1])) +
                0.5 * (source[j][s] + source_old);
      } else if (j < nlevsoi && j == jwt + 1) {
        rt[j] = epsilon_t_old / dtime_ch4 * conc_rel[j] +
                0.5 / dzj *
                    (dp1_zp1[j] * (conc_rel[j + 1] - conc_rel[j]) -
                     dm1_zm1[j] * (conc_rel[j] - conc_rel[j - 1] * k_h_cc[j - 1][s])) +
                0.5 * (source[j][s] + source_old);
      } else if (j < nlevsoi) {
        rt[j] = epsilon_t_old / dtime_ch4 * conc_rel[j] +
                0.5 / dzj *
                    (dp1_zp1[j] * (conc_rel[j + 1] - conc_rel[j]) - dm1_zm1[j] * (conc_rel[j] - conc_rel[j - 1])) +
                0.5 * (source[j][s] + source_old);
      } else if (j == nlevsoi && j == jwt + 1) {
        rt[j] = epsilon_t_old / dtime_ch4 * conc_rel[j] +
                0.5 / dzj * (-dm1_zm1[j] * (conc_rel[j] - conc_rel[j - 1] * k_h_cc[j - 1][s])) +
                0.5 * (source[j][s] + source_old);
      } else {
        rt[j] = epsilon_t_old / dtime_ch4 * conc_rel[j] +
                0.5 / dzj * (-dm1_zm1[j] * (conc_rel[j] - conc_rel[j - 1])) + 0.5 * (source[j][s] + source_old);
      }
    }
    CH4Tridiagonal(0, nlevsoi, at, bt, ct, rt, conc_rel);

    if (s == 0) {
      if (jwt != 0) {
        f.ch4_surf_diff(c) = dm1_zm1[1] * ((conc_ch4_rel[1] + conc_ch4_rel_old[1]) / 2.0 - x.c_atm[s]);
        f.ch4_surf_ebul(c) = 0.0;
      } else {
        f.ch4_surf_diff(c) =
            dm1_zm1[1] * ((conc_ch4_rel[1] + conc_ch4_rel_old[1]) / 2.0 - x.c_atm[s] * k_h_cc[0][s]);
        f.ch4_surf_ebul(c) = f.ch4_ebul_total(c);
      }
      for (int j = 1; j <= nlevsoi; ++j) {
        if (conc_ch4_rel[j] < 0.0) {
          const double deficit = -conc_ch4_rel[j] * epsilon_t[j][0] * x.dz[j];
          conc_ch4_rel[j] = 0.0;
          f.ch4_surf_diff(c) = f.ch4_surf_diff(c) - deficit / dtime_ch4;
        }
      }
    } else {
      for (int j = 1; j <= nlevsoi; ++j) {
        conc_o2_rel[j] = Kokkos::fmax(conc_o2_rel[j], 1.e-12);
        conc_o2_rel[j] = Kokkos::fmin(conc_o2_rel[j], x.c_atm[1] / epsilon_t[j][1]);
      }
    }
  }

  for (int j = 1; j <= nlevsoi; ++j) {
    f.conc_ch4(c, j - 1) = conc_ch4_rel[j] * epsilon_t[j][0];
    f.conc_o2(c, j - 1) = conc_o2_rel[j] * epsilon_t[j][1];
  }

  double errch4 = 0.0;
  for (int j = 1; j <= nlevsoi; ++j) {
    errch4 = errch4 + (f.conc_ch4(c, j - 1) - conc_ch4_bef[j]) * x.dz[j];
    errch4 = errch4 - f.ch4_prod_depth(c, j - 1) * x.dz[j] * dt;
    errch4 = errch4 + f.ch4_oxid_depth(c, j - 1) * x.dz[j] * dt;
  }
  grnd_ch4_cond(c) = spec_grnd_cond[0];
  errch4 = errch4 + (f.ch4_surf_aere(c) + f.ch4_surf_ebul(c) + f.ch4_surf_diff(c)) * dt;
  if (Kokkos::fabs(errch4) < 1.e-8) f.ch4_surf_diff(c) = f.ch4_surf_diff(c) - errch4 / dt;
  return nerr;
}

// ---------------------------------------------------------------- CH4

/// The methane model's column outputs ELM's driver keeps only locally or
/// sends to the gridcell (c2g).
// kELM-only: ELM CH4 locals ch4_prod_tot, ch4_oxid_tot
struct CH4StepCounts {
  int ntran = 0;  // ELM: ch4_tran endrun conditions (sink exceeds source)
  int nbal = 0;   // ELM: CH4 endrun "Methane conservation error"
};

/// ELM: ch4Mod :: CH4 (one natural soil column and its patches), after
/// the gridcell c_atm (computed by the caller into x.c_atm) and the
/// ch4_annualupdate `newrun` flag (over all columns, computed by the caller).
KOKKOS_INLINE_FUNCTION
void CH4Column(int c, int k0, int np, bool newrun, double dt, double dayspyr, double latdeg, double qflx_surf,
               double zwt, double zwt_perched, const CH4Params &q, int nlevdecomp, int nlevdecomp_full,
               const CH4ColumnIn &x, const Array1DI4 &itype, const Array1DReal &wtcol,
               const Kokkos::View<CH4PftParams *> &pft, const Array2DReal &rootfr, const Array2DReal &rootr,
               const Array1DReal &qflx_tran_veg, const Array1DReal &grnd_ch4_cond_patch, const Array1DReal &elai,
               const Array1DReal &frootc, const VegCarbonFlux &vcf, const ColCarbonFlux &ccf,
               const ColNitrogenFlux &cnf, const CH4Vars &m, CH4StepCounts &n) {
  const int nlevsoi = q.nlevsoi;
  const double redoxlags = q.redoxlag * SECSPDAY;
  const double redoxlags_vertical = q.redoxlag_vertical * SECSPDAY;

  const double totcolch4_bef = m.totcolch4(c);
  m.totcolch4(c) = 0.0;
  double qflxlags;
  if (latdeg < 45.0) {
    qflxlags = q.qflxlagd * SECSPDAY;
  } else {
    qflxlags = q.qflxlagd * SECSPDAY * q.highlatfact;
  }
  m.qflx_surf_lag(c) = m.qflx_surf_lag(c) * Kokkos::exp(-dt / qflxlags) + qflx_surf * (1.0 - Kokkos::exp(-dt / qflxlags));
  if (q.fin_use_fsat) {
    m.finundated(c) = x.frac_h2osfc;
  } else {
    if (m.zwt0(c) > 0.0) {
      double zwt_actual;
      if (zwt_perched < x.z[nlevsoi] - 1.e-5 && zwt_perched < zwt) {
        zwt_actual = zwt_perched;
      } else {
        zwt_actual = zwt;
      }
      m.finundated(c) = m.f0(c) * Kokkos::exp(-zwt_actual / m.zwt0(c)) + m.p3(c) * m.qflx_surf_lag(c);
    } else {
      m.finundated(c) = m.p3(c) * m.qflx_surf_lag(c);
    }
  }
  m.finundated(c) = Kokkos::fmax(Kokkos::fmin(m.finundated(c), 1.0), 0.0);
  if (redoxlags > 0.0) {
    m.finundated_lag(c) =
        m.finundated_lag(c) * Kokkos::exp(-dt / redoxlags) + m.finundated(c) * (1.0 - Kokkos::exp(-dt / redoxlags));
  } else {
    m.finundated_lag(c) = m.finundated(c);
  }

  for (int j = 1; j <= nlevsoi; ++j) {
    if (j == 1) m.ch4_dfsat_flux(c) = 0.0;
    if (m.fsat_bef(c) != SPVAL && m.finundated(c) > m.fsat_bef(c)) {
      const double dfsat = m.finundated(c) - m.fsat_bef(c);
      m.sat.conc_ch4(c, j - 1) =
          (m.fsat_bef(c) * m.sat.conc_ch4(c, j - 1) + dfsat * m.unsat.conc_ch4(c, j - 1)) / m.finundated(c);
    } else if (m.fsat_bef(c) != SPVAL && m.finundated(c) < m.fsat_bef(c)) {
      m.ch4_dfsat_flux(c) = m.ch4_dfsat_flux(c) + (m.fsat_bef(c) - m.finundated(c)) *
                                                      (m.sat.conc_ch4(c, j - 1) - m.unsat.conc_ch4(c, j - 1)) *
                                                      x.dz[j] / dt * ch4::CATOMW / 1000.0;
    }
  }

  CH4AnnualUpdateColumn(c, k0, np, newrun, dt, dayspyr, m, vcf, ccf.somhr(c));

  // p2c of the boundary-layer conductance
  m.grnd_ch4_cond(c) = 0.0;
  for (int p = k0; p < k0 + np; ++p)
    if (wtcol(p) > 0.0) m.grnd_ch4_cond(c) = m.grnd_ch4_cond(c) + grnd_ch4_cond_patch(p) * wtcol(p);

  for (int sat = 0; sat <= 1; ++sat) {
    int jwt;
    const CH4VarsSat &f = sat == 0 ? m.unsat : m.sat;
    if (sat == 0) {
      jwt = CH4GetJwt(x, q.f_sat, nlevsoi);
      m.zwt_ch4_unsat(c) = x.zi[jwt];
      for (int j = 1; j <= nlevsoi; ++j) {
        if (j > jwt && redoxlags_vertical > 0.0) {
          m.layer_sat_lag(c, j - 1) = m.layer_sat_lag(c, j - 1) * Kokkos::exp(-dt / redoxlags_vertical) +
                                      (1.0 - Kokkos::exp(-dt / redoxlags_vertical));
        } else if (redoxlags_vertical > 0.0) {
          m.layer_sat_lag(c, j - 1) = m.layer_sat_lag(c, j - 1) * Kokkos::exp(-dt / redoxlags_vertical);
        } else if (j > jwt) {
          m.layer_sat_lag(c, j - 1) = 1.0;
        } else {
          m.layer_sat_lag(c, j - 1) = 0.0;
        }
      }
    } else {
      jwt = 0;
    }
    CH4ProdColumn(c, k0, np, jwt, sat, q, nlevdecomp, nlevdecomp_full, x, itype, wtcol, rootfr, vcf, ccf, cnf, m, f);
    CH4OxidColumn(c, jwt, sat, q, x, f);
    CH4AereColumn(c, k0, np, jwt, sat, dt, q, x, itype, wtcol, pft, rootr, qflx_tran_veg, rootfr,
                  grnd_ch4_cond_patch, vcf, frootc, elai, f);
    CH4EbulColumn(c, jwt, sat, dt, q, x, f);
    n.ntran += CH4TranColumn(c, jwt, sat, dt, q, x, m.grnd_ch4_cond, f);
  }

  double ch4_oxid_tot = 0.0, ch4_prod_tot = 0.0;
  const double fin = m.finundated(c);
  for (int j = 1; j <= nlevsoi; ++j) {
    if (j == 1) {
      const double totalsat = m.sat.ch4_surf_diff(c) + m.sat.ch4_surf_aere(c) + m.sat.ch4_surf_ebul(c);
      const double totalunsat = m.unsat.ch4_surf_diff(c) + m.unsat.ch4_surf_aere(c) + m.unsat.ch4_surf_ebul(c);
      m.ch4_surf_flux_tot(c) = (fin * totalsat + (1.0 - fin) * totalunsat) * ch4::CATOMW / 1000.0;
    }
    ch4_oxid_tot = ch4_oxid_tot +
                   (fin * m.sat.ch4_oxid_depth(c, j - 1) + (1.0 - fin) * m.unsat.ch4_oxid_depth(c, j - 1)) * x.dz[j] *
                       ch4::CATOMW;
    ch4_prod_tot = ch4_prod_tot +
                   (fin * m.sat.ch4_prod_depth(c, j - 1) + (1.0 - fin) * m.unsat.ch4_prod_depth(c, j - 1)) * x.dz[j] *
                       ch4::CATOMW;
  }
  if (m.fsat_bef(c) != SPVAL) m.ch4_surf_flux_tot(c) = m.ch4_surf_flux_tot(c) + m.ch4_dfsat_flux(c);
  m.fsat_bef(c) = m.finundated(c);

  for (int j = 1; j <= nlevsoi; ++j) {
    m.totcolch4(c) = m.totcolch4(c) +
                     (fin * m.sat.conc_ch4(c, j - 1) + (1.0 - fin) * m.unsat.conc_ch4(c, j - 1)) * x.dz[j] * ch4::CATOMW;
    if (j == nlevsoi && totcolch4_bef != SPVAL) {
      const double errch4 =
          m.totcolch4(c) - totcolch4_bef - dt * (ch4_prod_tot - ch4_oxid_tot - m.ch4_surf_flux_tot(c) * 1000.0);
      if (Kokkos::fabs(errch4) > 1.e-7) n.nbal += 1;
    }
  }
}

}  // namespace KELM
