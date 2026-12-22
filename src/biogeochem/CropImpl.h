#ifndef KELM_CROP_IMPL_H
#define KELM_CROP_IMPL_H

/// @file CropImpl.h
/// ELM's CropMod (reference ET and the planting month) and the crop
/// parameters CropType and pftvarcon hold, kELM crop plan C7.
///
/// Literals and the order of operations follow ELM. CropMod's locals are
/// initialized in their declarations (implicitly SAVEd); none is assigned
/// after its declaration but c2, which is recomputed on every call.

#include <Kokkos_Core.hpp>
#include <cmath>

namespace KELM {

// ELM: CropType tcvp, tcvt, cst
constexpr double CROP_TCVP = 0.4;   // precipitation CV threshold for seasonality
constexpr double CROP_TCVT = 0.01;  // temperature CV threshold for seasonality
constexpr double CROP_CST = 283.0;  // cold-season temperature threshold [K]
// ELM: PhenologyMod NOT_Planted, NOT_Harvested
constexpr int CROP_NOT_PLANTED = 999;
constexpr int CROP_NOT_HARVESTED = 999;

/// The pftvarcon crop parameters the crop phenology and allocation read, by itype.
/// min/maxplantjday are CropPhenologyInit's int(get_calday(MMDD, 0)) per
/// hemisphere (index 0 north, 1 south), computed on the host.
// kELM-only: ELM pftvarcon module variables, by itype
struct CropPftParams {
  double iscft = 0.0;          // ELM: pftvarcon iscft — 1 for a prognostic crop type
  double percrop = 0.0;        // ELM: pftvarcon percrop — 1 for a perennial crop
  double planttemp = 0.0;      // ELM: pftvarcon planttemp — 10-day mean temperature to plant [K]
  double minplanttemp = 0.0;   // ELM: pftvarcon minplanttemp — 10-day mean minimum temperature to plant [K]
  double gddmin = 0.0;         // ELM: pftvarcon gddmin — minimum 20-year GDD to plant [ddays]
  double hybgdd = 0.0;         // ELM: pftvarcon hybgdd — GDD to maturity [ddays]
  double lfemerg = 0.0;        // ELM: pftvarcon lfemerg — leaf emergence, fraction of gddmaturity
  double grnfill = 0.0;        // ELM: pftvarcon grnfill — grain fill, fraction of gddmaturity
  double mxmat = 0.0;          // ELM: pftvarcon mxmat — maximum days to maturity
  double baset = 0.0;          // ELM: pftvarcon baset — GDD base temperature [degC]
  double mxtmp = 0.0;          // ELM: pftvarcon mxtmp — GDD daily maximum [degC]
  double manunitro = 0.0;      // ELM: pftvarcon manunitro — maximum manure N [kgN/m2]
  double presharv = 0.0;       // ELM: pftvarcon presharv — fraction of residue harvested
  double fyield = 0.0;         // ELM: pftvarcon fyield — fraction of grain harvested
  double convfact = 0.0;       // ELM: pftvarcon convfact — grain C to bu/acre
  double minplantjday_nh = 0.0;  // ELM: PhenologyMod minplantjday(ivt, inNH)
  double minplantjday_sh = 0.0;  // ELM: PhenologyMod minplantjday(ivt, inSH)
  double maxplantjday_nh = 0.0;  // ELM: PhenologyMod maxplantjday(ivt, inNH)
  double maxplantjday_sh = 0.0;  // ELM: PhenologyMod maxplantjday(ivt, inSH)
  double wcereal = 0.0;        // kELM-only: 1 for ELM's nwcereal or nwcerealirrig
  double corn = 0.0;           // kELM-only: 1 for ELM's ncorn or ncornirrig
  double scereal = 0.0;        // kELM-only: 1 for ELM's nscereal or nscerealirrig
  double soybean = 0.0;        // kELM-only: 1 for ELM's nsoybean or nsoybeanirrig
  double nsoybean = 0.0;       // kELM-only: 1 for ELM's nsoybean alone (TotalNPDemand does not test nsoybeanirrig)
  // Perennial crops.
  double senestemp = 0.0;      // ELM: pftvarcon senestemp — 10-day mean temperature below which a perennial senesces [K]
  double min_days_senes = 0.0; // ELM: pftvarcon min_days_senes — minimum days from onset to senescence
  double sugarcane = 0.0;      // kELM-only: 1 for ELM's nsugarcane or nsugarcaneirrig
  // Allocation (C8).
  double arooti = 0.0;         // ELM: pftvarcon arooti — root allocation at emergence
  double arootf = 0.0;         // ELM: pftvarcon arootf — root allocation at maturity
  double aleaff = 0.0;         // ELM: pftvarcon aleaff — final leaf allocation
  double astemf = 0.0;         // ELM: pftvarcon astemf — final stem allocation
  double fleafi = 0.0;         // ELM: pftvarcon fleafi — leaf share of the non-root allocation at emergence
  double bfact = 0.0;          // ELM: pftvarcon bfact — exponent of the leaf allocation curve
  double declfact = 0.0;       // ELM: pftvarcon declfact — shift of the end of the leaf and stem decline
  double allconsl = 0.0;       // ELM: pftvarcon allconsl — power of the leaf decline
  double allconss = 0.0;       // ELM: pftvarcon allconss — power of the stem decline
  double fleafcn = 0.0;        // ELM: pftvarcon fleafcn — leaf C:N during grain fill [gC/gN]
  double ffrootcn = 0.0;       // ELM: pftvarcon ffrootcn — fine root C:N during grain fill (0: no retranslocation) [gC/gN]
  double fstemcn = 0.0;        // ELM: pftvarcon fstemcn — stem C:N during grain fill [gC/gN]
  double graincn = 0.0;        // ELM: pftvarcon graincn — grain C:N [gC/gN]
  double graincp = 0.0;        // ELM: pftvarcon graincp — grain C:P [gC/gP]
};

/// Reference evapotranspiration of one step [mm].
// ELM: CropMod :: calculate_eto
KOKKOS_INLINE_FUNCTION
double CalculateEto(double T, double rn, double g, double p, double rh, double u, double dt) {
  const double tfrz = 273.15;  // ELM: elm_varcon tfrz = SHR_CONST_TKFRZ
  const double c1 = 0.408, c3 = 0.34, c4 = 900.0, c5 = 237.3;
  const double conv1 = 1000000.0, conv2 = 1000.0;
  const double esc1 = 0.6108, esc2 = 17.27, dc1 = 4098.0, gc1 = 0.000665;
  const double c2 = c4 / (86400.0 / dt);
  const double t_c = T - tfrz;
  const double rn_c = rn * dt / conv1;
  const double g_c = g * dt / conv1;
  const double p_c = p / conv2;
  const double es_c = esc1 * Kokkos::exp((esc2 * t_c) / (t_c + c5));
  const double ea = (rh / 100) * (es_c);
  const double tc5 = t_c + c5;
  const double delta = (dc1 * (esc1 * Kokkos::exp((esc2 * t_c) / (t_c + c5)))) / (tc5 * tc5);
  const double gamma1 = gc1 * p_c;
  double eto = (c1 * delta * (rn_c - g_c) + gamma1 * (c2 / (t_c + c5)) * u * (es_c - ea)) /
               (delta + gamma1 * (1 + c3 * u));
  eto = Kokkos::fmax(eto, 0.0);
  return eto;
}

/// The month to plant, from the year's mean monthly temperatures and 4-month
/// P:ETo sums (both ELM month order: temp[0] is January).
// ELM: CropMod :: plant_month
KOKKOS_INLINE_FUNCTION
double PlantMonth(double planttemp, double cvt, double cvp, const double *temp, const double *p2e,
                  int minplantjday) {
  const int month[12] = {10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8, 9};
  const int jday[12] = {1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335};
  int i = 0;
  double t_m = 1.0;  // indx(1)
  while ((temp[i] < planttemp || jday[i] < minplantjday) && i < 11) {
    i = i + 1;
    t_m = static_cast<double>(i + 1);  // indx(i)
  }
  double tmin = temp[0];
  int imax = 0;
  for (int m = 1; m < 12; ++m) {
    if (temp[m] < tmin) tmin = temp[m];
    if (p2e[m] > p2e[imax]) imax = m;  // maxloc: the first maximum
  }
  if (cvp > CROP_TCVP) {
    if (cvt >= CROP_TCVT) {
      if (tmin < CROP_CST) return t_m;
      return static_cast<double>(month[imax]);
    }
    return static_cast<double>(month[imax]);
  } else if (cvt > CROP_TCVT) {
    return t_m;
  }
  return 1.0;
}

}  // namespace KELM

#endif
