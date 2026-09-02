/// @file BalanceCheckImpl.h
/// BeginColWaterBalance — ELM BalanceCheckMod.F90:46.
///
/// ELM calls this near the top of the timestep (elm_driver.F90:559), before
/// any physics, so ELMxx dispatches it first in the kernel loop. It takes the
/// column's water inventory before anything moves; ColWaterBalanceCheck later
/// differences that against `endwb` plus the step's fluxes.
///
/// Natural (non-lake) columns only. ELM's urban branch drops h2osfc and the
/// aquifer from the inventory and is kept here because the check is cheap and
/// `ctype` is already to hand, but no ELMxx natural column is urban today.
#ifndef ELMXX_BALANCE_CHECK_IMPL_H
#define ELMXX_BALANCE_CHECK_IMPL_H

#include "private/BalanceCheckData.h"
#include "private/Constants.h"

#include <Kokkos_Core.hpp>

namespace ELMXX {

inline void BeginColWaterBalanceColumn(const BalanceCheckData &d) {
  Kokkos::parallel_for(
      "BeginColWaterBalance", d.numFilterC, KOKKOS_LAMBDA(const int fc) {
        const int c = d.filter_nolakec(fc);
        const int ct = d.ctype(c);

        // ── p2c: patch canopy water onto its column ──
        // ELM does this with subgridAveMod's p2c, an unweighted-'unity'
        // wtcol average. Same reduction the history PATCH_TO_COL level uses,
        // including testing wtcol > 0 *before* the multiply so a zero-weight
        // patch carrying a junk value cannot poison the sum.
        double h2ocan_c = 0.0;
        const int np = d.col_npfts(c);
        const int p0 = d.col_pfti(c);
        for (int pi = 0; pi < np; ++pi) {
          const int p = p0 + pi;
          if (d.wtcol(p) > 0.0) h2ocan_c += d.h2ocan(p) * d.wtcol(p);
        }
        d.h2ocan_col(c) = h2ocan_c;

        const bool is_urban_no_perv =
            (ct == ICOL_ROOF || ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL ||
             ct == ICOL_ROAD_IMPERV);

        double wb;
        if (is_urban_no_perv) {
          wb = h2ocan_c + d.h2osno(c);
        } else {
          wb = h2ocan_c + d.h2osno(c) + d.h2osfc(c) + d.wa(c);
        }

        const bool is_wall_roof =
            (ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL || ct == ICOL_ROOF);
        for (int j = 0; j < NLEVGRND; ++j) {
          if (is_wall_roof && j >= NLEVURB) continue;
          wb += d.h2osoi_ice(c, j) + d.h2osoi_liq(c, j);
        }

        // Zero unless FATES is active, but carried so the inventory matches
        // endwb's term for term.
        wb += d.total_plant_stored_h2o(c);

        d.begwb(c) = wb;
      });
  Kokkos::fence();
}

} // namespace ELMXX

#endif // ELMXX_BALANCE_CHECK_IMPL_H
