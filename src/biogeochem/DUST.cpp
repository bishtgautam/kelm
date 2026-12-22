/// @file DUST.cpp
/// Launches and C API for dust emission and turbulent dry deposition (ELM
/// DUSTMod). The per-patch physics are in DUSTImpl.h.
///
/// ELM runs DustEmission over filter_nolakep and DustDryDep over every
/// active patch, after LakeFluxes and before LakeTemperature
/// (elm_driver.F90). kELM runs one step entry, kELMComputeDust, at that
/// position (kELMDriver.cpp):
///   - natural patches: emission and dry deposition;
///   - glacier, lake, urban: dry deposition. ELM zeroes the emission of
///     every patch first and fills only soil and crop patches, so the other
///     surfaces' emission is the zero the export and history give them.

#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/UrbanSurface.h"
#include "biogeochem/DUSTImpl.h"

#include <Kokkos_Core.hpp>
#include <stdexcept>

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

namespace {

/// Emission and dry deposition on every patch of a soil surface (natural or
/// crop), one column at a time: the landunit's mean VAI first, then each of
/// its patches. A natural landunit is its one column. A crop landunit holds a
/// column per crop, so its mean comes in as `tlai_crop`, by `lun`.
// ELM: DUSTMod :: DustEmission, DustDryDep (soil and crop patches)
void DustSoilSurface(const char *label, int nc, const NaturalColumnData &col,
                     const NaturalPatchData &pch, const CellData &cell,
                     const DustNaturalData &d, const DustConstants k,
                     const Array1DI4 &lun = Array1DI4(),
                     const Array1DReal &tlai_crop = Array1DReal()) {
  if (nc <= 0) return;
  const bool forcing = cell.forc_rho.data() != nullptr;
  const bool crop = lun.data() != nullptr;
  Kokkos::View<int> bad("dust_bad");

  Kokkos::parallel_for(label, nc, KOKKOS_LAMBDA(const int c) {
    const int p0 = col.col_pfti(c), np = col.col_npfts(c);
    // ELM: tlai_lu, the wtlunit-weighted mean tlai+tsai over the landunit's
    // active patches of nonzero weight (wtlunit == wtcol on a natural
    // landunit, which has one column).
    double sumwt = 0.0, tlai_lu = SPVAL;
    if (crop) {
      tlai_lu = tlai_crop(lun(c));
    } else {
      for (int p = p0; p < p0 + np; ++p)
        DustVaiAccumulate(pch.patch_active(p) != 0, pch.wtcol(p), pch.tlai(p) + pch.tsai(p),
                          tlai_lu, sumwt);
      if (!DustVaiFinish(sumwt, tlai_lu)) bad() = 1;
    }

    const int g = col.col_gridcell(c);
    const double forc_rho = forcing ? cell.forc_rho(g) : col.forc_rho_col(c);
    const double forc_pbot = forcing ? cell.forc_pbot(g) : col.forc_pbot_col(c);
    const double forc_t = forcing ? cell.forc_t(g) : col.snowsoil.forc_t_col(c);
    const double frac_sno = col.snowsoil.frac_sno(c);

    for (int p = p0; p < p0 + np; ++p) {
      const bool soil_or_crop = pch.is_on_soil_col(p) != 0 || pch.is_on_crop_col(p) != 0;
      const double lnd = DustMobilizableFraction(soil_or_crop, tlai_lu, frac_sno);
      if (lnd > 1.0 || lnd < 0.0) bad() = 2;
      d.lnd_frc_mbl(p) = lnd;
      double flx[NDST] = {0.0, 0.0, 0.0, 0.0};
      double tot = 0.0;
      if (lnd > 0.0) {
        const double ttl = DustEmissionTotal(
            k, lnd, forc_rho, col.watsat(c, 0), col.h2osoi_vol(c, 0),
            col.snowsoil.h2osoi_liq_soi(c, 0), col.snowsoil.h2osoi_ice_soi(c, 0),
            d.gwc_thr(c), d.mss_frc_cly_vld(c), 1.0 /* ELM: mbl_bsn_fct, InitCold */,
            pch.fvdiag.fv(p), pch.fvdiag.u10(p));
        DustEmissionBins(k, ttl, flx, tot);
      }
      d.flx_mss_vrt_dst1(p) = flx[0];
      d.flx_mss_vrt_dst2(p) = flx[1];
      d.flx_mss_vrt_dst3(p) = flx[2];
      d.flx_mss_vrt_dst4(p) = flx[3];
      d.flx_mss_vrt_dst_tot(p) = tot;

      double v[NDST];
      DustDryDepVelocity(k, forc_t, forc_pbot, forc_rho, pch.fvdiag.fv(p), pch.ram1(p), v);
      d.vlc_trb1(p) = v[0];
      d.vlc_trb2(p) = v[1];
      d.vlc_trb3(p) = v[2];
      d.vlc_trb4(p) = v[3];
    }
  });
  Kokkos::fence();
  int h = 0;
  Kokkos::deep_copy(h, bad);
  if (h == 1) throw std::runtime_error("DustEmission: sumwt is greater than 1.0");
  if (h == 2) throw std::runtime_error("DustEmission: lnd_frc_mbl outside [0, 1]");
}

/// Every crop landunit's mean VAI, over all its columns' patches in ELM's
/// patch order.
// ELM: DUSTMod :: DustEmission (tlai_lu loop, crop landunits)
void DustCropVai(_p_kELM &e) {
  const auto &a = e.cropAux;
  if (a.numLandunits == 0) throw std::logic_error("dust on crop needs kELMSetCropLandunits");
  const NaturalColumnData col = e.cropCol;
  const NaturalPatchData pch = e.cropPatch;
  const Array1DI4 lun = a.col_landunit;
  const Array1DReal wt = a.wtlunit, vai = a.tlai_lu;
  const int nc = e.numCropColumns;
  int bad = 0;
  Kokkos::parallel_reduce("DustCropVai", a.numLandunits, KOKKOS_LAMBDA(const int l, int &err) {
    double sumwt = 0.0, tlai_lu = SPVAL;
    // The landunit's columns are contiguous, landunits in column order.
    int lo = 0, hi = nc;
    while (lo < hi) {
      const int mid = (lo + hi) / 2;
      if (lun(mid) < l) lo = mid + 1; else hi = mid;
    }
    for (int c = lo; c < nc && lun(c) == l; ++c)
      for (int p = col.col_pfti(c); p < col.col_pfti(c) + col.col_npfts(c); ++p)
        DustVaiAccumulate(pch.patch_active(p) != 0, wt(c) * pch.wtcol(p),
                          pch.tlai(p) + pch.tsai(p), tlai_lu, sumwt);
    if (!DustVaiFinish(sumwt, tlai_lu)) err += 1;
    vai(l) = tlai_lu;
  }, bad);
  if (bad > 0) throw std::runtime_error("DustEmission: sumwt is greater than 1.0");
}

/// Dry deposition on n entities of a surface other than natural, from
/// their cell's forcing and their own fv and ram1.
// ELM: DUSTMod :: DustDryDep (glacier, lake and urban patches)
void DustDryDepSurface(const char *label, int n, const Array1DI4 &gridcell,
                       const CellData &cell, const Array1DReal &fv, const Array1DReal &ram1,
                       const DustConstants &k, const DustDryDepData &d) {
  if (n <= 0) return;
  Kokkos::parallel_for(label, n, KOKKOS_LAMBDA(const int i) {
    const int g = gridcell(i);
    double v[NDST];
    DustDryDepVelocity(k, cell.forc_t(g), cell.forc_pbot(g), cell.forc_rho(g), fv(i), ram1(i), v);
    d.vlc_trb1(i) = v[0];
    d.vlc_trb2(i) = v[1];
    d.vlc_trb3(i) = v[2];
    d.vlc_trb4(i) = v[3];
  });
  Kokkos::fence();
}

} // namespace

void ComputeDust(_p_kELM &e) {
  DustSoilSurface("DustNatural", e.numNaturalColumns, e.naturalCol, e.naturalPatch, e.cell,
                  e.dustNat, e.dustConst);
  // The crop surface (crop plan C5): emission and dry deposition on crop
  // patches, as on natural ones (ELM: soil and crop patches alike).
  if (e.cropStepActive && e.cropAllocated && e.numCropColumns > 0) {
    DustCropVai(e);
    DustSoilSurface("DustCrop", e.numCropColumns, e.cropCol, e.cropPatch, e.cell,
                    e.cropAux.dust, e.dustConst, e.cropAux.col_landunit, e.cropAux.tlai_lu);
  }
  if (e.cell.forc_rho.data() == nullptr) return;  // standalone: natural only
  if (e.glacierSurfaceAllocated)
    DustDryDepSurface("DustDryDepGlacier", e.numGlacierColumns, e.glacier.col_gridcell, e.cell,
                      e.glacier.fvdiag.fv, e.glacier.ram1, e.dustConst, e.dustGlacier);
  if (e.lakeSurfaceAllocated)
    DustDryDepSurface("DustDryDepLake", e.numLakeColumns, e.lakeCol.col_gridcell, e.cell,
                      e.lakeCol.fvdiag.fv, e.lakeCol.ram1, e.dustConst, e.dustLake);
  if (e.urbanSurfaceAllocated && e.numUrbanLandunits > 0) {
    // ELM's urban fv and ram1 are landunit values (FrictionVelocity's
    // landunit_index form; ram1(p) = ramu(l) on every patch of the landunit).
    const UrbanSurfaceRef roof = MakeUrbanSurfaceRef(e, 0);
    DustDryDepSurface("DustDryDepUrban", e.numUrbanLandunits, e.urban.gridcell, e.cell,
                      e.urban.fvdiag.fv, roof.energy.ram1, e.dustConst, e.dustUrban);
  }
}

} // namespace KELM

// ── C API ────────────────────────────────────────────────────────────────

void kELMSetDustEmisScheme(kELMType elm, int scheme, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || (scheme != 1 && scheme != 2)) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->dustConst = KELM::InitDustVars(scheme);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMSetDustSoilStatics(kELMType elm, const double *gwc_thr, const double *mss_frc_cly_vld,
                            int n, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || gwc_thr == nullptr || mss_frc_cly_vld == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (n != elm->numNaturalColumns) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  auto a = Kokkos::create_mirror_view(elm->dustNat.gwc_thr);
  auto b = Kokkos::create_mirror_view(elm->dustNat.mss_frc_cly_vld);
  for (int i = 0; i < n; ++i) {
    a(i) = gwc_thr[i];
    b(i) = mss_frc_cly_vld[i];
  }
  Kokkos::deep_copy(elm->dustNat.gwc_thr, a);
  Kokkos::deep_copy(elm->dustNat.mss_frc_cly_vld, b);
  *status = KELM_SUCCESS;
}

void kELMComputeDust(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeDust(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}
