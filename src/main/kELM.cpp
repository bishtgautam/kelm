/// @file kELM.cpp
/// C API implementation for the kELM library.

#include "kELM.h"
#include "utils/DataTypes.h"
#include "main/ELMImpl.h"
#include "utils/GetViewHelpers.h"
#include "utils/SetViewHelpers.h"
#include "utils/Validation.h"
#include "utils/Timers.h"

// Kernel implementations
#include "biogeophys/SoilWaterMovementImpl.h"
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SnowSnicarRTImpl.h"
#include "biogeophys/SnowSnicarAgeImpl.h"
#include "main/SnowIndexing.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SoilHydrologyImpl.h"
#include "biogeophys/RootWaterUpdateImpl.h"
#include "biogeophys/SoilMoistStressImpl.h"
#include "biogeophys/SoilTemperature_GroundHeatFluxImpl.h"
#include "biogeophys/SurfaceAlbedoImpl.h"
#include "main/ForcingDerivedImpl.h"
#include "main/Atm2LndImpl.h"
#include "main/SnowIndexing.h"
#include "biogeophys/PhotosynForcingImpl.h"
#include "biogeochem/SatellitePhenologyImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"
#include "biogeophys/BalanceCheckImpl.h"
#include "main/ColumnSurface.h"
#include "biogeophys/LakeFluxesImpl.h"
#include "biogeophys/LakeTemperatureImpl.h"
#include "biogeophys/LakeHydrologyImpl.h"

// Forward declarations — implemented in SurfaceRadiation.cpp / UrbanRadiation.cpp / CanopyHydrology.cpp / CanopySunShadeFractions.cpp / CanopyTemperature.cpp / CanopyFluxes.cpp
namespace KELM {
void ComputeSurfaceRadiation(_p_kELM &elm, const ColumnSurfaceRef &s);
void ComputeUrbanRadiation(_p_kELM &elm);
void ComputeUrbanFluxes(_p_kELM &elm);
void ComputeUrbanAlbedo(_p_kELM &elm);
void ComputeCanopyHydrology(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime);
void ComputeSnowWater(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime);
void ComputeSnowCompaction(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime);
void ComputeSnowLayers(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime);
void ComputeCanopySunShadeFractions(_p_kELM &elm, const ColumnSurfaceRef &s);
void ComputeCanopyTemperature(_p_kELM &elm, const ColumnSurfaceRef &s);
void ComputeBareGroundFluxes(_p_kELM &elm, const ColumnSurfaceRef &s);
void ComputeCanopyFluxes(_p_kELM &elm, const ColumnSurfaceRef &s, const Real dtime);
void RegisterAllHistoryFields(_p_kELM &elm); // History.cpp
void RegisterHydrStressHistory(_p_kELM &elm); // History.cpp
void RegisterBgcHistoryFields(_p_kELM &elm); // BgcHistory.cpp
}

// The public opaque handle points to the internal implementation struct.
struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

extern "C" {

void kELMCreate(int numNaturalColumns, int numNaturalPatches,
                 int numUrbanLandunits,
                 kELMType *elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numNaturalColumns <= 0 || numNaturalPatches <= 0 ||
      numUrbanLandunits < 0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    *elm = new _p_kELM(numNaturalColumns, numNaturalPatches,
                        numUrbanLandunits);
    KELM::RegisterAllHistoryFields(**elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMDestroy(kELMType *elm, kELMErrorCode *status) {
  if (elm == nullptr || *elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    delete *elm;
    *elm = nullptr;
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — Column-level inputs
 * =================================================================== */

void kELMSetSnl(kELMType elm, const int *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.snl, values, length, status);
}

void kELMSetSnowDepth(kELMType elm, const double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.snow_depth, values, length, status);
}

void kELMSetFracSno(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.frac_sno, values, length, status);
}

void kELMSetForcAer(kELMType elm, const double *values, const int size[2],
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.snowsoil.forc_aer, values, size, status);
}

void kELMSetAlbgrd(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albgrd, values, size, status);
}

void kELMSetAlbgri(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albgri, values, size, status);
}

void kELMSetAlbsod(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albsod, values, size, status);
}

void kELMSetAlbsoi(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albsoi, values, size, status);
}

void kELMSetAlbsndHst(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albsnd_hst, values, size, status);
}

void kELMSetAlbsniHst(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.albsni_hst, values, size, status);
}

namespace {

/// Copy a host buffer into a 2D device view, checking the shape first.
bool FillTable2D(KELM::Array2DR8 dev, const double *src, int n1, int n2) {
  if (src == nullptr) return false;
  if (static_cast<int>(dev.extent(0)) != n1 ||
      static_cast<int>(dev.extent(1)) != n2) return false;
  auto h = Kokkos::create_mirror_view(dev);
  for (int a = 0; a < n1; ++a)
    for (int b = 0; b < n2; ++b) h(a, b) = src[static_cast<size_t>(a) * n2 + b];
  Kokkos::deep_copy(dev, h);
  return true;
}

bool FillTable3D(KELM::Array3DR8 dev, const double *src, int n1, int n2, int n3) {
  if (src == nullptr) return false;
  if (static_cast<int>(dev.extent(0)) != n1 ||
      static_cast<int>(dev.extent(1)) != n2 ||
      static_cast<int>(dev.extent(2)) != n3) return false;
  auto h = Kokkos::create_mirror_view(dev);
  for (int a = 0; a < n1; ++a)
    for (int b = 0; b < n2; ++b)
      for (int cc = 0; cc < n3; ++cc)
        h(a, b, cc) = src[(static_cast<size_t>(a) * n2 + b) * n3 + cc];
  Kokkos::deep_copy(dev, h);
  return true;
}

} // namespace

/// Push the pure-snow Mie tables. Each array is (NUMRAD_SNW, IDX_MIE_SNW_MX)
/// in C order, which is the same memory Fortran gets reading the NetCDF into
/// a (radius, band) array -- so the flat buffer maps straight across.
/// Push the aerosol Mie tables. Each array is (NAER_SNW, NUMRAD_SNW) in C
/// order -- species-major, so a Fortran (band, species) array crosses as-is.
void kELMSetSnicarAerosolOptics(kELMType elm, const double *ss_alb_aer,
                                 const double *asm_prm_aer,
                                 const double *ext_cff_aer,
                                 kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The snow tables allocate the whole struct; if they have not been pushed
    // yet this would write into unallocated views.
    if (!elm->snicarOpticsSet) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    const int na = KELM::NAER_SNW, nb = KELM::NUMRAD_SNW;
    const bool ok =
        FillTable2D(elm->snicarOptics.ss_alb_aer,      ss_alb_aer,  na, nb) &&
        FillTable2D(elm->snicarOptics.asm_prm_aer,     asm_prm_aer, na, nb) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_aer, ext_cff_aer, na, nb);
    if (!ok) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/// Push the absorption enhancement of BC inside ice grains, (NICE_BCINT,
/// NUMRAD_SNW) in C order, at MODAL_AER's fixed BC size. Never called without
/// kelm_modal_aer: the table is then 1 and the optics are ELM's bulk ones.
void kELMSetSnicarBcEnhancement(kELMType elm, const double *bcint_enh,
                                 kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (!elm->snicarOpticsSet ||
        !FillTable2D(elm->snicarOptics.bcint_enh, bcint_enh, KELM::NICE_BCINT,
                     KELM::NUMRAD_SNW)) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/// ELM's MODAL_AER treatment of BC and OC in snow, on or off (the default).
/// The optics also need the modal tables (kELMSetSnicarAerosolOptics species
/// 1-2 and kELMSetSnicarBcEnhancement).
// kELM-only: ELM selects it at compile time (#ifdef MODAL_AER)
void kELMSetModalAer(kELMType elm, int on, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->modalAer = (on != 0);
  *status = KELM_SUCCESS;
}

void kELMSetSnicarOptics(kELMType elm,
                          const double *ss_alb_drc, const double *asm_prm_drc,
                          const double *ext_cff_drc, const double *ss_alb_dfs,
                          const double *asm_prm_dfs, const double *ext_cff_dfs,
                          kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->snicarOptics.allocate();
    const int nb = KELM::NUMRAD_SNW, nr = KELM::IDX_MIE_SNW_MX;
    const bool ok =
        FillTable2D(elm->snicarOptics.ss_alb_drc,      ss_alb_drc,  nb, nr) &&
        FillTable2D(elm->snicarOptics.asm_prm_drc,     asm_prm_drc, nb, nr) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_drc, ext_cff_drc, nb, nr) &&
        FillTable2D(elm->snicarOptics.ss_alb_dfs,      ss_alb_dfs,  nb, nr) &&
        FillTable2D(elm->snicarOptics.asm_prm_dfs,     asm_prm_dfs, nb, nr) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_dfs, ext_cff_dfs, nb, nr);
    if (!ok) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    elm->snicarOpticsSet = true;
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/// Push the grain-aging best-fit tables, each (IDX_T_MAX, IDX_TGRD_MAX,
/// IDX_RHOS_MAX) in C order.
void kELMSetSnowAgeTables(kELMType elm, const double *tau,
                           const double *kappa, const double *drdt0,
                           kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->snowAgeTables.allocate();
    const int nt = KELM::IDX_T_MAX, ng = KELM::IDX_TGRD_MAX,
              nr = KELM::IDX_RHOS_MAX;
    const bool ok =
        FillTable3D(elm->snowAgeTables.tau,   tau,   nt, ng, nr) &&
        FillTable3D(elm->snowAgeTables.kappa, kappa, nt, ng, nr) &&
        FillTable3D(elm->snowAgeTables.drdt0, drdt0, nt, ng, nr);
    if (!ok) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
    elm->snowAgeTablesSet = true;
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMSetFlxAbsdv(kELMType elm, const double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.flx_absdv, values, size, status);
}

void kELMSetFlxAbsdn(kELMType elm, const double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.flx_absdn, values, size, status);
}

void kELMSetFlxAbsiv(kELMType elm, const double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.flx_absiv, values, size, status);
}

void kELMSetFlxAbsin(kELMType elm, const double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalCol.flx_absin, values, size, status);
}

/* ===================================================================
 *  Setters — Patch-level inputs
 * =================================================================== */

void kELMSetPatchColumn(kELMType elm, const int *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.patch_column, values, length, status);
}

void kELMSetForcSolad(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.forc_solad, values, size, status);
}

void kELMSetForcSolai(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.forc_solai, values, size, status);
}

void kELMSetAlbd(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.albd, values, size, status);
}

void kELMSetAlbi(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.albi, values, size, status);
}

void kELMSetFabd(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.fabd, values, size, status);
}

void kELMSetFabi(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.fabi, values, size, status);
}

void kELMSetFtdd(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.ftdd, values, size, status);
}

void kELMSetFtid(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.ftid, values, size, status);
}

void kELMSetFtii(kELMType elm, const double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.ftii, values, size, status);
}

void kELMSetElai(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.elai, values, length, status);
}

void kELMSetFsun(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fsun, values, length, status);
}

/* ===================================================================
 *  Getters — Patch-level outputs
 * =================================================================== */

void kELMGetFsa(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsa, values, length, status);
}

void kELMGetFsr(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsr, values, length, status);
}

void kELMGetSabv(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.sabv, values, length, status);
}

void kELMGetSabg(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.sabg, values, length, status);
}

void kELMGetSabgSoil(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.sabg_soil, values, length, status);
}

void kELMGetSabgSnow(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.sabg_snow, values, length, status);
}

void kELMGetSabgPen(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.sabg_pen, values, length, status);
}

void kELMGetFsaR(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsa, values, length, status);
}

void kELMGetFsun(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsun, values, length, status);
}

void kELMGetSabgLyr(kELMType elm, double *values, const int size[2],
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalPatch.sabg_lyr, values, size, status);
  if (*status != KELM_SUCCESS) return;
  // ELM order, like every other snow getter: storage is H7 (slot 0
  // soil-adjacent), ELM's sabg_lyr(p, -nlevsno+1:1) is top-first. Reflect the
  // NLEVSNO snow slots; the soil-surface slot NLEVSNO is last in both. This
  // getter used to return raw H7, which put one convention-mislabelled field
  // in an otherwise ELM-ordered trace (F3).
  const int np = size[0];
  Kokkos::View<double **, KELM::MemLayout, Kokkos::HostSpace,
               Kokkos::MemoryTraits<Kokkos::Unmanaged>> v(values, np, size[1]);
  for (int p = 0; p < np; ++p)
    for (int s = 0; s < KELM::NLEVSNO / 2; ++s) {
      const double tmp = v(p, s);
      v(p, s) = v(p, KELM::NLEVSNO - 1 - s);
      v(p, KELM::NLEVSNO - 1 - s) = tmp;
    }
}

void kELMGetParveg(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.parveg, values, length, status);
}

void kELMGetFsrVisD(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsr_vis_d, values, length, status);
}

void kELMGetFsrVisI(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsr_vis_i, values, length, status);
}

void kELMGetFsrNirD(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsr_nir_d, values, length, status);
}

void kELMGetFsrNirI(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsr_nir_i, values, length, status);
}

void kELMGetFsdsVisD(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsds_vis_d, values, length, status);
}

void kELMGetFsdsVisI(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsds_vis_i, values, length, status);
}

void kELMGetFsdsNirD(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsds_nir_d, values, length, status);
}

void kELMGetFsdsNirI(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fsds_nir_i, values, length, status);
}

/* ===================================================================
 *  Getters — Column-level outputs
 * =================================================================== */

void kELMGetSubSurfAbsSW(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.sub_surf_abs_SW, values, length, status);
}

/* ===================================================================
 *  Setters — Urban landunit inputs
 * =================================================================== */

// --- Canyon geometry ---

void kELMSetUrbanCanyonHWR(kELMType elm, const double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.canyonHWR, values, length, status);
}

void kELMSetUrbanWtRoadPerv(kELMType elm, const double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.wtRoadPerv, values, length, status);
}

// --- View factors ---

void kELMSetUrbanViewFactorSR(kELMType elm, const double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.viewFactors.skyFromRoad, values, length, status);
}

void kELMSetUrbanViewFactorSW(kELMType elm, const double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.viewFactors.skyFromWall, values, length, status);
}

void kELMSetUrbanViewFactorWR(kELMType elm, const double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.viewFactors.wallFromRoad, values, length,
                   status);
}

void kELMSetUrbanViewFactorRW(kELMType elm, const double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.viewFactors.roadFromWall, values, length,
                   status);
}

void kELMSetUrbanViewFactorWW(kELMType elm, const double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.viewFactors.otherWallFromWall, values, length,
                   status);
}

// --- Emissivities ---

void kELMSetUrbanEmissivityRoof(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.roof.energy.emg, values, length, status);
}

void kELMSetUrbanEmissivityWall(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.sunlitWall.energy.emg, values, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->urban.shadedWall.energy.emg, values, length, status);
}

void kELMSetUrbanEmissivityImpRoad(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.imperviousRoad.energy.emg, values, length,
                   status);
}

void kELMSetUrbanEmissivityPerRoad(kELMType elm, const double *values,
                                    int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.perviousRoad.energy.emg, values, length, status);
}

// --- Surface temperatures ---

void kELMSetUrbanTempRoof(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.roof.energy.t_grnd, values, length, status);
}

void kELMSetUrbanTempSunWall(kELMType elm, const double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.sunlitWall.energy.t_grnd, values, length, status);
}

void kELMSetUrbanTempShadeWall(kELMType elm, const double *values,
                                int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.shadedWall.energy.t_grnd, values, length, status);
}

void kELMSetUrbanTempImpRoad(kELMType elm, const double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.imperviousRoad.energy.t_grnd, values, length,
                   status);
}

void kELMSetUrbanTempPerRoad(kELMType elm, const double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.perviousRoad.energy.t_grnd, values, length,
                   status);
}

// --- Atmospheric forcing ---

void kELMSetUrbanForcLwDown(kELMType elm, const double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcLwDown, values, length, status);
  // Forcing set from outside is plane-parallel: UrbanRadiation reads the PP
  // copy (fineTOP keeps them apart only through UrbanGatherForcing).
  if (*status == KELM_SUCCESS) KELM::SetView1D(elm->urban.forcLwDownPP, values, length, status);
}

void kELMSetUrbanForcSolad(kELMType elm, const double *values,
                            const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.forcSolad, values, size, status);
  if (*status == KELM_SUCCESS) KELM::SetView2D(elm->urban.forcSoladPP, values, size, status);
}

void kELMSetUrbanForcSolai(kELMType elm, const double *values,
                            const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.forcSolai, values, size, status);
  if (*status == KELM_SUCCESS) KELM::SetView2D(elm->urban.forcSolaiPP, values, size, status);
}

// --- SW absorption: roof ---

void kELMSetUrbanSabsDirRoof(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.roof.rad.sabsDir, values, size, status);
}

void kELMSetUrbanSabsDifRoof(kELMType elm, const double *values,
                              const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.roof.rad.sabsDif, values, size, status);
}

// --- SW absorption: sunlit wall ---

void kELMSetUrbanSabsDirSunWall(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.sunlitWall.rad.sabsDir, values, size, status);
}

void kELMSetUrbanSabsDifSunWall(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.sunlitWall.rad.sabsDif, values, size, status);
}

// --- SW absorption: shaded wall ---

void kELMSetUrbanSabsDirShadeWall(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.shadedWall.rad.sabsDir, values, size, status);
}

void kELMSetUrbanSabsDifShadeWall(kELMType elm, const double *values,
                                   const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.shadedWall.rad.sabsDif, values, size, status);
}

// --- SW absorption: impervious road ---

void kELMSetUrbanSabsDirImpRoad(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.imperviousRoad.rad.sabsDir, values, size, status);
}

void kELMSetUrbanSabsDifImpRoad(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.imperviousRoad.rad.sabsDif, values, size, status);
}

// --- SW absorption: pervious road ---

void kELMSetUrbanSabsDirPerRoad(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.perviousRoad.rad.sabsDir, values, size, status);
}

void kELMSetUrbanSabsDifPerRoad(kELMType elm, const double *values,
                                 const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->urban.perviousRoad.rad.sabsDif, values, size, status);
}

// --- Snow fractions ---

void kELMSetUrbanFracSnoRoof(kELMType elm, const double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.roof.snowsoil.frac_sno, values, length, status);
}

void kELMSetUrbanFracSnoImpRoad(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.imperviousRoad.snowsoil.frac_sno, values, length, status);
}

void kELMSetUrbanFracSnoPerRoad(kELMType elm, const double *values,
                                 int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.perviousRoad.snowsoil.frac_sno, values, length, status);
}

/* ===================================================================
 *  Getters — Urban landunit outputs
 * =================================================================== */

// --- Net longwave per surface ---

void kELMGetUrbanNetLwRoof(kELMType elm, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.eflx_lwrad_net, values, length, status);
}

void kELMGetUrbanNetLwSunWall(kELMType elm, double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.eflx_lwrad_net, values, length, status);
}

void kELMGetUrbanNetLwShadeWall(kELMType elm, double *values, int length,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.eflx_lwrad_net, values, length, status);
}

void kELMGetUrbanNetLwImpRoad(kELMType elm, double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.eflx_lwrad_net, values, length,
                   status);
}

void kELMGetUrbanNetLwPerRoad(kELMType elm, double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.eflx_lwrad_net, values, length,
                   status);
}

// --- Upward longwave per surface ---

void kELMGetUrbanUpLwRoof(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.eflx_lwrad_out, values, length, status);
}

void kELMGetUrbanUpLwSunWall(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.eflx_lwrad_out, values, length,
                   status);
}

void kELMGetUrbanUpLwShadeWall(kELMType elm, double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.eflx_lwrad_out, values, length,
                   status);
}

void kELMGetUrbanUpLwImpRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.eflx_lwrad_out, values, length,
                   status);
}

void kELMGetUrbanUpLwPerRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.eflx_lwrad_out, values, length,
                   status);
}

// --- Absorbed shortwave per surface ---

void kELMGetUrbanSabgRoof(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.sabg, values, length, status);
}

void kELMGetUrbanSabgSunWall(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.sabg, values, length, status);
}

void kELMGetUrbanSabgShadeWall(kELMType elm, double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.sabg, values, length, status);
}

void kELMGetUrbanSabgImpRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.sabg, values, length, status);
}

void kELMGetUrbanSabgPerRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.sabg, values, length, status);
}

// --- Total absorbed solar per surface ---

void kELMGetUrbanFsaRoof(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaSunWall(kELMType elm, double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaShadeWall(kELMType elm, double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaImpRoad(kELMType elm, double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaPerRoad(kELMType elm, double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.fsa, values, length, status);
}

// --- Urban-specific absorbed solar per surface ---

void kELMGetUrbanFsaURoof(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaUSunWall(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaUShadeWall(kELMType elm, double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaUImpRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.fsa, values, length, status);
}

void kELMGetUrbanFsaUPerRoad(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.fsa, values, length, status);
}

/* ===================================================================
 *  Physics — SurfaceRadiation
 * =================================================================== */

void kELMComputeSurfaceRadiation(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeSurfaceRadiation(*elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Physics — UrbanRadiation
 * =================================================================== */

/* ===================================================================
 *  UrbanAlbedo (plan Stage 6.7, U3)
 * =================================================================== */

namespace {

/// The per-surface container for a C-API surface index (Topology.h SURF_*),
/// or nullptr when out of range.
KELM::UrbanSurfaceRadData *UrbanSurfaceByIndex(kELMType elm, int surf) {
  switch (surf) {
    case 0: return &elm->urban.roof.rad;
    case 1: return &elm->urban.sunlitWall.rad;
    case 2: return &elm->urban.shadedWall.rad;
    case 3: return &elm->urban.imperviousRoad.rad;
    case 4: return &elm->urban.perviousRoad.rad;
    default: return nullptr;
  }
}

/// The surface's energy record (t_grnd, qg, albedos, fluxes), or nullptr.
KELM::UrbanSurfaceEnergyData *UrbanEnergyByIndex(kELMType elm, int surf) {
  switch (surf) {
    case 0: return &elm->urban.roof.energy;
    case 1: return &elm->urban.sunlitWall.energy;
    case 2: return &elm->urban.shadedWall.energy;
    case 3: return &elm->urban.imperviousRoad.energy;
    case 4: return &elm->urban.perviousRoad.energy;
    default: return nullptr;
  }
}

} // namespace

void kELMComputeUrbanAlbedo(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeUrbanAlbedo(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMSetUrbanCoszen(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.coszen, values, length, status);
}

void kELMSetUrbanQg(kELMType elm, int surf, const double *values,
                     int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  KELM::SetView1D(s->qg, values, length, status);
}

void kELMSetUrbanDqgdT(kELMType elm, int surf, const double *values,
                        int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  KELM::SetView1D(s->dqgdT, values, length, status);
}

void kELMSetUrbanSoilalphaU(kELMType elm, const double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.perviousRoadSoil.soilalpha_u, values, length, status);
}

void kELMSetUrbanH2osno(kELMType elm, int surf, const double *values,
                         int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  switch (surf) {
    case 0: KELM::SetView1D(elm->urban.roof.snowsoil.h2osno, values, length, status); return;
    case 3: KELM::SetView1D(elm->urban.imperviousRoad.snowsoil.h2osno, values, length, status); return;
    case 4: KELM::SetView1D(elm->urban.perviousRoad.snowsoil.h2osno, values, length, status); return;
    default: *status = KELM_ERR_INVALID_ARGUMENT; return;  // walls hold no snow
  }
}

void kELMSetUrbanBaseAlbedo(kELMType elm, int surf, int beam,
                             const double *values, const int size[2],
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  auto *s = UrbanSurfaceByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::SetView2D(beam == 0 ? s->baseAlbedoDir : s->baseAlbedoDif, values,
                   size, status);
}

void kELMGetUrbanSabs(kELMType elm, int surf, int beam, double *values,
                       const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanSurfaceByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::GetView2D(beam == 0 ? s->sabsDir : s->sabsDif, values, size, status);
}

void kELMGetUrbanGrndAlbedo(kELMType elm, int surf, int beam, double *values,
                             const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::GetView2D(beam == 0 ? s->albgrd : s->albgri, values,
                   size, status);
}

void kELMGetUrbanSurfAlbedo(kELMType elm, int surf, int beam, double *values,
                             const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::GetView2D(beam == 0 ? s->albd : s->albi, values,
                   size, status);
}

void kELMComputeUrbanRadiation(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeUrbanRadiation(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeUrbanFluxes(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeUrbanFluxes(*elm);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — UrbanFluxes inputs
 * =================================================================== */

void kELMSetUrbanForcT(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcT, values, length, status);
}

void kELMSetUrbanForcTh(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcTh, values, length, status);
}

void kELMSetUrbanForcQ(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcQ, values, length, status);
}

void kELMSetUrbanForcPbot(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcPbot, values, length, status);
}

void kELMSetUrbanForcRho(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcRho, values, length, status);
}

void kELMSetUrbanForcU(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcU, values, length, status);
}

void kELMSetUrbanForcV(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcV, values, length, status);
}

void kELMSetUrbanForcHgtU(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcHgtU, values, length, status);
}

void kELMSetUrbanForcHgtT(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.forcHgtT, values, length, status);
}

void kELMSetUrbanZ0Town(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.z0Town, values, length, status);
}

void kELMSetUrbanZDTown(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.zDTown, values, length, status);
}

void kELMSetUrbanHtRoof(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.htRoof, values, length, status);
}

void kELMSetUrbanWtRoof(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.wtRoof, values, length, status);
}

void kELMSetUrbanWindHgtCanyon(kELMType elm, const double *values, int length,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.windHgtCanyon, values, length, status);
}

void kELMSetUrbanFwetRoof(kELMType elm, const double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.fwetRoof, values, length, status);
}

void kELMSetUrbanFwetImproad(kELMType elm, const double *values, int length,
                              kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.fwetImproad, values, length, status);
}

void kELMSetUrbanTaf(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.taf, values, length, status);
}

void kELMSetUrbanQaf(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->urban.qaf, values, length, status);
}

/* ===================================================================
 *  Getters — UrbanFluxes outputs
 * =================================================================== */

void kELMGetUrbanTaf(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.taf, values, length, status);
}

void kELMGetUrbanQaf(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.qaf, values, length, status);
}

void kELMGetUrbanUstar(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.ustarUrban, values, length, status);
}

void kELMGetUrbanCgrndsRoof(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.cgrnds, values, length, status);
}

void kELMGetUrbanCgrndlRoof(kELMType elm, double *values, int length,
                             kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.cgrndl, values, length, status);
}

void kELMGetUrbanCgrndsSunWall(kELMType elm, double *values, int length,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.cgrnds, values, length, status);
}

void kELMGetUrbanCgrndsShadeWall(kELMType elm, double *values, int length,
                                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.cgrnds, values, length, status);
}

void kELMGetUrbanCgrndsImpRoad(kELMType elm, double *values, int length,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.cgrnds, values, length, status);
}

void kELMGetUrbanCgrndsPerRoad(kELMType elm, double *values, int length,
                                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.cgrnds, values, length, status);
}

void kELMGetUrbanEflxShGrndRoof(kELMType elm, double *values, int length,
                                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.energy.eflx_sh_grnd, values, length, status);
}

void kELMGetUrbanEflxShGrndSunWall(kELMType elm, double *values, int length,
                                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.sunlitWall.energy.eflx_sh_grnd, values, length, status);
}

void kELMGetUrbanEflxShGrndShadeWall(kELMType elm, double *values, int length,
                                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.shadedWall.energy.eflx_sh_grnd, values, length, status);
}

void kELMGetUrbanEflxShGrndImpRoad(kELMType elm, double *values, int length,
                                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.imperviousRoad.energy.eflx_sh_grnd, values, length, status);
}

void kELMGetUrbanEflxShGrndPerRoad(kELMType elm, double *values, int length,
                                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.energy.eflx_sh_grnd, values, length, status);
}

void kELMGetUrbanQflxEvapSoilRoof(kELMType elm, double *values, int length,
                                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.roof.water.qflx_evap_soi, values, length, status);
}

void kELMGetUrbanQflxEvapSoilPerRoad(kELMType elm, double *values, int length,
                                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.water.qflx_evap_soi, values, length, status);
}

void kELMGetUrbanQflxTranEvapPerRoad(kELMType elm, double *values, int length,
                                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->urban.perviousRoad.water.qflx_tran_veg, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyHydrology column-level inputs
 * =================================================================== */

void kELMSetH2osno(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.h2osno, values, length, status);
}

void kELMSetIntSnow(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.int_snow, values, length, status);
}

void kELMSetFracSnoEff(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.frac_sno_eff, values, length, status);
}

void kELMSetH2osfc(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.h2osfc, values, length, status);
}

void kELMSetMicroSigma(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.micro_sigma, values, length, status);
}

void kELMSetNMelt(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.n_melt, values, length, status);
}

void kELMSetTGrnd(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.t_grnd, values, length, status);
}

void kELMSetDoCapsnow(kELMType elm, const int *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.do_capsnow, values, length, status);
}

void kELMSetQflxSnowMelt(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.qflx_snow_melt, values, length, status);
}

void kELMSetQflxSnomelt(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.qflx_snomelt, values, length, status);
}

void kELMSetQflxRainGrnd(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.qflx_rain_grnd, values, length, status);
}

void kELMSetForcTCol(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.snowsoil.forc_t_col, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyHydrology patch-level inputs
 * =================================================================== */

void kELMSetEsai(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.esai, values, length, status);
}

void kELMSetDewmx(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.dewmx, values, length, status);
}

void kELMSetFracVegNosno(kELMType elm, const int *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.frac_veg_nosno, values, length, status);
}

void kELMSetH2ocan(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.h2ocan, values, length, status);
}

void kELMSetForcRain(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_rain, values, length, status);
}

void kELMSetForcSnow(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_snow, values, length, status);
}

void kELMSetForcT(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_t, values, length, status);
}

void kELMSetWtcol(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.wtcol, values, length, status);
}

void kELMSetQflxTranVeg(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.qflx_tran_veg, values, length, status);
}

void kELMSetPatchItype(kELMType elm, const int *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.patch_itype, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyHydrology column-level outputs
 * =================================================================== */

void kELMGetH2osno(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.h2osno, values, length, status);
}

void kELMGetSnowDepth(kELMType elm, double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.snow_depth, values, length, status);
}

void kELMGetIntSnow(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.int_snow, values, length, status);
}

void kELMGetFracSno(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.frac_sno, values, length, status);
}

void kELMGetFracSnoEff(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.frac_sno_eff, values, length, status);
}

void kELMGetFracH2osfc(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.frac_h2osfc, values, length, status);
}

void kELMGetH2osfc(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.h2osfc, values, length, status);
}

void kELMGetQflxRainGrnd(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_rain_grnd, values, length, status);
}

void kELMGetQflxSnowGrnd(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_snow_grnd, values, length, status);
}

void kELMGetSnl(kELMType elm, int *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.snl, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyHydrology patch-level outputs
 * =================================================================== */

void kELMGetH2ocan(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.h2ocan, values, length, status);
}

void kELMGetQflxPrecIntr(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_prec_intr, values, length, status);
}

void kELMGetQflxPrecGrnd(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_prec_grnd, values, length, status);
}

void kELMGetQflxRainGrndPatch(kELMType elm, double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_rain_grnd_patch, values, length,
                   status);
}

void kELMGetQflxSnowGrndPatch(kELMType elm, double *values, int length,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_snow_grnd_patch, values, length,
                   status);
}

void kELMGetFwet(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fwet, values, length, status);
}

void kELMGetFdry(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fdry, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyHydrology
 * =================================================================== */

void kELMComputeCanopyHydrology(kELMType elm, double dtime,
                                 kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (dtime <= 0.0) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeCanopyHydrology(*elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeSnowWater(kELMType elm, double dtime,
                            kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeSnowWater(*elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeSnowCompaction(kELMType elm, double dtime,
                                 kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeSnowCompaction(*elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeSnowLayers(kELMType elm, double dtime,
                                 kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeSnowLayers(*elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/// ELM's end-of-HydrologyNoDrainage ground temperature
/// (HydrologyNoDrainageMod.F90:873-887): t_grnd re-weighted from the
/// post-hydrology snow top, soil top and standing water. ELM does this after
/// Combine/DivideSnowLayers and before HydrologyDrainage, so the t_grnd its
/// history records is this one. Nothing physical reads it before the next
/// step's CanopyTemperature recomputes it the same way -- which is why
/// leaving it out never moved a flux, only TG: on 1x1_glc's thin-snow days
/// (snl == 0 under a few mm of snow) kELM's TG sampled the pre-hydrology
/// value and read 1-3 K cold of ELM's.
void kELMUpdateGroundTemperatureNatural(kELMType elm,
                                         kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    UpdateGroundTemperatureSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopySunShadeFractions patch-level inputs
 * =================================================================== */

void kELMSetTlaiZ(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.tlai_z, values, length, status);
}

void kELMSetFsunZ(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fsun_z, values, length, status);
}

void kELMSetFabdSunZ(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fabd_sun_z, values, length, status);
}

void kELMSetFabdShaZ(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fabd_sha_z, values, length, status);
}

void kELMSetFabiSunZ(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fabi_sun_z, values, length, status);
}

void kELMSetFabiShaZ(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fabi_sha_z, values, length, status);
}

void kELMSetNrad(kELMType elm, const int *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.nrad, values, length, status);
}

/* ===================================================================
 *  Getters — CanopySunShadeFractions patch-level outputs
 * =================================================================== */

void kELMGetParsunZ(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.parsun_z, values, length, status);
}

void kELMGetParshaZ(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.parsha_z, values, length, status);
}

void kELMGetLaisunZ(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.laisun_z, values, length, status);
}

void kELMGetLaishaZ(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.laisha_z, values, length, status);
}

void kELMGetLaisun(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.laisun, values, length, status);
}

void kELMGetLaisha(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.laisha, values, length, status);
}

/* ===================================================================
 *  Physics — CanopySunShadeFractions
 * =================================================================== */

void kELMComputeCanopySunShadeFractions(kELMType elm,
                                         kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::ComputeCanopySunShadeFractions(*elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyTemperature column-level inputs (natural veg)
 * =================================================================== */

void kELMSetTH2osfc(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.t_h2osfc, values, length, status);
}

void kELMSetTH2osfcBef(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.t_h2osfc_bef, values, length, status);
}


// ── NLEVTOT <-> split-view bridge ──────────────────────────────────────
// The split _sno/_soi views are canonical. The combined NLEVTOT setters and
// getters remain so existing callers and the replay tests keep working; they
// fan out and gather so the two representations cannot drift, which is exactly
// what went wrong when the only reconciliation was a Fortran round-trip.
namespace {
// Refresh the NLEVTOT mirrors of the state that lives, canonically, in the
// split _sno/_soi arrays.
//
// Several kernels still read the NLEVTOT views (t_soisno, h2osoi_liq/ice)
// because they index ELM-style, NLEVSNO + j. Those views were only ever
// refreshed inside the host-facing getters, so on the device they held
// whatever the last Get left behind. With KELM_DIAG set the top-of-step
// snapshot happened to refresh them, which is why this stayed hidden -- the
// answer depended on whether diagnostics were enabled.
//
// It bit hardest on snow. When a layer first appears mid-step,
// CanopyHydrology writes t_soisno_sno but the NLEVTOT mirror still holds 0
// for that slot, so GroundHeatFlux computed the snow surface's outgoing
// longwave as emg*sb*0^4 -- no emission at all -- and handed SoilTemperature
// a top-of-snow flux several hundred W/m2 too large.
void RefreshCombinedFromSplit(kELMType elm);

void FanOutToSplit(kELMType elm, KELM::Array2DReal combined,
                   KELM::Array2DReal sno, KELM::Array2DReal soi) {
  const int nc = elm->numNaturalColumns;
  Kokkos::parallel_for("FanOutToSplit", nc, KOKKOS_LAMBDA(const int c) {
    // Reflect: ELM order in, snow-slot order out (see SnowIndexing.h).
    for (int j = 0; j < KELM::NLEVSNO; ++j) sno(c, KELM::ElmSnowSlot(j)) = combined(c, j);
    for (int j = 0; j < KELM::NLEVGRND; ++j) soi(c, j) = combined(c, KELM::NLEVSNO + j);
  });
  Kokkos::fence();
}
void GatherFromSplit(kELMType elm, KELM::Array2DReal combined,
                     KELM::Array2DReal sno, KELM::Array2DReal soi) {
  const int nc = elm->numNaturalColumns;
  Kokkos::parallel_for("GatherFromSplit", nc, KOKKOS_LAMBDA(const int c) {
    for (int j = 0; j < KELM::NLEVSNO; ++j) combined(c, j) = sno(c, KELM::ElmSnowSlot(j));
    for (int j = 0; j < KELM::NLEVGRND; ++j) combined(c, KELM::NLEVSNO + j) = soi(c, j);
  });
  Kokkos::fence();
}

void RefreshCombinedFromSplit(kELMType elm) {
  GatherFromSplit(elm, elm->naturalCol.t_soisno,
                  elm->naturalCol.snowsoil.t_soisno_sno, elm->naturalCol.thermal.t_soisno_soi);
  GatherFromSplit(elm, elm->naturalCol.h2osoi_liq,
                  elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->naturalCol.snowsoil.h2osoi_liq_soi);
  GatherFromSplit(elm, elm->naturalCol.h2osoi_ice,
                  elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->naturalCol.snowsoil.h2osoi_ice_soi);
  GatherFromSplit(elm, elm->naturalCol.dz,
                  elm->naturalCol.snowsoil.dz_sno, elm->naturalCol.thermal.dz_soi);
}
} // namespace

void kELMSetTSoisno(kELMType elm, const double *values, const int size[2],
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.t_soisno, values, size, status);
  if (*status == KELM_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.t_soisno,
                  elm->naturalCol.snowsoil.t_soisno_sno, elm->naturalCol.thermal.t_soisno_soi);
}

void kELMSetH2osoiLiq(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.h2osoi_liq, values, size, status);
  if (*status == KELM_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.h2osoi_liq,
                  elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->naturalCol.snowsoil.h2osoi_liq_soi);
}

void kELMSetH2osoiIce(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.h2osoi_ice, values, size, status);
  if (*status == KELM_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.h2osoi_ice,
                  elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->naturalCol.snowsoil.h2osoi_ice_soi);
}

void kELMSetDz(kELMType elm, const double *values, const int size[2],
                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.dz, values, size, status);
  if (*status == KELM_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.dz,
                  elm->naturalCol.snowsoil.dz_sno, elm->naturalCol.thermal.dz_soi);
}

void kELMGetH2osoiLiq(kELMType elm, double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.h2osoi_liq,
                  elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->naturalCol.snowsoil.h2osoi_liq_soi);
  KELM::GetView2D(elm->naturalCol.h2osoi_liq, values, size, status);
}

void kELMGetH2osoiIce(kELMType elm, double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.h2osoi_ice,
                  elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->naturalCol.snowsoil.h2osoi_ice_soi);
  KELM::GetView2D(elm->naturalCol.h2osoi_ice, values, size, status);
}

void kELMGetDz(kELMType elm, double *values, const int size[2],
                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.dz,
                  elm->naturalCol.snowsoil.dz_sno, elm->naturalCol.thermal.dz_soi);
  KELM::GetView2D(elm->naturalCol.dz, values, size, status);
}

void kELMGetMssBcphi(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_bcphi, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
}

void kELMGetMssBcpho(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_bcpho, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
}

void kELMGetMssOcphi(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_ocphi, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
}

void kELMGetMssOcpho(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_ocpho, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
}

void kELMGetMssDst1(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_dst1, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
}

void kELMGetMssDst2(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_dst2, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
}

void kELMGetMssDst3(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_dst3, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
}

void kELMGetMssDst4(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
  KELM::GetView2D(elm->naturalCol.snowsoil.mss_dst4, values, size, status);
  KELM::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
}

void kELMGetQflxSnowMelt(kELMType elm, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_snow_melt, values, length, status);
}

void kELMGetQflxInflCol(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qflx_infl, values, length, status);
}

void kELMGetQflxTopSoilCol(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_top_soil, values, length, status);
}

void kELMGetFsat(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.fsat, values, length, status);
}

void kELMGetFcov(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.fcov, values, length, status);
}

void kELMGetZwt(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.zwt, values, length, status);
}

void kELMGetWtfact(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.wtfact, values, length, status);
}

void kELMGetEffPorosity(kELMType elm, double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.eff_porosity, values, size, status);
}

void kELMGetFracice(kELMType elm, double *values, const int size[2],
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.fracice, values, size, status);
}

void kELMGetQflxSurfCol(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qflx_surf, values, length, status);
}

void kELMGetQflxDrainCol(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qflx_drain, values, length, status);
}

void kELMGetQflxTopSoil(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_top_soil, values, length, status);
}

void kELMSetWatsat(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.watsat, values, size, status);
}

void kELMSetWatfc(kELMType elm, const double *values, const int size[2],
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.watfc, values, size, status);
}

void kELMSetSucsat(kELMType elm, const double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.sucsat, values, size, status);
}

void kELMSetBsw(kELMType elm, const double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView2D(elm->naturalCol.bsw, values, size, status);
}

void kELMSetSmpmin(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.smpmin, values, length, status);
}

void kELMSetForcPbotCol(kELMType elm, const double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_pbot_col, values, length, status);
}

void kELMSetForcQCol(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_q_col, values, length, status);
}

void kELMSetForcThCol(kELMType elm, const double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_th_col, values, length, status);
}

void kELMSetFracH2osfc(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.frac_h2osfc, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyTemperature patch-level inputs (natural veg)
 * =================================================================== */

void kELMSetHtop(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.htop, values, length, status);
}

void kELMSetForcHgtPatch(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_hgt_patch, values, length, status);
}

/* ===================================================================
 *  Setters — PFT parameters (used by CanopyTemperature)
 * =================================================================== */

void kELMSetZ0mrPft(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  // One entry per PFT on the paramfile: the view takes the caller's length.
  if (length <= 0) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  if (static_cast<int>(elm->z0mr_pft.extent(0)) != length)
    elm->z0mr_pft = KELM::Array1DReal("z0mr_pft", length);
  KELM::SetView1D(elm->z0mr_pft, values, length, status);
}

void kELMSetDisplarPft(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  if (length <= 0) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  if (static_cast<int>(elm->displar_pft.extent(0)) != length)
    elm->displar_pft = KELM::Array1DReal("displar_pft", length);
  KELM::SetView1D(elm->displar_pft, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyTemperature column-level outputs (natural veg)
 * =================================================================== */

void kELMGetTGrnd(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.t_grnd, values, length, status);
}

void kELMGetTH2osfc(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.t_h2osfc, values, length, status);
}

void kELMGetXmf(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.xmf, values, length, status);
}

// --- Soil-moisture readback on the naturalCol path -------------------
//
// The integrated driver could push soil moisture in but had no way to read it
// back: the only h2osoi getter was kELMGetST_H2osoiLiqOut, which reads the
// STANDALONE SoilTemperature struct and is therefore empty when the
// ...Natural kernel variants are used. Without these, a Fortran-side btran
// keeps recomputing from its cold-start copy while the Kokkos column wets
// underneath it, and the water cycle never closes.
namespace {
/// Reverse each row in place: H7 storage order -> ELM order.
///
/// The snow getters below exist so the seeded snow state is OBSERVABLE. Until
/// now only the soil half was snapshotted, on the reasoning that "1x1_brazil
/// never carries snow, so nothing is lost" -- true when it was written, false
/// from the moment 1x1_glc was used, and it left the restart's snow state
/// unverifiable exactly when that mattered most.
///
/// `values` is in the views' own layout -- GetView2D deep-copies into a host
/// view of the device view's array_layout -- so index it through that layout.
/// This used to walk it as contiguous per-column rows, which is right only for
/// LayoutRight or a single column: under this build's LayoutLeft it scrambled
/// columns together whenever there was more than one
/// (SnowConventions.SnowGettersRoundTripWithSeveralColumns).
void FlipRowsToElmOrder(double *values, const int size[2]) {
  const int nc = size[0], n = size[1];
  Kokkos::View<double **, KELM::MemLayout, Kokkos::HostSpace,
               Kokkos::MemoryTraits<Kokkos::Unmanaged>> v(values, nc, n);
  for (int c = 0; c < nc; ++c)
    for (int j = 0; j < n / 2; ++j) {
      const double tmp = v(c, j);
      v(c, j) = v(c, n - 1 - j);
      v(c, n - 1 - j) = tmp;
    }
}
} // namespace

void kELMGetTSoisnoSno(kELMType elm, double *values, const int size[2],
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.t_soisno_sno, values, size, status);
  if (*status == KELM_SUCCESS) FlipRowsToElmOrder(values, size);
}

void kELMGetH2osoiLiqSno(kELMType elm, double *values, const int size[2],
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.h2osoi_liq_sno, values, size, status);
  if (*status == KELM_SUCCESS) FlipRowsToElmOrder(values, size);
}

void kELMGetH2osoiIceSno(kELMType elm, double *values, const int size[2],
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.h2osoi_ice_sno, values, size, status);
  if (*status == KELM_SUCCESS) FlipRowsToElmOrder(values, size);
}

void kELMGetDzSno(kELMType elm, double *values, const int size[2],
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.dz_sno, values, size, status);
  if (*status == KELM_SUCCESS) FlipRowsToElmOrder(values, size);
}

void kELMGetSnwRds(kELMType elm, double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.snw_rds, values, size, status);
  if (*status == KELM_SUCCESS) FlipRowsToElmOrder(values, size);
}

void kELMGetH2osoiLiqSoi(kELMType elm, double *values, const int size[2],
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.h2osoi_liq_soi, values, size, status);
}

void kELMGetH2osoiIceSoi(kELMType elm, double *values, const int size[2],
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.h2osoi_ice_soi, values, size, status);
}

void kELMGetTSoisno(kELMType elm, double *values, const int size[2],
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.t_soisno,
                  elm->naturalCol.snowsoil.t_soisno_sno, elm->naturalCol.thermal.t_soisno_soi);
  KELM::GetView2D(elm->naturalCol.t_soisno, values, size, status);
}

void kELMGetHsSoil(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.hs_soil, values, n, status);
}

void kELMGetHsTopSnow(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.hs_top_snow, values, n, status);
}

void kELMGetHsH2osfc(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.hs_h2osfc, values, n, status);
}

void kELMGetDhsdT(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.dhsdT, values, n, status);
}

void kELMGetSweOld(kELMType elm, double *values, const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.snowsoil.swe_old, values, size, status);
}

/// imelt as REAL, so the existing 2-D diagnostic writer can carry it.
void kELMGetImeltReal(kELMType elm, double *values, const int size[2], kELMErrorCode *status) {
  if (elm == nullptr || values == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  const int nc = elm->numNaturalColumns;
  const int nl = KELM::NLEVTOT;
  if (size[0] != nc || size[1] != nl) { *status = KELM_ERR_SIZE_MISMATCH; return; }
  auto h = Kokkos::create_mirror_view(elm->naturalCol.snowsoil.imelt);
  Kokkos::deep_copy(h, elm->naturalCol.snowsoil.imelt);
  for (int j = 0; j < nl; ++j)
    for (int c = 0; c < nc; ++c) values[j * nc + c] = static_cast<double>(h(c, j));
  *status = KELM_SUCCESS;
}

void kELMGetForcRhoCol(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.forc_rho_col, values, n, status);
}

void kELMGetQflxEvapGrndCol(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_evap_grnd_col, values, n, status);
}

void kELMGetQflxEvapGrnd(kELMType elm, double *values, int n, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_evap_grnd, values, n, status);
}

void kELMGetFact(kELMType elm, double *values, const int size[2],
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.fact, values, size, status);
}

void kELMGetEmg(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.emg, values, length, status);
}

void kELMGetHtvp(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.htvp, values, length, status);
}

void kELMGetZii(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.zii, values, length, status);
}

void kELMGetZ0mg(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.z0mg, values, length, status);
}

void kELMGetZ0hg(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.z0hg, values, length, status);
}

void kELMGetZ0qg(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.z0qg, values, length, status);
}

void kELMGetQg(kELMType elm, double *values, int length,
                kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qg, values, length, status);
}

void kELMGetQgSnow(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qg_snow, values, length, status);
}

void kELMGetQgSoil(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qg_soil, values, length, status);
}

void kELMGetQgH2osfc(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.qg_h2osfc, values, length, status);
}

void kELMGetDqgdT(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.dqgdT, values, length, status);
}

void kELMGetSoilalpha(kELMType elm, double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.soilalpha, values, length, status);
}

void kELMGetSoilbeta(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.soilbeta, values, length, status);
}

void kELMGetTSsbef(kELMType elm, double *values, const int size[2],
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView2D(elm->naturalCol.t_ssbef, values, size, status);
}

void kELMGetTH2osfcBef(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.t_h2osfc_bef, values, length, status);
}

void kELMGetThv(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.thv, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyTemperature patch-level outputs (natural veg)
 * =================================================================== */

void kELMGetEmv(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.emv, values, length, status);
}

void kELMGetThm(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.thm, values, length, status);
}

void kELMGetZ0m(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.z0m, values, length, status);
}

void kELMGetZ0mv(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.z0mv, values, length, status);
}

void kELMGetZ0hv(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.z0hv, values, length, status);
}

void kELMGetZ0qv(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.z0qv, values, length, status);
}

void kELMGetDispla(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.displa, values, length, status);
}

void kELMGetForcHgtUPatch(kELMType elm, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.forc_hgt_u_patch, values, length, status);
}

void kELMGetForcHgtTPatch(kELMType elm, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.forc_hgt_t_patch, values, length, status);
}

void kELMGetForcHgtQPatch(kELMType elm, double *values, int length,
                           kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.forc_hgt_q_patch, values, length, status);
}

void kELMGetEflxShTot(kELMType elm, double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_tot, values, length, status);
}

void kELMGetEflxLhTot(kELMType elm, double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_lh_tot, values, length, status);
}

void kELMGetCgrnd(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.cgrnd, values, length, status);
}

void kELMGetCgrnds(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.cgrnds, values, length, status);
}

void kELMGetCgrndl(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.cgrndl, values, length, status);
}

void kELMGetQflxEvapTot(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_evap_tot, values, length, status);
}

void kELMGetQflxEvapVeg(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_evap_veg, values, length, status);
}

void kELMGetQflxTranVeg(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_tran_veg, values, length, status);
}

void kELMGetEflxShVeg(kELMType elm, double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_veg, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyTemperature
 * =================================================================== */

void kELMComputeCanopyTemperature(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The driver refreshes the NLEVTOT mirror first (G5).
    KELM_TIMER("kELM::CanopyTemperature::Natural", 1);
    KELM::ComputeCanopyTemperature(*elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyTemperature outputs as BareGroundFluxes inputs
 * =================================================================== */

void kELMSetThv(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.thv, values, length, status);
}
void kELMSetZii(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.zii, values, length, status);
}
void kELMSetEmg(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.emg, values, length, status);
}
void kELMSetHtvp(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.htvp, values, length, status);
}
void kELMSetZ0mg(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.z0mg, values, length, status);
}
void kELMSetZ0hg(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.z0hg, values, length, status);
}
void kELMSetZ0qg(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.z0qg, values, length, status);
}
void kELMSetQg(kELMType elm, const double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.qg, values, length, status);
}
void kELMSetQgSnow(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.qg_snow, values, length, status);
}
void kELMSetQgSoil(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.qg_soil, values, length, status);
}
void kELMSetQgH2osfc(kELMType elm, const double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.qg_h2osfc, values, length, status);
}
void kELMSetDqgdT(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.dqgdT, values, length, status);
}
void kELMSetSoilbeta(kELMType elm, const double *values, int length,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.soilbeta, values, length, status);
}
void kELMSetThm(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.thm, values, length, status);
}
void kELMSetForcHgtUPatch(kELMType elm, const double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_hgt_u_patch, values, length, status);
}
void kELMSetForcHgtTPatch(kELMType elm, const double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_hgt_t_patch, values, length, status);
}
void kELMSetForcHgtQPatch(kELMType elm, const double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.forc_hgt_q_patch, values, length, status);
}

/* ===================================================================
 *  Setters — BareGroundFluxes column-level inputs (natural veg)
 * =================================================================== */

void kELMSetForcUCol(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_u_col, values, length, status);
}

void kELMSetForcVCol(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_v_col, values, length, status);
}

void kELMSetForcRhoCol(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_rho_col, values, length, status);
}

void kELMSetUgustCol(kELMType elm, const double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.ugust_col, values, length, status);
}

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

void kELMGetRam1(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.ram1, values, length, status);
}

void kELMGetU10Dust(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.fvdiag.u10, values, length, status);
}

void kELMGetTaux(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.taux, values, length, status);
}

void kELMGetTauy(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.tauy, values, length, status);
}

void kELMGetEflxShGrnd(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_grnd, values, length, status);
}

void kELMGetEflxShSnow(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_snow, values, length, status);
}

void kELMGetEflxShSoil(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_soil, values, length, status);
}

void kELMGetEflxShH2osfc(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.eflx_sh_h2osfc, values, length, status);
}

void kELMGetQflxEvapSoi(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_evap_soi, values, length, status);
}

void kELMGetQflxEvSnow(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_ev_snow, values, length, status);
}

/// Reads back naturalPatch.qflx_sub_snow / qflx_dew_snow, the ground-flux
/// partition of qflx_ev_snow that ELM's SoilFluxesMod computes right after
/// the heat solve (SoilFluxesMod.F90:445-461) and SoilTemperature_GroundHeatFluxImpl.h --
/// its kELM counterpart -- does not. Added to check directly against ELM's
/// soilflx_out:qflx_sub_snow / qflx_dew_snow, since these views have no
/// producer anywhere in the coupled dispatch and are suspected to stay at
/// their cold-start zero for the whole run.
void kELMGetQflxSubSnow(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_sub_snow, values, length, status);
}

void kELMGetQflxDewSnow(kELMType elm, double *values, int length,
                         kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_dew_snow, values, length, status);
}

/// Column-level (post p2c-reduction) sibling of kELMGetQflxDewSnow, for
/// checking SnowHydrologyImpl's actual input directly against ELM.
void kELMGetQflxDewSnowCol(kELMType elm, double *values, int length,
                            kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalCol.snowsoil.qflx_dew_snow, values, length, status);
}


void kELMGetQflxEvSoil(kELMType elm, double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_ev_soil, values, length, status);
}

void kELMGetQflxEvH2osfc(kELMType elm, double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.qflx_ev_h2osfc, values, length, status);
}

void kELMGetDlrad(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.dlrad, values, length, status);
}

void kELMGetUlrad(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.ulrad, values, length, status);
}

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

void kELMGetTRef2m(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.t_ref2m, values, length, status);
}

void kELMGetTRef2mR(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.t_ref2m, values, length, status);
}

void kELMGetQRef2m(kELMType elm, double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.q_ref2m, values, length, status);
}

void kELMGetRhRef2m(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.rh_ref2m, values, length, status);
}

void kELMGetRhRef2mR(kELMType elm, double *values, int length,
                      kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.rh_ref2m, values, length, status);
}

/* ===================================================================
 *  Physics — BareGroundFluxes
 * =================================================================== */

void kELMComputeBareGroundFluxes(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The driver refreshes the NLEVTOT mirror first (G5).
    KELM::ComputeBareGroundFluxes(*elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyFluxes inputs
 * =================================================================== */

void kELMSetLaisun(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.laisun, values, length, status);
}

void kELMSetLaisha(kELMType elm, const double *values, int length,
                    kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.laisha, values, length, status);
}

void kELMSetFwet(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fwet, values, length, status);
}

void kELMSetFdry(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.fdry, values, length, status);
}

void kELMSetSabv(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.sabv, values, length, status);
}

void kELMSetEmv(kELMType elm, const double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.emv, values, length, status);
}

void kELMSetTVeg(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.t_veg, values, length, status);
}

void kELMSetBtran(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.btran, values, length, status);
}

void kELMSetDleaf(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.dleaf, values, length, status);
}

void kELMSetWoody(kELMType elm, const double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.woody, values, length, status);
}

void kELMSetUsePhotosynthesis(kELMType elm, int enable,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  elm->usePhotosynthesis = (enable != 0);
  *status = KELM_SUCCESS;
}

void kELMSetUseHydrStress(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  if (elm->useHydrStress) { *status = KELM_SUCCESS; return; }
  if (elm->soilSurface != 0) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  try {
    elm->EnableHydrStress();
    KELM::RegisterHydrStressHistory(*elm);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMSetHydrStressPftParams(kELMType elm, const double *values,
                                const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  constexpr int nw = KELM::NVEGWCS;
  if (!elm->useHydrStress) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  const int np = size[0];
  if (np != elm->numNaturalPatches || size[1] != 3 * nw + 2) {
    *status = KELM_ERR_SIZE_MISMATCH;
    return;
  }
  // LayoutLeft: parameter k for patch p is at values[k*np + p].
  try {
    auto put = [&](const KELM::Array2DReal &v, int k0) {
      auto h = Kokkos::create_mirror_view(v);
      for (int p = 0; p < np; ++p)
        for (int i = 0; i < nw; ++i) h(p, i) = values[(k0 + i) * np + p];
      Kokkos::deep_copy(v, h);
    };
    put(elm->naturalPatch.phs.kmax, 0);
    put(elm->naturalPatch.phs.psi50, nw);
    put(elm->naturalPatch.phs.ck, 2 * nw);
  } catch (...) { *status = KELM_ERR_INTERNAL; return; }
  KELM::SetView1D(elm->naturalPatch.phs.krmax, values + 3 * nw * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.phs.froot_leaf, values + (3 * nw + 1) * np, np, status);
}

void kELMSetPhotoUniform(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  if (length != 14) { *status = KELM_ERR_SIZE_MISMATCH; return; }
  KELM::PhotoUniform &u = elm->photoUniform;
  u.fnr = values[0];  u.act25 = values[1];  u.kcha = values[2];
  u.koha = values[3]; u.cpha = values[4];   u.vcmaxha = values[5];
  u.jmaxha = values[6]; u.tpuha = values[7]; u.lmrha = values[8];
  u.vcmaxhd = values[9]; u.jmaxhd = values[10]; u.tpuhd = values[11];
  u.lmrhd = values[12]; u.lmrse = values[13];
  *status = KELM_SUCCESS;
}

void kELMSetPhotoUseCN(kELMType elm, int use_cn, double q10_mr,
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  elm->photoUniform.use_cn = (use_cn != 0);
  elm->photoUniform.q10_mr = q10_mr;
  *status = KELM_SUCCESS;
}

// ELM: pftvarcon :: pftconrd reads rsub_top_globalmax from the paramfile,
// 10 when it is absent (ELMImpl.h's default). SoilHydrology's drainage caps
// rsub_top_max with it.
void kELMSetRsubTopGlobalmax(kELMType elm, double value, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  elm->rsub_top_globalmax = value;
  *status = KELM_SUCCESS;
}

void kELMSetPhotoPftParams(kELMType elm, const double *values,
                            const int size[2], kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  if (size[1] != 9) { *status = KELM_ERR_SIZE_MISMATCH; return; }
  const int np = size[0];
  // LayoutLeft: parameter k for patch p is at values[k*np + p].
  int one[1];
  one[0] = np;
  KELM::SetView1D(elm->naturalPatch.ps_c3psn,    values + 0 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_leafcn,   values + 1 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_flnr,     values + 2 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_fnitr,    values + 3 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_slatop,   values + 4 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_qe,       values + 5 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_theta_cj, values + 6 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_bbbopt,   values + 7 * np, np, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->naturalPatch.ps_mbbopt,   values + 8 * np, np, status);
  (void)one;
}

void kELMSetParsunZ(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.parsun_z, values, length, status);
}

void kELMSetParshaZ(kELMType elm, const double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.parsha_z, values, length, status);
}

void kELMSetDaylFactor(kELMType elm, const double *values, int length,
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.dayl_factor, values, length, status);
}

void kELMSetT10(kELMType elm, const double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.t10, values, length, status);
}

void kELMSetOair(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.oair, values, length, status);
}

void kELMSetCair(kELMType elm, const double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.cair, values, length, status);
}

void kELMSetVcmaxcintSun(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.vcmaxcintsun, values, length, status);
}

void kELMSetVcmaxcintSha(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalPatch.vcmaxcintsha, values, length, status);
}

void kELMSetRssunIter(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.rssun_iter, values, size, status);
}

void kELMSetRsshaIter(kELMType elm, const double *values, const int size[2],
                       kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::SetView2D(elm->naturalPatch.rssha_iter, values, size, status);
}

void kELMSetForcLwradCol(kELMType elm, const double *values, int length,
                          kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::SetView1D(elm->naturalCol.forc_lwrad_col, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyFluxes output fields
 * =================================================================== */

void kELMGetTVeg(kELMType elm, double *values, int length,
                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.t_veg, values, length, status);
}

void kELMGetBtran(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.btran, values, length, status);
}

void kELMGetRb1(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.rb1, values, length, status);
}

void kELMGetUstar(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.ustar, values, length, status);
}

void kELMGetObu(kELMType elm, double *values, int length,
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.obu, values, length, status);
}

void kELMGetUmPatch(kELMType elm, double *values, int length,
                     kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.um_patch, values, length, status);
}

void kELMGetRssun(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.rssun, values, length, status);
}

/// BGC mode (B7a): the converged leaf photosynthesis / respiration per
/// canopy half. Unallocated (SP) -> KELM_ERR_SIZE_MISMATCH.
void kELMGetPsnsun(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.photoCN.psnsun, values, length, status);
}
void kELMGetPsnsha(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.photoCN.psnsha, values, length, status);
}
void kELMGetLmrsun(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.photoCN.lmrsun, values, length, status);
}
void kELMGetLmrsha(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.photoCN.lmrsha, values, length, status);
}

void kELMGetGrndCH4Cond(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.ch4cond.grnd_ch4_cond, values, length, status);
}

void kELMGetRssha(kELMType elm, double *values, int length,
                   kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.rssha, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyFluxes
 * =================================================================== */

void kELMComputeCanopyFluxes(kELMType elm, double dtime,
                              kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The driver refreshes the NLEVTOT mirror first (G5).
    KELM::ComputeCanopyFluxes(*elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Natural shared-kernel compute — Build*NaturalView helpers
 * =================================================================== */

} // extern "C" — close for C++ helpers

/* ===================================================================
 *  Column surfaces (natural, urban) for the column kernels' builders
 * =================================================================== */

KELM::ColumnSurfaceRef NaturalSurfaceRef(kELMType elm) {
  KELM::ColumnSurfaceRef s;
  s.col = elm->naturalCol;
  s.patch = elm->naturalPatch;
  s.nc = elm->numNaturalColumns;
  s.np = elm->numNaturalPatches;
  s.numFilterNoLakeC = elm->shared.numFilterNoLakeC;
  s.numFilterNoLakeP = elm->shared.numFilterNoLakeP;
  s.numFilterHydrologyC = elm->shared.numFilterHydrologyC;
  s.filter_nolakec = elm->shared.filter_nolakec;
  s.filter_nolakep = elm->shared.filter_nolakep;
  s.filter_hydrologyc = elm->shared.filter_hydrologyc;
  s.t_grnd0 = elm->shared.t_grnd0;
  s.tinc = elm->shared.tinc;
  s.egsmax = elm->shared.egsmax;
  s.topsoil_evap_tot = elm->shared.topsoil_evap_tot;
  s.egirat = elm->shared.egirat;
  s.fact_out = elm->shared.fact_out;
  s.fn_out = elm->shared.fn_out;
  s.bgcIn = elm->bgcAllocated ? &elm->bgcIn : nullptr;
  s.snicarDir = &elm->snicarDir;   // sized by EnsureSnicarScratch
  s.snicarDif = &elm->snicarDif;
  s.snowAge = &elm->snowAge;
  // Selected (swapped in) crop surface: its crop-only members too.
  s.crop = (elm->soilSurface == 1 && elm->cropAllocated) ? &elm->crop : nullptr;
  return s;
}

/* The natural column kernels on any vegetated surface (crop plan C3): each
 * C API ...Natural entry point passes NaturalSurfaceRef(elm). */
void SoilWaterSurface(kELMType elm, const KELM::ColumnSurfaceRef &s, double dtime) {
    auto d = BuildSoilWaterView(elm, s);
    KELM::ComputeHydraulicProperties(d);
    KELM::SetupHydrologyTridiagonal(d, dtime);
    KELM::SolveHydrologyTridiagonal(d);
    KELM::UpdateSoilWater(d, dtime);
    if (elm->useHydrStress) {
      // ELM: SoilWaterMovementMod :: soilwater_zengdecker2009 (smp_l, hk_l)
      const auto col = s.col;
      Kokkos::parallel_for("SoilWaterSaveForPhs", s.nc, KOKKOS_LAMBDA(const int c) {
        for (int j = 0; j < col.nlevbed(c); ++j) {
          col.phs.smp_l(c, j) = col.smp(c, j);
          col.phs.hk_l(c, j) = col.hk(c, j);
        }
      });
      Kokkos::fence();
    }
}

void SurfaceRunoffInfiltrationSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto d = BuildSurfaceRunoffInfiltrationView(elm, s);
    KELM::SurfaceRunoffInfiltration(d);
}

void RootWaterUpdateSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto d = BuildRootWaterUpdateView(elm, s);
    if (elm->useHydrStress)
      KELM::RootWaterUpdateHydStress(d);
    else
      KELM::RootWaterUpdate(d);
}

void BeginWaterBalanceSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto d = BuildBalanceCheckView(elm, s);
    KELM::BeginColWaterBalanceColumn(d);
}

void WaterBalanceCheckSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto d = BuildBalanceCheckView(elm, s);
    KELM::ColWaterBalanceCheckColumn(d);
}

void WaterTableSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto d = BuildSoilHydrologyView(elm, s);
    KELM::WaterTableColumn(d);
    // ELM ends WaterTable with the condensation renewal of the top soil
    // layer (SoilHydrologyMod.F90:1140), after the Richards solve.
    auto r = BuildSurfaceRunoffInfiltrationView(elm, s);
    KELM::RenewTopSoilCondensation(r);
}

void HydrologyDrainageSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    // ELM calls Drainage first thing in HydrologyDrainageMod (line 151),
    // before the volume/end-water-balance/flux-adjustment passes below.
    auto sh = BuildSoilHydrologyView(elm, s);
    KELM::DrainageColumn(sh);
    auto d = BuildHydrologyDrainageView(elm, s);
    KELM::HydrologyDrainageNatural(d);
}

void SoilTemperatureSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  const int nc = s.nc;
  ExpandSoilTemperatureState(s);
  auto d = BuildSoilTemperatureView(elm, s);
  Kokkos::parallel_for("SoilTemperatureNatural", nc,
      KOKKOS_LAMBDA(const int c) {
        KELM::SoilTemperatureNonUrban(c, d);
      });
  Kokkos::fence();
  CollapseSoilTemperatureState(s);
}

void SoilFluxesSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  RefreshCombinedFromSplitCol(s.col, s.nc);
  auto d = BuildSoilFluxesView(elm, s);
  d.use_finetop = elm->useFinetopRad;      // fineTOP: non-urban only
  d.cos_slope   = s.col.cos_slope;
  KELM::SoilFluxesNatural(d);
}

void UpdateGroundTemperatureSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  (void)elm;
    const auto col = s.col;
    Kokkos::parallel_for("UpdateGroundTemperature", s.nc,
        KOKKOS_LAMBDA(const int c) {
          const int snl = col.snowsoil.snl(c);
          const double fh = col.frac_h2osfc(c);
          const double t_soil1 = col.thermal.t_soisno_soi(c, 0);
          const double t_ssw = col.t_h2osfc(c);
          if (snl < 0) {
            const double fs = col.snowsoil.frac_sno_eff(c);
            const double t_top = col.snowsoil.t_soisno_sno(c, -snl - 1);   // H7 top
            col.t_grnd(c) = fs * t_top + (1.0 - fs - fh) * t_soil1 + fh * t_ssw;
          } else {
            col.t_grnd(c) = (1.0 - fh) * t_soil1 + fh * t_ssw;
          }
        });
    Kokkos::fence();
}

void SatellitePhenologySurface(kELMType elm, const KELM::ColumnSurfaceRef &s, int first_month,
                               int second_month, double wt_first, double wt_second) {
  (void)elm;
    KELM::PhenologyData d;
    d.numPatches   = s.np;
    d.first_month  = first_month;
    d.second_month = second_month;
    d.wt_first     = wt_first;
    d.wt_second    = wt_second;
    d.monthly_lai  = s.patch.monthly_lai;
    d.monthly_sai  = s.patch.monthly_sai;
    d.monthly_htop = s.patch.monthly_htop;
    d.monthly_hbot = s.patch.monthly_hbot;
    d.phen_active  = s.patch.phen_active;
    d.patch_column = s.patch.patch_column;
    d.woody        = s.patch.woody;
    d.snow_depth   = s.col.snowsoil.snow_depth;
    d.frac_sno     = s.col.snowsoil.frac_sno;
    d.elai = s.patch.elai;
    d.esai = s.patch.esai;
    d.htop = s.patch.htop;
    d.tlai = s.patch.tlai;
    d.tsai = s.patch.tsai;
    d.frac_veg_nosno = s.patch.frac_veg_nosno;
    KELM::SatellitePhenology(d);
}

void PhotosynForcingSurface(kELMType elm, const KELM::ColumnSurfaceRef &s, int nstep, int t10_period,
                            double declin, double co2_ppmv) {
    KELM::PhotosynForcingData d;
    d.numPatches = s.np;
    d.nstep = nstep;
    d.t10_period = t10_period;
    d.declin = declin;
    d.co2_ppmv = co2_ppmv;
    d.co2_per_cell = elm->co2PerCell;
    d.co2_cell     = elm->cell.forc_co2;
    d.col_gridcell = s.col.col_gridcell;
    d.patch_column = s.patch.patch_column;
    d.lat_rad   = s.patch.lat_rad;
    d.max_dayl  = s.patch.max_dayl;
    d.t_ref2m   = s.patch.t_ref2m;
    d.forc_pbot = s.col.forc_pbot_col;
    d.t10         = s.patch.t10;
    d.dayl_factor = s.patch.dayl_factor;
    d.oair        = s.patch.oair;
    d.cair        = s.patch.cair;
    KELM::ComputePhotosynForcing(d);
}

void RefreshCombinedFromSplitCol(const KELM::NaturalColumnData &c0, int nc) {
  const auto col = c0;
  // The surface's own layers: NLEVGRND on a natural column or road,
  // nlevurb on a roof or wall, whose deeper combined slots stay as seeded.
  const int nlev = col.thermal.nlev;
  Kokkos::parallel_for("RefreshCombinedFromSplitCol", nc, KOKKOS_LAMBDA(const int c) {
    for (int j = 0; j < KELM::NLEVSNO; ++j) {
      const int sj = KELM::ElmSnowSlot(j);
      col.t_soisno(c, j)   = col.snowsoil.t_soisno_sno(c, sj);
      col.h2osoi_liq(c, j) = col.snowsoil.h2osoi_liq_sno(c, sj);
      col.h2osoi_ice(c, j) = col.snowsoil.h2osoi_ice_sno(c, sj);
      col.dz(c, j)         = col.snowsoil.dz_sno(c, sj);
    }
    for (int j = 0; j < nlev; ++j) {
      col.t_soisno(c, KELM::NLEVSNO + j)   = col.thermal.t_soisno_soi(c, j);
      col.h2osoi_liq(c, KELM::NLEVSNO + j) = col.snowsoil.h2osoi_liq_soi(c, j);
      col.h2osoi_ice(c, KELM::NLEVSNO + j) = col.snowsoil.h2osoi_ice_soi(c, j);
      col.dz(c, KELM::NLEVSNO + j)         = col.thermal.dz_soi(c, j);
    }
  });
  Kokkos::fence();
}

KELM::SoilWaterData BuildSoilWaterView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  (void)elm;
  KELM::SoilWaterData d;

  d.numCols = s.nc;

  d.watsat = s.col.watsat_soi;
  d.hksat  = s.col.hksat;
  d.bsw    = s.col.bsw;
  d.sucsat = s.col.sucsat;

  // SOIL-ONLY geometry. Not dz_p1/z_p1/zi_p1: those carry a standing-water
  // slot between the snow and the soil, so soil layer j sits one slot further
  // down there. Mixing the two shifts the column with no error.
  d.dz = s.col.thermal.dz_soi;
  d.zc = s.col.thermal.zc_soi;
  d.zi = s.col.thermal.zi_soi;

  d.h2osoi_liq   = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice   = s.col.snowsoil.h2osoi_ice_soi;
  d.h2osoi_vol   = s.col.h2osoi_vol;
  d.eff_porosity = s.col.eff_porosity;
  d.t_soisno     = s.col.thermal.t_soisno_soi;

  d.hk  = s.col.hk;
  d.smp = s.col.smp;
  d.jwt = s.col.jwt;
  d.zwt = s.col.zwt;

  d.qflx_infl    = s.col.qflx_infl;
  d.qflx_rootsoi = s.col.qflx_rootsoi;

  d.qcharge      = s.col.qcharge;
  d.qflx_deficit = s.col.qflx_deficit;

  d.amx  = s.col.sw_amx;
  d.bmx  = s.col.sw_bmx;
  d.cmx  = s.col.sw_cmx;
  d.rmx  = s.col.sw_rmx;
  d.dwat = s.col.sw_dwat;

  return d;
}

KELM::SoilTemperatureData BuildSoilTemperatureView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::SoilTemperatureData d;

  d.numCols = s.nc;
  d.dtime = elm->dtime;

  d.dz = s.col.dz_p1;
  d.z = s.col.z_p1;
  d.zi = s.col.zi_p1;

  d.snl = s.col.snowsoil.snl;
  d.t_h2osfc = s.col.t_h2osfc;
  d.h2osno = s.col.snowsoil.h2osno;
  d.snow_depth = s.col.snowsoil.snow_depth;
  d.qflx_snofrz_lyr = s.col.qflx_snofrz_lyr;
  d.imelt = s.col.snowsoil.imelt;
  d.frac_sno_eff = s.col.snowsoil.frac_sno_eff;
  d.frac_h2osfc = s.col.frac_h2osfc;
  d.h2osfc = s.col.h2osfc;
  d.int_snow = s.col.snowsoil.int_snow;
  // dz_h2osfc/c_h2osfc are now written by the kernel, not read by it: ELM
  // recomputes both inside SoilTemperature every step. The dz_h2osfc view had
  // no producer other than the 0.0 that kelm_soil_kernel_init seeds, which
  // is what made c_h2osfc zero and the standing-water solve meaningless (G20).
  d.dz_h2osfc = s.col.dz_h2osfc;
  d.c_h2osfc = s.col.c_h2osfc;

  d.t_soisno = s.col.t_soisno_p1;
  d.h2osoi_liq = s.col.h2osoi_liq_p1;
  d.h2osoi_ice = s.col.h2osoi_ice_p1;

  d.watsat = s.col.watsat;
  d.tkmg = s.col.tkmg;
  d.tkdry = s.col.tkdry;
  d.tksatu = s.col.tksatu;
  d.csol = s.col.csol;
  d.sucsat = s.col.sucsat;
  d.bsw = s.col.bsw;
  d.nlevbed = s.col.nlevbed;

  d.hs_soil = s.col.hs_soil;
  d.hs_top_snow = s.col.hs_top_snow;
  d.hs_h2osfc = s.col.hs_h2osfc;
  d.dhsdT = s.col.dhsdT;
  d.sabg_lyr = s.col.sabg_lyr_col;
  d.eflx_bot = s.col.eflx_bot;

  d.col_itype = s.col.col_itype;
  d.col_is_soil = s.col.col_is_soil;
  d.col_is_crop = s.col.col_is_crop;
  d.lun_itype = s.col.lun_itype;

  // t_building, thk_urban, cv_urban: urban only, set by the urban glue
  // from the surface record (UrbanSoilTemperature).

  d.t_soisno_out = s.col.t_soisno_p1;
  d.t_h2osfc_out = s.col.t_h2osfc;
  d.h2osoi_liq_out = s.col.h2osoi_liq_p1;
  d.h2osoi_ice_out = s.col.h2osoi_ice_p1;
  d.xmf = s.col.xmf;
  // PhaseChangeH2osfc is ELM's only producer of these two, and it had no port
  // at all -- so SoilFluxes' errsoi has been reading them with no producer.
  // Inert while h2osfc == 0; not inert on 1x1_glc.
  d.xmf_h2osfc = s.col.xmf_h2osfc;
  d.qflx_h2osfc_to_ice = s.col.qflx_h2osfc_to_ice;
  d.eflx_h2osfc_to_snow = s.col.eflx_h2osfc_to_snow;
  // PhaseChange is ELM's only producer of these (SoilTemperatureMod.F90:1563,
  // 1623). SnowWater reads qflx_snomelt to build qflx_top_soil and
  // CanopyHydrology reads qflx_snow_melt; both had been reading zeros.
  d.qflx_snomelt = s.col.snowsoil.qflx_snomelt;
  d.qflx_snow_melt = s.col.snowsoil.qflx_snow_melt;
  d.t_grnd_out = s.col.t_grnd;
  d.fact_out = s.fact_out;
  d.fn_out = s.fn_out;

  return d;
}

void ExpandSoilTemperatureState(const KELM::ColumnSurfaceRef &s) {
  const int nc = s.nc;
  const auto col = s.col;
  const int nlev = col.thermal.nlev;

  // Counterpart of the collapse below. SoilTemperature works in the _p1
  // layout -- snow[0..NLEVSNO-1], a standing-surface-water node at NLEVSNO,
  // then soil -- and _p1 was written only by the init push and by
  // SoilTemperature itself. Nothing carried SoilWater's updates back into it,
  // so its phase change ran on a soil column that drifted from the real one
  // for the whole run (H9). 1x1_brazil never freezes, so it could not show
  // this; a freezing case would.
  Kokkos::parallel_for("ExpandSoilTemperatureNatural", nc,
      KOKKOS_LAMBDA(const int c) {
        constexpr int nlevsno = KELM::NLEVSNO;
        for (int j = 0; j < nlevsno; ++j) {
          const int sj = KELM::ElmSnowSlot(j);   // _p1 is ELM-ordered
          col.t_soisno_p1(c, j)   = col.snowsoil.t_soisno_sno(c, sj);
          col.h2osoi_liq_p1(c, j) = col.snowsoil.h2osoi_liq_sno(c, sj);
          col.h2osoi_ice_p1(c, j) = col.snowsoil.h2osoi_ice_sno(c, sj);
        }
        // The standing-surface-water node: liquid is h2osfc, no ice, and it
        // sits at the surface-water temperature.
        col.t_soisno_p1(c, nlevsno)   = col.t_h2osfc(c);
        col.h2osoi_liq_p1(c, nlevsno) = col.h2osfc(c);
        col.h2osoi_ice_p1(c, nlevsno) = 0.0;

        // The surface's own layers (thermal.nlev: NLEVGRND, or nlevurb on a
        // roof or wall); deeper _p1 slots keep their spval.
        for (int j = 0; j < nlev; ++j) {
          const int pj = nlevsno + 1 + j;
          col.t_soisno_p1(c, pj)   = col.thermal.t_soisno_soi(c, j);
          col.h2osoi_liq_p1(c, pj) = col.snowsoil.h2osoi_liq_soi(c, j);
          col.h2osoi_ice_p1(c, pj) = col.snowsoil.h2osoi_ice_soi(c, j);
        }

        // GEOMETRY (G2b, restored). dz_p1/z_p1/zi_p1 are otherwise written
        // only by kelm_soil_kernel_init, so a snow layer appearing mid-run
        // enters the solve with dz = 0.
        //
        // This was reverted once, because with G6 outstanding it turned an
        // inert snow layer into a live one carrying a wildly wrong surface
        // flux. G6 is fixed now, and the rebuild is required rather than
        // merely correct: one zero-thickness layer was inert, but a
        // multi-layer pack of them makes the tridiagonal solve divide by
        // zero, which is G8.
        //
        // Only the snow half and the standing-water node are rebuilt; the
        // soil half is static. zi_p1(nlevsno) is the ground surface, the
        // anchor the stack hangs from, so z and zi go negative above it as
        // ELM has them.
        //
        // The top layer is placed WITHOUT this step's snowfall. ELM's
        // CanopyHydrology adds dz_snowf*dtime to dz(snl+1) but recomputes
        // z/zi only in Combine/Divide at the end of the step, so its solve
        // uses the new dz with last step's node and top interface. Rebuilding
        // from the current dz instead put the top node 1 mm higher per 2 mm
        // of new snow and moved the top-layer temperature 1.6e-2 K in one
        // snowfall step from identical state (2026-10-04 probe). dz_p1 stays
        // the current thickness, as ELM's dz does.
        col.zi_p1(c, nlevsno) = 0.0;
        const int nsnow = -col.snowsoil.snl(c);
        for (int sslot = 0; sslot < nsnow; ++sslot) {
          const int e = KELM::ElmSnowSlot(sslot);   // _p1 is ELM-ordered
          const double dzs = col.snowsoil.dz_sno(c, sslot);
          const double dz_geom = (sslot == nsnow - 1)
              ? dzs - col.snowsoil.dz_snowf_top(c) : dzs;
          col.dz_p1(c, e) = dzs;
          col.z_p1(c, e)  = col.zi_p1(c, e + 1) - 0.5 * dz_geom;
          col.zi_p1(c, e) = col.zi_p1(c, e + 1) - dz_geom;
        }
        col.snowsoil.dz_snowf_top(c) = 0.0;
        for (int sslot = nsnow; sslot < nlevsno; ++sslot) {
          const int e = KELM::ElmSnowSlot(sslot);
          col.dz_p1(c, e) = 0.0;
          col.z_p1(c, e)  = 0.0;
          col.zi_p1(c, e) = 0.0;
        }
        const double dz_ssw = col.h2osfc(c) / 1000.0;
        col.dz_p1(c, nlevsno) = dz_ssw;
        col.z_p1(c, nlevsno)  = 0.5 * dz_ssw;

      });
  Kokkos::fence();
}

void CollapseSoilTemperatureState(const KELM::ColumnSurfaceRef &s) {
  const int nc = s.nc;
  const auto col = s.col;
  const auto fact_out = s.fact_out;
  const int nlev = col.thermal.nlev;

  Kokkos::parallel_for("CollapseSoilTemperatureNatural", nc,
      KOKKOS_LAMBDA(const int c) {
        constexpr int nlevsno = KELM::NLEVSNO;
        constexpr int nlevgrnd = KELM::NLEVGRND;
        for (int j = 0; j < nlevsno; ++j) {
          col.t_soisno(c, j) = col.t_soisno_p1(c, j);
          col.h2osoi_liq(c, j) = col.h2osoi_liq_p1(c, j);
          col.h2osoi_ice(c, j) = col.h2osoi_ice_p1(c, j);
          col.fact(c, j) = fact_out(c, j);
        }

        for (int j = 0; j < nlevgrnd; ++j) {
          const int old_idx = nlevsno + j;
          const int new_idx = nlevsno + 1 + j;
          col.t_soisno(c, old_idx) = col.t_soisno_p1(c, new_idx);
          col.h2osoi_liq(c, old_idx) = col.h2osoi_liq_p1(c, new_idx);
          col.h2osoi_ice(c, old_idx) = col.h2osoi_ice_p1(c, new_idx);
          col.fact(c, old_idx) = fact_out(c, new_idx);
        }

        // Scatter to the split views as well. Without this SoilTemperature's
        // phase-change result never reaches the _soi arrays SoilWater reads --
        // the Fortran round-trip was the only thing reconciling them, and the
        // device carried two disagreeing copies of the soil column.
        for (int j = 0; j < nlevsno; ++j) {
          const int sj = KELM::ElmSnowSlot(j);   // _p1 is ELM-ordered
          col.snowsoil.t_soisno_sno(c, sj)   = col.t_soisno_p1(c, j);
          col.snowsoil.h2osoi_liq_sno(c, sj) = col.h2osoi_liq_p1(c, j);
          col.snowsoil.h2osoi_ice_sno(c, sj) = col.h2osoi_ice_p1(c, j);
        }
        // Soil temperature AND water both come back. Water used to be
        // deliberately excluded, because _p1 was then pushed from the host
        // every step and was the host's master copy -- scattering water from
        // it overwrote SoilWater's result with host state one step stale, and
        // moved the month-long storage error from -4 kg/m2 to -313.
        //
        // ExpandSoilTemperatureNaturalState (H9) removed that host push: _p1
        // is now rebuilt from _sno/_soi at the top of every step, so it is
        // never stale and the old objection no longer applies. Leaving water
        // out instead threw away SoilTemperature's phase change, which lands
        // in _p1 and would be overwritten by the next step's expand.
        //
        // Safe with respect to SoilWater because SOILTEMP runs before
        // SOILWATER in kelm_kernels_run: SoilWater reads the phase-changed
        // _soi and solves on top of it, which is ELM's own sequence.
        for (int j = 0; j < nlev; ++j) {
          const int new_idx = nlevsno + 1 + j;
          col.thermal.t_soisno_soi(c, j)   = col.t_soisno_p1(c, new_idx);
          col.snowsoil.h2osoi_liq_soi(c, j) = col.h2osoi_liq_p1(c, new_idx);
          col.snowsoil.h2osoi_ice_soi(c, j) = col.h2osoi_ice_p1(c, new_idx);
        }
      });
  Kokkos::fence();
}

KELM::SoilFluxesData BuildSoilFluxesView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::SoilFluxesData d;

  d.numCols = s.nc;
  d.numPatches = s.np;
  d.numFilterC = s.numFilterNoLakeC;
  d.numFilterP = s.numFilterNoLakeP;
  d.dtime = elm->dtime;

  d.snl = s.col.snowsoil.snl;
  d.col_itype = s.col.col_itype;
  d.frac_sno_eff = s.col.snowsoil.frac_sno_eff;
  d.frac_sno = s.col.snowsoil.frac_sno;
  d.frac_h2osfc = s.col.frac_h2osfc;
  d.h2osfc = s.col.h2osfc;
  d.t_grnd = s.col.t_grnd;
  d.t_h2osfc = s.col.t_h2osfc;
  d.t_h2osfc_bef = s.col.t_h2osfc_bef;
  d.emg = s.col.emg;
  d.htvp = s.col.htvp;
  d.xmf = s.col.xmf;
  d.xmf_h2osfc = s.col.xmf_h2osfc;
  d.c_h2osfc = s.col.c_h2osfc;
  d.eflx_h2osfc_to_snow = s.col.eflx_h2osfc_to_snow;
  d.forc_lwrad = s.col.forc_lwrad_col;
  d.do_capsnow = s.col.snowsoil.do_capsnow;
  d.col_npfts = s.col.col_npfts;
  d.col_pfti = s.col.col_pfti;

  d.h2osoi_ice = s.col.h2osoi_ice;
  d.h2osoi_liq = s.col.h2osoi_liq;
  // t_ssbef, NOT tssbef. Two arrays existed: t_ssbef is the one the model
  // maintains -- CanopyTemperature and ComputePreSoilTemperature both write
  // it, and kELMGetTSsbef reads it -- while tssbef was written only by
  // kELMSetTssbef, which nothing in the coupled path calls. SoilFluxes read
  // the unwritten one, so t_grnd0 came out 0 and tinc became t_grnd itself
  // (267.55 instead of -6.45). The correction tinc*cgrndl then ADDED
  // 1.35e-03 to a 5.9e-05 evaporation, which is the whole of G6.
  d.tssbef = s.col.t_ssbef;
  d.t_soisno = s.col.t_soisno;
  d.fact = s.col.fact;

  d.patch_column = s.patch.patch_column;
  d.patch_landunit = s.patch.patch_landunit;
  d.frac_veg_nosno = s.patch.frac_veg_nosno;
  d.patch_active = s.patch.patch_active;
  d.is_on_soil_col = s.patch.is_on_soil_col;
  d.is_on_crop_col = s.patch.is_on_crop_col;
  d.wtcol = s.patch.wtcol;
  d.sabg_soil = s.patch.sabg_soil;
  d.sabg_snow = s.patch.sabg_snow;
  d.sabg = s.patch.sabg;
  d.dlrad = s.patch.dlrad;
  d.ulrad = s.patch.ulrad;
  d.cgrnds = s.patch.cgrnds;
  d.cgrndl = s.patch.cgrndl;
  d.eflx_sh_veg = s.patch.eflx_sh_veg;
  d.qflx_evap_veg = s.patch.qflx_evap_veg;
  d.qflx_tran_veg = s.patch.qflx_tran_veg;

  d.filter_nolakec = s.filter_nolakec;
  d.filter_nolakep = s.filter_nolakep;

  d.eflx_sh_grnd = s.patch.eflx_sh_grnd;
  d.qflx_evap_soi = s.patch.qflx_evap_soi;
  d.qflx_ev_snow = s.patch.qflx_ev_snow;
  d.qflx_ev_soil = s.patch.qflx_ev_soil;
  d.qflx_ev_h2osfc = s.patch.qflx_ev_h2osfc;
  d.eflx_lwrad_out = s.patch.eflx_lwrad_out;
  d.eflx_lwrad_net = s.patch.eflx_lwrad_net;
  d.qflx_snwcp_liq = s.patch.qflx_snwcp_liq;
  d.qflx_snwcp_ice = s.patch.qflx_snwcp_ice;

  d.eflx_sh_tot = s.patch.eflx_sh_tot;
  d.eflx_lh_tot = s.patch.eflx_lh_tot;
  d.eflx_lh_vege = s.patch.eflx_lh_vege;
  d.eflx_lh_vegt = s.patch.eflx_lh_vegt;
  d.eflx_lh_grnd = s.patch.eflx_lh_grnd;
  d.eflx_soil_grnd = s.patch.eflx_soil_grnd;
  d.qflx_evap_tot = s.patch.qflx_evap_tot;
  d.qflx_evap_can = s.patch.qflx_evap_can;
  d.qflx_snwcp_ice_col = s.col.qflx_snwcp_ice_col;
  d.qflx_snwcp_liq_col = s.col.qflx_snwcp_liq_col;
  d.qflx_evap_tot_col = s.col.qflx_evap_tot_col;
  d.h2ocan = s.patch.h2ocan;
  d.h2ocan_col = s.col.h2ocan_col;
  d.qflx_evap_grnd = s.patch.qflx_evap_grnd;
  d.qflx_sub_snow = s.patch.qflx_sub_snow;
  d.qflx_dew_snow = s.patch.qflx_dew_snow;
  d.qflx_dew_grnd = s.patch.qflx_dew_grnd;
  // Column counterparts of the ground-evaporation family (Pass 7's p2c).
  // These are the views SurfaceRunoffInfiltration's Infiltration and dew/sublimation
  // renewal read; ComputeSnowWater used to be their only producer.
  d.qflx_evap_grnd_col = s.col.snowsoil.qflx_evap_grnd_col;
  d.qflx_sub_snow_col = s.col.snowsoil.qflx_sub_snow;
  d.qflx_dew_snow_col = s.col.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd_col = s.col.snowsoil.qflx_dew_grnd;
  d.qflx_ev_soil_col = s.col.qflx_ev_soil_col;
  d.qflx_ev_h2osfc_col = s.col.qflx_ev_h2osfc_col;
  d.errsoi_patch = s.patch.errsoi_patch;

  d.errsoi_col = s.col.errsoi_col;

  d.t_grnd0 = s.t_grnd0;
  d.tinc = s.tinc;
  d.egsmax = s.egsmax;
  d.topsoil_evap_tot = s.topsoil_evap_tot;
  d.egirat = s.egirat;

  return d;
}

KELM::SurfaceRunoffInfiltrationData BuildSurfaceRunoffInfiltrationView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::SurfaceRunoffInfiltrationData d;

  d.numCols = s.nc;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterHydro = s.numFilterHydrologyC;
  d.numFilterUrban = 0;   // natural: no urban columns

  d.origflag = elm->origflag;
  d.h2osfcflag = elm->h2osfcflag;
  d.e_ice = elm->e_ice;
  d.pc = elm->pc;
  d.mu = elm->mu;
  d.dtime = elm->dtime;
  d.pondmx_urban = elm->pondmx_urban;
  d.use_modified_infil = elm->use_modified_infil;

  d.ctype = s.col.col_itype;
  d.col_gridcell = s.col.col_gridcell;
  d.snl = s.col.snowsoil.snl;
  d.nlevbed = s.col.nlevbed;
  d.col_is_soil = s.col.col_is_soil;
  d.col_is_crop = s.col.col_is_crop;

  d.dz = s.col.thermal.dz_soi;
  d.watsat = s.col.watsat_soi;
  d.hksat = s.col.hksat;
  d.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.col.snowsoil.h2osoi_ice_soi;

  d.wtfact = s.col.wtfact;
  d.zwt = s.col.zwt;
  d.zwt_perched = s.col.zwt_perched;
  d.frost_table = s.col.frost_table;
  d.h2osfc_thresh = s.col.h2osfc_thresh;
  d.topo_slope = s.col.topo_slope;
  d.h2osfc = s.col.h2osfc;
  d.frac_h2osfc = s.col.frac_h2osfc;
  d.frac_h2osfc_act = s.col.frac_h2osfc_act;
  d.frac_sno_eff = s.col.snowsoil.frac_sno_eff;

  d.qflx_top_soil = s.col.snowsoil.qflx_top_soil;
  d.qflx_evap_grnd = s.col.snowsoil.qflx_evap_grnd_col;
  d.qflx_sub_snow  = s.col.snowsoil.qflx_sub_snow;
  d.qflx_dew_snow  = s.col.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd  = s.col.snowsoil.qflx_dew_grnd;
  d.qflx_floodc = s.col.qflx_floodc;
  d.qflx_snow_h2osfc = s.col.qflx_snow_h2osfc;
  d.qflx_ev_soil = s.col.qflx_ev_soil_col;
  d.qflx_ev_h2osfc = s.col.qflx_ev_h2osfc_col;

  d.fover = elm->cell.fover;
  d.filter_hydrologyc = s.filter_hydrologyc;

  d.qflx_surf = s.col.qflx_surf;
  d.fsat = s.col.fsat;
  d.fcov = s.col.fcov;
  d.fracice = s.col.fracice;
  d.icefrac = s.col.icefrac;
  d.eff_porosity = s.col.eff_porosity;
  d.qflx_infl = s.col.qflx_infl;
  d.qflx_h2osfc_surf = s.col.qflx_h2osfc_surf;
  d.qflx_gross_infl_soil = s.col.qflx_gross_infl_soil;
  d.qflx_gross_evap_soil = s.col.qflx_gross_evap_soil;

  return d;
}

KELM::RootWaterUpdateData BuildRootWaterUpdateView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  (void)elm;
  KELM::RootWaterUpdateData d;

  d.numCols = s.nc;
  d.numPatches = s.np;
  d.numFilterC = s.numFilterHydrologyC;

  d.nlevbed = s.col.nlevbed;
  d.npfts = s.col.col_npfts;
  d.pfti = s.col.col_pfti;

  d.rootr_patch = s.patch.rootr_patch;
  d.qflx_tran_veg_patch = s.patch.qflx_tran_veg;
  d.patch_wtcol = s.patch.wtcol;
  d.patch_active = s.patch.patch_active;

  d.k_soil_root = s.patch.phs.k_soil_root;
  d.vegwp = s.patch.phs.vegwp;
  d.frac_veg_nosno = s.patch.frac_veg_nosno;
  d.smp = s.col.phs.smp_l;
  d.z = s.col.thermal.zc_soi;

  d.qflx_tran_veg_col = s.col.qflx_tran_veg_col;
  d.filter_hydrologyc = s.filter_hydrologyc;

  d.rootr_col = s.col.rootr_col;
  d.qflx_rootsoi = s.col.qflx_rootsoi;

  return d;
}

KELM::BalanceCheckData BuildBalanceCheckView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::BalanceCheckData d;

  d.numCols = s.nc;
  d.numFilterC = s.numFilterNoLakeC;

  d.filter_nolakec = s.filter_nolakec;
  d.ctype = s.col.col_itype;
  d.col_npfts = s.col.col_npfts;
  d.col_pfti = s.col.col_pfti;

  d.h2ocan = s.patch.h2ocan;
  d.wtcol = s.patch.wtcol;

  d.h2ocan_col = s.col.h2ocan_col;
  d.h2osno = s.col.snowsoil.h2osno;
  d.h2osfc = s.col.h2osfc;
  d.wa = s.col.wa;
  d.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.col.snowsoil.h2osoi_ice_soi;
  d.total_plant_stored_h2o = s.col.total_plant_stored_h2o;

  d.begwb = s.col.begwb;

  // ── ColWaterBalanceCheck ──
  d.numFilterP = s.numFilterNoLakeP;
  d.numTopounits = elm->numTopounits;
  d.numGridcells = elm->numGridcells;
  d.dtime = elm->dtime;

  d.filter_nolakep = s.filter_nolakep;
  d.col_active = s.col.col_active;
  d.col_topounit = s.col.col_topounit;
  d.col_gridcell = s.col.col_gridcell;
  d.patch_active = s.patch.patch_active;
  d.patch_column = s.patch.patch_column;

  d.endwb = s.col.endwb;
  d.forc_rain = elm->cell.forc_rain;
  d.forc_snow = elm->cell.forc_snow;
  d.qflx_floodg = elm->cell.qflx_floodg;
  d.qflx_surf_irrig = s.col.qflx_surf_irrig_col;
  d.qflx_evap_tot = s.col.qflx_evap_tot_col;
  d.qflx_surf = s.col.qflx_surf;
  d.qflx_h2osfc_surf = s.col.qflx_h2osfc_surf;
  d.qflx_qrgwl = s.col.qflx_qrgwl;
  d.qflx_drain = s.col.qflx_drain;
  d.qflx_drain_perched = s.col.qflx_drain_perched;
  d.qflx_snwcp_ice = s.col.qflx_snwcp_ice_col;
  d.qflx_lnd2ocn = s.col.qflx_lnd2ocn;

  d.errh2o = s.col.errh2o;
  d.dwb = s.col.dwb;
  d.wbal_inv = s.col.wbal_inv;

  // ── Snow mass balance ──
  d.snl = s.col.snowsoil.snl;
  d.do_capsnow = s.col.snowsoil.do_capsnow;
  d.h2osno_old = s.col.h2osno_old;
  d.frac_sno_eff = s.col.snowsoil.frac_sno_eff;
  d.qflx_prec_grnd = s.col.qflx_prec_grnd_col;
  d.qflx_snow_grnd = s.col.snowsoil.qflx_snow_grnd;
  d.qflx_rain_grnd = s.col.snowsoil.qflx_rain_grnd;
  d.qflx_snow_h2osfc = s.col.qflx_snow_h2osfc;
  d.qflx_h2osfc_to_ice = s.col.qflx_h2osfc_to_ice;
  d.qflx_dew_snow = s.col.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd = s.col.snowsoil.qflx_dew_grnd;
  d.qflx_sub_snow = s.col.snowsoil.qflx_sub_snow;
  d.qflx_evap_grnd = s.col.snowsoil.qflx_evap_grnd_col;
  d.qflx_snow_melt = s.col.snowsoil.qflx_snow_melt;
  d.qflx_snwcp_liq = s.col.qflx_snwcp_liq_col;
  d.qflx_sl_top_soil = s.col.snowsoil.qflx_sl_top_soil;

  d.errh2osno = s.col.errh2osno;
  d.snow_sources = s.col.snow_sources;
  d.snow_sinks = s.col.snow_sinks;

  d.forc_lwrad = s.col.forc_lwrad_col;
  d.forc_solad = s.patch.forc_solad;
  d.forc_solai = s.patch.forc_solai;
  d.fsa = s.patch.fsa;
  d.fsr = s.patch.fsr;
  d.sabv = s.patch.sabv;
  d.sabg_chk = s.patch.sabg_chk;
  d.eflx_lwrad_out = s.patch.eflx_lwrad_out;
  d.eflx_lwrad_net = s.patch.eflx_lwrad_net;
  d.eflx_sh_tot = s.patch.eflx_sh_tot;
  d.eflx_lh_tot = s.patch.eflx_lh_tot;
  d.eflx_soil_grnd = s.patch.eflx_soil_grnd;

  d.errsol = s.patch.errsol;
  d.errlon = s.patch.errlon;
  d.errseb = s.patch.errseb;
  d.netrad = s.patch.netrad;

  return d;
}

KELM::SoilHydrologyData BuildSoilHydrologyView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::SoilHydrologyData d;

  d.numCols = s.nc;
  d.numFilterC = s.numFilterHydrologyC;
  d.dtime = elm->dtime;

  d.origflag = elm->origflag;
  d.h2osfcflag = elm->h2osfcflag;
  d.e_ice = elm->e_ice;
  d.watmin = 0.01;  // elm_varcon.F90:73
  d.pondmx = 0.0;   // elm_varcon.F90:104
  d.rsub_top_globalmax = elm->rsub_top_globalmax;

  d.filter_hydrologyc = s.filter_hydrologyc;
  d.nlevbed = s.col.nlevbed;
  d.snl = s.col.snowsoil.snl;

  d.dz = s.col.thermal.dz_soi;
  d.z = s.col.thermal.zc_soi;
  d.zi = s.col.thermal.zi_soi;

  d.watsat = s.col.watsat_soi;
  d.sucsat = s.col.sucsat;
  d.bsw = s.col.bsw;
  d.hksat = s.col.hksat;
  d.eff_porosity = s.col.eff_porosity;
  d.hkdepth = s.col.hkdepth;
  d.topo_slope = s.col.topo_slope;

  d.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.col.snowsoil.h2osoi_ice_soi;
  d.h2osoi_vol = s.col.h2osoi_vol;
  d.icefrac = s.col.icefrac;
  d.t_soisno = s.col.thermal.t_soisno_soi;
  d.zwt = s.col.zwt;
  d.zwt_perched = s.col.zwt_perched;
  d.frost_table = s.col.frost_table;
  d.wa = s.col.wa;
  d.h2osfc = s.col.h2osfc;

  d.qcharge = s.col.qcharge;
  d.frac_h2osfc = s.col.frac_h2osfc;
  d.qflx_dew_grnd = s.col.snowsoil.qflx_dew_grnd;
  d.qflx_dew_snow = s.col.snowsoil.qflx_dew_snow;
  d.qflx_sub_snow = s.col.snowsoil.qflx_sub_snow;
  d.qflx_drain = s.col.qflx_drain;
  d.qflx_drain_perched = s.col.qflx_drain_perched;
  d.qflx_rsub_sat = s.col.qflx_rsub_sat;
  d.qflx_lnd2ocn = s.col.qflx_lnd2ocn;
  d.qflx_qrgwl = s.col.qflx_qrgwl;
  d.qflx_snwcp_ice = s.col.qflx_snwcp_ice_col;
  d.qflx_snwcp_liq = s.col.qflx_snwcp_liq_col;

  return d;
}

KELM::HydrologyDrainageData BuildHydrologyDrainageView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::HydrologyDrainageData d;

  d.numCols = s.nc;
  d.numTopounits = elm->shared.numTopounits;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterC = s.numFilterNoLakeC;
  d.dtime = elm->dtime;

  d.ctype = s.col.col_itype;
  d.lun_itype = s.col.lun_itype;
  d.col_is_soil = s.col.col_is_soil;
  d.col_is_crop = s.col.col_is_crop;
  d.col_active = s.col.col_active;
  d.col_topounit = s.col.col_topounit;
  d.col_gridcell = s.col.col_gridcell;

  d.h2ocan = s.col.h2ocan_col;
  d.h2osno = s.col.snowsoil.h2osno;
  d.h2osfc = s.col.h2osfc;
  d.wa = s.col.wa;
  d.begwb = s.col.begwb;
  d.total_plant_stored_h2o = s.col.total_plant_stored_h2o;

  d.dz = s.col.thermal.dz_soi;
  d.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.col.snowsoil.h2osoi_ice_soi;

  d.qflx_evap_tot = s.col.qflx_evap_tot_col;
  d.qflx_irrig = s.col.qflx_irrig;
  d.f_surf_col = s.col.f_surf_col;

  d.forc_rain = elm->cell.forc_rain;
  d.forc_snow = elm->cell.forc_snow;
  d.qflx_floodg = elm->cell.qflx_floodg;
  d.filter_nolakec = s.filter_nolakec;

  d.h2osoi_liq_depth_intg = s.col.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = s.col.h2osoi_ice_depth_intg;
  // These aliased the *_in slots until 2026-09-01, which was correct only
  // while nothing on the coupled path produced them: the *_in slots are fed
  // by kELMSet* setters that exist for the isolated replay harness and that
  // the Fortran side never calls, so this kernel was computing qflx_runoff
  // from a set of identically-zero inputs. SurfaceRunoffInfiltration produces the first
  // three, and the WaterTable/Drainage port now produces the rest, so point
  // at the real state. The replay test is unaffected -- it builds its own
  // HydrologyDrainageData and calls HydrologyDrainageNatural directly.
  d.qflx_drain = s.col.qflx_drain;
  d.qflx_drain_perched = s.col.qflx_drain_perched;
  d.qflx_surf = s.col.qflx_surf;
  d.qflx_h2osfc_surf = s.col.qflx_h2osfc_surf;
  d.qflx_infl = s.col.qflx_infl;
  d.qflx_rsub_sat = s.col.qflx_rsub_sat;
  d.qflx_lnd2ocn = s.col.qflx_lnd2ocn;
  d.qflx_qrgwl = s.col.qflx_qrgwl;
  d.qflx_snwcp_ice = s.col.qflx_snwcp_ice_col;

  d.h2osoi_vol = s.col.h2osoi_vol;
  d.endwb = s.col.endwb;
  d.qflx_runoff = s.col.qflx_runoff;
  d.qflx_glcice_frz = s.col.qflx_glcice_frz;
  d.qflx_irr_demand = s.col.qflx_irr_demand;

  return d;
}

/* ===================================================================
 *  Shared-kernel compute entry points (natural + urban)
 * =================================================================== */

extern "C" {

void kELMComputeSoilWaterNatural(kELMType elm, double dtime,
                                  kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    SoilWaterSurface(elm, NaturalSurfaceRef(elm), dtime);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeSoilTemperatureNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The surface reference carries the scratch, so size it first.
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns);
    SoilTemperatureSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeSoilFluxesNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM_TIMER("kELM::SoilFluxes::Natural", 1);
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns);
    SoilFluxesSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeSurfaceRunoffInfiltration(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    SurfaceRunoffInfiltrationSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

static KELM::RootStressData BuildRootStressView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::RootStressData d;
  d.numPatches = s.np;
  d.tc_stress  = elm->rootStressTcStress;
  d.btran0     = 0.0;
  d.hydrstress = elm->useHydrStress;

  d.patch_column = s.patch.patch_column;
  d.patch_itype  = s.patch.patch_itype;
  d.rootfr       = s.patch.rootfr;
  d.smpsc        = s.patch.smpsc;
  d.smpso        = s.patch.smpso;

  d.h2osoi_liq = s.col.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.col.snowsoil.h2osoi_ice_soi;
  d.dz         = s.col.thermal.dz_soi;
  d.t_soisno   = s.col.t_soisno;   // NLEVTOT; kernel offsets by NLEVSNO
  d.frac_veg_nosno = s.patch.frac_veg_nosno;
  d.watsat     = s.col.watsat_soi;
  d.bsw        = s.col.bsw;
  d.sucsat     = s.col.sucsat;
  d.nlevbed    = s.col.nlevbed;

  d.rootr = s.patch.rootr_patch;
  d.btran = s.patch.btran;
  // BGC mode (B7b): the second stress index, from total water, into the
  // BGC drivers' inputs.
  if (s.bgcIn != nullptr) {
    d.h2osoi_vol = s.col.h2osoi_vol;
    d.btran2 = s.bgcIn->btran2;
  }
  return d;
}

void kELMGetRootrPatch(kELMType elm, double *values, const int size[2],
                        kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalPatch.rootr_patch, values, size, status);
}

void kELMGetElai(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.elai, values, length, status);
}
void kELMGetEsai(kELMType elm, double *values, int length, kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  KELM::GetView1D(elm->naturalPatch.esai, values, length, status);
}

void kELMComputeSatellitePhenologyNatural(kELMType elm, int first_month, int second_month,
                                  double wt_first, double wt_second,
                                  kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    SatellitePhenologySurface(elm, NaturalSurfaceRef(elm), first_month, second_month, wt_first, wt_second);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputePhotosynForcingNatural(kELMType elm, int nstep, int t10_period,
                                        double declin, double co2_ppmv,
                                        kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    PhotosynForcingSurface(elm, NaturalSurfaceRef(elm), nstep, t10_period, declin, co2_ppmv);
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMSetCellCO2(kELMType elm, const double *co2_ppmv, int ncell, kELMErrorCode *status) {
  if (elm == nullptr || co2_ppmv == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::SetView1D(elm->cell.forc_co2, co2_ppmv, ncell, status);
  if (*status == KELM_SUCCESS) elm->co2PerCell = true;
}

void kELMAllocateCells(kELMType elm, int numCells, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || numCells < 0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateCells(numCells);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMSetNumPft(kELMType elm, int npft, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || npft <= 0 || elm->bgcAllocated) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->numPft = npft;
  *status = KELM_SUCCESS;
}

void kELMAllocateBgc(kELMType elm, int nlevdecomp, int nlevdecomp_full,
                     int ndecomp_pools, int ndecomp_cascade_transitions,
                     kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || nlevdecomp <= 0 ||
      nlevdecomp_full < nlevdecomp || ndecomp_pools <= 0 ||
      ndecomp_cascade_transitions <= 0 || elm->dynPftOn) {  // BGC first: its land-use containers follow
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::BgcDims d;
    d.nlevdecomp = nlevdecomp;
    d.nlevdecomp_full = nlevdecomp_full;
    d.ndecomp_pools = ndecomp_pools;
    d.ndecomp_cascade_transitions = ndecomp_cascade_transitions;
    elm->AllocateBgc(d);
    KELM::RegisterBgcHistoryFields(*elm);  // B10: BGC mode only
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMAllocateCrop(kELMType elm, int numCropColumns, int numCropPatches,
                      kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || numCropColumns <= 0 || numCropPatches <= 0) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (!elm->bgcAllocated || elm->cropAllocated) {  // crop needs BGC; once only
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateCrop(numCropColumns, numCropPatches);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMSelectSoilSurface(kELMType elm, int surface, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr ||
      (surface != KELM_SOIL_SURFACE_NATURAL && surface != KELM_SOIL_SURFACE_CROP)) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (surface == KELM_SOIL_SURFACE_CROP && !elm->cropAllocated) {
    *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (elm->soilSurface != surface) elm->SwapSoilSurface();
  *status = KELM_SUCCESS;
}

void kELMSetCropIrrigation(kELMType elm, const int *irrigated, const int *tz_offset,
                           int length, int irrigate, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || !elm->cropAllocated ||
      length != elm->crop.irrigated.extent_int(0)) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::SetView1D(elm->crop.irrigated, irrigated, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->crop.irrig_tz_offset, tz_offset, length, status);
  if (*status != KELM_SUCCESS) return;
  elm->irrigate = irrigate != 0;
}

void kELMSetCropPhenologyInputs(kELMType elm, const int *pcrop, const int *ppercrop, const double *fertnitro,
                                const double *fertphosp, int length, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || !elm->cropAllocated || pcrop == nullptr || ppercrop == nullptr || fertnitro == nullptr ||
      fertphosp == nullptr || length != elm->crop.pcrop.extent_int(0)) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::SetView1D(elm->crop.pcrop, pcrop, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->crop.ppercrop, ppercrop, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->crop.fertnitro, fertnitro, length, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView1D(elm->crop.fertphosp, fertphosp, length, status);
}

void kELMSetCropLandunits(kELMType elm, const int *col_landunit, const double *wtlunit,
                          int length, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || !elm->cropAllocated || col_landunit == nullptr ||
      wtlunit == nullptr || length != elm->numCropColumns) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  int nl = 0;
  for (int c = 0; c < length; ++c) {
    // Packed by landunit: 0, 0, ..., 1, 1, ...
    if (col_landunit[c] != nl - 1 && col_landunit[c] != nl) {
      *status = KELM_ERR_INVALID_ARGUMENT;
      return;
    }
    nl = col_landunit[c] + 1;
  }
  try {
    auto &a = elm->cropAux;
    a.numLandunits = nl;
    a.col_landunit = KELM::Array1DI4("cropAux.col_landunit", length);
    a.wtlunit = KELM::Array1DReal("cropAux.wtlunit", length);
    a.tlai_lu = KELM::Array1DReal("cropAux.tlai_lu", nl);
    KELM::SetView1D(a.col_landunit, col_landunit, length, status);
    if (*status != KELM_SUCCESS) return;
    KELM::SetView1D(a.wtlunit, wtlunit, length, status);
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMSetCropStepActive(kELMType elm, int on, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr || (on != 0 && !elm->cropAllocated)) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->cropStepActive = on != 0;
  elm->bgcPar.use_crop = on != 0;
  *status = KELM_SUCCESS;
}

/// Air density and the next radiation step's zenith angle, derived on the
/// cell from its forcing and position; then the natural columns' copies
/// (the natural kernels' inputs). The lake and urban surfaces read the
/// cell's directly.
void kELMComputeForcingDerived(kELMType elm, double jday, double declin,
                                int compute_rho, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The albedo pass at the end of this step uses the same solar geometry.
    elm->orbJday   = jday;
    elm->orbDeclin = declin;
    const auto &cell = elm->cell;
    KELM::ForcingDerivedData d;
    d.numColumns  = cell.numCells;
    d.jday        = jday;
    d.declin      = declin;
    d.compute_rho = (compute_rho != 0);
    d.forc_t    = cell.forc_t;
    d.forc_pbot = cell.forc_pbot;
    d.forc_q    = cell.forc_q;
    d.lat_rad   = cell.lat_rad;
    d.lon_rad   = cell.lon_rad;
    d.forc_rho  = cell.forc_rho;
    d.coszen    = cell.coszen;
    Kokkos::parallel_for("ForcingDerived", cell.numCells,
        KOKKOS_LAMBDA(const int g) {
          KELM::ForcingDerived(g, d);
        });

    // fineTOP: the incidence angle on the slope, for this step's albedo.
    const bool finetop = elm->useFinetopRad;
    if (finetop) {
      Kokkos::parallel_for("ForcingDerivedCosinc", cell.numCells,
          KOKKOS_LAMBDA(const int g) {
            cell.cosinc(g) = KELM::SurfaceAlbedoCosinc(jday, cell.lat_rad(g), cell.lon_rad(g),
                                                       declin, cell.slope_deg(g),
                                                       cell.aspect_deg(g));
          });
    }

    const bool rho = (compute_rho != 0);
    // The natural columns, and the crop columns once seeded (crop plan C5).
    auto toColumns = [&](const KELM::NaturalColumnData &nat, int n) {
      Kokkos::parallel_for("ForcingDerivedToNatural", n,
          KOKKOS_LAMBDA(const int c) {
            const int g = nat.col_gridcell(c);
            nat.coszen(c) = cell.coszen(g);
            if (finetop) {
              nat.cosinc(c)    = cell.cosinc(g);
              nat.cos_slope(c) = cell.cos_slope(g);
            }
            if (rho) nat.forc_rho_col(c) = cell.forc_rho(g);
          });
    };
    toColumns(elm->naturalCol, elm->numNaturalColumns);
    if (elm->cropStepActive && elm->cropAllocated)
      toColumns(elm->cropCol, elm->numCropColumns);
    // The glacier columns' cos(slope), refreshed with the natural copy (their
    // cell map also arrives with the forcing push). They read cosinc from the
    // cell directly.
    if (finetop && elm->glacierSurfaceAllocated) {
      const auto glc = elm->glacier;
      const auto cs = elm->glacierAux.cos_slope;
      Kokkos::parallel_for("ForcingDerivedToGlacier", elm->numGlacierColumns,
          KOKKOS_LAMBDA(const int c) {
            cs(c) = cell.cos_slope(glc.col_gridcell(c));
          });
    }
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/// fineTOP on or off. Called once at init, after the cell's terrain
/// (slope_deg, aspect_deg, sky_view_factor, terrain_config_factor,
/// horizon_angle_deg) is set: derives cos(slope) on the cell. The natural
/// columns' copy is refreshed with cosinc in kELMComputeForcingDerived,
/// because their cell map (col_gridcell) arrives only with the first forcing
/// push -- copying it here gave every column cell 0's slope.
// kELM-only: ELM reads use_finetop_rad from elm_varctl
void kELMSetUseFinetopRad(kELMType elm, int on, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->useFinetopRad = (on != 0);
    elm->naturalCol.use_finetop = (on != 0);
    elm->cropCol.use_finetop = (on != 0);   // crop plan C5 (allocated or not)
    if (on != 0) {
      const auto cell = elm->cell;
      Kokkos::parallel_for("FinetopCosSlope", cell.numCells,
          KOKKOS_LAMBDA(const int g) {
            cell.cos_slope(g) = Kokkos::cos(cell.slope_deg(g) * (KELM::RPI / 180.0));
          });
      Kokkos::fence();
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

// ELM: elm_varctl :: use_surfdata_soil_albedo (SurfaceAlbedoType :: ReadSoilAlbedo)
void kELMSetSoilAlbedo(kELMType elm, const double *albsat, const double *albdry,
                       const int size[2], kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  KELM::SetView2D(elm->naturalCol.albsat_col, albsat, size, status);
  if (*status != KELM_SUCCESS) return;
  KELM::SetView2D(elm->naturalCol.albdry_col, albdry, size, status);
  if (*status != KELM_SUCCESS) return;
  elm->useSurfdataSoilAlbedo = true;
}

// ELM: elm_varctl :: use_modified_infil (SoilHydrologyMod :: Infiltration)
void kELMSetUseModifiedInfil(kELMType elm, int on, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  elm->use_modified_infil = (on != 0) ? 1 : 0;
  *status = KELM_SUCCESS;
}

/// fineTOP: adjust every cell's radiation forcing for its terrain (keeping
/// the plane-parallel values in *_pp). Called each step after the forcing
/// push and before any surface gathers it; a no-op with fineTOP off.
// ELM: atm2lndMod :: topographic_effects_on_radiation
void kELMTopographicEffectsOnRadiation(kELMType elm, double jday, double declin,
                                       kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (elm->useFinetopRad) {
      const auto cell = elm->cell;
      Kokkos::parallel_for("TopographicEffectsOnRadiation", cell.numCells,
          KOKKOS_LAMBDA(const int g) {
            KELM::TopographicEffectsOnRadiation(g, cell, jday, declin);
          });
      Kokkos::fence();
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

} // extern "C"

/// A surface's per-column and per-patch forcing copies, from their cell.
// kELM-only: ELM's soil kernels read the topounit's forcing
void GatherForcingSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  const auto cell = elm->cell;
  const auto col = s.col;
  const auto pch = s.patch;
  Kokkos::parallel_for("GatherNaturalForcingCol", s.nc,
      KOKKOS_LAMBDA(const int c) {
        const int g = col.col_gridcell(c);
        col.snowsoil.forc_t_col(c) = cell.forc_t(g);
        col.forc_pbot_col(c)  = cell.forc_pbot(g);
        col.forc_q_col(c)     = cell.forc_q(g);
        col.forc_lwrad_col(c) = cell.forc_lwrad(g);
        col.forc_u_col(c)     = cell.forc_u(g);
        col.forc_v_col(c)     = cell.forc_v(g);
        col.forc_th_col(c)    = cell.forc_th(g);
        for (int a = 0; a < KELM::NFORCAER; ++a) col.snowsoil.forc_aer(c, a) = cell.forc_aer(g, a);
      });
  Kokkos::parallel_for("GatherNaturalForcingPatch", s.np,
      KOKKOS_LAMBDA(const int p) {
        const int g = col.col_gridcell(pch.patch_column(p));
        pch.forc_t(p)         = cell.forc_t(g);
        pch.forc_rain(p)      = cell.forc_rain(g);
        pch.forc_snow(p)      = cell.forc_snow(g);
        pch.forc_hgt_patch(p) = cell.forc_hgt(g);
        for (int b = 0; b < KELM::NUMRAD; ++b) {
          pch.forc_solad(p, b) = cell.forc_solad(g, b);
          pch.forc_solai(p, b) = cell.forc_solai(g, b);
        }
      });
  Kokkos::fence();
}

void GatherStaticsSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  const auto cell = elm->cell;
  const auto col = s.col;
  Kokkos::parallel_for("GatherNaturalStatics", s.nc,
      KOKKOS_LAMBDA(const int c) {
        const int g = col.col_gridcell(c);
        col.topo_slope(c)  = cell.topo_slope(g);
        col.wtfact(c)      = cell.wtfact(g);
        col.snowsoil.n_melt(c) = cell.n_melt(g);
        col.micro_sigma(c) = cell.micro_sigma(g);
        col.smpmin(c)      = cell.smpmin(g);
      });
  Kokkos::fence();
}

extern "C" {

/// The natural columns' and patches' forcing (their kernels' inputs), from
/// their cell.
// kELM-only: ELM's natural kernels read the topounit's forcing
void kELMGatherNaturalForcing(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    GatherForcingSurface(elm, NaturalSurfaceRef(elm));
    // The crop surface's copies too, once the host has seeded it (crop plan C5).
    if (elm->cropStepActive && elm->cropAllocated && elm->numCropColumns > 0) {
      elm->SwapSoilSurface();
      try { GatherForcingSurface(elm, NaturalSurfaceRef(elm)); }
      catch (...) { elm->SwapSoilSurface(); throw; }
      elm->SwapSoilSurface();
    }
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

/// The natural columns' static surface parameters, from their cell.
void kELMGatherNaturalStatics(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    GatherStaticsSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

static KELM::SurfaceAlbedoData BuildSurfaceAlbedoView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::SurfaceAlbedoData d;
  d.numCols    = s.nc;
  d.numPatches = s.np;

  d.coszen     = s.col.coszen;
  // fineTOP: SoilAlbedo, SNICAR and TwoStream see the incidence on the slope.
  d.use_finetop = elm->useFinetopRad;
  d.cosinc      = elm->useFinetopRad ? s.col.cosinc : s.col.coszen;
  d.cos_slope   = s.col.cos_slope;
  d.soil_color = s.col.soil_color;
  d.use_surfdata_soil_albedo = elm->useSurfdataSoilAlbedo;
  d.albsat_col = s.col.albsat_col;
  d.albdry_col = s.col.albdry_col;
  d.h2osoi_vol = s.col.h2osoi_vol;
  d.frac_sno   = s.col.snowsoil.frac_sno;
  d.h2osno     = s.col.snowsoil.h2osno;

  d.patch_column = s.patch.patch_column;
  d.elai  = s.patch.elai;
  d.esai  = s.patch.esai;
  d.t_veg = s.patch.t_veg;
  d.fwet  = s.patch.fwet;
  d.rhol  = s.patch.rhol;
  d.rhos  = s.patch.rhos;
  d.taul  = s.patch.taul;
  d.taus  = s.patch.taus;
  d.xl    = s.patch.xl;

  d.albsod = s.col.albsod;
  d.albsoi = s.col.albsoi;
  d.albgrd = s.col.albgrd;
  d.albgri = s.col.albgri;
  // The snow-only albedos SurfaceRadiation reads for sabg_snow. Seeded to
  // ELM's 0.6 cold-start constant by kelm_kokkos_seed_albedo and, until
  // 2026-09-03, written by nothing thereafter -- see SurfaceAlbedoData.h.
  d.albsnd_hst = s.col.albsnd_hst;
  d.albsni_hst = s.col.albsni_hst;

  d.albd = s.patch.albd;
  d.albi = s.patch.albi;
  d.fabd = s.patch.fabd;
  d.fabi = s.patch.fabi;
  d.ftdd = s.patch.ftdd;
  d.ftid = s.patch.ftid;
  d.ftii = s.patch.ftii;
  d.nrad = s.patch.nrad;
  d.tlai_z = s.patch.tlai_z;
  d.fsun_z = s.patch.fsun_z;
  d.fabd_sun_z = s.patch.fabd_sun_z;
  d.fabi_sun_z = s.patch.fabi_sun_z;
  d.fabd_sha_z = s.patch.fabd_sha_z;
  d.fabi_sha_z = s.patch.fabi_sha_z;
  d.vcmaxcintsun = s.patch.vcmaxcintsun;
  d.vcmaxcintsha = s.patch.vcmaxcintsha;

  // TOP (ELM: use_top_solar_rad): the cell's terrain and the next radiation
  // step's solar geometry, recorded by kELMComputeForcingDerived.
  d.use_top        = elm->useTopSolarRad;
  d.jday           = elm->orbJday;
  d.declin         = elm->orbDeclin;
  d.col_gridcell   = s.col.col_gridcell;
  d.lat_rad        = elm->cell.lat_rad;
  d.lon_rad        = elm->cell.lon_rad;
  d.stdev_elev     = elm->cell.stdev_elev;
  d.sky_view       = elm->cell.sky_view;
  d.terrain_config = elm->cell.terrain_config;
  d.sinsl_cosas    = elm->cell.sinsl_cosas;
  d.sinsl_sinas    = elm->cell.sinsl_sinas;
  return d;
}

void kELMGetAlbgrd(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.albgrd, values, size, status);
}

void kELMGetAlbgri(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.albgri, values, size, status);
}

void kELMGetAlbsod(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.albsod, values, size, status);
}

void kELMGetAlbsoi(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalCol.albsoi, values, size, status);
}

void kELMGetAlbd(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalPatch.albd, values, size, status);
}

void kELMGetAlbi(kELMType elm, double *values, const int size[2],
                 kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithSize(elm, values, size, status)) return;
  KELM::GetView2D(elm->naturalPatch.albi, values, size, status);
}

namespace {

/// Allocate the SNICAR/SnowAge scratch once, when the column count is known.
void EnsureSnicarScratch(kELMType elm) {
  if (elm->snicarScratchAllocated) return;
  const int nc = elm->numNaturalColumns;
  elm->snicarDir = KELM::SnicarData(nc, KELM::FLG_SLR_DIRECT,
                                     KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->snicarDif = KELM::SnicarData(nc, KELM::FLG_SLR_DIFFUSE,
                                     KELM::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->snowAge   = KELM::SnowAgeData(nc, elm->dtime);
  elm->snicarScratchAllocated = true;
}

/// Fill one SnicarData from column state, reflecting the H7 snow arrays into
/// ELM order. albsfc is albsoi, which is what ELM passes for both flavours.
void SeedSnicar(kELMType elm, const KELM::ColumnSurfaceRef &s, KELM::SnicarData &sd) {
  auto &col = s.col;
  const int nc = s.nc;
  // fineTOP: ELM passes cosinc_col, and scales the snow mass to the slope.
  const bool finetop = elm->useFinetopRad;
  sd.use_finetop = finetop;
  sd.cos_slope   = col.cos_slope;
  Kokkos::parallel_for("SeedSnicar", nc, KOKKOS_LAMBDA(const int c) {
    sd.snl(c)    = col.snowsoil.snl(c);
    sd.coszen(c) = finetop ? col.cosinc(c) : col.coszen(c);
    sd.h2osno(c) = col.snowsoil.h2osno(c);
    for (int j = 0; j < KELM::NLEVSNO; ++j) {
      const int e = KELM::ElmSnowSlot(j);
      sd.h2osno_liq(c, e) = col.snowsoil.h2osoi_liq_sno(c, j);
      sd.h2osno_ice(c, e) = col.snowsoil.h2osoi_ice_sno(c, j);
      sd.snw_rds(c, e)    = col.snowsoil.snw_rds(c, j);
      // The aerosol masses cross the same H7 -> ELM boundary as the water
      // and the grain radius, and in the same species order the deposition
      // and the optics fixture use.
      sd.mss_aer(c, e, 0) = col.snowsoil.mss_bcphi(c, j);
      sd.mss_aer(c, e, 1) = col.snowsoil.mss_bcpho(c, j);
      // OC is passed as the pack holds it; SnicarAdRt drops it from the
      // radiation per DO_SNO_OC (SnowSnicarRTData.h), as ELM does.
      sd.mss_aer(c, e, 2) = col.snowsoil.mss_ocphi(c, j);
      sd.mss_aer(c, e, 3) = col.snowsoil.mss_ocpho(c, j);
      sd.mss_aer(c, e, 4) = col.snowsoil.mss_dst1(c, j);
      sd.mss_aer(c, e, 5) = col.snowsoil.mss_dst2(c, j);
      sd.mss_aer(c, e, 6) = col.snowsoil.mss_dst3(c, j);
      sd.mss_aer(c, e, 7) = col.snowsoil.mss_dst4(c, j);
    }
    for (int ib = 0; ib < KELM::NUMRAD; ++ib)
      sd.albsfc(c, ib) = col.albsoi(c, ib);
  });
  Kokkos::fence();
}

/// Scatter SNICAR's per-layer absorbed flux into the four column views
/// SurfaceRadiation reads. Those are ELM-ordered (C, NLEVSNO+1), the same
/// layout SnicarData::flx_abs uses, so no reflection here.
void HarvestSnicar(const KELM::ColumnSurfaceRef &s) {
  auto &col = s.col;
  auto &dir = *s.snicarDir;
  auto &dif = *s.snicarDif;
  const int nc = s.nc;
  Kokkos::parallel_for("HarvestSnicar", nc, KOKKOS_LAMBDA(const int c) {
    // Weight by (1 - snow albedo), as ELM does at SurfaceAlbedoMod.F90:772-777
    // for subgridflag /= 0 -- the branch this configuration compiles.
    //
    // SNICAR's factors ALREADY sum to (1 - albedo), so this makes them sum to
    // (1 - albedo)^2. That looks wrong, and ELM's own comment above it says
    // "NEEDED FOR ENERGY CONSERVATION", but it is what the twin does, and the
    // consequence is load-bearing: sabg_snl_sum then falls far short of
    // sabg_snow, so SurfaceRadiation's error-redistribution branch fires on
    // EVERY sunlit snow step. Measured on the 0001-12-01 probe: ELM
    // redistributes 1175/1175, and its raw flx_abs sums to 0.00017 against a
    // 1-albsnd of 0.01286 (VIS) and 0.05925 against 0.24342 (NIR).
    //
    // Omitting it left kELM's flx_abs summing to (1 - albedo), err ~ 0, and
    // the redistribution never firing -- which is a different vertical
    // profile from ELM's on every step with snow.
    for (int j = 0; j <= KELM::NLEVSNO; ++j) {
      col.flx_absdv(c, j) = dir.flx_abs(c, j, 0) * (1.0 - dir.albout(c, 0));
      col.flx_absdn(c, j) = dir.flx_abs(c, j, 1) * (1.0 - dir.albout(c, 1));
      col.flx_absiv(c, j) = dif.flx_abs(c, j, 0) * (1.0 - dif.albout(c, 0));
      col.flx_absin(c, j) = dif.flx_abs(c, j, 1) * (1.0 - dif.albout(c, 1));
    }
  });
  Kokkos::fence();
}

} // namespace

} // extern "C"

void SnowAgeGrainSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
    auto &sa  = *s.snowAge;
    auto &col = s.col;
    const int nc = s.nc;
    sa.dtime = elm->dtime;
    sa.modal_aer = elm->modalAer;

    // Seed, reflecting the H7 snow arrays into ELM order.
    //
    // filt_flag stands in for ELM's snowc/nosnowc filters: every natural
    // column here is a snow-capable soil column, so membership reduces to
    // whether it has snow layers. Lake columns are a separate filter in ELM
    // and are not part of this call.
    Kokkos::parallel_for("SeedSnowAge", nc, KOKKOS_LAMBDA(const int c) {
      sa.snl(c)            = col.snowsoil.snl(c);
      sa.filt_flag(c)      = (col.snowsoil.snl(c) < 0) ? 1 : 2;
      sa.do_capsnow(c)     = col.snowsoil.do_capsnow(c);
      sa.frac_sno(c)       = col.snowsoil.frac_sno_eff(c);
      sa.h2osno(c)         = col.snowsoil.h2osno(c);
      sa.qflx_snow_grnd(c) = col.snowsoil.qflx_snow_grnd(c);
      sa.qflx_snwcp_ice(c) = col.qflx_snwcp_ice_col(c);
      for (int j = 0; j < KELM::NLEVSNO; ++j) {
        const int e = KELM::ElmSnowSlot(j);
        sa.dz(c, e)              = col.snowsoil.dz_sno(c, j);
        sa.t_soisno(c, e)        = col.snowsoil.t_soisno_sno(c, j);
        sa.h2osoi_liq(c, e)      = col.snowsoil.h2osoi_liq_sno(c, j);
        sa.h2osoi_ice(c, e)      = col.snowsoil.h2osoi_ice_sno(c, j);
        sa.snw_rds(c, e)         = col.snowsoil.snw_rds(c, j);
        // NOT reflected, unlike every other line above. Their sources are the
        // H7 _sno views; qflx_snofrz_lyr is already ELM-ordered, because
        // SoilTemperature writes it from the _p1 snow half
        // (SoilTemperatureImpl.h) and SnowAge_grain reads it ELM-ordered
        // (kELMSetters.cpp says so at the setter). Flipping it here sent the
        // refreeze of each layer to the mirrored slot -- zero for every pack
        // shallower than NLEVSNO, a true reversal at a full pack -- so
        // frc_refrz was 0 and SNW_RDS_REFRZ never entered the grain blend.
        sa.qflx_snofrz_lyr(c, j) = col.qflx_snofrz_lyr(c, j);
      }
      // The slot past the pack is the first SOIL layer -- the bottom snow
      // layer interpolates its gradient against it.
      sa.dz(c, KELM::NLEVSNO)       = col.thermal.dz_soi(c, 0);
      sa.t_soisno(c, KELM::NLEVSNO) = col.thermal.t_soisno_soi(c, 0);
    });
    Kokkos::fence();

    KELM::SnowAgeGrain(sa, elm->snowAgeTables);

    // Reflect the updated radius back into H7 order.
    Kokkos::parallel_for("HarvestSnowAge", nc, KOKKOS_LAMBDA(const int c) {
      for (int j = 0; j < KELM::NLEVSNO; ++j)
        col.snowsoil.snw_rds(c, j) = sa.snw_rds(c, KELM::ElmSnowSlot(j));
    });
    Kokkos::fence();
}

void SurfaceAlbedoSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  auto d = BuildSurfaceAlbedoView(elm, s);

  if (elm->snicarReady()) {
    // SNICAR needs the SOIL albedo as its underlying surface, so the soil
    // pass has to complete before it runs and the ground combine after.
    KELM::ComputeSoilAlbedo(d);
    SeedSnicar(elm, s, *s.snicarDir);
    SeedSnicar(elm, s, *s.snicarDif);
    KELM::SnicarAdRt(*s.snicarDir, elm->snicarOptics);
    KELM::SnicarAdRt(*s.snicarDif, elm->snicarOptics);
    HarvestSnicar(s);
    d.use_snicar = true;
    d.albsnd = s.snicarDir->albout;
    d.albsni = s.snicarDif->albout;
    KELM::ComputeGroundAlbedo(d);
    KELM::ComputeSnowAlbedoHistory(d);
    KELM::ComputeCanopyTwoStream(d);
  } else {
    KELM::ComputeSurfaceAlbedo(d);
    KELM::ComputeSnowAlbedoHistory(d);
  }
}

extern "C" {

void kELMSnowAgeGrainNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  if (!elm->snicarReady()) { *status = KELM_SUCCESS; return; }  // no tables: no-op
  try {
    EnsureSnicarScratch(elm);
    SnowAgeGrainSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeSurfaceAlbedoNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    if (elm->snicarReady()) EnsureSnicarScratch(elm);
    SurfaceAlbedoSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

static KELM::GroundHeatFluxData BuildGroundHeatFluxView(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  KELM::GroundHeatFluxData d;
  d.numCols = s.nc;
  d.sb      = elm->groundHeatFluxSb;
  d.use_finetop = elm->useFinetopRad;   // fineTOP: natural (non-urban) only
  d.cos_slope   = s.col.cos_slope;

  d.npfts      = s.col.col_npfts;
  d.pfti       = s.col.col_pfti;
  d.snl        = s.col.snowsoil.snl;
  d.emg        = s.col.emg;
  d.htvp       = s.col.htvp;
  d.t_grnd     = s.col.t_grnd;
  d.t_h2osfc   = s.col.t_h2osfc;
  d.forc_lwrad = s.col.forc_lwrad_col;
  d.t_soisno   = s.col.t_soisno;

  d.wtcol          = s.patch.wtcol;
  d.frac_veg_nosno = s.patch.frac_veg_nosno;
  d.patch_active   = s.patch.patch_active;
  d.sabg_soil      = s.patch.sabg_soil;
  d.sabg_snow  = s.patch.sabg_snow;
  d.sabg_chk   = s.patch.sabg_chk;
  d.frac_sno_eff = s.col.snowsoil.frac_sno_eff;
  d.dlrad          = s.patch.dlrad;
  d.cgrnd          = s.patch.cgrnd;
  d.eflx_sh_soil   = s.patch.eflx_sh_soil;
  d.eflx_sh_snow   = s.patch.eflx_sh_snow;
  d.eflx_sh_h2osfc = s.patch.eflx_sh_h2osfc;
  d.qflx_ev_soil   = s.patch.qflx_ev_soil;
  d.qflx_ev_snow   = s.patch.qflx_ev_snow;
  d.qflx_ev_h2osfc = s.patch.qflx_ev_h2osfc;
  d.sabg_lyr       = s.patch.sabg_lyr;

  d.hs_soil      = s.col.hs_soil;
  d.hs_top_snow  = s.col.hs_top_snow;
  d.hs_h2osfc    = s.col.hs_h2osfc;
  d.dhsdT        = s.col.dhsdT;
  d.sabg_lyr_col = s.col.sabg_lyr_col;

  d.t_ssbef           = s.col.t_ssbef;
  d.qflx_top_soil     = s.col.snowsoil.qflx_top_soil;
  d.qflx_rain_grnd    = s.col.snowsoil.qflx_rain_grnd;
  d.qflx_tran_veg     = s.patch.qflx_tran_veg;
  d.qflx_tran_veg_col = s.col.qflx_tran_veg_col;
  return d;
}

} // extern "C"

void GroundHeatFluxSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  RefreshCombinedFromSplitCol(s.col, s.nc);
  auto d = BuildGroundHeatFluxView(elm, s);
  KELM::ComputeGroundHeatFluxAndDeriv(d);
  KELM::ComputePreSoilTemperature(d);
}

void SoilMoistStressSurface(kELMType elm, const KELM::ColumnSurfaceRef &s) {
  RefreshCombinedFromSplitCol(s.col, s.nc);
  auto d = BuildRootStressView(elm, s);
  KELM::CalcRootMoistStress(d);
}

extern "C" {

void kELMComputeGroundHeatFluxAndDerivNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    GroundHeatFluxSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMSetGroundHeatFluxSb(kELMType elm, double v, kELMErrorCode *status) {
  if (!elm || !status) { if (status) *status = KELM_ERR_INVALID_ARGUMENT; return; }
  elm->groundHeatFluxSb = v; *status = KELM_SUCCESS;
}

void kELMSetUseTopSolarRad(kELMType elm, int on, kELMErrorCode *status) {
  if (!elm || !status) { if (status) *status = KELM_ERR_INVALID_ARGUMENT; return; }
  elm->useTopSolarRad = (on != 0); *status = KELM_SUCCESS;
}

void kELMComputeSoilMoistStressNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    SoilMoistStressSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}

void kELMComputeRootWaterUpdateNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    RootWaterUpdateSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeBeginWaterBalanceNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    BeginWaterBalanceSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMGetWaterInventoryNatural(kELMType elm, double *values, int length,
                                  kELMErrorCode *status) {
  if (!KELM::ValidateInputsWithData(elm, values, status)) return;
  try {
    auto d = BuildBalanceCheckView(elm, NaturalSurfaceRef(elm));
    KELM::WaterInventoryColumn(d);
    KELM::GetView1D(elm->naturalCol.wbal_inv, values, length, status);
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeWaterBalanceCheckNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    WaterBalanceCheckSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeWaterTableNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    WaterTableSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeHydrologyDrainageNatural(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    HydrologyDrainageSurface(elm, NaturalSurfaceRef(elm));
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMAllocateLakeState(kELMType elm, int numCols, int numPatches,
                            kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateLakeState(numCols, numPatches);
    auto &s = elm->lakeState;

    // ── Wire into LakeFluxes ──
    {
      auto &lake = elm->lakeFluxes;
      lake.snl            = s.snl;
      lake.t_grnd_in      = s.t_grnd;
      lake.t_grnd_out     = s.t_grnd;
      lake.savedtke1      = s.savedtke1;  // in-place: output writes back to same View
      lake.ust_lake_in    = s.ust_lake;
      lake.ust_lake_out   = s.ust_lake;
      lake.t_lake         = s.t_lake;
      lake.t_soisno       = s.t_soisno;
      lake.h2osoi_liq     = s.h2osoi_liq;
      lake.h2osoi_ice     = s.h2osoi_ice;
      lake.ks             = s.ks;
      lake.ws             = s.ws;
      lake.lake_raw       = s.lake_raw;
      lake.eflx_sh_grnd   = s.eflx_sh_grnd;
      lake.eflx_sh_tot    = s.eflx_sh_tot;
      lake.eflx_gnet      = s.eflx_gnet;
      lake.eflx_soil_grnd = s.eflx_soil_grnd;
      lake.qflx_evap_soi  = s.qflx_evap_soi;
      lake.qflx_evap_tot  = s.qflx_evap_tot;
    }

    // ── Wire into LakeTemperature ──
    {
      auto &d = elm->lakeTemperature;
      d.snl                = s.snl;
      d.ks                 = s.ks;
      d.ws                 = s.ws;
      d.lake_raw           = s.lake_raw;
      d.t_grnd             = s.t_grnd;
      d.h2osno_in          = s.h2osno;
      d.snow_depth_in      = s.snow_depth;
      d.t_lake_in          = s.t_lake;
      d.t_soisno_in        = s.t_soisno;
      d.lake_icefrac_in    = s.lake_icefrac;
      d.h2osoi_liq_in      = s.h2osoi_liq;
      d.h2osoi_ice_in      = s.h2osoi_ice;
      d.eflx_gnet_in       = s.eflx_gnet;
      d.eflx_sh_tot_in     = s.eflx_sh_tot;
      d.eflx_sh_grnd_in    = s.eflx_sh_grnd;
      d.eflx_soil_grnd_in  = s.eflx_soil_grnd;
      // output Views alias the same backing storage → in-place update
      d.h2osno_out         = s.h2osno;
      d.snow_depth_out     = s.snow_depth;
      d.t_lake_out         = s.t_lake;
      d.t_soisno_out       = s.t_soisno;
      d.lake_icefrac_out   = s.lake_icefrac;
      d.h2osoi_liq_out     = s.h2osoi_liq;
      d.h2osoi_ice_out     = s.h2osoi_ice;
      d.frac_iceold        = s.frac_iceold;
      d.qflx_snomelt       = s.qflx_snomelt;
      d.qflx_snow_melt     = s.qflx_snow_melt;
      d.eflx_snomelt       = s.eflx_snomelt;
      d.eflx_sh_tot_out    = s.eflx_sh_tot;
      d.eflx_sh_grnd_out   = s.eflx_sh_grnd;
      d.eflx_soil_grnd_out = s.eflx_soil_grnd;
      d.eflx_gnet_out      = s.eflx_gnet;
    }

    // ── Wire into LakeHydrology ──
    {
      auto &lh = elm->lakeHydrology;
      lh.snl            = s.snl;
      lh.h2osno         = s.h2osno;
      lh.snow_depth     = s.snow_depth;
      lh.t_grnd         = s.t_grnd;
      lh.qflx_snomelt   = s.qflx_snomelt;
      lh.qflx_snow_melt = s.qflx_snow_melt;
      lh.eflx_snomelt   = s.eflx_snomelt;
      lh.h2osoi_liq     = s.h2osoi_liq;
      lh.h2osoi_ice     = s.h2osoi_ice;
      lh.t_soisno       = s.t_soisno;
      lh.frac_iceold    = s.frac_iceold;
      lh.t_lake         = s.t_lake;
      lh.lake_icefrac   = s.lake_icefrac;
      lh.qflx_evap_soi  = s.qflx_evap_soi;
      lh.qflx_evap_tot  = s.qflx_evap_tot;
      lh.eflx_sh_tot    = s.eflx_sh_tot;
      lh.eflx_sh_grnd   = s.eflx_sh_grnd;
      lh.eflx_soil_grnd = s.eflx_soil_grnd;
      lh.eflx_gnet      = s.eflx_gnet;
    }

    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeFluxes(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int np = elm->lakeFluxes.numPatches;
    auto &lake = elm->lakeFluxes;
    Kokkos::parallel_for("LakeFluxes", np,
        KOKKOS_LAMBDA(const int p) {
          KELM::LakeFluxesPatch(p, lake);
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeTemperature(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int nc = elm->lakeTemperature.numCols;
    auto &d = elm->lakeTemperature;
    Kokkos::parallel_for("LakeTemperature", nc,
        KOKKOS_LAMBDA(const int c) {
          const int p = d.patchColumn(c) >= 0 ? c : c; // 1:1 for lakes
          KELM::LakeTemperatureColumn(c, p, d);
        });
    Kokkos::fence();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMComputeLakeHydrology(kELMType elm, kELMErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = KELM_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    KELM::LakeHydrology(elm->lakeHydrology);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

} // extern "C"
