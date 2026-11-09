/// @file ELMxx.cpp
/// C API implementation for the ELMxx library.

#include "ELMxx.h"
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
namespace ELMXX {
void ComputeSurfaceRadiation(_p_ELMxx &elm);
void ComputeUrbanRadiation(_p_ELMxx &elm);
void ComputeUrbanFluxes(_p_ELMxx &elm);
void ComputeUrbanAlbedo(_p_ELMxx &elm);
void ComputeCanopyHydrology(_p_ELMxx &elm, const Real dtime);
void ComputeSnowWater(_p_ELMxx &elm, const Real dtime);
void ComputeSnowCompaction(_p_ELMxx &elm, const Real dtime);
void ComputeSnowLayers(_p_ELMxx &elm, const Real dtime);
void ComputeCanopySunShadeFractions(_p_ELMxx &elm);
void ComputeCanopyTemperature(_p_ELMxx &elm);
void ComputeBareGroundFluxes(_p_ELMxx &elm);
void ComputeCanopyFluxes(_p_ELMxx &elm, const Real dtime);
void RegisterAllHistoryFields(_p_ELMxx &elm); // History.cpp
}

// The public opaque handle points to the internal implementation struct.
struct _p_ELMxx : public ELMXX::_p_ELMxx {
  using ELMXX::_p_ELMxx::_p_ELMxx;
};

extern "C" {

void ELMxxCreate(int numNaturalColumns, int numNaturalPatches,
                 int numUrbanLandunits,
                 ELMxxType *elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (numNaturalColumns <= 0 || numNaturalPatches <= 0 ||
      numUrbanLandunits < 0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    *elm = new _p_ELMxx(numNaturalColumns, numNaturalPatches,
                        numUrbanLandunits);
    ELMXX::RegisterAllHistoryFields(**elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxDestroy(ELMxxType *elm, ELMxxErrorCode *status) {
  if (elm == nullptr || *elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    delete *elm;
    *elm = nullptr;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — Column-level inputs
 * =================================================================== */

void ELMxxSetSnl(ELMxxType elm, const int *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.snl, values, length, status);
}

void ELMxxSetSnowDepth(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.snow_depth, values, length, status);
}

void ELMxxSetFracSno(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.frac_sno, values, length, status);
}

void ELMxxSetForcAer(ELMxxType elm, const double *values, const int size[2],
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.snowsoil.forc_aer, values, size, status);
}

void ELMxxSetAlbgrd(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albgrd, values, size, status);
}

void ELMxxSetAlbgri(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albgri, values, size, status);
}

void ELMxxSetAlbsod(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albsod, values, size, status);
}

void ELMxxSetAlbsoi(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albsoi, values, size, status);
}

void ELMxxSetAlbsndHst(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albsnd_hst, values, size, status);
}

void ELMxxSetAlbsniHst(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.albsni_hst, values, size, status);
}

namespace {

/// Copy a host buffer into a 2D device view, checking the shape first.
bool FillTable2D(ELMXX::Array2DR8 dev, const double *src, int n1, int n2) {
  if (src == nullptr) return false;
  if (static_cast<int>(dev.extent(0)) != n1 ||
      static_cast<int>(dev.extent(1)) != n2) return false;
  auto h = Kokkos::create_mirror_view(dev);
  for (int a = 0; a < n1; ++a)
    for (int b = 0; b < n2; ++b) h(a, b) = src[static_cast<size_t>(a) * n2 + b];
  Kokkos::deep_copy(dev, h);
  return true;
}

bool FillTable3D(ELMXX::Array3DR8 dev, const double *src, int n1, int n2, int n3) {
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
void ELMxxSetSnicarAerosolOptics(ELMxxType elm, const double *ss_alb_aer,
                                 const double *asm_prm_aer,
                                 const double *ext_cff_aer,
                                 ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The snow tables allocate the whole struct; if they have not been pushed
    // yet this would write into unallocated views.
    if (!elm->snicarOpticsSet) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    const int na = ELMXX::NAER_SNW, nb = ELMXX::NUMRAD_SNW;
    const bool ok =
        FillTable2D(elm->snicarOptics.ss_alb_aer,      ss_alb_aer,  na, nb) &&
        FillTable2D(elm->snicarOptics.asm_prm_aer,     asm_prm_aer, na, nb) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_aer, ext_cff_aer, na, nb);
    if (!ok) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxSetSnicarOptics(ELMxxType elm,
                          const double *ss_alb_drc, const double *asm_prm_drc,
                          const double *ext_cff_drc, const double *ss_alb_dfs,
                          const double *asm_prm_dfs, const double *ext_cff_dfs,
                          ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->snicarOptics.allocate();
    const int nb = ELMXX::NUMRAD_SNW, nr = ELMXX::IDX_MIE_SNW_MX;
    const bool ok =
        FillTable2D(elm->snicarOptics.ss_alb_drc,      ss_alb_drc,  nb, nr) &&
        FillTable2D(elm->snicarOptics.asm_prm_drc,     asm_prm_drc, nb, nr) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_drc, ext_cff_drc, nb, nr) &&
        FillTable2D(elm->snicarOptics.ss_alb_dfs,      ss_alb_dfs,  nb, nr) &&
        FillTable2D(elm->snicarOptics.asm_prm_dfs,     asm_prm_dfs, nb, nr) &&
        FillTable2D(elm->snicarOptics.ext_cff_mss_dfs, ext_cff_dfs, nb, nr);
    if (!ok) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    elm->snicarOpticsSet = true;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/// Push the grain-aging best-fit tables, each (IDX_T_MAX, IDX_TGRD_MAX,
/// IDX_RHOS_MAX) in C order.
void ELMxxSetSnowAgeTables(ELMxxType elm, const double *tau,
                           const double *kappa, const double *drdt0,
                           ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->snowAgeTables.allocate();
    const int nt = ELMXX::IDX_T_MAX, ng = ELMXX::IDX_TGRD_MAX,
              nr = ELMXX::IDX_RHOS_MAX;
    const bool ok =
        FillTable3D(elm->snowAgeTables.tau,   tau,   nt, ng, nr) &&
        FillTable3D(elm->snowAgeTables.kappa, kappa, nt, ng, nr) &&
        FillTable3D(elm->snowAgeTables.drdt0, drdt0, nt, ng, nr);
    if (!ok) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
    elm->snowAgeTablesSet = true;
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxSetFlxAbsdv(ELMxxType elm, const double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.flx_absdv, values, size, status);
}

void ELMxxSetFlxAbsdn(ELMxxType elm, const double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.flx_absdn, values, size, status);
}

void ELMxxSetFlxAbsiv(ELMxxType elm, const double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.flx_absiv, values, size, status);
}

void ELMxxSetFlxAbsin(ELMxxType elm, const double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalCol.flx_absin, values, size, status);
}

/* ===================================================================
 *  Setters — Patch-level inputs
 * =================================================================== */

void ELMxxSetPatchColumn(ELMxxType elm, const int *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.patch_column, values, length, status);
}

void ELMxxSetForcSolad(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.forc_solad, values, size, status);
}

void ELMxxSetForcSolai(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.forc_solai, values, size, status);
}

void ELMxxSetAlbd(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.albd, values, size, status);
}

void ELMxxSetAlbi(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.albi, values, size, status);
}

void ELMxxSetFabd(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.fabd, values, size, status);
}

void ELMxxSetFabi(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.fabi, values, size, status);
}

void ELMxxSetFtdd(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.ftdd, values, size, status);
}

void ELMxxSetFtid(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.ftid, values, size, status);
}

void ELMxxSetFtii(ELMxxType elm, const double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.ftii, values, size, status);
}

void ELMxxSetElai(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.elai, values, length, status);
}

void ELMxxSetFsun(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fsun, values, length, status);
}

/* ===================================================================
 *  Getters — Patch-level outputs
 * =================================================================== */

void ELMxxGetFsa(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsa, values, length, status);
}

void ELMxxGetFsr(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsr, values, length, status);
}

void ELMxxGetSabv(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.sabv, values, length, status);
}

void ELMxxGetSabg(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.sabg, values, length, status);
}

void ELMxxGetSabgSoil(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.sabg_soil, values, length, status);
}

void ELMxxGetSabgSnow(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.sabg_snow, values, length, status);
}

void ELMxxGetSabgPen(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.sabg_pen, values, length, status);
}

void ELMxxGetFsaR(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsa, values, length, status);
}

void ELMxxGetFsun(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsun, values, length, status);
}

void ELMxxGetSabgLyr(ELMxxType elm, double *values, const int size[2],
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalPatch.sabg_lyr, values, size, status);
  if (*status != ELMXX_SUCCESS) return;
  // ELM order, like every other snow getter: storage is H7 (slot 0
  // soil-adjacent), ELM's sabg_lyr(p, -nlevsno+1:1) is top-first. Reflect the
  // NLEVSNO snow slots; the soil-surface slot NLEVSNO is last in both. This
  // getter used to return raw H7, which put one convention-mislabelled field
  // in an otherwise ELM-ordered trace (F3).
  const int np = size[0];
  Kokkos::View<double **, ELMXX::MemLayout, Kokkos::HostSpace,
               Kokkos::MemoryTraits<Kokkos::Unmanaged>> v(values, np, size[1]);
  for (int p = 0; p < np; ++p)
    for (int s = 0; s < ELMXX::NLEVSNO / 2; ++s) {
      const double tmp = v(p, s);
      v(p, s) = v(p, ELMXX::NLEVSNO - 1 - s);
      v(p, ELMXX::NLEVSNO - 1 - s) = tmp;
    }
}

void ELMxxGetParveg(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.parveg, values, length, status);
}

void ELMxxGetFsrVisD(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsr_vis_d, values, length, status);
}

void ELMxxGetFsrVisI(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsr_vis_i, values, length, status);
}

void ELMxxGetFsrNirD(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsr_nir_d, values, length, status);
}

void ELMxxGetFsrNirI(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsr_nir_i, values, length, status);
}

void ELMxxGetFsdsVisD(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsds_vis_d, values, length, status);
}

void ELMxxGetFsdsVisI(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsds_vis_i, values, length, status);
}

void ELMxxGetFsdsNirD(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsds_nir_d, values, length, status);
}

void ELMxxGetFsdsNirI(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fsds_nir_i, values, length, status);
}

/* ===================================================================
 *  Getters — Column-level outputs
 * =================================================================== */

void ELMxxGetSubSurfAbsSW(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.sub_surf_abs_SW, values, length, status);
}

/* ===================================================================
 *  Setters — Urban landunit inputs
 * =================================================================== */

// --- Canyon geometry ---

void ELMxxSetUrbanCanyonHWR(ELMxxType elm, const double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.canyonHWR, values, length, status);
}

void ELMxxSetUrbanWtRoadPerv(ELMxxType elm, const double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.wtRoadPerv, values, length, status);
}

// --- View factors ---

void ELMxxSetUrbanViewFactorSR(ELMxxType elm, const double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.viewFactors.skyFromRoad, values, length, status);
}

void ELMxxSetUrbanViewFactorSW(ELMxxType elm, const double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.viewFactors.skyFromWall, values, length, status);
}

void ELMxxSetUrbanViewFactorWR(ELMxxType elm, const double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.viewFactors.wallFromRoad, values, length,
                   status);
}

void ELMxxSetUrbanViewFactorRW(ELMxxType elm, const double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.viewFactors.roadFromWall, values, length,
                   status);
}

void ELMxxSetUrbanViewFactorWW(ELMxxType elm, const double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.viewFactors.otherWallFromWall, values, length,
                   status);
}

// --- Emissivities ---

void ELMxxSetUrbanEmissivityRoof(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.roof.energy.emg, values, length, status);
}

void ELMxxSetUrbanEmissivityWall(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.sunlitWall.energy.emg, values, length, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->urban.shadedWall.energy.emg, values, length, status);
}

void ELMxxSetUrbanEmissivityImpRoad(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.imperviousRoad.energy.emg, values, length,
                   status);
}

void ELMxxSetUrbanEmissivityPerRoad(ELMxxType elm, const double *values,
                                    int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.perviousRoad.energy.emg, values, length, status);
}

// --- Surface temperatures ---

void ELMxxSetUrbanTempRoof(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.roof.energy.t_grnd, values, length, status);
}

void ELMxxSetUrbanTempSunWall(ELMxxType elm, const double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.sunlitWall.energy.t_grnd, values, length, status);
}

void ELMxxSetUrbanTempShadeWall(ELMxxType elm, const double *values,
                                int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.shadedWall.energy.t_grnd, values, length, status);
}

void ELMxxSetUrbanTempImpRoad(ELMxxType elm, const double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.imperviousRoad.energy.t_grnd, values, length,
                   status);
}

void ELMxxSetUrbanTempPerRoad(ELMxxType elm, const double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.perviousRoad.energy.t_grnd, values, length,
                   status);
}

// --- Atmospheric forcing ---

void ELMxxSetUrbanForcLwDown(ELMxxType elm, const double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcLwDown, values, length, status);
}

void ELMxxSetUrbanForcSolad(ELMxxType elm, const double *values,
                            const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.forcSolad, values, size, status);
}

void ELMxxSetUrbanForcSolai(ELMxxType elm, const double *values,
                            const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.forcSolai, values, size, status);
}

// --- SW absorption: roof ---

void ELMxxSetUrbanSabsDirRoof(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.roof.rad.sabsDir, values, size, status);
}

void ELMxxSetUrbanSabsDifRoof(ELMxxType elm, const double *values,
                              const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.roof.rad.sabsDif, values, size, status);
}

// --- SW absorption: sunlit wall ---

void ELMxxSetUrbanSabsDirSunWall(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.sunlitWall.rad.sabsDir, values, size, status);
}

void ELMxxSetUrbanSabsDifSunWall(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.sunlitWall.rad.sabsDif, values, size, status);
}

// --- SW absorption: shaded wall ---

void ELMxxSetUrbanSabsDirShadeWall(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.shadedWall.rad.sabsDir, values, size, status);
}

void ELMxxSetUrbanSabsDifShadeWall(ELMxxType elm, const double *values,
                                   const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.shadedWall.rad.sabsDif, values, size, status);
}

// --- SW absorption: impervious road ---

void ELMxxSetUrbanSabsDirImpRoad(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.imperviousRoad.rad.sabsDir, values, size, status);
}

void ELMxxSetUrbanSabsDifImpRoad(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.imperviousRoad.rad.sabsDif, values, size, status);
}

// --- SW absorption: pervious road ---

void ELMxxSetUrbanSabsDirPerRoad(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.perviousRoad.rad.sabsDir, values, size, status);
}

void ELMxxSetUrbanSabsDifPerRoad(ELMxxType elm, const double *values,
                                 const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->urban.perviousRoad.rad.sabsDif, values, size, status);
}

// --- Snow fractions ---

void ELMxxSetUrbanFracSnoRoof(ELMxxType elm, const double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.roof.snowsoil.frac_sno, values, length, status);
}

void ELMxxSetUrbanFracSnoImpRoad(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.imperviousRoad.snowsoil.frac_sno, values, length, status);
}

void ELMxxSetUrbanFracSnoPerRoad(ELMxxType elm, const double *values,
                                 int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.perviousRoad.snowsoil.frac_sno, values, length, status);
}

/* ===================================================================
 *  Getters — Urban landunit outputs
 * =================================================================== */

// --- Net longwave per surface ---

void ELMxxGetUrbanNetLwRoof(ELMxxType elm, double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.eflx_lwrad_net, values, length, status);
}

void ELMxxGetUrbanNetLwSunWall(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.eflx_lwrad_net, values, length, status);
}

void ELMxxGetUrbanNetLwShadeWall(ELMxxType elm, double *values, int length,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.eflx_lwrad_net, values, length, status);
}

void ELMxxGetUrbanNetLwImpRoad(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.eflx_lwrad_net, values, length,
                   status);
}

void ELMxxGetUrbanNetLwPerRoad(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.eflx_lwrad_net, values, length,
                   status);
}

// --- Upward longwave per surface ---

void ELMxxGetUrbanUpLwRoof(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.eflx_lwrad_out, values, length, status);
}

void ELMxxGetUrbanUpLwSunWall(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.eflx_lwrad_out, values, length,
                   status);
}

void ELMxxGetUrbanUpLwShadeWall(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.eflx_lwrad_out, values, length,
                   status);
}

void ELMxxGetUrbanUpLwImpRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.eflx_lwrad_out, values, length,
                   status);
}

void ELMxxGetUrbanUpLwPerRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.eflx_lwrad_out, values, length,
                   status);
}

// --- Absorbed shortwave per surface ---

void ELMxxGetUrbanSabgRoof(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.sabg, values, length, status);
}

void ELMxxGetUrbanSabgSunWall(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.sabg, values, length, status);
}

void ELMxxGetUrbanSabgShadeWall(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.sabg, values, length, status);
}

void ELMxxGetUrbanSabgImpRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.sabg, values, length, status);
}

void ELMxxGetUrbanSabgPerRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.sabg, values, length, status);
}

// --- Total absorbed solar per surface ---

void ELMxxGetUrbanFsaRoof(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaSunWall(ELMxxType elm, double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaShadeWall(ELMxxType elm, double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaImpRoad(ELMxxType elm, double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaPerRoad(ELMxxType elm, double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.fsa, values, length, status);
}

// --- Urban-specific absorbed solar per surface ---

void ELMxxGetUrbanFsaURoof(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaUSunWall(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaUShadeWall(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaUImpRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.fsa, values, length, status);
}

void ELMxxGetUrbanFsaUPerRoad(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.fsa, values, length, status);
}

/* ===================================================================
 *  Physics — SurfaceRadiation
 * =================================================================== */

void ELMxxComputeSurfaceRadiation(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeSurfaceRadiation(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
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
ELMXX::UrbanSurfaceRadData *UrbanSurfaceByIndex(ELMxxType elm, int surf) {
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
ELMXX::UrbanSurfaceEnergyData *UrbanEnergyByIndex(ELMxxType elm, int surf) {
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

void ELMxxComputeUrbanAlbedo(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeUrbanAlbedo(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxSetUrbanCoszen(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.coszen, values, length, status);
}

void ELMxxSetUrbanQg(ELMxxType elm, int surf, const double *values,
                     int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  ELMXX::SetView1D(s->qg, values, length, status);
}

void ELMxxSetUrbanDqgdT(ELMxxType elm, int surf, const double *values,
                        int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr) { *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  ELMXX::SetView1D(s->dqgdT, values, length, status);
}

void ELMxxSetUrbanSoilalphaU(ELMxxType elm, const double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.perviousRoadSoil.soilalpha_u, values, length, status);
}

void ELMxxSetUrbanH2osno(ELMxxType elm, int surf, const double *values,
                         int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  switch (surf) {
    case 0: ELMXX::SetView1D(elm->urban.roof.snowsoil.h2osno, values, length, status); return;
    case 3: ELMXX::SetView1D(elm->urban.imperviousRoad.snowsoil.h2osno, values, length, status); return;
    case 4: ELMXX::SetView1D(elm->urban.perviousRoad.snowsoil.h2osno, values, length, status); return;
    default: *status = ELMXX_ERR_INVALID_ARGUMENT; return;  // walls hold no snow
  }
}

void ELMxxSetUrbanBaseAlbedo(ELMxxType elm, int surf, int beam,
                             const double *values, const int size[2],
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  auto *s = UrbanSurfaceByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::SetView2D(beam == 0 ? s->baseAlbedoDir : s->baseAlbedoDif, values,
                   size, status);
}

void ELMxxGetUrbanSabs(ELMxxType elm, int surf, int beam, double *values,
                       const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanSurfaceByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::GetView2D(beam == 0 ? s->sabsDir : s->sabsDif, values, size, status);
}

void ELMxxGetUrbanGrndAlbedo(ELMxxType elm, int surf, int beam, double *values,
                             const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::GetView2D(beam == 0 ? s->albgrd : s->albgri, values,
                   size, status);
}

void ELMxxGetUrbanSurfAlbedo(ELMxxType elm, int surf, int beam, double *values,
                             const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  auto *s = UrbanEnergyByIndex(elm, surf);
  if (s == nullptr || beam < 0 || beam > 1) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  ELMXX::GetView2D(beam == 0 ? s->albd : s->albi, values,
                   size, status);
}

void ELMxxComputeUrbanRadiation(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeUrbanRadiation(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeUrbanFluxes(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeUrbanFluxes(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — UrbanFluxes inputs
 * =================================================================== */

void ELMxxSetUrbanForcT(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcT, values, length, status);
}

void ELMxxSetUrbanForcTh(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcTh, values, length, status);
}

void ELMxxSetUrbanForcQ(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcQ, values, length, status);
}

void ELMxxSetUrbanForcPbot(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcPbot, values, length, status);
}

void ELMxxSetUrbanForcRho(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcRho, values, length, status);
}

void ELMxxSetUrbanForcU(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcU, values, length, status);
}

void ELMxxSetUrbanForcV(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcV, values, length, status);
}

void ELMxxSetUrbanForcHgtU(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcHgtU, values, length, status);
}

void ELMxxSetUrbanForcHgtT(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.forcHgtT, values, length, status);
}

void ELMxxSetUrbanZ0Town(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.z0Town, values, length, status);
}

void ELMxxSetUrbanZDTown(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.zDTown, values, length, status);
}

void ELMxxSetUrbanHtRoof(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.htRoof, values, length, status);
}

void ELMxxSetUrbanWtRoof(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.wtRoof, values, length, status);
}

void ELMxxSetUrbanWindHgtCanyon(ELMxxType elm, const double *values, int length,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.windHgtCanyon, values, length, status);
}

void ELMxxSetUrbanFwetRoof(ELMxxType elm, const double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.fwetRoof, values, length, status);
}

void ELMxxSetUrbanFwetImproad(ELMxxType elm, const double *values, int length,
                              ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.fwetImproad, values, length, status);
}

void ELMxxSetUrbanTaf(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.taf, values, length, status);
}

void ELMxxSetUrbanQaf(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->urban.qaf, values, length, status);
}

/* ===================================================================
 *  Getters — UrbanFluxes outputs
 * =================================================================== */

void ELMxxGetUrbanTaf(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.taf, values, length, status);
}

void ELMxxGetUrbanQaf(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.qaf, values, length, status);
}

void ELMxxGetUrbanUstar(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.ustarUrban, values, length, status);
}

void ELMxxGetUrbanCgrndsRoof(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.cgrnds, values, length, status);
}

void ELMxxGetUrbanCgrndlRoof(ELMxxType elm, double *values, int length,
                             ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.cgrndl, values, length, status);
}

void ELMxxGetUrbanCgrndsSunWall(ELMxxType elm, double *values, int length,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.cgrnds, values, length, status);
}

void ELMxxGetUrbanCgrndsShadeWall(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.cgrnds, values, length, status);
}

void ELMxxGetUrbanCgrndsImpRoad(ELMxxType elm, double *values, int length,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.cgrnds, values, length, status);
}

void ELMxxGetUrbanCgrndsPerRoad(ELMxxType elm, double *values, int length,
                                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.cgrnds, values, length, status);
}

void ELMxxGetUrbanEflxShGrndRoof(ELMxxType elm, double *values, int length,
                                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.energy.eflx_sh_grnd, values, length, status);
}

void ELMxxGetUrbanEflxShGrndSunWall(ELMxxType elm, double *values, int length,
                                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.sunlitWall.energy.eflx_sh_grnd, values, length, status);
}

void ELMxxGetUrbanEflxShGrndShadeWall(ELMxxType elm, double *values, int length,
                                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.shadedWall.energy.eflx_sh_grnd, values, length, status);
}

void ELMxxGetUrbanEflxShGrndImpRoad(ELMxxType elm, double *values, int length,
                                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.imperviousRoad.energy.eflx_sh_grnd, values, length, status);
}

void ELMxxGetUrbanEflxShGrndPerRoad(ELMxxType elm, double *values, int length,
                                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.energy.eflx_sh_grnd, values, length, status);
}

void ELMxxGetUrbanQflxEvapSoilRoof(ELMxxType elm, double *values, int length,
                                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.roof.water.qflx_evap_soi, values, length, status);
}

void ELMxxGetUrbanQflxEvapSoilPerRoad(ELMxxType elm, double *values, int length,
                                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.water.qflx_evap_soi, values, length, status);
}

void ELMxxGetUrbanQflxTranEvapPerRoad(ELMxxType elm, double *values, int length,
                                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->urban.perviousRoad.water.qflx_tran_veg, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyHydrology column-level inputs
 * =================================================================== */

void ELMxxSetH2osno(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.h2osno, values, length, status);
}

void ELMxxSetIntSnow(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.int_snow, values, length, status);
}

void ELMxxSetFracSnoEff(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.frac_sno_eff, values, length, status);
}

void ELMxxSetH2osfc(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.h2osfc, values, length, status);
}

void ELMxxSetMicroSigma(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.micro_sigma, values, length, status);
}

void ELMxxSetNMelt(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.n_melt, values, length, status);
}

void ELMxxSetTGrnd(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.t_grnd, values, length, status);
}

void ELMxxSetDoCapsnow(ELMxxType elm, const int *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.do_capsnow, values, length, status);
}

void ELMxxSetQflxSnowMelt(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.qflx_snow_melt, values, length, status);
}

void ELMxxSetQflxSnomelt(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.qflx_snomelt, values, length, status);
}

void ELMxxSetQflxRainGrnd(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.qflx_rain_grnd, values, length, status);
}

void ELMxxSetForcTCol(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snowsoil.forc_t_col, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyHydrology patch-level inputs
 * =================================================================== */

void ELMxxSetEsai(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.esai, values, length, status);
}

void ELMxxSetDewmx(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.dewmx, values, length, status);
}

void ELMxxSetFracVegNosno(ELMxxType elm, const int *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.frac_veg_nosno, values, length, status);
}

void ELMxxSetH2ocan(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.h2ocan, values, length, status);
}

void ELMxxSetForcRain(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_rain, values, length, status);
}

void ELMxxSetForcSnow(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_snow, values, length, status);
}

void ELMxxSetForcT(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_t, values, length, status);
}

void ELMxxSetWtcol(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.wtcol, values, length, status);
}

void ELMxxSetQflxTranVeg(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.qflx_tran_veg, values, length, status);
}

void ELMxxSetPatchItype(ELMxxType elm, const int *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.patch_itype, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyHydrology column-level outputs
 * =================================================================== */

void ELMxxGetH2osno(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.h2osno, values, length, status);
}

void ELMxxGetSnowDepth(ELMxxType elm, double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.snow_depth, values, length, status);
}

void ELMxxGetIntSnow(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.int_snow, values, length, status);
}

void ELMxxGetFracSno(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.frac_sno, values, length, status);
}

void ELMxxGetFracSnoEff(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.frac_sno_eff, values, length, status);
}

void ELMxxGetFracH2osfc(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.frac_h2osfc, values, length, status);
}

void ELMxxGetH2osfc(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.h2osfc, values, length, status);
}

void ELMxxGetQflxRainGrnd(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_rain_grnd, values, length, status);
}

void ELMxxGetQflxSnowGrnd(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_snow_grnd, values, length, status);
}

void ELMxxGetSnl(ELMxxType elm, int *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.snl, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyHydrology patch-level outputs
 * =================================================================== */

void ELMxxGetH2ocan(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.h2ocan, values, length, status);
}

void ELMxxGetQflxPrecIntr(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_prec_intr, values, length, status);
}

void ELMxxGetQflxPrecGrnd(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_prec_grnd, values, length, status);
}

void ELMxxGetQflxRainGrndPatch(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_rain_grnd_patch, values, length,
                   status);
}

void ELMxxGetQflxSnowGrndPatch(ELMxxType elm, double *values, int length,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_snow_grnd_patch, values, length,
                   status);
}

void ELMxxGetFwet(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fwet, values, length, status);
}

void ELMxxGetFdry(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.fdry, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyHydrology
 * =================================================================== */

void ELMxxComputeCanopyHydrology(ELMxxType elm, double dtime,
                                 ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (dtime <= 0.0) {
    *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeCanopyHydrology(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeSnowWater(ELMxxType elm, double dtime,
                            ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeSnowWater(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeSnowCompaction(ELMxxType elm, double dtime,
                                 ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeSnowCompaction(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeSnowLayers(ELMxxType elm, double dtime,
                                 ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr || dtime <= 0.0) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeSnowLayers(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/// ELM's end-of-HydrologyNoDrainage ground temperature
/// (HydrologyNoDrainageMod.F90:873-887): t_grnd re-weighted from the
/// post-hydrology snow top, soil top and standing water. ELM does this after
/// Combine/DivideSnowLayers and before HydrologyDrainage, so the t_grnd its
/// history records is this one. Nothing physical reads it before the next
/// step's CanopyTemperature recomputes it the same way -- which is why
/// leaving it out never moved a flux, only TG: on 1x1_glc's thin-snow days
/// (snl == 0 under a few mm of snow) ELMxx's TG sampled the pre-hydrology
/// value and read 1-3 K cold of ELM's.
void ELMxxUpdateGroundTemperatureNatural(ELMxxType elm,
                                         ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const auto col = elm->naturalCol;
    Kokkos::parallel_for("UpdateGroundTemperature", elm->numNaturalColumns,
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
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopySunShadeFractions patch-level inputs
 * =================================================================== */

void ELMxxSetTlaiZ(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.tlai_z, values, length, status);
}

void ELMxxSetFsunZ(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fsun_z, values, length, status);
}

void ELMxxSetFabdSunZ(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fabd_sun_z, values, length, status);
}

void ELMxxSetFabdShaZ(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fabd_sha_z, values, length, status);
}

void ELMxxSetFabiSunZ(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fabi_sun_z, values, length, status);
}

void ELMxxSetFabiShaZ(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fabi_sha_z, values, length, status);
}

void ELMxxSetNrad(ELMxxType elm, const int *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.nrad, values, length, status);
}

/* ===================================================================
 *  Getters — CanopySunShadeFractions patch-level outputs
 * =================================================================== */

void ELMxxGetParsunZ(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.parsun_z, values, length, status);
}

void ELMxxGetParshaZ(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.parsha_z, values, length, status);
}

void ELMxxGetLaisunZ(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.laisun_z, values, length, status);
}

void ELMxxGetLaishaZ(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.laisha_z, values, length, status);
}

void ELMxxGetLaisun(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.laisun, values, length, status);
}

void ELMxxGetLaisha(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.laisha, values, length, status);
}

/* ===================================================================
 *  Physics — CanopySunShadeFractions
 * =================================================================== */

void ELMxxComputeCanopySunShadeFractions(ELMxxType elm,
                                         ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::ComputeCanopySunShadeFractions(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyTemperature column-level inputs (natural veg)
 * =================================================================== */

void ELMxxSetTH2osfc(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.t_h2osfc, values, length, status);
}

void ELMxxSetTH2osfcBef(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.t_h2osfc_bef, values, length, status);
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
// whatever the last Get left behind. With ELMXX_DIAG set the top-of-step
// snapshot happened to refresh them, which is why this stayed hidden -- the
// answer depended on whether diagnostics were enabled.
//
// It bit hardest on snow. When a layer first appears mid-step,
// CanopyHydrology writes t_soisno_sno but the NLEVTOT mirror still holds 0
// for that slot, so GroundHeatFlux computed the snow surface's outgoing
// longwave as emg*sb*0^4 -- no emission at all -- and handed SoilTemperature
// a top-of-snow flux several hundred W/m2 too large.
void RefreshCombinedFromSplit(ELMxxType elm);

void FanOutToSplit(ELMxxType elm, ELMXX::Array2DReal combined,
                   ELMXX::Array2DReal sno, ELMXX::Array2DReal soi) {
  const int nc = elm->numNaturalColumns;
  Kokkos::parallel_for("FanOutToSplit", nc, KOKKOS_LAMBDA(const int c) {
    // Reflect: ELM order in, snow-slot order out (see SnowIndexing.h).
    for (int j = 0; j < ELMXX::NLEVSNO; ++j) sno(c, ELMXX::ElmSnowSlot(j)) = combined(c, j);
    for (int j = 0; j < ELMXX::NLEVGRND; ++j) soi(c, j) = combined(c, ELMXX::NLEVSNO + j);
  });
  Kokkos::fence();
}
void GatherFromSplit(ELMxxType elm, ELMXX::Array2DReal combined,
                     ELMXX::Array2DReal sno, ELMXX::Array2DReal soi) {
  const int nc = elm->numNaturalColumns;
  Kokkos::parallel_for("GatherFromSplit", nc, KOKKOS_LAMBDA(const int c) {
    for (int j = 0; j < ELMXX::NLEVSNO; ++j) combined(c, j) = sno(c, ELMXX::ElmSnowSlot(j));
    for (int j = 0; j < ELMXX::NLEVGRND; ++j) combined(c, ELMXX::NLEVSNO + j) = soi(c, j);
  });
  Kokkos::fence();
}

void RefreshCombinedFromSplit(ELMxxType elm) {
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

void ELMxxSetTSoisno(ELMxxType elm, const double *values, const int size[2],
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.t_soisno, values, size, status);
  if (*status == ELMXX_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.t_soisno,
                  elm->naturalCol.snowsoil.t_soisno_sno, elm->naturalCol.thermal.t_soisno_soi);
}

void ELMxxSetH2osoiLiq(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.h2osoi_liq, values, size, status);
  if (*status == ELMXX_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.h2osoi_liq,
                  elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->naturalCol.snowsoil.h2osoi_liq_soi);
}

void ELMxxSetH2osoiIce(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.h2osoi_ice, values, size, status);
  if (*status == ELMXX_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.h2osoi_ice,
                  elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->naturalCol.snowsoil.h2osoi_ice_soi);
}

void ELMxxSetDz(ELMxxType elm, const double *values, const int size[2],
                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.dz, values, size, status);
  if (*status == ELMXX_SUCCESS)
    FanOutToSplit(elm, elm->naturalCol.dz,
                  elm->naturalCol.snowsoil.dz_sno, elm->naturalCol.thermal.dz_soi);
}

void ELMxxGetH2osoiLiq(ELMxxType elm, double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.h2osoi_liq,
                  elm->naturalCol.snowsoil.h2osoi_liq_sno, elm->naturalCol.snowsoil.h2osoi_liq_soi);
  ELMXX::GetView2D(elm->naturalCol.h2osoi_liq, values, size, status);
}

void ELMxxGetH2osoiIce(ELMxxType elm, double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.h2osoi_ice,
                  elm->naturalCol.snowsoil.h2osoi_ice_sno, elm->naturalCol.snowsoil.h2osoi_ice_soi);
  ELMXX::GetView2D(elm->naturalCol.h2osoi_ice, values, size, status);
}

void ELMxxGetDz(ELMxxType elm, double *values, const int size[2],
                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.dz,
                  elm->naturalCol.snowsoil.dz_sno, elm->naturalCol.thermal.dz_soi);
  ELMXX::GetView2D(elm->naturalCol.dz, values, size, status);
}

void ELMxxGetMssBcphi(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_bcphi, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcphi, elm->numNaturalColumns);
}

void ELMxxGetMssBcpho(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_bcpho, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_bcpho, elm->numNaturalColumns);
}

void ELMxxGetMssOcphi(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_ocphi, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocphi, elm->numNaturalColumns);
}

void ELMxxGetMssOcpho(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_ocpho, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_ocpho, elm->numNaturalColumns);
}

void ELMxxGetMssDst1(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_dst1, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst1, elm->numNaturalColumns);
}

void ELMxxGetMssDst2(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_dst2, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst2, elm->numNaturalColumns);
}

void ELMxxGetMssDst3(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_dst3, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst3, elm->numNaturalColumns);
}

void ELMxxGetMssDst4(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
  ELMXX::GetView2D(elm->naturalCol.snowsoil.mss_dst4, values, size, status);
  ELMXX::FlipSnowLayers(elm->naturalCol.snowsoil.mss_dst4, elm->numNaturalColumns);
}

void ELMxxGetQflxSnowMelt(ELMxxType elm, double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_snow_melt, values, length, status);
}

void ELMxxGetQflxInflCol(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qflx_infl, values, length, status);
}

void ELMxxGetQflxTopSoilCol(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_top_soil, values, length, status);
}

void ELMxxGetFsat(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.fsat, values, length, status);
}

void ELMxxGetFcov(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.fcov, values, length, status);
}

void ELMxxGetZwt(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.zwt, values, length, status);
}

void ELMxxGetWtfact(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.wtfact, values, length, status);
}

void ELMxxGetEffPorosity(ELMxxType elm, double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.eff_porosity, values, size, status);
}

void ELMxxGetFracice(ELMxxType elm, double *values, const int size[2],
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.fracice, values, size, status);
}

void ELMxxGetQflxSurfCol(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qflx_surf, values, length, status);
}

void ELMxxGetQflxDrainCol(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qflx_drain, values, length, status);
}

void ELMxxGetQflxTopSoil(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_top_soil, values, length, status);
}

void ELMxxSetWatsat(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.watsat, values, size, status);
}

void ELMxxSetWatfc(ELMxxType elm, const double *values, const int size[2],
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.watfc, values, size, status);
}

void ELMxxSetSucsat(ELMxxType elm, const double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.sucsat, values, size, status);
}

void ELMxxSetBsw(ELMxxType elm, const double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView2D(elm->naturalCol.bsw, values, size, status);
}

void ELMxxSetSmpmin(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.smpmin, values, length, status);
}

void ELMxxSetForcPbotCol(ELMxxType elm, const double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_pbot_col, values, length, status);
}

void ELMxxSetForcQCol(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_q_col, values, length, status);
}

void ELMxxSetForcThCol(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_th_col, values, length, status);
}

void ELMxxSetFracH2osfc(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.frac_h2osfc, values, length, status);
}

/* ===================================================================
 *  Setters — CanopyTemperature patch-level inputs (natural veg)
 * =================================================================== */

void ELMxxSetHtop(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.htop, values, length, status);
}

void ELMxxSetForcHgtPatch(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_hgt_patch, values, length, status);
}

/* ===================================================================
 *  Setters — PFT parameters (used by CanopyTemperature)
 * =================================================================== */

void ELMxxSetZ0mrPft(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->z0mr_pft, values, length, status);
}

void ELMxxSetDisplarPft(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->displar_pft, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyTemperature column-level outputs (natural veg)
 * =================================================================== */

void ELMxxGetTGrnd(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.t_grnd, values, length, status);
}

void ELMxxGetTH2osfc(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.t_h2osfc, values, length, status);
}

void ELMxxGetXmf(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.xmf, values, length, status);
}

// --- Soil-moisture readback on the naturalCol path -------------------
//
// The integrated driver could push soil moisture in but had no way to read it
// back: the only h2osoi getter was ELMxxGetST_H2osoiLiqOut, which reads the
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
  Kokkos::View<double **, ELMXX::MemLayout, Kokkos::HostSpace,
               Kokkos::MemoryTraits<Kokkos::Unmanaged>> v(values, nc, n);
  for (int c = 0; c < nc; ++c)
    for (int j = 0; j < n / 2; ++j) {
      const double tmp = v(c, j);
      v(c, j) = v(c, n - 1 - j);
      v(c, n - 1 - j) = tmp;
    }
}
} // namespace

void ELMxxGetTSoisnoSno(ELMxxType elm, double *values, const int size[2],
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.t_soisno_sno, values, size, status);
  if (*status == ELMXX_SUCCESS) FlipRowsToElmOrder(values, size);
}

void ELMxxGetH2osoiLiqSno(ELMxxType elm, double *values, const int size[2],
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.h2osoi_liq_sno, values, size, status);
  if (*status == ELMXX_SUCCESS) FlipRowsToElmOrder(values, size);
}

void ELMxxGetH2osoiIceSno(ELMxxType elm, double *values, const int size[2],
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.h2osoi_ice_sno, values, size, status);
  if (*status == ELMXX_SUCCESS) FlipRowsToElmOrder(values, size);
}

void ELMxxGetDzSno(ELMxxType elm, double *values, const int size[2],
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.dz_sno, values, size, status);
  if (*status == ELMXX_SUCCESS) FlipRowsToElmOrder(values, size);
}

void ELMxxGetSnwRds(ELMxxType elm, double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.snw_rds, values, size, status);
  if (*status == ELMXX_SUCCESS) FlipRowsToElmOrder(values, size);
}

void ELMxxGetH2osoiLiqSoi(ELMxxType elm, double *values, const int size[2],
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.h2osoi_liq_soi, values, size, status);
}

void ELMxxGetH2osoiIceSoi(ELMxxType elm, double *values, const int size[2],
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.h2osoi_ice_soi, values, size, status);
}

void ELMxxGetTSoisno(ELMxxType elm, double *values, const int size[2],
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  GatherFromSplit(elm, elm->naturalCol.t_soisno,
                  elm->naturalCol.snowsoil.t_soisno_sno, elm->naturalCol.thermal.t_soisno_soi);
  ELMXX::GetView2D(elm->naturalCol.t_soisno, values, size, status);
}

void ELMxxGetHsSoil(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.hs_soil, values, n, status);
}

void ELMxxGetHsTopSnow(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.hs_top_snow, values, n, status);
}

void ELMxxGetHsH2osfc(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.hs_h2osfc, values, n, status);
}

void ELMxxGetDhsdT(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.dhsdT, values, n, status);
}

void ELMxxGetSweOld(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.snowsoil.swe_old, values, size, status);
}

/// imelt as REAL, so the existing 2-D diagnostic writer can carry it.
void ELMxxGetImeltReal(ELMxxType elm, double *values, const int size[2], ELMxxErrorCode *status) {
  if (elm == nullptr || values == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  const int nc = elm->numNaturalColumns;
  const int nl = ELMXX::NLEVTOT;
  if (size[0] != nc || size[1] != nl) { *status = ELMXX_ERR_SIZE_MISMATCH; return; }
  auto h = Kokkos::create_mirror_view(elm->naturalCol.snowsoil.imelt);
  Kokkos::deep_copy(h, elm->naturalCol.snowsoil.imelt);
  for (int j = 0; j < nl; ++j)
    for (int c = 0; c < nc; ++c) values[j * nc + c] = static_cast<double>(h(c, j));
  *status = ELMXX_SUCCESS;
}

void ELMxxGetForcRhoCol(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.forc_rho_col, values, n, status);
}

void ELMxxGetQflxEvapGrndCol(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_evap_grnd_col, values, n, status);
}

void ELMxxGetQflxEvapGrnd(ELMxxType elm, double *values, int n, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_evap_grnd, values, n, status);
}

void ELMxxGetFact(ELMxxType elm, double *values, const int size[2],
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.fact, values, size, status);
}

void ELMxxGetEmg(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.emg, values, length, status);
}

void ELMxxGetHtvp(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.htvp, values, length, status);
}

void ELMxxGetZii(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.zii, values, length, status);
}

void ELMxxGetZ0mg(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.z0mg, values, length, status);
}

void ELMxxGetZ0hg(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.z0hg, values, length, status);
}

void ELMxxGetZ0qg(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.z0qg, values, length, status);
}

void ELMxxGetQg(ELMxxType elm, double *values, int length,
                ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qg, values, length, status);
}

void ELMxxGetQgSnow(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qg_snow, values, length, status);
}

void ELMxxGetQgSoil(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qg_soil, values, length, status);
}

void ELMxxGetQgH2osfc(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.qg_h2osfc, values, length, status);
}

void ELMxxGetDqgdT(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.dqgdT, values, length, status);
}

void ELMxxGetSoilalpha(ELMxxType elm, double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.soilalpha, values, length, status);
}

void ELMxxGetSoilbeta(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.soilbeta, values, length, status);
}

void ELMxxGetTSsbef(ELMxxType elm, double *values, const int size[2],
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView2D(elm->naturalCol.t_ssbef, values, size, status);
}

void ELMxxGetTH2osfcBef(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.t_h2osfc_bef, values, length, status);
}

void ELMxxGetThv(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.thv, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyTemperature patch-level outputs (natural veg)
 * =================================================================== */

void ELMxxGetEmv(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.emv, values, length, status);
}

void ELMxxGetThm(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.thm, values, length, status);
}

void ELMxxGetZ0m(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.z0m, values, length, status);
}

void ELMxxGetZ0mv(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.z0mv, values, length, status);
}

void ELMxxGetZ0hv(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.z0hv, values, length, status);
}

void ELMxxGetZ0qv(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.z0qv, values, length, status);
}

void ELMxxGetDispla(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.displa, values, length, status);
}

void ELMxxGetForcHgtUPatch(ELMxxType elm, double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.forc_hgt_u_patch, values, length, status);
}

void ELMxxGetForcHgtTPatch(ELMxxType elm, double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.forc_hgt_t_patch, values, length, status);
}

void ELMxxGetForcHgtQPatch(ELMxxType elm, double *values, int length,
                           ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.forc_hgt_q_patch, values, length, status);
}

void ELMxxGetEflxShTot(ELMxxType elm, double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_tot, values, length, status);
}

void ELMxxGetEflxLhTot(ELMxxType elm, double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_lh_tot, values, length, status);
}

void ELMxxGetCgrnd(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.cgrnd, values, length, status);
}

void ELMxxGetCgrnds(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.cgrnds, values, length, status);
}

void ELMxxGetCgrndl(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.cgrndl, values, length, status);
}

void ELMxxGetQflxEvapTot(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_evap_tot, values, length, status);
}

void ELMxxGetQflxEvapVeg(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_evap_veg, values, length, status);
}

void ELMxxGetQflxTranVeg(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_tran_veg, values, length, status);
}

void ELMxxGetEflxShVeg(ELMxxType elm, double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_veg, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyTemperature
 * =================================================================== */

void ELMxxComputeCanopyTemperature(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The phase-1 flux kernels read the NLEVTOT t_soisno mirror for the
    // top snow layer. CanopyHydrology may have just created that layer in
    // this same step, writing only t_soisno_sno, so refresh first (G5).
    ELMXX_TIMER("ELMxx::CanopyTemperature::Natural", 1);
    RefreshCombinedFromSplit(elm);
    ELMXX::ComputeCanopyTemperature(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyTemperature outputs as BareGroundFluxes inputs
 * =================================================================== */

void ELMxxSetThv(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.thv, values, length, status);
}
void ELMxxSetZii(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.zii, values, length, status);
}
void ELMxxSetEmg(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.emg, values, length, status);
}
void ELMxxSetHtvp(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.htvp, values, length, status);
}
void ELMxxSetZ0mg(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.z0mg, values, length, status);
}
void ELMxxSetZ0hg(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.z0hg, values, length, status);
}
void ELMxxSetZ0qg(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.z0qg, values, length, status);
}
void ELMxxSetQg(ELMxxType elm, const double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.qg, values, length, status);
}
void ELMxxSetQgSnow(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.qg_snow, values, length, status);
}
void ELMxxSetQgSoil(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.qg_soil, values, length, status);
}
void ELMxxSetQgH2osfc(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.qg_h2osfc, values, length, status);
}
void ELMxxSetDqgdT(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.dqgdT, values, length, status);
}
void ELMxxSetSoilbeta(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.soilbeta, values, length, status);
}
void ELMxxSetThm(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.thm, values, length, status);
}
void ELMxxSetForcHgtUPatch(ELMxxType elm, const double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_hgt_u_patch, values, length, status);
}
void ELMxxSetForcHgtTPatch(ELMxxType elm, const double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_hgt_t_patch, values, length, status);
}
void ELMxxSetForcHgtQPatch(ELMxxType elm, const double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.forc_hgt_q_patch, values, length, status);
}

/* ===================================================================
 *  Setters — BareGroundFluxes column-level inputs (natural veg)
 * =================================================================== */

void ELMxxSetForcUCol(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_u_col, values, length, status);
}

void ELMxxSetForcVCol(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_v_col, values, length, status);
}

void ELMxxSetForcRhoCol(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_rho_col, values, length, status);
}

void ELMxxSetUgustCol(ELMxxType elm, const double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.ugust_col, values, length, status);
}

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

void ELMxxGetRam1(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.ram1, values, length, status);
}

void ELMxxGetTaux(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.taux, values, length, status);
}

void ELMxxGetTauy(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.tauy, values, length, status);
}

void ELMxxGetEflxShGrnd(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_grnd, values, length, status);
}

void ELMxxGetEflxShSnow(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_snow, values, length, status);
}

void ELMxxGetEflxShSoil(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_soil, values, length, status);
}

void ELMxxGetEflxShH2osfc(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.eflx_sh_h2osfc, values, length, status);
}

void ELMxxGetQflxEvapSoi(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_evap_soi, values, length, status);
}

void ELMxxGetQflxEvSnow(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_ev_snow, values, length, status);
}

/// Reads back naturalPatch.qflx_sub_snow / qflx_dew_snow, the ground-flux
/// partition of qflx_ev_snow that ELM's SoilFluxesMod computes right after
/// the heat solve (SoilFluxesMod.F90:445-461) and SoilTemperature_GroundHeatFluxImpl.h --
/// its ELMxx counterpart -- does not. Added to check directly against ELM's
/// soilflx_out:qflx_sub_snow / qflx_dew_snow, since these views have no
/// producer anywhere in the coupled dispatch and are suspected to stay at
/// their cold-start zero for the whole run.
void ELMxxGetQflxSubSnow(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_sub_snow, values, length, status);
}

void ELMxxGetQflxDewSnow(ELMxxType elm, double *values, int length,
                         ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_dew_snow, values, length, status);
}

/// Column-level (post p2c-reduction) sibling of ELMxxGetQflxDewSnow, for
/// checking SnowHydrologyImpl's actual input directly against ELM.
void ELMxxGetQflxDewSnowCol(ELMxxType elm, double *values, int length,
                            ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalCol.snowsoil.qflx_dew_snow, values, length, status);
}


void ELMxxGetQflxEvSoil(ELMxxType elm, double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_ev_soil, values, length, status);
}

void ELMxxGetQflxEvH2osfc(ELMxxType elm, double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.qflx_ev_h2osfc, values, length, status);
}

void ELMxxGetDlrad(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.dlrad, values, length, status);
}

void ELMxxGetUlrad(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.ulrad, values, length, status);
}

/* ===================================================================
 *  Getters — BareGroundFluxes patch-level outputs (natural veg)
 * =================================================================== */

void ELMxxGetTRef2m(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.t_ref2m, values, length, status);
}

void ELMxxGetTRef2mR(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.t_ref2m, values, length, status);
}

void ELMxxGetQRef2m(ELMxxType elm, double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.q_ref2m, values, length, status);
}

void ELMxxGetRhRef2m(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.rh_ref2m, values, length, status);
}

void ELMxxGetRhRef2mR(ELMxxType elm, double *values, int length,
                      ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.rh_ref2m, values, length, status);
}

/* ===================================================================
 *  Physics — BareGroundFluxes
 * =================================================================== */

void ELMxxComputeBareGroundFluxes(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The phase-1 flux kernels read the NLEVTOT t_soisno mirror for the
    // top snow layer. CanopyHydrology may have just created that layer in
    // this same step, writing only t_soisno_sno, so refresh first (G5).
    RefreshCombinedFromSplit(elm);
    ELMXX::ComputeBareGroundFluxes(*elm);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Setters — CanopyFluxes inputs
 * =================================================================== */

void ELMxxSetLaisun(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.laisun, values, length, status);
}

void ELMxxSetLaisha(ELMxxType elm, const double *values, int length,
                    ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.laisha, values, length, status);
}

void ELMxxSetFwet(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fwet, values, length, status);
}

void ELMxxSetFdry(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.fdry, values, length, status);
}

void ELMxxSetSabv(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.sabv, values, length, status);
}

void ELMxxSetEmv(ELMxxType elm, const double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.emv, values, length, status);
}

void ELMxxSetTVeg(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.t_veg, values, length, status);
}

void ELMxxSetBtran(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.btran, values, length, status);
}

void ELMxxSetDleaf(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.dleaf, values, length, status);
}

void ELMxxSetWoody(ELMxxType elm, const double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.woody, values, length, status);
}

void ELMxxSetUsePhotosynthesis(ELMxxType elm, int enable,
                               ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputs(elm, status)) return;
  elm->usePhotosynthesis = (enable != 0);
  *status = ELMXX_SUCCESS;
}

void ELMxxSetPhotoUniform(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  if (length != 14) { *status = ELMXX_ERR_SIZE_MISMATCH; return; }
  ELMXX::PhotoUniform &u = elm->photoUniform;
  u.fnr = values[0];  u.act25 = values[1];  u.kcha = values[2];
  u.koha = values[3]; u.cpha = values[4];   u.vcmaxha = values[5];
  u.jmaxha = values[6]; u.tpuha = values[7]; u.lmrha = values[8];
  u.vcmaxhd = values[9]; u.jmaxhd = values[10]; u.tpuhd = values[11];
  u.lmrhd = values[12]; u.lmrse = values[13];
  *status = ELMXX_SUCCESS;
}

void ELMxxSetPhotoPftParams(ELMxxType elm, const double *values,
                            const int size[2], ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  if (size[1] != 9) { *status = ELMXX_ERR_SIZE_MISMATCH; return; }
  const int np = size[0];
  // LayoutLeft: parameter k for patch p is at values[k*np + p].
  int one[1];
  one[0] = np;
  ELMXX::SetView1D(elm->naturalPatch.ps_c3psn,    values + 0 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_leafcn,   values + 1 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_flnr,     values + 2 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_fnitr,    values + 3 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_slatop,   values + 4 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_qe,       values + 5 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_theta_cj, values + 6 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_bbbopt,   values + 7 * np, np, status);
  if (*status != ELMXX_SUCCESS) return;
  ELMXX::SetView1D(elm->naturalPatch.ps_mbbopt,   values + 8 * np, np, status);
  (void)one;
}

void ELMxxSetParsunZ(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.parsun_z, values, length, status);
}

void ELMxxSetParshaZ(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.parsha_z, values, length, status);
}

void ELMxxSetDaylFactor(ELMxxType elm, const double *values, int length,
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.dayl_factor, values, length, status);
}

void ELMxxSetT10(ELMxxType elm, const double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.t10, values, length, status);
}

void ELMxxSetOair(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.oair, values, length, status);
}

void ELMxxSetCair(ELMxxType elm, const double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.cair, values, length, status);
}

void ELMxxSetVcmaxcintSun(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.vcmaxcintsun, values, length, status);
}

void ELMxxSetVcmaxcintSha(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalPatch.vcmaxcintsha, values, length, status);
}

void ELMxxSetRssunIter(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.rssun_iter, values, size, status);
}

void ELMxxSetRsshaIter(ELMxxType elm, const double *values, const int size[2],
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::SetView2D(elm->naturalPatch.rssha_iter, values, size, status);
}

void ELMxxSetForcLwradCol(ELMxxType elm, const double *values, int length,
                          ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.forc_lwrad_col, values, length, status);
}

/* ===================================================================
 *  Getters — CanopyFluxes output fields
 * =================================================================== */

void ELMxxGetTVeg(ELMxxType elm, double *values, int length,
                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.t_veg, values, length, status);
}

void ELMxxGetBtran(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.btran, values, length, status);
}

void ELMxxGetRb1(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.rb1, values, length, status);
}

void ELMxxGetUstar(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.ustar, values, length, status);
}

void ELMxxGetObu(ELMxxType elm, double *values, int length,
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.obu, values, length, status);
}

void ELMxxGetUmPatch(ELMxxType elm, double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.um_patch, values, length, status);
}

void ELMxxGetRssun(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.rssun, values, length, status);
}

void ELMxxGetRssha(ELMxxType elm, double *values, int length,
                   ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.rssha, values, length, status);
}

/* ===================================================================
 *  Physics — CanopyFluxes
 * =================================================================== */

void ELMxxComputeCanopyFluxes(ELMxxType elm, double dtime,
                              ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status)
      *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // The phase-1 flux kernels read the NLEVTOT t_soisno mirror for the
    // top snow layer. CanopyHydrology may have just created that layer in
    // this same step, writing only t_soisno_sno, so refresh first (G5).
    {
      ELMXX_TIMER("ELMxx::CanopyFluxes::RefreshCombined", 1);
      RefreshCombinedFromSplit(elm);
    }
    ELMXX::ComputeCanopyFluxes(*elm, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

/* ===================================================================
 *  Natural shared-kernel compute — Build*NaturalView helpers
 * =================================================================== */

} // extern "C" — close for C++ helpers

/* ===================================================================
 *  Column surfaces (natural, urban) for the column kernels' builders
 * =================================================================== */

ELMXX::ColumnSurfaceRef NaturalSurfaceRef(ELMxxType elm) {
  ELMXX::ColumnSurfaceRef s;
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
  return s;
}

void RefreshCombinedFromSplitCol(const ELMXX::NaturalColumnData &c0, int nc) {
  const auto col = c0;
  // The surface's own layers: NLEVGRND on a natural column or road,
  // nlevurb on a roof or wall, whose deeper combined slots stay as seeded.
  const int nlev = col.thermal.nlev;
  Kokkos::parallel_for("RefreshCombinedFromSplitCol", nc, KOKKOS_LAMBDA(const int c) {
    for (int j = 0; j < ELMXX::NLEVSNO; ++j) {
      const int sj = ELMXX::ElmSnowSlot(j);
      col.t_soisno(c, j)   = col.snowsoil.t_soisno_sno(c, sj);
      col.h2osoi_liq(c, j) = col.snowsoil.h2osoi_liq_sno(c, sj);
      col.h2osoi_ice(c, j) = col.snowsoil.h2osoi_ice_sno(c, sj);
      col.dz(c, j)         = col.snowsoil.dz_sno(c, sj);
    }
    for (int j = 0; j < nlev; ++j) {
      col.t_soisno(c, ELMXX::NLEVSNO + j)   = col.thermal.t_soisno_soi(c, j);
      col.h2osoi_liq(c, ELMXX::NLEVSNO + j) = col.snowsoil.h2osoi_liq_soi(c, j);
      col.h2osoi_ice(c, ELMXX::NLEVSNO + j) = col.snowsoil.h2osoi_ice_soi(c, j);
      col.dz(c, ELMXX::NLEVSNO + j)         = col.thermal.dz_soi(c, j);
    }
  });
  Kokkos::fence();
}

ELMXX::SoilWaterData BuildSoilWaterView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  (void)elm;
  ELMXX::SoilWaterData d;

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

ELMXX::SoilTemperatureData BuildSoilTemperatureView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::SoilTemperatureData d;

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
  // no producer other than the 0.0 that elmxx_soil_kernel_init seeds, which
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

void ExpandSoilTemperatureState(const ELMXX::ColumnSurfaceRef &s) {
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
        constexpr int nlevsno = ELMXX::NLEVSNO;
        for (int j = 0; j < nlevsno; ++j) {
          const int sj = ELMXX::ElmSnowSlot(j);   // _p1 is ELM-ordered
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
        // only by elmxx_soil_kernel_init, so a snow layer appearing mid-run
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
          const int e = ELMXX::ElmSnowSlot(sslot);   // _p1 is ELM-ordered
          const double dzs = col.snowsoil.dz_sno(c, sslot);
          const double dz_geom = (sslot == nsnow - 1)
              ? dzs - col.snowsoil.dz_snowf_top(c) : dzs;
          col.dz_p1(c, e) = dzs;
          col.z_p1(c, e)  = col.zi_p1(c, e + 1) - 0.5 * dz_geom;
          col.zi_p1(c, e) = col.zi_p1(c, e + 1) - dz_geom;
        }
        col.snowsoil.dz_snowf_top(c) = 0.0;
        for (int sslot = nsnow; sslot < nlevsno; ++sslot) {
          const int e = ELMXX::ElmSnowSlot(sslot);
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

void CollapseSoilTemperatureState(const ELMXX::ColumnSurfaceRef &s) {
  const int nc = s.nc;
  const auto col = s.col;
  const auto fact_out = s.fact_out;
  const int nlev = col.thermal.nlev;

  Kokkos::parallel_for("CollapseSoilTemperatureNatural", nc,
      KOKKOS_LAMBDA(const int c) {
        constexpr int nlevsno = ELMXX::NLEVSNO;
        constexpr int nlevgrnd = ELMXX::NLEVGRND;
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
          const int sj = ELMXX::ElmSnowSlot(j);   // _p1 is ELM-ordered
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
        // SOILWATER in elmxx_kernels_run: SoilWater reads the phase-changed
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

ELMXX::SoilFluxesData BuildSoilFluxesView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::SoilFluxesData d;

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
  // it, and ELMxxGetTSsbef reads it -- while tssbef was written only by
  // ELMxxSetTssbef, which nothing in the coupled path calls. SoilFluxes read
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

ELMXX::SurfaceRunoffInfiltrationData BuildSurfaceRunoffInfiltrationView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::SurfaceRunoffInfiltrationData d;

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

ELMXX::RootWaterUpdateData BuildRootWaterUpdateView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  (void)elm;
  ELMXX::RootWaterUpdateData d;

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

  d.qflx_tran_veg_col = s.col.qflx_tran_veg_col;
  d.filter_hydrologyc = s.filter_hydrologyc;

  d.rootr_col = s.col.rootr_col;
  d.qflx_rootsoi = s.col.qflx_rootsoi;

  return d;
}

ELMXX::BalanceCheckData BuildBalanceCheckView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::BalanceCheckData d;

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

ELMXX::SoilHydrologyData BuildSoilHydrologyView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::SoilHydrologyData d;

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

ELMXX::HydrologyDrainageData BuildHydrologyDrainageView(ELMxxType elm, const ELMXX::ColumnSurfaceRef &s) {
  ELMXX::HydrologyDrainageData d;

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
  // by ELMxxSet* setters that exist for the isolated replay harness and that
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

void ELMxxComputeSoilWaterNatural(ELMxxType elm, double dtime,
                                  ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildSoilWaterView(elm, NaturalSurfaceRef(elm));
    ELMXX::ComputeHydraulicProperties(d);
    ELMXX::SetupHydrologyTridiagonal(d, dtime);
    ELMXX::SolveHydrologyTridiagonal(d);
    ELMXX::UpdateSoilWater(d, dtime);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSoilTemperatureNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns);
    const int nc = elm->numNaturalColumns;
    ExpandSoilTemperatureState(NaturalSurfaceRef(elm));
    auto d = BuildSoilTemperatureView(elm, NaturalSurfaceRef(elm));
    Kokkos::parallel_for("SoilTemperatureNatural", nc,
        KOKKOS_LAMBDA(const int c) {
          ELMXX::SoilTemperatureNonUrban(c, d);
        });
    Kokkos::fence();
    CollapseSoilTemperatureState(NaturalSurfaceRef(elm));
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSoilFluxesNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX_TIMER("ELMxx::SoilFluxes::Natural", 1);
    elm->shared.EnsureKernelTemporaries(elm->numNaturalColumns);
    RefreshCombinedFromSplit(elm);
    auto d = BuildSoilFluxesView(elm, NaturalSurfaceRef(elm));
    ELMXX::SoilFluxesNatural(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeSurfaceRunoffInfiltration(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildSurfaceRunoffInfiltrationView(elm, NaturalSurfaceRef(elm));
    ELMXX::SurfaceRunoffInfiltration(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

static ELMXX::RootStressData BuildRootStressNaturalView(ELMxxType elm) {
  ELMXX::RootStressData d;
  d.numPatches = elm->numNaturalPatches;
  d.tc_stress  = elm->rootStressTcStress;
  d.btran0     = 0.0;

  d.patch_column = elm->naturalPatch.patch_column;
  d.patch_itype  = elm->naturalPatch.patch_itype;
  d.rootfr       = elm->naturalPatch.rootfr;
  d.smpsc        = elm->naturalPatch.smpsc;
  d.smpso        = elm->naturalPatch.smpso;

  d.h2osoi_liq = elm->naturalCol.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = elm->naturalCol.snowsoil.h2osoi_ice_soi;
  d.dz         = elm->naturalCol.thermal.dz_soi;
  d.t_soisno   = elm->naturalCol.t_soisno;   // NLEVTOT; kernel offsets by NLEVSNO
  d.frac_veg_nosno = elm->naturalPatch.frac_veg_nosno;
  d.watsat     = elm->naturalCol.watsat_soi;
  d.bsw        = elm->naturalCol.bsw;
  d.sucsat     = elm->naturalCol.sucsat;
  d.nlevbed    = elm->naturalCol.nlevbed;

  d.rootr = elm->naturalPatch.rootr_patch;
  d.btran = elm->naturalPatch.btran;
  return d;
}

void ELMxxGetRootrPatch(ELMxxType elm, double *values, const int size[2],
                        ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalPatch.rootr_patch, values, size, status);
}

void ELMxxGetElai(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.elai, values, length, status);
}
void ELMxxGetEsai(ELMxxType elm, double *values, int length, ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::GetView1D(elm->naturalPatch.esai, values, length, status);
}

void ELMxxComputeSatellitePhenologyNatural(ELMxxType elm, int first_month, int second_month,
                                  double wt_first, double wt_second,
                                  ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::PhenologyData d;
    d.numPatches   = elm->numNaturalPatches;
    d.first_month  = first_month;
    d.second_month = second_month;
    d.wt_first     = wt_first;
    d.wt_second    = wt_second;
    d.monthly_lai  = elm->naturalPatch.monthly_lai;
    d.monthly_sai  = elm->naturalPatch.monthly_sai;
    d.monthly_htop = elm->naturalPatch.monthly_htop;
    d.monthly_hbot = elm->naturalPatch.monthly_hbot;
    d.phen_active  = elm->naturalPatch.phen_active;
    d.patch_column = elm->naturalPatch.patch_column;
    d.woody        = elm->naturalPatch.woody;
    d.snow_depth   = elm->naturalCol.snowsoil.snow_depth;
    d.frac_sno     = elm->naturalCol.snowsoil.frac_sno;
    d.elai = elm->naturalPatch.elai;
    d.esai = elm->naturalPatch.esai;
    d.htop = elm->naturalPatch.htop;
    d.tlai = elm->naturalPatch.tlai;
    d.tsai = elm->naturalPatch.tsai;
    d.frac_veg_nosno = elm->naturalPatch.frac_veg_nosno;
    ELMXX::SatellitePhenology(d);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputePhotosynForcingNatural(ELMxxType elm, int nstep, int t10_period,
                                        double declin, double co2_ppmv,
                                        ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::PhotosynForcingData d;
    d.numPatches = elm->numNaturalPatches;
    d.nstep = nstep;
    d.t10_period = t10_period;
    d.declin = declin;
    d.co2_ppmv = co2_ppmv;
    d.patch_column = elm->naturalPatch.patch_column;
    d.lat_rad   = elm->naturalPatch.lat_rad;
    d.max_dayl  = elm->naturalPatch.max_dayl;
    d.t_ref2m   = elm->naturalPatch.t_ref2m;
    d.forc_pbot = elm->naturalCol.forc_pbot_col;
    d.t10         = elm->naturalPatch.t10;
    d.dayl_factor = elm->naturalPatch.dayl_factor;
    d.oair        = elm->naturalPatch.oair;
    d.cair        = elm->naturalPatch.cair;
    ELMXX::ComputePhotosynForcing(d);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxAllocateCells(ELMxxType elm, int numCells, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr || numCells < 0) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    elm->AllocateCells(numCells);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/// Air density and the next radiation step's zenith angle, derived on the
/// cell from its forcing and position; then the natural columns' copies
/// (the natural kernels' inputs). The lake and urban surfaces read the
/// cell's directly.
void ELMxxComputeForcingDerived(ELMxxType elm, double jday, double declin,
                                int compute_rho, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const auto &cell = elm->cell;
    ELMXX::ForcingDerivedData d;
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
          ELMXX::ForcingDerived(g, d);
        });

    const auto nat = elm->naturalCol;
    const bool rho = (compute_rho != 0);
    Kokkos::parallel_for("ForcingDerivedToNatural", elm->numNaturalColumns,
        KOKKOS_LAMBDA(const int c) {
          const int g = nat.col_gridcell(c);
          nat.coszen(c) = cell.coszen(g);
          if (rho) nat.forc_rho_col(c) = cell.forc_rho(g);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/// The natural columns' and patches' forcing (their kernels' inputs), from
/// their cell.
// ELMxx-only: ELM's natural kernels read the topounit's forcing
void ELMxxGatherNaturalForcing(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const auto cell = elm->cell;
    const auto col = elm->naturalCol;
    const auto pch = elm->naturalPatch;
    Kokkos::parallel_for("GatherNaturalForcingCol", elm->numNaturalColumns,
        KOKKOS_LAMBDA(const int c) {
          const int g = col.col_gridcell(c);
          col.snowsoil.forc_t_col(c) = cell.forc_t(g);
          col.forc_pbot_col(c)  = cell.forc_pbot(g);
          col.forc_q_col(c)     = cell.forc_q(g);
          col.forc_lwrad_col(c) = cell.forc_lwrad(g);
          col.forc_u_col(c)     = cell.forc_u(g);
          col.forc_v_col(c)     = cell.forc_v(g);
          col.forc_th_col(c)    = cell.forc_th(g);
          for (int a = 0; a < ELMXX::NFORCAER; ++a) col.snowsoil.forc_aer(c, a) = cell.forc_aer(g, a);
        });
    Kokkos::parallel_for("GatherNaturalForcingPatch", elm->numNaturalPatches,
        KOKKOS_LAMBDA(const int p) {
          const int g = col.col_gridcell(pch.patch_column(p));
          pch.forc_t(p)         = cell.forc_t(g);
          pch.forc_rain(p)      = cell.forc_rain(g);
          pch.forc_snow(p)      = cell.forc_snow(g);
          pch.forc_hgt_patch(p) = cell.forc_hgt(g);
          for (int b = 0; b < ELMXX::NUMRAD; ++b) {
            pch.forc_solad(p, b) = cell.forc_solad(g, b);
            pch.forc_solai(p, b) = cell.forc_solai(g, b);
          }
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

/// The natural columns' static surface parameters, from their cell.
void ELMxxGatherNaturalStatics(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const auto cell = elm->cell;
    const auto col = elm->naturalCol;
    Kokkos::parallel_for("GatherNaturalStatics", elm->numNaturalColumns,
        KOKKOS_LAMBDA(const int c) {
          const int g = col.col_gridcell(c);
          col.topo_slope(c)  = cell.topo_slope(g);
          col.wtfact(c)      = cell.wtfact(g);
          col.snowsoil.n_melt(c) = cell.n_melt(g);
          col.micro_sigma(c) = cell.micro_sigma(g);
          col.smpmin(c)      = cell.smpmin(g);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

static ELMXX::SurfaceAlbedoData BuildSurfaceAlbedoNaturalView(ELMxxType elm) {
  ELMXX::SurfaceAlbedoData d;
  d.numCols    = elm->numNaturalColumns;
  d.numPatches = elm->numNaturalPatches;

  d.coszen     = elm->naturalCol.coszen;
  d.soil_color = elm->naturalCol.soil_color;
  d.h2osoi_vol = elm->naturalCol.h2osoi_vol;
  d.frac_sno   = elm->naturalCol.snowsoil.frac_sno;
  d.h2osno     = elm->naturalCol.snowsoil.h2osno;

  d.patch_column = elm->naturalPatch.patch_column;
  d.elai  = elm->naturalPatch.elai;
  d.esai  = elm->naturalPatch.esai;
  d.t_veg = elm->naturalPatch.t_veg;
  d.fwet  = elm->naturalPatch.fwet;
  d.rhol  = elm->naturalPatch.rhol;
  d.rhos  = elm->naturalPatch.rhos;
  d.taul  = elm->naturalPatch.taul;
  d.taus  = elm->naturalPatch.taus;
  d.xl    = elm->naturalPatch.xl;

  d.albsod = elm->naturalCol.albsod;
  d.albsoi = elm->naturalCol.albsoi;
  d.albgrd = elm->naturalCol.albgrd;
  d.albgri = elm->naturalCol.albgri;
  // The snow-only albedos SurfaceRadiation reads for sabg_snow. Seeded to
  // ELM's 0.6 cold-start constant by elmxx_kokkos_seed_albedo and, until
  // 2026-09-03, written by nothing thereafter -- see SurfaceAlbedoData.h.
  d.albsnd_hst = elm->naturalCol.albsnd_hst;
  d.albsni_hst = elm->naturalCol.albsni_hst;

  d.albd = elm->naturalPatch.albd;
  d.albi = elm->naturalPatch.albi;
  d.fabd = elm->naturalPatch.fabd;
  d.fabi = elm->naturalPatch.fabi;
  d.ftdd = elm->naturalPatch.ftdd;
  d.ftid = elm->naturalPatch.ftid;
  d.ftii = elm->naturalPatch.ftii;
  d.nrad = elm->naturalPatch.nrad;
  d.tlai_z = elm->naturalPatch.tlai_z;
  d.fsun_z = elm->naturalPatch.fsun_z;
  d.fabd_sun_z = elm->naturalPatch.fabd_sun_z;
  d.fabi_sun_z = elm->naturalPatch.fabi_sun_z;
  d.fabd_sha_z = elm->naturalPatch.fabd_sha_z;
  d.fabi_sha_z = elm->naturalPatch.fabi_sha_z;
  d.vcmaxcintsun = elm->naturalPatch.vcmaxcintsun;
  d.vcmaxcintsha = elm->naturalPatch.vcmaxcintsha;
  return d;
}

void ELMxxGetAlbgrd(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.albgrd, values, size, status);
}

void ELMxxGetAlbgri(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.albgri, values, size, status);
}

void ELMxxGetAlbsod(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.albsod, values, size, status);
}

void ELMxxGetAlbsoi(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalCol.albsoi, values, size, status);
}

void ELMxxGetAlbd(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalPatch.albd, values, size, status);
}

void ELMxxGetAlbi(ELMxxType elm, double *values, const int size[2],
                 ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithSize(elm, values, size, status)) return;
  ELMXX::GetView2D(elm->naturalPatch.albi, values, size, status);
}

namespace {

/// Allocate the SNICAR/SnowAge scratch once, when the column count is known.
void EnsureSnicarScratch(ELMxxType elm) {
  if (elm->snicarScratchAllocated) return;
  const int nc = elm->numNaturalColumns;
  elm->snicarDir = ELMXX::SnicarData(nc, ELMXX::FLG_SLR_DIRECT,
                                     ELMXX::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->snicarDif = ELMXX::SnicarData(nc, ELMXX::FLG_SLR_DIFFUSE,
                                     ELMXX::SNOW_SHAPE_HEXAGONAL_PLATE);
  elm->snowAge   = ELMXX::SnowAgeData(nc, elm->dtime);
  elm->snicarScratchAllocated = true;
}

/// Fill one SnicarData from column state, reflecting the H7 snow arrays into
/// ELM order. albsfc is albsoi, which is what ELM passes for both flavours.
void SeedSnicar(ELMxxType elm, ELMXX::SnicarData &sd) {
  auto &col = elm->naturalCol;
  const int nc = elm->numNaturalColumns;
  Kokkos::parallel_for("SeedSnicar", nc, KOKKOS_LAMBDA(const int c) {
    sd.snl(c)    = col.snowsoil.snl(c);
    sd.coszen(c) = col.coszen(c);
    sd.h2osno(c) = col.snowsoil.h2osno(c);
    for (int j = 0; j < ELMXX::NLEVSNO; ++j) {
      const int e = ELMXX::ElmSnowSlot(j);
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
    for (int ib = 0; ib < ELMXX::NUMRAD; ++ib)
      sd.albsfc(c, ib) = col.albsoi(c, ib);
  });
  Kokkos::fence();
}

/// Scatter SNICAR's per-layer absorbed flux into the four column views
/// SurfaceRadiation reads. Those are ELM-ordered (C, NLEVSNO+1), the same
/// layout SnicarData::flx_abs uses, so no reflection here.
void HarvestSnicar(ELMxxType elm) {
  auto &col = elm->naturalCol;
  auto &dir = elm->snicarDir;
  auto &dif = elm->snicarDif;
  const int nc = elm->numNaturalColumns;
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
    // Omitting it left ELMxx's flx_abs summing to (1 - albedo), err ~ 0, and
    // the redistribution never firing -- which is a different vertical
    // profile from ELM's on every step with snow.
    for (int j = 0; j <= ELMXX::NLEVSNO; ++j) {
      col.flx_absdv(c, j) = dir.flx_abs(c, j, 0) * (1.0 - dir.albout(c, 0));
      col.flx_absdn(c, j) = dir.flx_abs(c, j, 1) * (1.0 - dir.albout(c, 1));
      col.flx_absiv(c, j) = dif.flx_abs(c, j, 0) * (1.0 - dif.albout(c, 0));
      col.flx_absin(c, j) = dif.flx_abs(c, j, 1) * (1.0 - dif.albout(c, 1));
    }
  });
  Kokkos::fence();
}

} // namespace

void ELMxxSnowAgeGrainNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  if (!elm->snicarReady()) { *status = ELMXX_SUCCESS; return; }  // no tables: no-op
  try {
    EnsureSnicarScratch(elm);
    auto &sa  = elm->snowAge;
    auto &col = elm->naturalCol;
    const int nc = elm->numNaturalColumns;
    sa.dtime = elm->dtime;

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
      for (int j = 0; j < ELMXX::NLEVSNO; ++j) {
        const int e = ELMXX::ElmSnowSlot(j);
        sa.dz(c, e)              = col.snowsoil.dz_sno(c, j);
        sa.t_soisno(c, e)        = col.snowsoil.t_soisno_sno(c, j);
        sa.h2osoi_liq(c, e)      = col.snowsoil.h2osoi_liq_sno(c, j);
        sa.h2osoi_ice(c, e)      = col.snowsoil.h2osoi_ice_sno(c, j);
        sa.snw_rds(c, e)         = col.snowsoil.snw_rds(c, j);
        // NOT reflected, unlike every other line above. Their sources are the
        // H7 _sno views; qflx_snofrz_lyr is already ELM-ordered, because
        // SoilTemperature writes it from the _p1 snow half
        // (SoilTemperatureImpl.h) and SnowAge_grain reads it ELM-ordered
        // (ELMxxSetters.cpp says so at the setter). Flipping it here sent the
        // refreeze of each layer to the mirrored slot -- zero for every pack
        // shallower than NLEVSNO, a true reversal at a full pack -- so
        // frc_refrz was 0 and SNW_RDS_REFRZ never entered the grain blend.
        sa.qflx_snofrz_lyr(c, j) = col.qflx_snofrz_lyr(c, j);
      }
      // The slot past the pack is the first SOIL layer -- the bottom snow
      // layer interpolates its gradient against it.
      sa.dz(c, ELMXX::NLEVSNO)       = col.thermal.dz_soi(c, 0);
      sa.t_soisno(c, ELMXX::NLEVSNO) = col.thermal.t_soisno_soi(c, 0);
    });
    Kokkos::fence();

    ELMXX::SnowAgeGrain(sa, elm->snowAgeTables);

    // Reflect the updated radius back into H7 order.
    Kokkos::parallel_for("HarvestSnowAge", nc, KOKKOS_LAMBDA(const int c) {
      for (int j = 0; j < ELMXX::NLEVSNO; ++j)
        col.snowsoil.snw_rds(c, j) = sa.snw_rds(c, ELMXX::ElmSnowSlot(j));
    });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeSurfaceAlbedoNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildSurfaceAlbedoNaturalView(elm);

    if (elm->snicarReady()) {
      // SNICAR needs the SOIL albedo as its underlying surface, so the soil
      // pass has to complete before it runs and the ground combine after.
      ELMXX::ComputeSoilAlbedo(d);
      EnsureSnicarScratch(elm);
      SeedSnicar(elm, elm->snicarDir);
      SeedSnicar(elm, elm->snicarDif);
      ELMXX::SnicarAdRt(elm->snicarDir, elm->snicarOptics);
      ELMXX::SnicarAdRt(elm->snicarDif, elm->snicarOptics);
      HarvestSnicar(elm);
      d.use_snicar = true;
      d.albsnd = elm->snicarDir.albout;
      d.albsni = elm->snicarDif.albout;
      ELMXX::ComputeGroundAlbedo(d);
      ELMXX::ComputeSnowAlbedoHistory(d);
      ELMXX::ComputeCanopyTwoStream(d);
    } else {
      ELMXX::ComputeSurfaceAlbedo(d);
      ELMXX::ComputeSnowAlbedoHistory(d);
    }
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

static ELMXX::GroundHeatFluxData BuildGroundHeatFluxNaturalView(ELMxxType elm) {
  ELMXX::GroundHeatFluxData d;
  d.numCols = elm->numNaturalColumns;
  d.sb      = elm->groundHeatFluxSb;

  d.npfts      = elm->naturalCol.col_npfts;
  d.pfti       = elm->naturalCol.col_pfti;
  d.snl        = elm->naturalCol.snowsoil.snl;
  d.emg        = elm->naturalCol.emg;
  d.htvp       = elm->naturalCol.htvp;
  d.t_grnd     = elm->naturalCol.t_grnd;
  d.t_h2osfc   = elm->naturalCol.t_h2osfc;
  d.forc_lwrad = elm->naturalCol.forc_lwrad_col;
  d.t_soisno   = elm->naturalCol.t_soisno;

  d.wtcol          = elm->naturalPatch.wtcol;
  d.frac_veg_nosno = elm->naturalPatch.frac_veg_nosno;
  d.patch_active   = elm->naturalPatch.patch_active;
  d.sabg_soil      = elm->naturalPatch.sabg_soil;
  d.sabg_snow  = elm->naturalPatch.sabg_snow;
  d.sabg_chk   = elm->naturalPatch.sabg_chk;
  d.frac_sno_eff = elm->naturalCol.snowsoil.frac_sno_eff;
  d.dlrad          = elm->naturalPatch.dlrad;
  d.cgrnd          = elm->naturalPatch.cgrnd;
  d.eflx_sh_soil   = elm->naturalPatch.eflx_sh_soil;
  d.eflx_sh_snow   = elm->naturalPatch.eflx_sh_snow;
  d.eflx_sh_h2osfc = elm->naturalPatch.eflx_sh_h2osfc;
  d.qflx_ev_soil   = elm->naturalPatch.qflx_ev_soil;
  d.qflx_ev_snow   = elm->naturalPatch.qflx_ev_snow;
  d.qflx_ev_h2osfc = elm->naturalPatch.qflx_ev_h2osfc;
  d.sabg_lyr       = elm->naturalPatch.sabg_lyr;

  d.hs_soil      = elm->naturalCol.hs_soil;
  d.hs_top_snow  = elm->naturalCol.hs_top_snow;
  d.hs_h2osfc    = elm->naturalCol.hs_h2osfc;
  d.dhsdT        = elm->naturalCol.dhsdT;
  d.sabg_lyr_col = elm->naturalCol.sabg_lyr_col;

  d.t_ssbef           = elm->naturalCol.t_ssbef;
  d.qflx_top_soil     = elm->naturalCol.snowsoil.qflx_top_soil;
  d.qflx_rain_grnd    = elm->naturalCol.snowsoil.qflx_rain_grnd;
  d.qflx_tran_veg     = elm->naturalPatch.qflx_tran_veg;
  d.qflx_tran_veg_col = elm->naturalCol.qflx_tran_veg_col;
  return d;
}

void ELMxxComputeGroundHeatFluxAndDerivNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    RefreshCombinedFromSplit(elm);
    auto d = BuildGroundHeatFluxNaturalView(elm);
    ELMXX::ComputeGroundHeatFluxAndDeriv(d);
    ELMXX::ComputePreSoilTemperature(d);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxSetGroundHeatFluxSb(ELMxxType elm, double v, ELMxxErrorCode *status) {
  if (!elm || !status) { if (status) *status = ELMXX_ERR_INVALID_ARGUMENT; return; }
  elm->groundHeatFluxSb = v; *status = ELMXX_SUCCESS;
}

void ELMxxComputeSoilMoistStressNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    RefreshCombinedFromSplit(elm);
    auto d = BuildRootStressNaturalView(elm);
    ELMXX::CalcRootMoistStress(d);
    *status = ELMXX_SUCCESS;
  } catch (...) {
    *status = ELMXX_ERR_INTERNAL;
  }
}

void ELMxxComputeRootWaterUpdateNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildRootWaterUpdateView(elm, NaturalSurfaceRef(elm));
    ELMXX::RootWaterUpdate(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeBeginWaterBalanceNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildBalanceCheckView(elm, NaturalSurfaceRef(elm));
    ELMXX::BeginColWaterBalanceColumn(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxGetWaterInventoryNatural(ELMxxType elm, double *values, int length,
                                  ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  try {
    auto d = BuildBalanceCheckView(elm, NaturalSurfaceRef(elm));
    ELMXX::WaterInventoryColumn(d);
    ELMXX::GetView1D(elm->naturalCol.wbal_inv, values, length, status);
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeWaterBalanceCheckNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildBalanceCheckView(elm, NaturalSurfaceRef(elm));
    ELMXX::ColWaterBalanceCheckColumn(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeWaterTableNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    auto d = BuildSoilHydrologyView(elm, NaturalSurfaceRef(elm));
    ELMXX::WaterTableColumn(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeHydrologyDrainageNatural(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    // ELM calls Drainage first thing in HydrologyDrainageMod (line 151),
    // before the volume/end-water-balance/flux-adjustment passes below.
    auto sh = BuildSoilHydrologyView(elm, NaturalSurfaceRef(elm));
    ELMXX::DrainageColumn(sh);
    auto d = BuildHydrologyDrainageView(elm, NaturalSurfaceRef(elm));
    ELMXX::HydrologyDrainageNatural(d);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxAllocateLakeState(ELMxxType elm, int numCols, int numPatches,
                            ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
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

    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeLakeFluxes(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int np = elm->lakeFluxes.numPatches;
    auto &lake = elm->lakeFluxes;
    Kokkos::parallel_for("LakeFluxes", np,
        KOKKOS_LAMBDA(const int p) {
          ELMXX::LakeFluxesPatch(p, lake);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeLakeTemperature(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    const int nc = elm->lakeTemperature.numCols;
    auto &d = elm->lakeTemperature;
    Kokkos::parallel_for("LakeTemperature", nc,
        KOKKOS_LAMBDA(const int c) {
          const int p = d.patchColumn(c) >= 0 ? c : c; // 1:1 for lakes
          ELMXX::LakeTemperatureColumn(c, p, d);
        });
    Kokkos::fence();
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

void ELMxxComputeLakeHydrology(ELMxxType elm, ELMxxErrorCode *status) {
  if (elm == nullptr || status == nullptr) {
    if (status) *status = ELMXX_ERR_INVALID_ARGUMENT;
    return;
  }
  try {
    ELMXX::LakeHydrology(elm->lakeHydrology);
    *status = ELMXX_SUCCESS;
  } catch (...) { *status = ELMXX_ERR_INTERNAL; }
}

} // extern "C"
