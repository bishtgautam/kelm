/// @file ELMxx.cpp
/// C API implementation for the ELMxx library.

#include "ELMxx.h"
#include "private/DataTypes.h"
#include "private/ELMImpl.h"
#include "private/GetViewHelpers.h"
#include "private/SetViewHelpers.h"
#include "private/Validation.h"

// Forward declaration — implemented in SurfaceRadiation.cpp
namespace ELMXX {
void ComputeSurfaceRadiation(_p_ELMxx &elm);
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
  ELMXX::SetView1D(elm->naturalCol.snl, values, length, status);
}

void ELMxxSetSnowDepth(ELMxxType elm, const double *values, int length,
                       ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.snow_depth, values, length, status);
}

void ELMxxSetFracSno(ELMxxType elm, const double *values, int length,
                     ELMxxErrorCode *status) {
  if (!ELMXX::ValidateInputsWithData(elm, values, status)) return;
  ELMXX::SetView1D(elm->naturalCol.frac_sno, values, length, status);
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
  ELMXX::GetView1D(elm->naturalPatch.fsa_r, values, length, status);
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

} // extern "C"
