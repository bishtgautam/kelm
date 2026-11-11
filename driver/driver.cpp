/// @file driver.cpp
/// kELM production driver â reads atmospheric forcing from an ELM
/// diagnostic binary and runs the full physics sequence per timestep.
///
/// Architecture:
///   setupInitialState()     â one-time properties, state, upstream data
///   setAtmosphericForcing() â per-timestep atmospheric forcing only
///   main()                  â clean timestep loop calling all physics
///
/// Usage:  mpirun -n 1 kelm_driver /path/to/elm_diagnostics.bin

#include "utils/DiagnosticReader.h"
#include "main/Topology.h"
#include <kELM.h>
#include <kELMMacros.h>
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <mpi.h>
#include <string>
#include <vector>

// ââ Constants ââââââââââââââââââââââââââââââââââââââââââââââââââââââââââââ
static constexpr int NUMRAD   = 2;
static constexpr int NLEVSNO  = 5;
static constexpr int NLYR     = NLEVSNO + 1;
static constexpr int NLEVGRND = 15;
static constexpr int NLEVSOI  = 10;
static constexpr int NLEVTOT  = NLEVSNO + NLEVGRND;
static constexpr int NLEVTOT_P1 = NLEVSNO + 1 + NLEVGRND; // 21 (SSW slot)
static constexpr int NLEVLAK  = 10;
static constexpr int ITMAX    = 41;
static constexpr double DTIME = 1800.0;
static constexpr double PONDMX_URBAN = 1.0;
static constexpr int ISTSOIL = 1;
static constexpr int ISTCROP = 2;
static constexpr int ISTWET  = 6;

using InputMap = std::map<std::string, const kelm::DiagRecord *>;

// ââ Extraction helpers ââââââââââââââââââââââââââââââââââââââââââââââââââââââ

static void extract1D(const std::vector<double> &src,
                      const std::vector<int> &idx,
                      std::vector<double> &out) {
  const int n = static_cast<int>(idx.size());
  out.resize(n);
  for (int i = 0; i < n; ++i) out[i] = src[idx[i]];
}

static void extractInt1D(const std::vector<int> &src,
                         const std::vector<int> &idx,
                         std::vector<int> &out) {
  const int n = static_cast<int>(idx.size());
  out.resize(n);
  for (int i = 0; i < n; ++i) out[i] = src[idx[i]];
}

static void extract2D(const std::vector<double> &src,
                      const std::vector<int> &idx, int /*n1*/, int d2,
                      std::vector<double> &out) {
  const int n = static_cast<int>(idx.size());
  out.resize(n * d2);
  for (int j = 0; j < d2; ++j)
    for (int i = 0; i < n; ++i)
      out[j * n + i] = src[idx[i] * d2 + j];
}

/// Convert a row-major (n1 × n2) array to column-major (LayoutLeft).
static std::vector<double> toColMajor(const std::vector<double> &rm,
                                      int n1, int n2) {
  std::vector<double> cm(n1 * n2);
  for (int i = 0; i < n1; ++i)
    for (int j = 0; j < n2; ++j)
      cm[j * n1 + i] = rm[i * n2 + j];
  return cm;
}

/// Extract soil-only subarray from row-major 2D data, skipping the first
/// nskip columns (snow layers), and return in column-major order.
static std::vector<double> extractSoilColMajor(const std::vector<double> &rm,
                                               int n1, int n2_full,
                                               int nskip, int n2_out) {
  std::vector<double> cm(n1 * n2_out);
  for (int i = 0; i < n1; ++i)
    for (int j = 0; j < n2_out; ++j)
      cm[j * n1 + i] = rm[i * n2_full + nskip + j];
  return cm;
}

// ââ NatIO: natural-subset setter helper ââââââââââââââââââââââââââââââââââââââââââââââ

struct NatIO {
  kELMType elm;
  kELMErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx;
  int nC, nP;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  NatIO(kELMType e, kELMErrorCode &err,
        const std::vector<int> &ci, const std::vector<int> &pi,
        int nc, int np)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), nC(nc), nP(np) {}

  template <typename Fn> void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    kELMCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    kELMCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    kELMCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, patchIdx, bi);
    kELMCall(fn(elm, bi.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
};

// ── LakeIO: lake-subset setter helper ────────────────────────────────────

struct LakeIO {
  kELMType elm;
  kELMErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx, &topoIdx, &gcIdx;
  int nC, nP, nT, nG;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  LakeIO(kELMType e, kELMErrorCode &err,
         const std::vector<int> &ci, const std::vector<int> &pi,
         const std::vector<int> &ti, const std::vector<int> &gi,
         int nc, int np, int nt, int ng)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), topoIdx(ti), gcIdx(gi),
        nC(nc), nP(np), nT(nt), nG(ng) {}

  template <typename Fn> void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    kELMCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    kELMCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    kELMCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    kELMCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setT1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, topoIdx, b1);
    kELMCall(fn(elm, b1.data(), nT, &ierr), &ierr);
  }
  template <typename Fn> void setG1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, gcIdx, b1);
    kELMCall(fn(elm, b1.data(), nG, &ierr), &ierr);
  }
};

// -- Driver context -------------------------------------------------------

struct Ctx {
  kELMType elm = nullptr;
  kELMErrorCode ierr{};
  kelm::DiagnosticReader *reader = nullptr;

  // Natural topology
  int nC = 0, nP = 0;
  std::vector<int> colIdx, patchIdx, patchCol, fullColToNat;

  // Urban topology
  int nUL = 0;
  std::vector<int> urbLunIdx, urbColBySurf, urbPatchBySurf, lunRepPatch;

  // Forcing scatter mappings (built once from first timestep)
  std::vector<int> colTopo;     // nC: natural col -> topounit (0-based)
  std::vector<int> patchTopo;   // nP: natural patch -> topounit (0-based)
  std::vector<int> colGC;       // nC: natural col -> gridcell (0-based)
  std::vector<int> lunGC;       // nUL: urban lun -> gridcell (0-based)

  // Shared-kernel dimensions (discovered from binary)
  int stNC = 0;                 // SoilTemp: non-urban column count
  std::vector<int> stNonUrbanColIdx; // full-domain indices of non-urban cols
  int sfNC = 0, sfNP = 0, sfNL = 0, sfNFC = 0, sfNFP = 0; // SoilFluxes
  int sriNC = 0, sriNG = 0, sriNFH = 0, sriNFU = 0;       // SurfaceRunoffInfiltration
  int rwuNC = 0, rwuNP = 0, rwuNFC = 0;                    // RootWaterUpdate
  int hdNC = 0, hdNT = 0, hdNG = 0, hdNFC = 0;             // HydrologyDrainage

  // Lake topology
  int lakeNC = 0, lakeNP = 0, lakeNT = 0, lakeNG = 0;
  std::vector<int> lakeColIdx, lakePatchIdx, lakeTopoIdx, lakeGCIdx;
  std::vector<int> lakePatchCol, lakePatchTopo, lakeColGC;

  std::unique_ptr<NatIO> io;
  std::unique_ptr<LakeIO> lakeIO;
  void initIO() {
    io = std::make_unique<NatIO>(elm, ierr, colIdx, patchIdx, nC, nP);
  }
  void initLakeIO() {
    lakeIO = std::make_unique<LakeIO>(elm, ierr, lakeColIdx, lakePatchIdx,
                                       lakeTopoIdx, lakeGCIdx,
                                       lakeNC, lakeNP, lakeNT, lakeNG);
  }
};

// =================================================================
//  INITIAL STATE
// =================================================================

static void setupInitialState(Ctx &c) {
  auto ts0 = c.reader->timesteps()[0];
  auto sr  = c.reader->get_inputs("surfrad",   ts0);
  auto ch  = c.reader->get_inputs("canhydro",  ts0);
  auto ct  = c.reader->get_inputs("cantemp",   ts0);
  auto cf  = c.reader->get_inputs("canflx",    ts0);
  auto ss  = c.reader->get_inputs("sunshade",  ts0);
  auto ur  = c.reader->get_inputs("urbanrad",  ts0);
  auto uf  = c.reader->get_inputs("urbanflux", ts0);
  auto &io = *c.io;

  // -- Forcing scatter topology (col/patch -> topounit/gridcell) --
  {
    auto itCT = ct.find("col_topounit");
    if (itCT != ct.end()) {
      c.colTopo.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        c.colTopo[i] = itCT->second->idata[c.colIdx[i]] - 1;
    }
    auto itPT = ct.find("patch_topounit");
    if (itPT != ct.end()) {
      c.patchTopo.resize(c.nP);
      for (int i = 0; i < c.nP; ++i)
        c.patchTopo[i] = itPT->second->idata[c.patchIdx[i]] - 1;
    }
    c.colGC.resize(c.nC, -1);
    auto itPC = cf.find("patch_column");
    auto itPG = cf.find("patch_gridcell");
    if (itPC != cf.end() && itPG != cf.end())
      for (int i = 0; i < c.nP; ++i) {
        int fp = c.patchIdx[i];
        int nc = c.fullColToNat[itPC->second->idata[fp] - 1];
        if (nc >= 0 && c.colGC[nc] < 0)
          c.colGC[nc] = itPG->second->idata[fp] - 1;
      }
    if (c.nUL > 0) {
      c.lunGC.resize(c.nUL, 0);
      auto itLG = uf.find("lun_gridcell");
      if (itLG != uf.end())
        for (int l = 0; l < c.nUL; ++l)
          c.lunGC[l] = itLG->second->idata[c.urbLunIdx[l]] - 1;
    }
  }

  // -- PFT parameters --
  {
    auto it0 = ct.find("z0mr");
    auto it1 = ct.find("displar");
    if (it0 != ct.end())
      kELMCall(kELMSetZ0mrPft(c.elm, it0->second->data1d.data(),
                it0->second->n1, &c.ierr), &c.ierr);
    if (it1 != ct.end())
      kELMCall(kELMSetDisplarPft(c.elm, it1->second->data1d.data(),
                it1->second->n1, &c.ierr), &c.ierr);
  }

  // -- Soil properties --
  io.setC1D (ct, "smpmin",      kELMSetSmpmin);
  io.setC1D (ch, "micro_sigma", kELMSetMicroSigma);
  io.setC2D (ct, "watsat", NLEVSOI, kELMSetWatsat);
  io.setC2D (ct, "watfc",  NLEVSOI, kELMSetWatfc);
  io.setC2D (ct, "sucsat", NLEVSOI, kELMSetSucsat);
  io.setC2D (ct, "bsw",    NLEVSOI, kELMSetBsw);
  io.setC2D (ct, "dz",     NLEVTOT, kELMSetDz);

  // -- Vegetation properties --
  io.setP1D (ch, "dewmx",       kELMSetDewmx);
  io.setP1D (ch, "wtcol",       kELMSetWtcol);
  io.setP1DI(ch, "patch_itype", kELMSetPatchItype);
  io.setP1D (ct, "htop",        kELMSetHtop);
  io.setP1D (cf, "dleaf_patch", kELMSetDleaf);

  // -- Initial snow/water state --
  io.setC1DI(ch, "snl",        kELMSetSnl);
  io.setC1D (ch, "snow_depth", kELMSetSnowDepth);
  io.setC1D (ch, "frac_sno",   kELMSetFracSno);
  io.setC1D (ch, "h2osno",     kELMSetH2osno);
  io.setC1D (ch, "int_snow",   kELMSetIntSnow);
  io.setC1D (ch, "h2osfc",     kELMSetH2osfc);
  io.setC1D (ch, "t_grnd",     kELMSetTGrnd);
  io.setC1D (ct, "t_h2osfc",   kELMSetTH2osfc);
  io.setC2D (ct, "t_soisno",    NLEVTOT, kELMSetTSoisno);
  io.setC2D (ct, "h2osoi_liq",  NLEVTOT, kELMSetH2osoiLiq);
  io.setC2D (ct, "h2osoi_ice",  NLEVTOT, kELMSetH2osoiIce);

  // -- Initial vegetation state --
  io.setP1D (ch, "h2ocan", kELMSetH2ocan);
  io.setP1D (cf, "t_veg",  kELMSetTVeg);
  io.setP1D (cf, "btran",  kELMSetBtran);

  // -- Canopy state from unported phases (Phenology, SnowMelt) --
  io.setP1D (ch, "elai",           kELMSetElai);
  io.setP1D (ch, "esai",           kELMSetEsai);
  io.setP1DI(ch, "frac_veg_nosno", kELMSetFracVegNosno);
  io.setC1D (ch, "n_melt",         kELMSetNMelt);
  io.setC1D (ch, "qflx_snow_melt", kELMSetQflxSnowMelt);
  io.setC1DI(ch, "do_capsnow",     kELMSetDoCapsnow);

  // -- Radiation state from unported phases (SNICAR, SurfaceAlbedo) --
  io.setC2D (sr, "albgrd",     NUMRAD, kELMSetAlbgrd);
  io.setC2D (sr, "albgri",     NUMRAD, kELMSetAlbgri);
  io.setC2D (sr, "albsod",     NUMRAD, kELMSetAlbsod);
  io.setC2D (sr, "albsoi",     NUMRAD, kELMSetAlbsoi);
  io.setC2D (sr, "albsnd_hst", NUMRAD, kELMSetAlbsndHst);
  io.setC2D (sr, "albsni_hst", NUMRAD, kELMSetAlbsniHst);
  io.setC2D (sr, "flx_absdv",  NLYR,   kELMSetFlxAbsdv);
  io.setC2D (sr, "flx_absdn",  NLYR,   kELMSetFlxAbsdn);
  io.setC2D (sr, "flx_absiv",  NLYR,   kELMSetFlxAbsiv);
  io.setC2D (sr, "flx_absin",  NLYR,   kELMSetFlxAbsin);
  io.setP2D (sr, "albd",  NUMRAD, kELMSetAlbd);
  io.setP2D (sr, "albi",  NUMRAD, kELMSetAlbi);
  io.setP2D (sr, "fabd",  NUMRAD, kELMSetFabd);
  io.setP2D (sr, "fabi",  NUMRAD, kELMSetFabi);
  io.setP2D (sr, "ftdd",  NUMRAD, kELMSetFtdd);
  io.setP2D (sr, "ftid",  NUMRAD, kELMSetFtid);
  io.setP2D (sr, "ftii",  NUMRAD, kELMSetFtii);
  io.setP1D (sr, "fsun",  kELMSetFsun);

  // -- Sun/shade fractions from unported SurfaceAlbedo --
  io.setP1D (ss, "tlai_z",     kELMSetTlaiZ);
  io.setP1DI(ss, "nrad",       kELMSetNrad);
  io.setP1D (ss, "fsun_z",     kELMSetFsunZ);
  io.setP1D (ss, "fabd_sun_z", kELMSetFabdSunZ);
  io.setP1D (ss, "fabd_sha_z", kELMSetFabdShaZ);
  io.setP1D (ss, "fabi_sun_z", kELMSetFabiSunZ);
  io.setP1D (ss, "fabi_sha_z", kELMSetFabiShaZ);

  // -- Stomatal resistance from unported Photosynthesis --
  {
    auto cfiter = c.reader->get_snapshots("canflx_iter", ts0);
    auto itRS = cfiter.find("rssun");
    if (itRS != cfiter.end()) {
      extract2D(itRS->second->data2d, c.patchIdx,
                itRS->second->n1, ITMAX, io.b2);
      int sz[2] = {c.nP, ITMAX};
      kELMCall(kELMSetRssunIter(c.elm, io.b2.data(), sz, &c.ierr), &c.ierr);
    }
    auto itSH = cfiter.find("rssha");
    if (itSH != cfiter.end()) {
      extract2D(itSH->second->data2d, c.patchIdx,
                itSH->second->n1, ITMAX, io.b2);
      int sz[2] = {c.nP, ITMAX};
      kELMCall(kELMSetRsshaIter(c.elm, io.b2.data(), sz, &c.ierr), &c.ierr);
    }
  }

  // -- Urban geometry + initial state --
  if (c.nUL > 0) {
    std::vector<double> ubuf;

    auto setLun1D = [&](const char *var, auto fn, const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      extract1D(it->second->data1d, c.urbLunIdx, ubuf);
      kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
    };
    auto setLun2D = [&](const char *var, int d2, auto fn,
                        const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      std::vector<double> buf2d;
      extract2D(it->second->data2d, c.urbLunIdx, it->second->n1, d2, buf2d);
      int sz[2] = {c.nUL, d2};
      kELMCall(fn(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    };
    auto setColToSurf1D = [&](const char *var, int si, auto fn,
                              const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      ubuf.resize(c.nUL);
      for (int l = 0; l < c.nUL; ++l)
        ubuf[l] = it->second->data1d[c.urbColBySurf[l * kelm::NUM_URBAN_SURF + si]];
      kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
    };

    // UrbanRadiation geometry
    setLun1D("canyon_hwr",   kELMSetUrbanCanyonHWR,   ur);
    setLun1D("wtroad_perv",  kELMSetUrbanWtRoadPerv,  ur);
    setLun1D("vf_sr",        kELMSetUrbanViewFactorSR, ur);
    setLun1D("vf_sw",        kELMSetUrbanViewFactorSW, ur);
    setLun1D("vf_wr",        kELMSetUrbanViewFactorWR, ur);
    setLun1D("vf_rw",        kELMSetUrbanViewFactorRW, ur);
    setLun1D("vf_ww",        kELMSetUrbanViewFactorWW, ur);
    setLun1D("em_roof",      kELMSetUrbanEmissivityRoof,    ur);
    setLun1D("em_wall",      kELMSetUrbanEmissivityWall,    ur);
    setLun1D("em_improad",   kELMSetUrbanEmissivityImpRoad, ur);
    setLun1D("em_perroad",   kELMSetUrbanEmissivityPerRoad, ur);

    // UrbanFluxes geometry
    setLun1D("z_0_town",       kELMSetUrbanZ0Town,        uf);
    setLun1D("z_d_town",       kELMSetUrbanZDTown,        uf);
    setLun1D("ht_roof",        kELMSetUrbanHtRoof,        uf);
    setLun1D("wtlunit_roof",   kELMSetUrbanWtRoof,        uf);
    setLun1D("wind_hgt_canyon", kELMSetUrbanWindHgtCanyon, uf);

    // Initial canyon air state
    setLun1D("taf", kELMSetUrbanTaf, uf);
    setLun1D("qaf", kELMSetUrbanQaf, uf);

    // Per-surface ground temperature + snow fraction
    setColToSurf1D("t_grnd", kelm::SURF_ROOF,      kELMSetUrbanTempRoof,      ur);
    setColToSurf1D("t_grnd", kelm::SURF_SUNWALL,   kELMSetUrbanTempSunWall,   ur);
    setColToSurf1D("t_grnd", kelm::SURF_SHADEWALL, kELMSetUrbanTempShadeWall, ur);
    setColToSurf1D("t_grnd", kelm::SURF_IMPROAD,   kELMSetUrbanTempImpRoad,   ur);
    setColToSurf1D("t_grnd", kelm::SURF_PERROAD,   kELMSetUrbanTempPerRoad,   ur);
    setColToSurf1D("frac_sno", kelm::SURF_ROOF,    kELMSetUrbanFracSnoRoof,    ur);
    setColToSurf1D("frac_sno", kelm::SURF_IMPROAD, kELMSetUrbanFracSnoImpRoad, ur);
    setColToSurf1D("frac_sno", kelm::SURF_PERROAD, kELMSetUrbanFracSnoPerRoad, ur);

    // Absorbed solar from unported UrbanAlbedo
    setLun2D("sabs_roof_dir",      NUMRAD, kELMSetUrbanSabsDirRoof,      ur);
    setLun2D("sabs_roof_dif",      NUMRAD, kELMSetUrbanSabsDifRoof,      ur);
    setLun2D("sabs_sunwall_dir",   NUMRAD, kELMSetUrbanSabsDirSunWall,   ur);
    setLun2D("sabs_sunwall_dif",   NUMRAD, kELMSetUrbanSabsDifSunWall,   ur);
    setLun2D("sabs_shadewall_dir", NUMRAD, kELMSetUrbanSabsDirShadeWall, ur);
    setLun2D("sabs_shadewall_dif", NUMRAD, kELMSetUrbanSabsDifShadeWall, ur);
    setLun2D("sabs_improad_dir",   NUMRAD, kELMSetUrbanSabsDirImpRoad,   ur);
    setLun2D("sabs_improad_dif",   NUMRAD, kELMSetUrbanSabsDifImpRoad,   ur);
    setLun2D("sabs_perroad_dir",   NUMRAD, kELMSetUrbanSabsDirPerRoad,   ur);
    setLun2D("sabs_perroad_dif",   NUMRAD, kELMSetUrbanSabsDifPerRoad,   ur);

    // Wet fractions from unported surface water calculation
    auto itSD  = uf.find("snow_depth");
    auto itLiq = uf.find("h2osoi_liq1");
    auto itIce = uf.find("h2osoi_ice1");
    if (itSD != uf.end() && itLiq != uf.end() && itIce != uf.end()) {
      auto fwet = [&](int si, auto fn) {
        ubuf.resize(c.nUL);
        for (int l = 0; l < c.nUL; ++l) {
          int ci = c.urbColBySurf[l * kelm::NUM_URBAN_SURF + si];
          double sd  = itSD->second->data1d[ci];
          double h2o = itLiq->second->data1d[ci] + itIce->second->data1d[ci];
          if (sd > 0.0)
            ubuf[l] = std::min(sd / 0.05, 1.0);
          else
            ubuf[l] = std::min(std::pow(std::max(0.0, h2o), 2.0/3.0) /
                               std::pow(PONDMX_URBAN, 2.0/3.0), 1.0);
        }
        kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      fwet(kelm::SURF_ROOF,    kELMSetUrbanFwetRoof);
      fwet(kelm::SURF_IMPROAD, kELMSetUrbanFwetImproad);
    }
  }
}

// =================================================================
//  ATMOSPHERIC FORCING
// =================================================================

static void setAtmosphericForcing(Ctx &c, int ts) {
  auto &io = *c.io;

  // -- Solar radiation (patch-level, 2 bands) --
  {
    auto sr = c.reader->get_inputs("surfrad", ts);
    io.setP2D(sr, "forc_solad", NUMRAD, kELMSetForcSolad);
    io.setP2D(sr, "forc_solai", NUMRAD, kELMSetForcSolai);
  }

  // -- Temperature + precipitation (column-level, topo-adjusted) --
  {
    auto ch = c.reader->get_inputs("canhydro", ts);
    io.setC1D(ch, "forc_t_topo", kELMSetForcTCol);
    auto scatterC2P = [&](const char *var, auto fn) {
      auto it = ch.find(var); if (it == ch.end()) return;
      io.b1.resize(c.nP);
      for (int i = 0; i < c.nP; ++i)
        io.b1[i] = it->second->data1d[c.colIdx[c.patchCol[i]]];
      kELMCall(fn(c.elm, io.b1.data(), c.nP, &c.ierr), &c.ierr);
    };
    scatterC2P("forc_rain_topo", kELMSetForcRain);
    scatterC2P("forc_snow_topo", kELMSetForcSnow);
    scatterC2P("forc_t_topo",    kELMSetForcT);
  }

  // -- Pressure, humidity, potential temperature (topounit -> column) --
  {
    auto ct = c.reader->get_inputs("cantemp", ts);
    auto scatterT2C = [&](const char *v, auto fn) {
      auto it = ct.find(v); if (it == ct.end()) return;
      io.b1.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        io.b1[i] = it->second->data1d[c.colTopo[i]];
      kELMCall(fn(c.elm, io.b1.data(), c.nC, &c.ierr), &c.ierr);
    };
    scatterT2C("forc_pbot", kELMSetForcPbotCol);
    scatterT2C("forc_q",    kELMSetForcQCol);
    scatterT2C("forc_th",   kELMSetForcThCol);

    // Forcing height (topounit -> patch)
    {
      auto it = ct.find("forc_hgt");
      if (it != ct.end()) {
        io.b1.resize(c.nP);
        for (int i = 0; i < c.nP; ++i)
          io.b1[i] = it->second->data1d[c.patchTopo[i]];
        kELMCall(kELMSetForcHgtPatch(c.elm, io.b1.data(), c.nP, &c.ierr),
                  &c.ierr);
      }
    }
  }

  // -- Wind, air density, gustiness (topounit -> column) --
  {
    auto bg = c.reader->get_inputs("bgflux", ts);
    auto scatterT2C = [&](const char *v, auto fn) {
      auto it = bg.find(v); if (it == bg.end()) return;
      io.b1.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        io.b1[i] = it->second->data1d[c.colTopo[i]];
      kELMCall(fn(c.elm, io.b1.data(), c.nC, &c.ierr), &c.ierr);
    };
    scatterT2C("forc_u",   kELMSetForcUCol);
    scatterT2C("forc_v",   kELMSetForcVCol);
    scatterT2C("forc_rho", kELMSetForcRhoCol);
    scatterT2C("ugust",    kELMSetUgustCol);
  }

  // -- Longwave radiation (gridcell -> column broadcast) --
  {
    auto cf = c.reader->get_inputs("canflx", ts);
    auto it = cf.find("forc_lwrad");
    if (it != cf.end()) {
      io.b1.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        io.b1[i] = it->second->data1d[c.colGC[i]];
      kELMCall(kELMSetForcLwradCol(c.elm, io.b1.data(), c.nC, &c.ierr),
                &c.ierr);
    }
  }

  // -- Urban atmospheric forcing --
  if (c.nUL > 0) {
    std::vector<double> ubuf, ubuf2d;

    // Atmosphere state (gridcell -> landunit broadcast)
    auto uf = c.reader->get_inputs("urbanflux", ts);
    if (!uf.empty()) {
      auto gcBcast = [&](const char *v, auto fn) {
        auto it = uf.find(v); if (it == uf.end()) return;
        ubuf.resize(c.nUL);
        for (int l = 0; l < c.nUL; ++l)
          ubuf[l] = it->second->data1d[c.lunGC[l]];
        kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      gcBcast("forc_t",    kELMSetUrbanForcT);
      gcBcast("forc_th",   kELMSetUrbanForcTh);
      gcBcast("forc_q",    kELMSetUrbanForcQ);
      gcBcast("forc_pbot", kELMSetUrbanForcPbot);
      gcBcast("forc_rho",  kELMSetUrbanForcRho);
      gcBcast("forc_u",    kELMSetUrbanForcU);
      gcBcast("forc_v",    kELMSetUrbanForcV);

      // Forcing heights (from roof representative patch)
      auto setHgt = [&](const char *v, auto fn) {
        auto it = uf.find(v); if (it == uf.end()) return;
        ubuf.resize(c.nUL);
        for (int l = 0; l < c.nUL; ++l)
          ubuf[l] = it->second->data1d[c.lunRepPatch[l]];
        kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      setHgt("forc_hgt_u_patch", kELMSetUrbanForcHgtU);
      setHgt("forc_hgt_t_patch", kELMSetUrbanForcHgtT);
    }

    // Solar + longwave (from urbanrad, via roof representative patch)
    auto ur = c.reader->get_inputs("urbanrad", ts);
    if (!ur.empty()) {
      auto setPL1D = [&](const char *var, auto fn) {
        auto it = ur.find(var); if (it == ur.end()) return;
        extract1D(it->second->data1d, c.lunRepPatch, ubuf);
        kELMCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      auto setPL2D = [&](const char *var, int d2, auto fn) {
        auto it = ur.find(var); if (it == ur.end()) return;
        extract2D(it->second->data2d, c.lunRepPatch, it->second->n1, d2, ubuf2d);
        int sz[2] = {c.nUL, d2};
        kELMCall(fn(c.elm, ubuf2d.data(), sz, &c.ierr), &c.ierr);
      };
      setPL1D("forc_lwrad", kELMSetUrbanForcLwDown);
      setPL2D("forc_solad", NUMRAD, kELMSetUrbanForcSolad);
      setPL2D("forc_solai", NUMRAD, kELMSetUrbanForcSolai);
    }
  }

  // -- Lake atmospheric forcing --
  if (c.lakeNC > 0) {
    auto lf  = c.reader->get_inputs("lakeflux",  ts);
    auto lt  = c.reader->get_inputs("laketemp",  ts);
    auto lh  = c.reader->get_inputs("lakehydro", ts);
    auto &lio = *c.lakeIO;

    // LakeFluxes: topo atmospheric forcing
    lio.setT1D(lf, "forc_t",     kELMSetLF_ForcT);
    lio.setT1D(lf, "forc_th",    kELMSetLF_ForcTh);
    lio.setT1D(lf, "forc_q",     kELMSetLF_ForcQ);
    lio.setT1D(lf, "forc_pbot",  kELMSetLF_ForcPbot);
    lio.setT1D(lf, "forc_rho",   kELMSetLF_ForcRho);
    lio.setT1D(lf, "forc_u",     kELMSetLF_ForcU);
    lio.setT1D(lf, "forc_v",     kELMSetLF_ForcV);
    lio.setT1D(lf, "forc_lwrad", kELMSetLF_ForcLwrad);
    lio.setT1D(lf, "forc_rain",  kELMSetLF_ForcRain);
    lio.setT1D(lf, "forc_snow",  kELMSetLF_ForcSnow);

    // LakeFluxes: gridcell
    lio.setG1D(lf, "lat", kELMSetLF_Lat);

    // LakeFluxes: patch-level radiation + forcing heights
    lio.setP1D(lf, "sabg",             kELMSetLF_Sabg);
    lio.setP1D(lf, "forc_hgt_u_patch", kELMSetLF_ForcHgtUPatch);
    lio.setP1D(lf, "forc_hgt_t_patch", kELMSetLF_ForcHgtTPatch);
    lio.setP1D(lf, "forc_hgt_q_patch", kELMSetLF_ForcHgtQPatch);
    lio.setP1D(lf, "fsds_nir_d",       kELMSetLF_FsdsNirD);
    lio.setP1D(lf, "fsds_nir_i",       kELMSetLF_FsdsNirI);
    lio.setP1D(lf, "fsr_nir_d",        kELMSetLF_FsrNirD);
    lio.setP1D(lf, "fsr_nir_i",        kELMSetLF_FsrNirI);
    lio.setP2D(lf, "sabg_lyr", NLYR,   kELMSetLF_SabgLyr);

    // LakeTemperature: patch-level radiation
    lio.setP1D(lt, "sabg",       kELMSetLT_Sabg);
    lio.setP1D(lt, "fsds_nir_d", kELMSetLT_FsdsNirD);
    lio.setP1D(lt, "fsds_nir_i", kELMSetLT_FsdsNirI);
    lio.setP1D(lt, "fsr_nir_d",  kELMSetLT_FsrNirD);
    lio.setP1D(lt, "fsr_nir_i",  kELMSetLT_FsrNirI);
    lio.setP2D(lt, "sabg_lyr", NLYR, kELMSetLT_SabgLyr);

    // LakeHydrology: topo forcing + gridcell flood
    lio.setT1D(lh, "forc_rain",   kELMSetLH_ForcRain);
    lio.setT1D(lh, "forc_snow",   kELMSetLH_ForcSnow);
    lio.setT1D(lh, "forc_t",      kELMSetLH_ForcT);
    lio.setG1D(lh, "qflx_floodg", kELMSetLH_QflxFloodg);
  }
}

// =================================================================
//  LAKE KERNEL INITIALIZATION + PER-TIMESTEP SETTERS
// =================================================================

/// One-time lake kernel init: allocates internal data, sets mappings
/// and static properties, then allocates persistent lake state.
static void initLakeKernels(Ctx &c) {
  // Init all three lake phases
  kELMCall(kELMInitLF(c.elm, c.lakeNC, c.lakeNP, c.lakeNT, c.lakeNG, &c.ierr), &c.ierr);
  kELMCall(kELMInitLT(c.elm, c.lakeNC, c.lakeNP, DTIME, &c.ierr), &c.ierr);
  kELMCall(kELMInitLH(c.elm, c.lakeNC, c.lakeNP, c.lakeNT, c.lakeNG, DTIME, &c.ierr), &c.ierr);

  // Set dense mappings
  kELMCall(kELMSetLF_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  kELMCall(kELMSetLF_PatchTopounit(c.elm, c.lakePatchTopo.data(), c.lakeNP, &c.ierr), &c.ierr);
  kELMCall(kELMSetLF_ColGridcell(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);
  kELMCall(kELMSetLT_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  kELMCall(kELMSetLH_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  kELMCall(kELMSetLH_PatchTopounit(c.elm, c.lakePatchTopo.data(), c.lakeNP, &c.ierr), &c.ierr);
  kELMCall(kELMSetLH_ColTopounit(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);
  kELMCall(kELMSetLH_ColGridcell(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);

  // Allocate persistent lake state and wire Views once
  kELMCall(kELMAllocateLakeState(c.elm, c.lakeNC, c.lakeNP, &c.ierr), &c.ierr);
}

/// Set initial lake prognostic state from binary at t=0.
/// Called once after initLakeKernels.  Reads snl, t_grnd, h2osno,
/// snow_depth, t_lake, t_soisno, h2osoi_liq/ice, and lake_icefrac.
/// All fields write into lakeState Views via the existing setters
/// because kELMAllocateLakeState has already wired them.
static void setupLakeInitialState(Ctx &c) {
  auto ts0  = c.reader->timesteps()[0];
  auto lf   = c.reader->get_inputs("lakeflux",  ts0);
  auto lt   = c.reader->get_inputs("laketemp",  ts0);
  auto lh   = c.reader->get_inputs("lakehydro", ts0);
  auto &io  = *c.lakeIO;

  // Prognostic column 1D state
  io.setC1DI(lf, "snl",         kELMSetLF_Snl);
  io.setC1D (lf, "t_grnd",      kELMSetLF_TGrndIn);
  io.setC1D (lf, "savedtke1",   kELMSetLF_Savedtke1);
  io.setC1D (lf, "ust_lake",    kELMSetLF_UstLakeIn);

  // Prognostic column 2D state
  io.setC2D(lf, "t_lake",      NLEVLAK, kELMSetLF_TLake);
  io.setC2D(lf, "t_soisno",    NLEVTOT, kELMSetLF_TSoisno);
  io.setC2D(lf, "h2osoi_liq",  NLEVTOT, kELMSetLF_H2osoiLiq);
  io.setC2D(lf, "h2osoi_ice",  NLEVTOT, kELMSetLF_H2osoiIce);

  // Additional prognostic state from laketemp binary
  io.setC1D(lt, "h2osno",       kELMSetLT_H2osnoIn);
  io.setC1D(lt, "snow_depth",   kELMSetLT_SnowDepthIn);
  io.setC2D(lt, "lake_icefrac", NLEVLAK, kELMSetLT_LakeIcefracIn);
  // frac_iceold is left zero; LakeTemperature computes it on the first timestep.

  // Static column geometry (LakeFluxes)
  io.setC1D(lf, "lakedepth", kELMSetLF_Lakedepth);
  io.setC1D(lf, "lakefetch", kELMSetLF_Lakefetch);
  io.setC2D(lf, "dz",        NLEVTOT, kELMSetLF_Dz);
  io.setC2D(lf, "dz_lake",   NLEVLAK, kELMSetLF_DzLake);

  // Static column geometry + soil properties (LakeTemperature)
  io.setC1D(lt, "lakedepth", kELMSetLT_Lakedepth);
  io.setC1D(lt, "etal",      kELMSetLT_Etal);
  io.setC2D(lt, "dz_lake",   NLEVLAK, kELMSetLT_DzLake);
  io.setC2D(lt, "z_lake",    NLEVLAK, kELMSetLT_ZLake);
  io.setC2D(lt, "dz",        NLEVTOT, kELMSetLT_Dz);
  io.setC2D(lt, "z",         NLEVTOT, kELMSetLT_Z);
  io.setC2D(lt, "zi",        NLEVTOT, kELMSetLT_Zi);
  io.setC2D(lt, "watsat",    NLEVGRND, kELMSetLT_Watsat);
  io.setC2D(lt, "tksatu",    NLEVGRND, kELMSetLT_Tksatu);
  io.setC2D(lt, "tkmg",      NLEVGRND, kELMSetLT_Tkmg);
  io.setC2D(lt, "tkdry",     NLEVGRND, kELMSetLT_Tkdry);
  io.setC2D(lt, "csol",      NLEVGRND, kELMSetLT_Csol);

  // Static column geometry (LakeHydrology)
  io.setC2D(lh, "dz",      NLEVTOT,     kELMSetLH_Dz);
  io.setC2D(lh, "z",       NLEVTOT,     kELMSetLH_Z);
  io.setC2D(lh, "zi",      NLEVTOT + 1, kELMSetLH_Zi);
  io.setC2D(lh, "watsat",  NLEVGRND,    kELMSetLH_Watsat);
  io.setC2D(lh, "dz_lake", NLEVLAK,     kELMSetLH_DzLake);
}

/// Set LakeFluxes replay-mode overrides for a given timestep.
/// Static geometry is set once in setupLakeInitialState; atmospheric
/// forcing is set by setAtmosphericForcing; savedtke1 and ust_lake are
/// persistent (seeded at t=0, evolved by LakeFluxes).  Only z0mg_col
/// (produced by BareGroundFluxes outside the lake kernels) still requires
/// a per-timestep override.
static void setLakeFluxInputs(Ctx &c, int ts) {
  auto lf = c.reader->get_inputs("lakeflux", ts);
  auto &io = *c.lakeIO;

  // Replay-mode overrides (computed outside lake kernels in full ELM)
  io.setC1D(lf, "z0mg_col",  kELMSetLF_Z0mgColIn);
}

/// Capture LakeFluxes outputs — REMOVED: Views are aliased into lakeState;
/// inter-kernel flow propagates automatically without host capture.

/// Capture LakeTemperature outputs — REMOVED: Views are aliased into lakeState;
/// inter-kernel flow propagates automatically without host capture.

/// Set LakeHydrology replay-mode overrides for a given timestep.
/// Static geometry is set once in setupLakeInitialState; atmospheric
/// forcing is set by setAtmosphericForcing.
static void setLakeHydroInputs(Ctx &c, int ts) {
  auto lh = c.reader->get_inputs("lakehydro", ts);
  auto &io = *c.lakeIO;

  // Column 1D int (derived per-timestep, not persistent)
  io.setC1DI(lh, "do_capsnow", kELMSetLH_DoCapsnow);

  // Column 1D water-balance diagnostics (reset each timestep)
  io.setC1D(lh, "begwb",                   kELMSetLH_Begwb);
  io.setC1D(lh, "h2osoi_liq_depth_intg",   kELMSetLH_H2osoiLiqDepthIntg);
  io.setC1D(lh, "h2osoi_ice_depth_intg",   kELMSetLH_H2osoiIceDepthIntg);

  // Replay-mode overrides (computed outside lake kernels in full ELM)
  io.setC2D(lh, "snw_rds", NLEVSNO, kELMSetLH_SnwRds);

  // imelt: 2D int via double binary → int conversion
  {
    auto it = lh.find("imelt");
    if (it != lh.end()) {
      int d2 = it->second->n2;
      std::vector<int> imelt_cm(c.lakeNC * NLEVTOT);
      for (int i = 0; i < c.lakeNC; ++i) {
        int fi = c.lakeColIdx[i];
        for (int j = 0; j < NLEVTOT; ++j)
          imelt_cm[j * c.lakeNC + i] = static_cast<int>(it->second->data2d[fi * d2 + j]);
      }
      int sz[2] = {c.lakeNC, NLEVTOT};
      kELMCall(kELMSetLH_Imelt(c.elm, imelt_cm.data(), sz, &c.ierr), &c.ierr);
    }
  }
}

// =================================================================
//  SHARED-KERNEL INITIALIZATION
// =================================================================

static void initSharedKernels(Ctx &c) {
  auto ts0 = c.reader->timesteps()[0];

  // ── SoilTemperature: discover non-urban columns ──
  {
    auto snap = c.reader->get_snapshots("soiltemp_therm", ts0);
    auto it = snap.find("lun_itype");
    if (it != snap.end()) {
      for (int i = 0; i < it->second->n1; ++i) {
        int lt = it->second->idata[i];
        if (lt == ISTSOIL || lt == ISTCROP || lt == ISTWET)
          c.stNonUrbanColIdx.push_back(i);
      }
    }
    c.stNC = static_cast<int>(c.stNonUrbanColIdx.size());
  }

  // ── SoilFluxes: full-domain dimensions ──
  {
    auto inp = c.reader->get_inputs("soilflx", ts0);
    if (!inp.empty()) {
      auto it = inp.find("snl");
      if (it != inp.end()) c.sfNC = it->second->n1;
      auto it2 = inp.find("sabg");
      if (it2 != inp.end()) c.sfNP = it2->second->n1;
      auto it3 = inp.find("urbpoi");
      if (it3 != inp.end()) c.sfNL = it3->second->n1;
      auto it4 = inp.find("nolakec");
      if (it4 != inp.end()) c.sfNFC = it4->second->n1;
      auto it5 = inp.find("nolakep");
      if (it5 != inp.end()) c.sfNFP = it5->second->n1;
    }
  }

  // ── SurfaceRunoffInfiltration ──
  {
    auto inp = c.reader->get_inputs("surfrun", ts0);
    if (!inp.empty()) {
      auto it = inp.find("wtfact");
      if (it != inp.end()) c.sriNC = it->second->n1;
      auto it2 = inp.find("fover");
      if (it2 != inp.end()) c.sriNG = it2->second->n1;
      auto it3 = inp.find("filter_hydrologyc");
      if (it3 != inp.end()) c.sriNFH = it3->second->n1;
      auto it4 = inp.find("filter_urbanc");
      if (it4 != inp.end()) c.sriNFU = it4->second->n1;
    }
  }

  // ── RootWaterUpdate ──
  {
    auto inp = c.reader->get_inputs("rootwu", ts0);
    if (!inp.empty()) {
      auto it = inp.find("qflx_tran_veg_col");
      if (it != inp.end()) c.rwuNC = it->second->n1;
      auto it2 = inp.find("qflx_tran_veg_patch");
      if (it2 != inp.end()) c.rwuNP = it2->second->n1;
      auto sri0 = c.reader->get_inputs("surfrun", ts0);
      auto it3 = sri0.find("filter_hydrologyc");
      if (it3 != sri0.end()) c.rwuNFC = it3->second->n1;
    }
  }

  // ── HydrologyDrainage ──
  {
    auto inp = c.reader->get_inputs("hydrodrain", ts0);
    if (!inp.empty()) {
      auto it = inp.find("ctype");
      if (it != inp.end()) c.hdNC = it->second->n1;
      auto it2 = inp.find("forc_rain");
      if (it2 != inp.end()) c.hdNT = it2->second->n1;
      auto it3 = inp.find("qflx_floodg");
      if (it3 != inp.end()) c.hdNG = it3->second->n1;
      auto it4 = inp.find("filter_nolakec");
      if (it4 != inp.end()) c.hdNFC = it4->second->n1;
    }
  }

  // ── Allocate shared metadata (filters, forcing, temporaries) ──
  {
    int numTopos = c.hdNT;
    int numGrid  = std::max(c.sriNG, c.hdNG);
    int numNLC   = std::max(c.sfNFC, c.hdNFC);
    int numNLP   = c.sfNFP;
    int numHC    = std::max(c.sriNFH, c.rwuNFC);
    kELMCall(kELMInitSharedMetadata(c.elm, numTopos, numGrid,
                                       numNLC, numNLP, numHC,
                                       DTIME, &c.ierr), &c.ierr);
  }

  // ── Static column metadata (set once from SRI colmeta + HD inputs) ──
  if (c.sriNC > 0) {
    auto cm = c.reader->get_snapshots("colmeta", ts0);
    std::vector<int> bi;
    auto itCT = cm.find("itype");
    auto itGC = cm.find("gridcell");
    auto itLT = cm.find("lunit_itype");
    if (itCT != cm.end())
      kELMCall(kELMSetColItype(c.elm, itCT->second->idata.data(), c.sriNC,
                                 &c.ierr), &c.ierr);
    if (itGC != cm.end()) {
      bi = itGC->second->idata;
      for (auto &x : bi) x -= 1;
      kELMCall(kELMSetColGridcell(c.elm, bi.data(), c.sriNC, &c.ierr),
                &c.ierr);
    }
    if (itLT != cm.end()) {
      std::vector<int> isSoil(c.sriNC, 0), isCrop(c.sriNC, 0);
      for (int i = 0; i < c.sriNC; ++i) {
        int lt = itLT->second->idata[i];
        if (lt == ISTSOIL) isSoil[i] = 1;
        if (lt == ISTCROP) isCrop[i] = 1;
      }
      kELMCall(kELMSetColIsSoil(c.elm, isSoil.data(), c.sriNC, &c.ierr),
          &c.ierr);
      kELMCall(kELMSetColIsCrop(c.elm, isCrop.data(), c.sriNC, &c.ierr),
          &c.ierr);
    }
  }

  if (c.hdNC > 0) {
    auto inp0 = c.reader->get_inputs("hydrodrain", ts0);
    std::vector<int> bi;
    auto set1DI = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      kELMCall(fn(c.elm, jt->second->idata.data(), jt->second->n1, &c.ierr),
                &c.ierr);
    };
    auto set1DI_0b = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      bi = jt->second->idata;
      for (auto &x : bi) x -= 1;
      kELMCall(fn(c.elm, bi.data(), jt->second->n1, &c.ierr), &c.ierr);
    };
    auto set2D_soil = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      int d2 = jt->second->n2;
      if (d2 > NLEVGRND) {
        int nsnow = d2 - NLEVGRND;
        int sz[2] = {jt->second->n1, NLEVGRND};
        auto cm = extractSoilColMajor(jt->second->data2d, jt->second->n1, d2,
                                      nsnow, NLEVGRND);
        kELMCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
      } else {
        int sz[2] = {jt->second->n1, d2};
        auto cm = toColMajor(jt->second->data2d, jt->second->n1, d2);
        kELMCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
      }
    };

    set1DI("ctype",       kELMSetColItype);
    set1DI("lun_itype",   kELMSetLunItype);
    set1DI("col_is_soil", kELMSetColIsSoil);
    set1DI("col_is_crop", kELMSetColIsCrop);
    set1DI("col_active",  kELMSetColActive);
    set1DI_0b("col_topounit", kELMSetColTopounit);
    set1DI_0b("col_gridcell", kELMSetColGridcell);
    set2D_soil("dz", kELMSetDzSoi);

    // Static filter (1-based → 0-based)
    {
      auto jt = inp0.find("filter_nolakec");
      if (jt != inp0.end()) {
        bi = jt->second->idata;
        for (auto &x : bi) x -= 1;
        kELMCall(kELMSetSharedFilterNolakec(c.elm, bi.data(), c.hdNFC,
                                                &c.ierr), &c.ierr);
      }
    }
  }
}
// =================================================================
//  MAIN
// =================================================================

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  int mpi_rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  kELMKokkosInitialize();

  if (argc < 2) {
    if (mpi_rank == 0)
      std::cerr << "Usage: " << argv[0] << " <elm_diagnostics.bin>\n";
    kELMKokkosFinalize();
    MPI_Finalize();
    return 1;
  }

  // -- Read binary + discover topology --
  kelm::DiagnosticReader reader(argv[1]);
  auto ts_all = reader.timesteps();

  Ctx c;
  c.reader = &reader;
  {
    auto nat = kelm::NaturalTopology::discover(reader, ts_all[0]);
    auto urb = kelm::UrbanTopology::discover(reader, ts_all[0]);
    c.nC = nat.numColumns;   c.nP = nat.numPatches;  c.nUL = urb.numLandunits;
    c.colIdx        = std::move(nat.colIdx);
    c.patchIdx      = std::move(nat.patchIdx);
    c.patchCol      = std::move(nat.patchColumn);
    c.fullColToNat  = std::move(nat.fullColToNat);
    c.urbLunIdx     = std::move(urb.lunIdx);
    c.urbColBySurf  = std::move(urb.colBySurf);
    c.urbPatchBySurf = std::move(urb.patchBySurf);
    c.lunRepPatch.resize(c.nUL);
    for (int l = 0; l < c.nUL; ++l)
      c.lunRepPatch[l] = c.urbPatchBySurf[l * kelm::NUM_URBAN_SURF + kelm::SURF_ROOF];
  }

  // Discover lake topology (may be absent in non-lake binaries)
  {
    auto lake = kelm::LakeTopology::discover(reader, ts_all[0]);
    c.lakeNC = lake.numColumns;   c.lakeNP = lake.numPatches;
    c.lakeNT = lake.numTopounits; c.lakeNG = lake.numGridcells;
    c.lakeColIdx    = std::move(lake.colIdx);
    c.lakePatchIdx  = std::move(lake.patchIdx);
    c.lakeTopoIdx   = std::move(lake.topoIdx);
    c.lakeGCIdx     = std::move(lake.gcIdx);
    c.lakePatchCol  = std::move(lake.patchColumn);
    c.lakePatchTopo = std::move(lake.patchTopo);
    c.lakeColGC     = std::move(lake.colGridcell);
  }

  // -- Create model --
  kELMCall(kELMCreate(c.nC, c.nP, c.nUL, &c.elm, &c.ierr), &c.ierr);
  kELMCall(kELMSetPatchColumn(c.elm, c.patchCol.data(), c.nP, &c.ierr),
            &c.ierr);
  c.initIO();
  if (c.lakeNC > 0) c.initLakeIO();

  if (mpi_rank == 0)
    std::cout << "kELM driver: " << c.nC << " natural cols, "
              << c.nP << " patches, " << c.nUL << " urban LUs, "
              << c.lakeNC << " lake cols, "
              << reader.num_timesteps() << " timesteps\n";

  setupInitialState(c);
  initSharedKernels(c);
  if (c.lakeNC > 0) {
    initLakeKernels(c);
    setupLakeInitialState(c);
  }

  if (mpi_rank == 0)
    std::cout << "  Shared: ST=" << c.stNC << " SF=" << c.sfNC
              << "/" << c.sfNP << " SRI=" << c.sriNC
              << " RWU=" << c.rwuNC << "/" << c.rwuNP
              << " HD=" << c.hdNC << "\n";

  // -- Timestep loop --
  for (int ts : ts_all) {
    setAtmosphericForcing(c, ts);

    // Persistent phases (shared natural column/patch state)
    kELMCall(kELMComputeSurfaceRadiation(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeUrbanRadiation(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeCanopyHydrology(c.elm, DTIME, &c.ierr), &c.ierr);
    kELMCall(kELMComputeCanopySunShadeFractions(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeCanopyTemperature(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeBareGroundFluxes(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeCanopyFluxes(c.elm, DTIME, &c.ierr), &c.ierr);
    kELMCall(kELMComputeUrbanFluxes(c.elm, &c.ierr), &c.ierr);

    // Lake phases (persistent state; only forcing + geometry set per timestep)
    if (c.lakeNC > 0) {
      setLakeFluxInputs(c, ts);
      kELMCall(kELMComputeLakeFluxes(c.elm, &c.ierr), &c.ierr);

      kELMCall(kELMComputeLakeTemperature(c.elm, &c.ierr), &c.ierr);
    }

    // Shared-kernel phases (read from persistent state written above)
    kELMCall(kELMComputeSoilTemperatureNatural(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeSoilFluxesNatural(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeSurfaceRunoffInfiltration(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeRootWaterUpdateNatural(c.elm, &c.ierr), &c.ierr);
    kELMCall(kELMComputeHydrologyDrainageNatural(c.elm, &c.ierr), &c.ierr);

    // Lake hydrology (after HydrologyDrainage, per ELM driver ordering)
    if (c.lakeNC > 0) {
      setLakeHydroInputs(c, ts);
      kELMCall(kELMComputeLakeHydrology(c.elm, &c.ierr), &c.ierr);
    }

    if (mpi_rank == 0 && (ts == ts_all.front() || ts == ts_all.back()))
      std::cout << "  Timestep " << ts << " complete\n";
  }

  // -- Cleanup --
  kELMCall(kELMDestroy(&c.elm, &c.ierr), &c.ierr);
  kELMKokkosFinalize();
  MPI_Finalize();
  if (mpi_rank == 0) std::cout << "Done (" << ts_all.size() << " timesteps)\n";
  return 0;
}
