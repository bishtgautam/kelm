/// @file driver.cpp
/// ELMxx production driver â reads atmospheric forcing from an ELM
/// diagnostic binary and runs the full physics sequence per timestep.
///
/// Architecture:
///   setupInitialState()     â one-time properties, state, upstream data
///   setAtmosphericForcing() â per-timestep atmospheric forcing only
///   main()                  â clean timestep loop calling all physics
///
/// Usage:  mpirun -n 1 elmxx_driver /path/to/elm_diagnostics.bin

#include "utils/DiagnosticReader.h"
#include "main/Topology.h"
#include <ELMxx.h>
#include <ELMxxMacros.h>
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

using InputMap = std::map<std::string, const elmxx::DiagRecord *>;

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
  ELMxxType elm;
  ELMxxErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx;
  int nC, nP;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  NatIO(ELMxxType e, ELMxxErrorCode &err,
        const std::vector<int> &ci, const std::vector<int> &pi,
        int nc, int np)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), nC(nc), nP(np) {}

  template <typename Fn> void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    ELMxxCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, patchIdx, bi);
    ELMxxCall(fn(elm, bi.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
};

// ── LakeIO: lake-subset setter helper ────────────────────────────────────

struct LakeIO {
  ELMxxType elm;
  ELMxxErrorCode &ierr;
  const std::vector<int> &colIdx, &patchIdx, &topoIdx, &gcIdx;
  int nC, nP, nT, nG;
  std::vector<double> b1, b2;
  std::vector<int> bi;

  LakeIO(ELMxxType e, ELMxxErrorCode &err,
         const std::vector<int> &ci, const std::vector<int> &pi,
         const std::vector<int> &ti, const std::vector<int> &gi,
         int nc, int np, int nt, int ng)
      : elm(e), ierr(err), colIdx(ci), patchIdx(pi), topoIdx(ti), gcIdx(gi),
        nC(nc), nP(np), nT(nt), nG(ng) {}

  template <typename Fn> void setC1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, colIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC1DI(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extractInt1D(it->second->idata, colIdx, bi);
    ELMxxCall(fn(elm, bi.data(), nC, &ierr), &ierr);
  }
  template <typename Fn> void setC2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, colIdx, it->second->n1, d2, b2);
    int sz[2] = {nC, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setP1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, patchIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nP, &ierr), &ierr);
  }
  template <typename Fn> void setP2D(const InputMap &m, const char *v, int d2, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract2D(it->second->data2d, patchIdx, it->second->n1, d2, b2);
    int sz[2] = {nP, d2};
    ELMxxCall(fn(elm, b2.data(), sz, &ierr), &ierr);
  }
  template <typename Fn> void setT1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, topoIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nT, &ierr), &ierr);
  }
  template <typename Fn> void setG1D(const InputMap &m, const char *v, Fn fn) {
    auto it = m.find(v); if (it == m.end()) return;
    extract1D(it->second->data1d, gcIdx, b1);
    ELMxxCall(fn(elm, b1.data(), nG, &ierr), &ierr);
  }
};

// -- Driver context -------------------------------------------------------

struct Ctx {
  ELMxxType elm = nullptr;
  ELMxxErrorCode ierr{};
  elmxx::DiagnosticReader *reader = nullptr;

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
      ELMxxCall(ELMxxSetZ0mrPft(c.elm, it0->second->data1d.data(),
                it0->second->n1, &c.ierr), &c.ierr);
    if (it1 != ct.end())
      ELMxxCall(ELMxxSetDisplarPft(c.elm, it1->second->data1d.data(),
                it1->second->n1, &c.ierr), &c.ierr);
  }

  // -- Soil properties --
  io.setC1D (ct, "smpmin",      ELMxxSetSmpmin);
  io.setC1D (ch, "micro_sigma", ELMxxSetMicroSigma);
  io.setC2D (ct, "watsat", NLEVSOI, ELMxxSetWatsat);
  io.setC2D (ct, "watfc",  NLEVSOI, ELMxxSetWatfc);
  io.setC2D (ct, "sucsat", NLEVSOI, ELMxxSetSucsat);
  io.setC2D (ct, "bsw",    NLEVSOI, ELMxxSetBsw);
  io.setC2D (ct, "dz",     NLEVTOT, ELMxxSetDz);

  // -- Vegetation properties --
  io.setP1D (ch, "dewmx",       ELMxxSetDewmx);
  io.setP1D (ch, "wtcol",       ELMxxSetWtcol);
  io.setP1DI(ch, "patch_itype", ELMxxSetPatchItype);
  io.setP1D (ct, "htop",        ELMxxSetHtop);
  io.setP1D (cf, "dleaf_patch", ELMxxSetDleaf);

  // -- Initial snow/water state --
  io.setC1DI(ch, "snl",        ELMxxSetSnl);
  io.setC1D (ch, "snow_depth", ELMxxSetSnowDepth);
  io.setC1D (ch, "frac_sno",   ELMxxSetFracSno);
  io.setC1D (ch, "h2osno",     ELMxxSetH2osno);
  io.setC1D (ch, "int_snow",   ELMxxSetIntSnow);
  io.setC1D (ch, "h2osfc",     ELMxxSetH2osfc);
  io.setC1D (ch, "t_grnd",     ELMxxSetTGrnd);
  io.setC1D (ct, "t_h2osfc",   ELMxxSetTH2osfc);
  io.setC2D (ct, "t_soisno",    NLEVTOT, ELMxxSetTSoisno);
  io.setC2D (ct, "h2osoi_liq",  NLEVTOT, ELMxxSetH2osoiLiq);
  io.setC2D (ct, "h2osoi_ice",  NLEVTOT, ELMxxSetH2osoiIce);

  // -- Initial vegetation state --
  io.setP1D (ch, "h2ocan", ELMxxSetH2ocan);
  io.setP1D (cf, "t_veg",  ELMxxSetTVeg);
  io.setP1D (cf, "btran",  ELMxxSetBtran);

  // -- Canopy state from unported phases (Phenology, SnowMelt) --
  io.setP1D (ch, "elai",           ELMxxSetElai);
  io.setP1D (ch, "esai",           ELMxxSetEsai);
  io.setP1DI(ch, "frac_veg_nosno", ELMxxSetFracVegNosno);
  io.setC1D (ch, "n_melt",         ELMxxSetNMelt);
  io.setC1D (ch, "qflx_snow_melt", ELMxxSetQflxSnowMelt);
  io.setC1DI(ch, "do_capsnow",     ELMxxSetDoCapsnow);

  // -- Radiation state from unported phases (SNICAR, SurfaceAlbedo) --
  io.setC2D (sr, "albgrd",     NUMRAD, ELMxxSetAlbgrd);
  io.setC2D (sr, "albgri",     NUMRAD, ELMxxSetAlbgri);
  io.setC2D (sr, "albsod",     NUMRAD, ELMxxSetAlbsod);
  io.setC2D (sr, "albsoi",     NUMRAD, ELMxxSetAlbsoi);
  io.setC2D (sr, "albsnd_hst", NUMRAD, ELMxxSetAlbsndHst);
  io.setC2D (sr, "albsni_hst", NUMRAD, ELMxxSetAlbsniHst);
  io.setC2D (sr, "flx_absdv",  NLYR,   ELMxxSetFlxAbsdv);
  io.setC2D (sr, "flx_absdn",  NLYR,   ELMxxSetFlxAbsdn);
  io.setC2D (sr, "flx_absiv",  NLYR,   ELMxxSetFlxAbsiv);
  io.setC2D (sr, "flx_absin",  NLYR,   ELMxxSetFlxAbsin);
  io.setP2D (sr, "albd",  NUMRAD, ELMxxSetAlbd);
  io.setP2D (sr, "albi",  NUMRAD, ELMxxSetAlbi);
  io.setP2D (sr, "fabd",  NUMRAD, ELMxxSetFabd);
  io.setP2D (sr, "fabi",  NUMRAD, ELMxxSetFabi);
  io.setP2D (sr, "ftdd",  NUMRAD, ELMxxSetFtdd);
  io.setP2D (sr, "ftid",  NUMRAD, ELMxxSetFtid);
  io.setP2D (sr, "ftii",  NUMRAD, ELMxxSetFtii);
  io.setP1D (sr, "fsun",  ELMxxSetFsun);

  // -- Sun/shade fractions from unported SurfaceAlbedo --
  io.setP1D (ss, "tlai_z",     ELMxxSetTlaiZ);
  io.setP1DI(ss, "nrad",       ELMxxSetNrad);
  io.setP1D (ss, "fsun_z",     ELMxxSetFsunZ);
  io.setP1D (ss, "fabd_sun_z", ELMxxSetFabdSunZ);
  io.setP1D (ss, "fabd_sha_z", ELMxxSetFabdShaZ);
  io.setP1D (ss, "fabi_sun_z", ELMxxSetFabiSunZ);
  io.setP1D (ss, "fabi_sha_z", ELMxxSetFabiShaZ);

  // -- Stomatal resistance from unported Photosynthesis --
  {
    auto cfiter = c.reader->get_snapshots("canflx_iter", ts0);
    auto itRS = cfiter.find("rssun");
    if (itRS != cfiter.end()) {
      extract2D(itRS->second->data2d, c.patchIdx,
                itRS->second->n1, ITMAX, io.b2);
      int sz[2] = {c.nP, ITMAX};
      ELMxxCall(ELMxxSetRssunIter(c.elm, io.b2.data(), sz, &c.ierr), &c.ierr);
    }
    auto itSH = cfiter.find("rssha");
    if (itSH != cfiter.end()) {
      extract2D(itSH->second->data2d, c.patchIdx,
                itSH->second->n1, ITMAX, io.b2);
      int sz[2] = {c.nP, ITMAX};
      ELMxxCall(ELMxxSetRsshaIter(c.elm, io.b2.data(), sz, &c.ierr), &c.ierr);
    }
  }

  // -- Urban geometry + initial state --
  if (c.nUL > 0) {
    std::vector<double> ubuf;

    auto setLun1D = [&](const char *var, auto fn, const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      extract1D(it->second->data1d, c.urbLunIdx, ubuf);
      ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
    };
    auto setLun2D = [&](const char *var, int d2, auto fn,
                        const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      std::vector<double> buf2d;
      extract2D(it->second->data2d, c.urbLunIdx, it->second->n1, d2, buf2d);
      int sz[2] = {c.nUL, d2};
      ELMxxCall(fn(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    };
    auto setColToSurf1D = [&](const char *var, int si, auto fn,
                              const InputMap &src) {
      auto it = src.find(var); if (it == src.end()) return;
      ubuf.resize(c.nUL);
      for (int l = 0; l < c.nUL; ++l)
        ubuf[l] = it->second->data1d[c.urbColBySurf[l * elmxx::NUM_URBAN_SURF + si]];
      ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
    };

    // UrbanRadiation geometry
    setLun1D("canyon_hwr",   ELMxxSetUrbanCanyonHWR,   ur);
    setLun1D("wtroad_perv",  ELMxxSetUrbanWtRoadPerv,  ur);
    setLun1D("vf_sr",        ELMxxSetUrbanViewFactorSR, ur);
    setLun1D("vf_sw",        ELMxxSetUrbanViewFactorSW, ur);
    setLun1D("vf_wr",        ELMxxSetUrbanViewFactorWR, ur);
    setLun1D("vf_rw",        ELMxxSetUrbanViewFactorRW, ur);
    setLun1D("vf_ww",        ELMxxSetUrbanViewFactorWW, ur);
    setLun1D("em_roof",      ELMxxSetUrbanEmissivityRoof,    ur);
    setLun1D("em_wall",      ELMxxSetUrbanEmissivityWall,    ur);
    setLun1D("em_improad",   ELMxxSetUrbanEmissivityImpRoad, ur);
    setLun1D("em_perroad",   ELMxxSetUrbanEmissivityPerRoad, ur);

    // UrbanFluxes geometry
    setLun1D("z_0_town",       ELMxxSetUrbanZ0Town,        uf);
    setLun1D("z_d_town",       ELMxxSetUrbanZDTown,        uf);
    setLun1D("ht_roof",        ELMxxSetUrbanHtRoof,        uf);
    setLun1D("wtlunit_roof",   ELMxxSetUrbanWtRoof,        uf);
    setLun1D("wind_hgt_canyon", ELMxxSetUrbanWindHgtCanyon, uf);

    // Initial canyon air state
    setLun1D("taf", ELMxxSetUrbanTaf, uf);
    setLun1D("qaf", ELMxxSetUrbanQaf, uf);

    // Per-surface ground temperature + snow fraction
    setColToSurf1D("t_grnd", elmxx::SURF_ROOF,      ELMxxSetUrbanTempRoof,      ur);
    setColToSurf1D("t_grnd", elmxx::SURF_SUNWALL,   ELMxxSetUrbanTempSunWall,   ur);
    setColToSurf1D("t_grnd", elmxx::SURF_SHADEWALL, ELMxxSetUrbanTempShadeWall, ur);
    setColToSurf1D("t_grnd", elmxx::SURF_IMPROAD,   ELMxxSetUrbanTempImpRoad,   ur);
    setColToSurf1D("t_grnd", elmxx::SURF_PERROAD,   ELMxxSetUrbanTempPerRoad,   ur);
    setColToSurf1D("frac_sno", elmxx::SURF_ROOF,    ELMxxSetUrbanFracSnoRoof,    ur);
    setColToSurf1D("frac_sno", elmxx::SURF_IMPROAD, ELMxxSetUrbanFracSnoImpRoad, ur);
    setColToSurf1D("frac_sno", elmxx::SURF_PERROAD, ELMxxSetUrbanFracSnoPerRoad, ur);

    // Absorbed solar from unported UrbanAlbedo
    setLun2D("sabs_roof_dir",      NUMRAD, ELMxxSetUrbanSabsDirRoof,      ur);
    setLun2D("sabs_roof_dif",      NUMRAD, ELMxxSetUrbanSabsDifRoof,      ur);
    setLun2D("sabs_sunwall_dir",   NUMRAD, ELMxxSetUrbanSabsDirSunWall,   ur);
    setLun2D("sabs_sunwall_dif",   NUMRAD, ELMxxSetUrbanSabsDifSunWall,   ur);
    setLun2D("sabs_shadewall_dir", NUMRAD, ELMxxSetUrbanSabsDirShadeWall, ur);
    setLun2D("sabs_shadewall_dif", NUMRAD, ELMxxSetUrbanSabsDifShadeWall, ur);
    setLun2D("sabs_improad_dir",   NUMRAD, ELMxxSetUrbanSabsDirImpRoad,   ur);
    setLun2D("sabs_improad_dif",   NUMRAD, ELMxxSetUrbanSabsDifImpRoad,   ur);
    setLun2D("sabs_perroad_dir",   NUMRAD, ELMxxSetUrbanSabsDirPerRoad,   ur);
    setLun2D("sabs_perroad_dif",   NUMRAD, ELMxxSetUrbanSabsDifPerRoad,   ur);

    // Wet fractions from unported surface water calculation
    auto itSD  = uf.find("snow_depth");
    auto itLiq = uf.find("h2osoi_liq1");
    auto itIce = uf.find("h2osoi_ice1");
    if (itSD != uf.end() && itLiq != uf.end() && itIce != uf.end()) {
      auto fwet = [&](int si, auto fn) {
        ubuf.resize(c.nUL);
        for (int l = 0; l < c.nUL; ++l) {
          int ci = c.urbColBySurf[l * elmxx::NUM_URBAN_SURF + si];
          double sd  = itSD->second->data1d[ci];
          double h2o = itLiq->second->data1d[ci] + itIce->second->data1d[ci];
          if (sd > 0.0)
            ubuf[l] = std::min(sd / 0.05, 1.0);
          else
            ubuf[l] = std::min(std::pow(std::max(0.0, h2o), 2.0/3.0) /
                               std::pow(PONDMX_URBAN, 2.0/3.0), 1.0);
        }
        ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      fwet(elmxx::SURF_ROOF,    ELMxxSetUrbanFwetRoof);
      fwet(elmxx::SURF_IMPROAD, ELMxxSetUrbanFwetImproad);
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
    io.setP2D(sr, "forc_solad", NUMRAD, ELMxxSetForcSolad);
    io.setP2D(sr, "forc_solai", NUMRAD, ELMxxSetForcSolai);
  }

  // -- Temperature + precipitation (column-level, topo-adjusted) --
  {
    auto ch = c.reader->get_inputs("canhydro", ts);
    io.setC1D(ch, "forc_t_topo", ELMxxSetForcTCol);
    auto scatterC2P = [&](const char *var, auto fn) {
      auto it = ch.find(var); if (it == ch.end()) return;
      io.b1.resize(c.nP);
      for (int i = 0; i < c.nP; ++i)
        io.b1[i] = it->second->data1d[c.colIdx[c.patchCol[i]]];
      ELMxxCall(fn(c.elm, io.b1.data(), c.nP, &c.ierr), &c.ierr);
    };
    scatterC2P("forc_rain_topo", ELMxxSetForcRain);
    scatterC2P("forc_snow_topo", ELMxxSetForcSnow);
    scatterC2P("forc_t_topo",    ELMxxSetForcT);
  }

  // -- Pressure, humidity, potential temperature (topounit -> column) --
  {
    auto ct = c.reader->get_inputs("cantemp", ts);
    auto scatterT2C = [&](const char *v, auto fn) {
      auto it = ct.find(v); if (it == ct.end()) return;
      io.b1.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        io.b1[i] = it->second->data1d[c.colTopo[i]];
      ELMxxCall(fn(c.elm, io.b1.data(), c.nC, &c.ierr), &c.ierr);
    };
    scatterT2C("forc_pbot", ELMxxSetForcPbotCol);
    scatterT2C("forc_q",    ELMxxSetForcQCol);
    scatterT2C("forc_th",   ELMxxSetForcThCol);

    // Forcing height (topounit -> patch)
    {
      auto it = ct.find("forc_hgt");
      if (it != ct.end()) {
        io.b1.resize(c.nP);
        for (int i = 0; i < c.nP; ++i)
          io.b1[i] = it->second->data1d[c.patchTopo[i]];
        ELMxxCall(ELMxxSetForcHgtPatch(c.elm, io.b1.data(), c.nP, &c.ierr),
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
      ELMxxCall(fn(c.elm, io.b1.data(), c.nC, &c.ierr), &c.ierr);
    };
    scatterT2C("forc_u",   ELMxxSetForcUCol);
    scatterT2C("forc_v",   ELMxxSetForcVCol);
    scatterT2C("forc_rho", ELMxxSetForcRhoCol);
    scatterT2C("ugust",    ELMxxSetUgustCol);
  }

  // -- Longwave radiation (gridcell -> column broadcast) --
  {
    auto cf = c.reader->get_inputs("canflx", ts);
    auto it = cf.find("forc_lwrad");
    if (it != cf.end()) {
      io.b1.resize(c.nC);
      for (int i = 0; i < c.nC; ++i)
        io.b1[i] = it->second->data1d[c.colGC[i]];
      ELMxxCall(ELMxxSetForcLwradCol(c.elm, io.b1.data(), c.nC, &c.ierr),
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
        ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      gcBcast("forc_t",    ELMxxSetUrbanForcT);
      gcBcast("forc_th",   ELMxxSetUrbanForcTh);
      gcBcast("forc_q",    ELMxxSetUrbanForcQ);
      gcBcast("forc_pbot", ELMxxSetUrbanForcPbot);
      gcBcast("forc_rho",  ELMxxSetUrbanForcRho);
      gcBcast("forc_u",    ELMxxSetUrbanForcU);
      gcBcast("forc_v",    ELMxxSetUrbanForcV);

      // Forcing heights (from roof representative patch)
      auto setHgt = [&](const char *v, auto fn) {
        auto it = uf.find(v); if (it == uf.end()) return;
        ubuf.resize(c.nUL);
        for (int l = 0; l < c.nUL; ++l)
          ubuf[l] = it->second->data1d[c.lunRepPatch[l]];
        ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      setHgt("forc_hgt_u_patch", ELMxxSetUrbanForcHgtU);
      setHgt("forc_hgt_t_patch", ELMxxSetUrbanForcHgtT);
    }

    // Solar + longwave (from urbanrad, via roof representative patch)
    auto ur = c.reader->get_inputs("urbanrad", ts);
    if (!ur.empty()) {
      auto setPL1D = [&](const char *var, auto fn) {
        auto it = ur.find(var); if (it == ur.end()) return;
        extract1D(it->second->data1d, c.lunRepPatch, ubuf);
        ELMxxCall(fn(c.elm, ubuf.data(), c.nUL, &c.ierr), &c.ierr);
      };
      auto setPL2D = [&](const char *var, int d2, auto fn) {
        auto it = ur.find(var); if (it == ur.end()) return;
        extract2D(it->second->data2d, c.lunRepPatch, it->second->n1, d2, ubuf2d);
        int sz[2] = {c.nUL, d2};
        ELMxxCall(fn(c.elm, ubuf2d.data(), sz, &c.ierr), &c.ierr);
      };
      setPL1D("forc_lwrad", ELMxxSetUrbanForcLwDown);
      setPL2D("forc_solad", NUMRAD, ELMxxSetUrbanForcSolad);
      setPL2D("forc_solai", NUMRAD, ELMxxSetUrbanForcSolai);
    }
  }

  // -- Lake atmospheric forcing --
  if (c.lakeNC > 0) {
    auto lf  = c.reader->get_inputs("lakeflux",  ts);
    auto lt  = c.reader->get_inputs("laketemp",  ts);
    auto lh  = c.reader->get_inputs("lakehydro", ts);
    auto &lio = *c.lakeIO;

    // LakeFluxes: topo atmospheric forcing
    lio.setT1D(lf, "forc_t",     ELMxxSetLF_ForcT);
    lio.setT1D(lf, "forc_th",    ELMxxSetLF_ForcTh);
    lio.setT1D(lf, "forc_q",     ELMxxSetLF_ForcQ);
    lio.setT1D(lf, "forc_pbot",  ELMxxSetLF_ForcPbot);
    lio.setT1D(lf, "forc_rho",   ELMxxSetLF_ForcRho);
    lio.setT1D(lf, "forc_u",     ELMxxSetLF_ForcU);
    lio.setT1D(lf, "forc_v",     ELMxxSetLF_ForcV);
    lio.setT1D(lf, "forc_lwrad", ELMxxSetLF_ForcLwrad);
    lio.setT1D(lf, "forc_rain",  ELMxxSetLF_ForcRain);
    lio.setT1D(lf, "forc_snow",  ELMxxSetLF_ForcSnow);

    // LakeFluxes: gridcell
    lio.setG1D(lf, "lat", ELMxxSetLF_Lat);

    // LakeFluxes: patch-level radiation + forcing heights
    lio.setP1D(lf, "sabg",             ELMxxSetLF_Sabg);
    lio.setP1D(lf, "forc_hgt_u_patch", ELMxxSetLF_ForcHgtUPatch);
    lio.setP1D(lf, "forc_hgt_t_patch", ELMxxSetLF_ForcHgtTPatch);
    lio.setP1D(lf, "forc_hgt_q_patch", ELMxxSetLF_ForcHgtQPatch);
    lio.setP1D(lf, "fsds_nir_d",       ELMxxSetLF_FsdsNirD);
    lio.setP1D(lf, "fsds_nir_i",       ELMxxSetLF_FsdsNirI);
    lio.setP1D(lf, "fsr_nir_d",        ELMxxSetLF_FsrNirD);
    lio.setP1D(lf, "fsr_nir_i",        ELMxxSetLF_FsrNirI);
    lio.setP2D(lf, "sabg_lyr", NLYR,   ELMxxSetLF_SabgLyr);

    // LakeTemperature: patch-level radiation
    lio.setP1D(lt, "sabg",       ELMxxSetLT_Sabg);
    lio.setP1D(lt, "fsds_nir_d", ELMxxSetLT_FsdsNirD);
    lio.setP1D(lt, "fsds_nir_i", ELMxxSetLT_FsdsNirI);
    lio.setP1D(lt, "fsr_nir_d",  ELMxxSetLT_FsrNirD);
    lio.setP1D(lt, "fsr_nir_i",  ELMxxSetLT_FsrNirI);
    lio.setP2D(lt, "sabg_lyr", NLYR, ELMxxSetLT_SabgLyr);

    // LakeHydrology: topo forcing + gridcell flood
    lio.setT1D(lh, "forc_rain",   ELMxxSetLH_ForcRain);
    lio.setT1D(lh, "forc_snow",   ELMxxSetLH_ForcSnow);
    lio.setT1D(lh, "forc_t",      ELMxxSetLH_ForcT);
    lio.setG1D(lh, "qflx_floodg", ELMxxSetLH_QflxFloodg);
  }
}

// =================================================================
//  LAKE KERNEL INITIALIZATION + PER-TIMESTEP SETTERS
// =================================================================

/// One-time lake kernel init: allocates internal data, sets mappings
/// and static properties, then allocates persistent lake state.
static void initLakeKernels(Ctx &c) {
  // Init all three lake phases
  ELMxxCall(ELMxxInitLF(c.elm, c.lakeNC, c.lakeNP, c.lakeNT, c.lakeNG, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxInitLT(c.elm, c.lakeNC, c.lakeNP, DTIME, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxInitLH(c.elm, c.lakeNC, c.lakeNP, c.lakeNT, c.lakeNG, DTIME, &c.ierr), &c.ierr);

  // Set dense mappings
  ELMxxCall(ELMxxSetLF_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLF_PatchTopounit(c.elm, c.lakePatchTopo.data(), c.lakeNP, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLF_ColGridcell(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLT_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLH_PatchColumn(c.elm, c.lakePatchCol.data(), c.lakeNP, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLH_PatchTopounit(c.elm, c.lakePatchTopo.data(), c.lakeNP, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLH_ColTopounit(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetLH_ColGridcell(c.elm, c.lakeColGC.data(), c.lakeNC, &c.ierr), &c.ierr);

  // Allocate persistent lake state and wire Views once
  ELMxxCall(ELMxxAllocateLakeState(c.elm, c.lakeNC, c.lakeNP, &c.ierr), &c.ierr);
}

/// Set initial lake prognostic state from binary at t=0.
/// Called once after initLakeKernels.  Reads snl, t_grnd, h2osno,
/// snow_depth, t_lake, t_soisno, h2osoi_liq/ice, and lake_icefrac.
/// All fields write into lakeState Views via the existing setters
/// because ELMxxAllocateLakeState has already wired them.
static void setupLakeInitialState(Ctx &c) {
  auto ts0  = c.reader->timesteps()[0];
  auto lf   = c.reader->get_inputs("lakeflux",  ts0);
  auto lt   = c.reader->get_inputs("laketemp",  ts0);
  auto lh   = c.reader->get_inputs("lakehydro", ts0);
  auto &io  = *c.lakeIO;

  // Prognostic column 1D state
  io.setC1DI(lf, "snl",         ELMxxSetLF_Snl);
  io.setC1D (lf, "t_grnd",      ELMxxSetLF_TGrndIn);
  io.setC1D (lf, "savedtke1",   ELMxxSetLF_Savedtke1);
  io.setC1D (lf, "ust_lake",    ELMxxSetLF_UstLakeIn);

  // Prognostic column 2D state
  io.setC2D(lf, "t_lake",      NLEVLAK, ELMxxSetLF_TLake);
  io.setC2D(lf, "t_soisno",    NLEVTOT, ELMxxSetLF_TSoisno);
  io.setC2D(lf, "h2osoi_liq",  NLEVTOT, ELMxxSetLF_H2osoiLiq);
  io.setC2D(lf, "h2osoi_ice",  NLEVTOT, ELMxxSetLF_H2osoiIce);

  // Additional prognostic state from laketemp binary
  io.setC1D(lt, "h2osno",       ELMxxSetLT_H2osnoIn);
  io.setC1D(lt, "snow_depth",   ELMxxSetLT_SnowDepthIn);
  io.setC2D(lt, "lake_icefrac", NLEVLAK, ELMxxSetLT_LakeIcefracIn);
  // frac_iceold is left zero; LakeTemperature computes it on the first timestep.

  // Static column geometry (LakeFluxes)
  io.setC1D(lf, "lakedepth", ELMxxSetLF_Lakedepth);
  io.setC1D(lf, "lakefetch", ELMxxSetLF_Lakefetch);
  io.setC2D(lf, "dz",        NLEVTOT, ELMxxSetLF_Dz);
  io.setC2D(lf, "dz_lake",   NLEVLAK, ELMxxSetLF_DzLake);

  // Static column geometry + soil properties (LakeTemperature)
  io.setC1D(lt, "lakedepth", ELMxxSetLT_Lakedepth);
  io.setC1D(lt, "etal",      ELMxxSetLT_Etal);
  io.setC2D(lt, "dz_lake",   NLEVLAK, ELMxxSetLT_DzLake);
  io.setC2D(lt, "z_lake",    NLEVLAK, ELMxxSetLT_ZLake);
  io.setC2D(lt, "dz",        NLEVTOT, ELMxxSetLT_Dz);
  io.setC2D(lt, "z",         NLEVTOT, ELMxxSetLT_Z);
  io.setC2D(lt, "zi",        NLEVTOT, ELMxxSetLT_Zi);
  io.setC2D(lt, "watsat",    NLEVGRND, ELMxxSetLT_Watsat);
  io.setC2D(lt, "tksatu",    NLEVGRND, ELMxxSetLT_Tksatu);
  io.setC2D(lt, "tkmg",      NLEVGRND, ELMxxSetLT_Tkmg);
  io.setC2D(lt, "tkdry",     NLEVGRND, ELMxxSetLT_Tkdry);
  io.setC2D(lt, "csol",      NLEVGRND, ELMxxSetLT_Csol);

  // Static column geometry (LakeHydrology)
  io.setC2D(lh, "dz",      NLEVTOT,     ELMxxSetLH_Dz);
  io.setC2D(lh, "z",       NLEVTOT,     ELMxxSetLH_Z);
  io.setC2D(lh, "zi",      NLEVTOT + 1, ELMxxSetLH_Zi);
  io.setC2D(lh, "watsat",  NLEVGRND,    ELMxxSetLH_Watsat);
  io.setC2D(lh, "dz_lake", NLEVLAK,     ELMxxSetLH_DzLake);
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
  io.setC1D(lf, "z0mg_col",  ELMxxSetLF_Z0mgColIn);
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
  io.setC1DI(lh, "do_capsnow", ELMxxSetLH_DoCapsnow);

  // Column 1D water-balance diagnostics (reset each timestep)
  io.setC1D(lh, "begwb",                   ELMxxSetLH_Begwb);
  io.setC1D(lh, "h2osoi_liq_depth_intg",   ELMxxSetLH_H2osoiLiqDepthIntg);
  io.setC1D(lh, "h2osoi_ice_depth_intg",   ELMxxSetLH_H2osoiIceDepthIntg);

  // Replay-mode overrides (computed outside lake kernels in full ELM)
  io.setC2D(lh, "snw_rds", NLEVSNO, ELMxxSetLH_SnwRds);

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
      ELMxxCall(ELMxxSetLH_Imelt(c.elm, imelt_cm.data(), sz, &c.ierr), &c.ierr);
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
    int numUC    = c.sriNFU;
    ELMxxCall(ELMxxInitSharedMetadata(c.elm, numTopos, numGrid,
                                       numNLC, numNLP, numHC, numUC,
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
      ELMxxCall(ELMxxSetColItype(c.elm, itCT->second->idata.data(), c.sriNC,
                                 &c.ierr), &c.ierr);
    if (itGC != cm.end()) {
      bi = itGC->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetColGridcell(c.elm, bi.data(), c.sriNC, &c.ierr),
                &c.ierr);
    }
    if (itLT != cm.end()) {
      std::vector<int> isSoil(c.sriNC, 0), isCrop(c.sriNC, 0);
      for (int i = 0; i < c.sriNC; ++i) {
        int lt = itLT->second->idata[i];
        if (lt == ISTSOIL) isSoil[i] = 1;
        if (lt == ISTCROP) isCrop[i] = 1;
      }
      ELMxxCall(ELMxxSetColIsSoil(c.elm, isSoil.data(), c.sriNC, &c.ierr),
          &c.ierr);
      ELMxxCall(ELMxxSetColIsCrop(c.elm, isCrop.data(), c.sriNC, &c.ierr),
          &c.ierr);
    }
  }

  if (c.hdNC > 0) {
    auto inp0 = c.reader->get_inputs("hydrodrain", ts0);
    std::vector<int> bi;
    auto set1DI = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      ELMxxCall(fn(c.elm, jt->second->idata.data(), jt->second->n1, &c.ierr),
                &c.ierr);
    };
    auto set1DI_0b = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      bi = jt->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(fn(c.elm, bi.data(), jt->second->n1, &c.ierr), &c.ierr);
    };
    auto set2D_soil = [&](const char *v, auto fn) {
      auto jt = inp0.find(v); if (jt == inp0.end()) return;
      int d2 = jt->second->n2;
      if (d2 > NLEVGRND) {
        int nsnow = d2 - NLEVGRND;
        int sz[2] = {jt->second->n1, NLEVGRND};
        auto cm = extractSoilColMajor(jt->second->data2d, jt->second->n1, d2,
                                      nsnow, NLEVGRND);
        ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
      } else {
        int sz[2] = {jt->second->n1, d2};
        auto cm = toColMajor(jt->second->data2d, jt->second->n1, d2);
        ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
      }
    };

    set1DI("ctype",       ELMxxSetColItype);
    set1DI("lun_itype",   ELMxxSetLunItype);
    set1DI("lun_urbpoi",  ELMxxSetLunUrbpoi);
    set1DI("col_is_soil", ELMxxSetColIsSoil);
    set1DI("col_is_crop", ELMxxSetColIsCrop);
    set1DI("col_active",  ELMxxSetColActive);
    set1DI_0b("col_topounit", ELMxxSetColTopounit);
    set1DI_0b("col_gridcell", ELMxxSetColGridcell);
    set2D_soil("dz", ELMxxSetDzSoi);

    // Static filter (1-based → 0-based)
    {
      auto jt = inp0.find("filter_nolakec");
      if (jt != inp0.end()) {
        bi = jt->second->idata;
        for (auto &x : bi) x -= 1;
        ELMxxCall(ELMxxSetSharedFilterNolakec(c.elm, bi.data(), c.hdNFC,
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
  ELMxxKokkosInitialize();

  if (argc < 2) {
    if (mpi_rank == 0)
      std::cerr << "Usage: " << argv[0] << " <elm_diagnostics.bin>\n";
    ELMxxKokkosFinalize();
    MPI_Finalize();
    return 1;
  }

  // -- Read binary + discover topology --
  elmxx::DiagnosticReader reader(argv[1]);
  auto ts_all = reader.timesteps();

  Ctx c;
  c.reader = &reader;
  {
    auto nat = elmxx::NaturalTopology::discover(reader, ts_all[0]);
    auto urb = elmxx::UrbanTopology::discover(reader, ts_all[0]);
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
      c.lunRepPatch[l] = c.urbPatchBySurf[l * elmxx::NUM_URBAN_SURF + elmxx::SURF_ROOF];
  }

  // Discover lake topology (may be absent in non-lake binaries)
  {
    auto lake = elmxx::LakeTopology::discover(reader, ts_all[0]);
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
  ELMxxCall(ELMxxCreate(c.nC, c.nP, c.nUL, &c.elm, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetPatchColumn(c.elm, c.patchCol.data(), c.nP, &c.ierr),
            &c.ierr);
  c.initIO();
  if (c.lakeNC > 0) c.initLakeIO();

  if (mpi_rank == 0)
    std::cout << "ELMxx driver: " << c.nC << " natural cols, "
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
    ELMxxCall(ELMxxComputeSurfaceRadiation(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeUrbanRadiation(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeCanopyHydrology(c.elm, DTIME, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeCanopySunShadeFractions(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeCanopyTemperature(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeBareGroundFluxes(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeCanopyFluxes(c.elm, DTIME, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeUrbanFluxes(c.elm, &c.ierr), &c.ierr);

    // Lake phases (persistent state; only forcing + geometry set per timestep)
    if (c.lakeNC > 0) {
      setLakeFluxInputs(c, ts);
      ELMxxCall(ELMxxComputeLakeFluxes(c.elm, &c.ierr), &c.ierr);

      ELMxxCall(ELMxxComputeLakeTemperature(c.elm, &c.ierr), &c.ierr);
    }

    // Shared-kernel phases (read from persistent state written above)
    ELMxxCall(ELMxxComputeSoilTemperatureNatural(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeSoilFluxesNatural(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeSurfaceRunoffInfiltration(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeRootWaterUpdateNatural(c.elm, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxComputeHydrologyDrainageNatural(c.elm, &c.ierr), &c.ierr);

    // Lake hydrology (after HydrologyDrainage, per ELM driver ordering)
    if (c.lakeNC > 0) {
      setLakeHydroInputs(c, ts);
      ELMxxCall(ELMxxComputeLakeHydrology(c.elm, &c.ierr), &c.ierr);
    }

    if (mpi_rank == 0 && (ts == ts_all.front() || ts == ts_all.back()))
      std::cout << "  Timestep " << ts << " complete\n";
  }

  // -- Cleanup --
  ELMxxCall(ELMxxDestroy(&c.elm, &c.ierr), &c.ierr);
  ELMxxKokkosFinalize();
  MPI_Finalize();
  if (mpi_rank == 0) std::cout << "Done (" << ts_all.size() << " timesteps)\n";
  return 0;
}
