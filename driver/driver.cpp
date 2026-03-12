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

#include "private/DiagnosticReader.h"
#include "private/Topology.h"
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
  int sriNC = 0, sriNG = 0, sriNFH = 0, sriNFU = 0;       // SurfRunInfil
  int rwuNC = 0, rwuNP = 0, rwuNFC = 0;                    // RootWaterUpdate
  int hdNC = 0, hdNT = 0, hdNG = 0, hdNFC = 0;             // HydrologyDrainage

  std::unique_ptr<NatIO> io;
  void initIO() {
    io = std::make_unique<NatIO>(elm, ierr, colIdx, patchIdx, nC, nP);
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
    if (c.stNC > 0)
      ELMxxCall(ELMxxInitST(c.elm, c.stNC, DTIME, &c.ierr), &c.ierr);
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
    if (c.sfNC > 0 && c.sfNP > 0)
      ELMxxCall(ELMxxInitSF(c.elm, c.sfNC, c.sfNP, c.sfNL, c.sfNFC, c.sfNFP,
                             DTIME, &c.ierr), &c.ierr);
  }

  // ── SurfRunInfil ──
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
    if (c.sriNC > 0) {
      ELMxxCall(ELMxxInitSRI(c.elm, c.sriNC, c.sriNG, c.sriNFH, c.sriNFU,
                              DTIME, &c.ierr), &c.ierr);
      // Static column metadata (set once)
      auto cm = c.reader->get_snapshots("colmeta", ts0);
      auto itCT = cm.find("itype");
      auto itGC = cm.find("gridcell");
      auto itLT = cm.find("lunit_itype");
      if (itCT != cm.end()) {
        ELMxxCall(ELMxxSetSRI_Ctype(c.elm, itCT->second->idata.data(),
                                    c.sriNC, &c.ierr), &c.ierr);
        ELMxxCall(ELMxxSetColItype(c.elm, itCT->second->idata.data(), c.sriNC,
                                   &c.ierr), &c.ierr);
      }
      if (itGC != cm.end()) {
        std::vector<int> gc0 = itGC->second->idata;
        for (auto &x : gc0) x -= 1;
        ELMxxCall(ELMxxSetSRI_ColGridcell(c.elm, gc0.data(), c.sriNC,
                                          &c.ierr), &c.ierr);
        ELMxxCall(ELMxxSetColGridcell(c.elm, gc0.data(), c.sriNC, &c.ierr),
                  &c.ierr);
      }
      if (itLT != cm.end()) {
        std::vector<int> isSoil(c.sriNC, 0), isCrop(c.sriNC, 0);
        for (int i = 0; i < c.sriNC; ++i) {
          int lt = itLT->second->idata[i];
          if (lt == ISTSOIL) isSoil[i] = 1;
          if (lt == ISTCROP) isCrop[i] = 1;
        }
        ELMxxCall(ELMxxSetSRI_ColIsSoil(c.elm, isSoil.data(), c.sriNC,
                                        &c.ierr), &c.ierr);
        ELMxxCall(ELMxxSetSRI_ColIsCrop(c.elm, isCrop.data(), c.sriNC,
                                        &c.ierr), &c.ierr);
        ELMxxCall(ELMxxSetColIsSoil(c.elm, isSoil.data(), c.sriNC, &c.ierr),
            &c.ierr);
        ELMxxCall(ELMxxSetColIsCrop(c.elm, isCrop.data(), c.sriNC, &c.ierr),
            &c.ierr);
      }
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
    if (c.rwuNC > 0 && c.rwuNP > 0)
      ELMxxCall(ELMxxInitRWU(c.elm, c.rwuNC, c.rwuNP, c.rwuNFC, &c.ierr),
                &c.ierr);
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
    if (c.hdNC > 0) {
      ELMxxCall(ELMxxInitHD(c.elm, c.hdNC, c.hdNT, c.hdNG, c.hdNFC, DTIME,
                             &c.ierr), &c.ierr);

      // Static column metadata (set once, constant across timesteps)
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
      auto set2D = [&](const char *v, auto fn) {
        auto jt = inp0.find(v); if (jt == inp0.end()) return;
        int sz[2] = {jt->second->n1, jt->second->n2};
        auto cm = toColMajor(jt->second->data2d, jt->second->n1, jt->second->n2);
        ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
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
        set2D_soil("dz", ELMxxSetHD_Dz);
        set2D_soil("dz", ELMxxSetDzSoi);

      // Static filter (1-based → 0-based)
      {
        auto jt = inp0.find("filter_nolakec");
        if (jt != inp0.end()) {
          bi = jt->second->idata;
          for (auto &x : bi) x -= 1;
          ELMxxCall(ELMxxSetHD_FilterNolakec(c.elm, bi.data(), c.hdNFC,
                                              &c.ierr), &c.ierr);
        }
      }
    }
  }
}

// =================================================================
//  SoilTemperature  (non-urban columns, SSW 20→21 expansion)
// =================================================================

static void runSoilTemperature(Ctx &c, int ts) {
  if (c.stNC == 0) return;
  auto stinp  = c.reader->get_inputs("soiltemp", ts);
  auto stsnap = c.reader->get_snapshots("soiltemp_therm", ts);
  auto stmid  = c.reader->get_snapshots("soiltemp_mid", ts);
  if (stinp.empty()) return;

  std::vector<double> buf1d;
  std::vector<int>    bufi;
  std::vector<double> buf2d;
  const int nc = c.stNC;
  const auto &idx = c.stNonUrbanColIdx;

  auto set1D = [&](const char *v, auto fn, const InputMap &src) {
    auto it = src.find(v); if (it == src.end()) return;
    extract1D(it->second->data1d, idx, buf1d);
    ELMxxCall(fn(c.elm, buf1d.data(), nc, &c.ierr), &c.ierr);
  };
  auto set1DI = [&](const char *v, auto fn, const InputMap &src) {
    auto it = src.find(v); if (it == src.end()) return;
    extractInt1D(it->second->idata, idx, bufi);
    ELMxxCall(fn(c.elm, bufi.data(), nc, &c.ierr), &c.ierr);
  };
  auto set2D = [&](const char *v, int d2, auto fn, const InputMap &src) {
    auto it = src.find(v); if (it == src.end()) return;
    extract2D(it->second->data2d, idx, it->second->n1, d2, buf2d);
    int sz[2] = {nc, d2};
    ELMxxCall(fn(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
  };

  // SSW expansion: 20-layer binary → 21-layer kernel (insert at NLEVSNO=5)
  // Both extract2D output and expand result are column-major
  auto expand20to21 = [&](const std::vector<double> &src20,
                          const std::vector<double> &sswVals) {
    std::vector<double> dst(nc * NLEVTOT_P1);
    for (int ci = 0; ci < nc; ++ci) {
      for (int j = 0; j < NLEVSNO; ++j)
        dst[j * nc + ci] = src20[j * nc + ci];
      dst[NLEVSNO * nc + ci] = sswVals[ci];
      for (int j = 0; j < NLEVGRND; ++j)
        dst[(NLEVSNO + 1 + j) * nc + ci] = src20[(NLEVSNO + j) * nc + ci];
    }
    return dst;
  };
  auto set2D_exp = [&](const char *v, auto fn, const InputMap &src,
                       const std::vector<double> &sswVals) {
    auto it = src.find(v); if (it == src.end()) return;
    extract2D(it->second->data2d, idx, it->second->n1, NLEVTOT, buf2d);
    auto exp = expand20to21(buf2d, sswVals);
    int sz[2] = {nc, NLEVTOT_P1};
    ELMxxCall(fn(c.elm, exp.data(), sz, &c.ierr), &c.ierr);
  };

  // 1D inputs from soiltemp
  set1DI("snl",          ELMxxSetST_Snl, stinp);
  set1D ("t_h2osfc",     ELMxxSetST_T_h2osfc, stinp);
  set1D ("frac_sno_eff", ELMxxSetST_FracSnoEff, stinp);
  set1D ("frac_h2osfc",  ELMxxSetST_FracH2osfc, stinp);
  set1D ("h2osfc",       ELMxxSetST_H2osfc, stinp);
  set1D ("eflx_bot",     ELMxxSetST_EflxBot, stinp);

  // Extract h2osfc / t_h2osfc for SSW fill values
  std::vector<double> stH2osfc(nc, 0.0), stTH2osfc(nc, 0.0);
  {
    auto it = stinp.find("h2osfc");
    if (it != stinp.end()) extract1D(it->second->data1d, idx, stH2osfc);
    auto it2 = stinp.find("t_h2osfc");
    if (it2 != stinp.end()) extract1D(it2->second->data1d, idx, stTH2osfc);
  }
  std::vector<double> dzH2osfc(nc), zSsw(nc);
  for (int i = 0; i < nc; ++i) {
    dzH2osfc[i] = stH2osfc[i] / 1000.0;
    zSsw[i]     = 0.5 * dzH2osfc[i];
  }
  ELMxxCall(ELMxxSetST_DzH2osfc(c.elm, dzH2osfc.data(), nc, &c.ierr),
            &c.ierr);
  ELMxxCall(ELMxxSetDzH2osfc(c.elm, dzH2osfc.data(), nc, &c.ierr),
            &c.ierr);
  {
    buf1d.assign(nc, 0.0); // h2osno = 0 for tropical case
    ELMxxCall(ELMxxSetST_H2osno(c.elm, buf1d.data(), nc, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxSetH2osno(c.elm, buf1d.data(), nc, &c.ierr), &c.ierr);
  }

  // 2D inputs with 20→21 expansion
  set2D_exp("dz",       ELMxxSetST_Dz,      stinp, dzH2osfc);
  set2D_exp("dz",       ELMxxSetDzP1,       stinp, dzH2osfc);
  set2D_exp("z",        ELMxxSetST_Z,       stinp, zSsw);
  set2D_exp("z",        ELMxxSetZP1,        stinp, zSsw);
  set2D_exp("t_soisno", ELMxxSetST_TSoisno, stinp, stTH2osfc);
  set2D_exp("t_soisno", ELMxxSetTSoisnoP1,  stinp, stTH2osfc);

  // zi: 21→22 expansion (duplicate ground surface for SSW bottom)
  {
    auto it = stinp.find("zi");
    if (it != stinp.end()) {
      extract2D(it->second->data2d, idx, it->second->n1, NLEVTOT + 1, buf2d);
      std::vector<double> dst(nc * (NLEVTOT + 2));
      for (int ci = 0; ci < nc; ++ci) {
        for (int j = 0; j <= NLEVSNO; ++j)
          dst[j * nc + ci] = buf2d[j * nc + ci];
        dst[(NLEVSNO + 1) * nc + ci] = buf2d[NLEVSNO * nc + ci];
        for (int j = NLEVSNO + 1; j < NLEVTOT + 1; ++j)
          dst[(j + 1) * nc + ci] = buf2d[j * nc + ci];
      }
      int sz[2] = {nc, NLEVTOT + 2};
      ELMxxCall(ELMxxSetST_Zi(c.elm, dst.data(), sz, &c.ierr), &c.ierr);
      ELMxxCall(ELMxxSetZiP1(c.elm, dst.data(), sz, &c.ierr), &c.ierr);
    }
  }

  // Therm snapshots with SSW expansion
  set2D_exp("h2osoi_liq", ELMxxSetST_H2osoiLiq, stsnap, stH2osfc);
  set2D_exp("h2osoi_liq", ELMxxSetH2osoiLiqP1, stsnap, stH2osfc);
  { std::vector<double> zeros(nc, 0.0);
    set2D_exp("h2osoi_ice", ELMxxSetST_H2osoiIce, stsnap, zeros); }
  { std::vector<double> zeros(nc, 0.0);
    set2D_exp("h2osoi_ice", ELMxxSetH2osoiIceP1, stsnap, zeros); }

  set1DI("snl",          ELMxxSetSnl, stinp);
  set1D ("t_h2osfc",     ELMxxSetTH2osfc, stinp);
  set1D ("frac_sno_eff", ELMxxSetFracSnoEff, stinp);
  set1D ("frac_h2osfc",  ELMxxSetFracH2osfc, stinp);
  set1D ("h2osfc",       ELMxxSetH2osfc, stinp);
  set1D ("eflx_bot",     ELMxxSetEflxBot, stinp);

  // Soil properties (NLEVGRND)
  set2D("watsat", NLEVGRND, ELMxxSetST_Watsat, stsnap);
  set2D("tkmg",   NLEVGRND, ELMxxSetST_Tkmg,   stsnap);
  set2D("tkdry",  NLEVGRND, ELMxxSetST_Tkdry,  stsnap);
  set2D("tksatu", NLEVGRND, ELMxxSetST_Tksatu, stsnap);
  set2D("csol",   NLEVGRND, ELMxxSetST_Csol,   stsnap);
  set2D("watsat", NLEVGRND, ELMxxSetWatsat,    stsnap);
  set2D("tkmg",   NLEVGRND, ELMxxSetTkmg,      stsnap);
  set2D("tkdry",  NLEVGRND, ELMxxSetTkdry,     stsnap);
  set2D("tksatu", NLEVGRND, ELMxxSetTksatu,    stsnap);
  set2D("csol",   NLEVGRND, ELMxxSetCsol,      stsnap);
  set1DI("nlevbed",   ELMxxSetST_Nlevbed,  stsnap);
  set1DI("lun_itype", ELMxxSetST_LunItype, stsnap);
  set1DI("nlevbed",   ELMxxSetNlevbed,     stsnap);
  set1DI("lun_itype", ELMxxSetLunItype,    stsnap);

  // Derive col_itype, col_is_soil, col_is_crop
  {
    auto it = stsnap.find("lun_itype");
    if (it != stsnap.end()) {
      std::vector<int> citype(nc), cissoil(nc), ciscrop(nc);
      for (int i = 0; i < nc; ++i) {
        int lt = it->second->idata[idx[i]];
        citype[i] = lt;
        cissoil[i] = (lt == ISTSOIL) ? 1 : 0;
        ciscrop[i] = (lt == ISTCROP) ? 1 : 0;
      }
      ELMxxCall(ELMxxSetST_ColItype(c.elm, citype.data(), nc, &c.ierr),
                &c.ierr);
      ELMxxCall(ELMxxSetST_ColIsSoil(c.elm, cissoil.data(), nc, &c.ierr),
                &c.ierr);
      ELMxxCall(ELMxxSetST_ColIsCrop(c.elm, ciscrop.data(), nc, &c.ierr),
                &c.ierr);
      ELMxxCall(ELMxxSetColItype(c.elm, citype.data(), nc, &c.ierr),
                &c.ierr);
      ELMxxCall(ELMxxSetColIsSoil(c.elm, cissoil.data(), nc, &c.ierr),
                &c.ierr);
      ELMxxCall(ELMxxSetColIsCrop(c.elm, ciscrop.data(), nc, &c.ierr),
                &c.ierr);
    }
  }

  // Hardcode defaults: sucsat=100, bsw=5, sabg_lyr=0
  {
    buf2d.assign(nc * NLEVGRND, 100.0);
    int sz[2] = {nc, NLEVGRND};
    ELMxxCall(ELMxxSetST_Sucsat(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxSetSucsat(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    std::fill(buf2d.begin(), buf2d.end(), 5.0);
    ELMxxCall(ELMxxSetST_Bsw(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxSetBsw(c.elm, buf2d.data(), sz, &c.ierr), &c.ierr);
    buf2d.assign(nc * NLEVTOT_P1, 0.0);
    int sz2[2] = {nc, NLEVTOT_P1};
    ELMxxCall(ELMxxSetST_SabgLyr(c.elm, buf2d.data(), sz2, &c.ierr), &c.ierr);
    ELMxxCall(ELMxxSetSabgLyrCol(c.elm, buf2d.data(), sz2, &c.ierr), &c.ierr);
  }

  // Surface fluxes from soiltemp_mid
  set1D("hs_soil",     ELMxxSetST_HsSoil, stmid);
  set1D("hs_top_snow", ELMxxSetST_HsTopSnow, stmid);
  set1D("hs_h2osfc",   ELMxxSetST_HsH2osfc, stmid);
  set1D("dhsdT",       ELMxxSetST_DhsdT, stmid);
  set1D("hs_soil",     ELMxxSetHsSoil, stmid);
  set1D("hs_top_snow", ELMxxSetHsTopSnow, stmid);
  set1D("hs_h2osfc",   ELMxxSetHsH2osfc, stmid);
  set1D("dhsdT",       ELMxxSetDhsdT, stmid);

  ELMxxCall(ELMxxComputeSoilTemperatureNatural(c.elm, &c.ierr), &c.ierr);
}

// =================================================================
//  SoilFluxes  (full-domain column + patch)
// =================================================================

static void runSoilFluxes(Ctx &c, int ts) {
  if (c.sfNC == 0 || c.sfNP == 0) return;
  auto inp = c.reader->get_inputs("soilflx", ts);
  if (inp.empty()) return;

  std::vector<int> bi;

  auto set1D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    ELMxxCall(fn(c.elm, it->second->data1d.data(), it->second->n1, &c.ierr),
              &c.ierr);
  };
  auto set1DI = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    ELMxxCall(fn(c.elm, it->second->idata.data(), it->second->n1, &c.ierr),
              &c.ierr);
  };
  auto set1DI_0b = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    bi = it->second->idata;
    for (auto &x : bi) x -= 1;
    ELMxxCall(fn(c.elm, bi.data(), it->second->n1, &c.ierr), &c.ierr);
  };
  auto set2D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    int sz[2] = {it->second->n1, it->second->n2};
    auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
    ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
  };

  // Column int
  set1DI("snl",        ELMxxSetSF_Snl);
  set1DI("snl",        ELMxxSetSnl);
  set1DI("col_itype",  ELMxxSetSF_ColItype);
  set1DI("col_itype",  ELMxxSetColItype);
  set1DI("do_capsnow", ELMxxSetSF_DoCapsnow);
  set1DI("do_capsnow", ELMxxSetDoCapsnow);
  set1DI("col_npfts",  ELMxxSetSF_ColNpfts);
  set1DI("col_npfts",  ELMxxSetColNpfts);
  set1DI_0b("col_pfti", ELMxxSetSF_ColPfti);
  set1DI_0b("col_pfti", ELMxxSetColPfti);

  // Column double
  set1D("frac_sno_eff",       ELMxxSetSF_FracSnoEff);
  set1D("frac_sno_eff",       ELMxxSetFracSnoEff);
  set1D("frac_sno",           ELMxxSetSF_FracSno);
  set1D("frac_sno",           ELMxxSetFracSno);
  set1D("frac_h2osfc",        ELMxxSetSF_FracH2osfc);
  set1D("frac_h2osfc",        ELMxxSetFracH2osfc);
  set1D("h2osfc",             ELMxxSetSF_H2osfc);
  set1D("h2osfc",             ELMxxSetH2osfc);
  set1D("t_grnd",             ELMxxSetSF_TGrnd);
  set1D("t_grnd",             ELMxxSetTGrnd);
  set1D("t_h2osfc",           ELMxxSetSF_TH2osfc);
  set1D("t_h2osfc",           ELMxxSetTH2osfc);
  set1D("t_h2osfc_bef",       ELMxxSetSF_TH2osfcBef);
  set1D("t_h2osfc_bef",       ELMxxSetTH2osfcBef);
  set1D("emg",                ELMxxSetSF_Emg);
  set1D("emg",                ELMxxSetEmg);
  set1D("htvp",               ELMxxSetSF_Htvp);
  set1D("htvp",               ELMxxSetHtvp);
  set1D("xmf",                ELMxxSetSF_Xmf);
  set1D("xmf",                ELMxxSetXmf);
  set1D("xmf_h2osfc",         ELMxxSetSF_XmfH2osfc);
  set1D("xmf_h2osfc",         ELMxxSetXmfH2osfc);
  set1D("c_h2osfc",           ELMxxSetSF_CH2osfc);
  set1D("c_h2osfc",           ELMxxSetCH2osfc);
  set1D("eflx_building_heat", ELMxxSetSF_EflxBuildingHeat);
  set1D("eflx_building_heat", ELMxxSetEflxBuildingHeat);
  set1D("eflx_h2osfc_to_snow", ELMxxSetSF_EflxH2osfcToSnow);
  set1D("eflx_h2osfc_to_snow", ELMxxSetEflxH2osfcToSnow);
  set1D("forc_lwrad",         ELMxxSetSF_ForcLwrad);
  set1D("forc_lwrad",         ELMxxSetForcLwradCol);

  // Column 2D
  set2D("h2osoi_ice", ELMxxSetSF_H2osoiIce);
  set2D("h2osoi_ice", ELMxxSetH2osoiIce);
  set2D("h2osoi_liq", ELMxxSetSF_H2osoiLiq);
  set2D("h2osoi_liq", ELMxxSetH2osoiLiq);
  set2D("tssbef",     ELMxxSetSF_Tssbef);
  set2D("tssbef",     ELMxxSetTssbef);
  set2D("t_soisno",   ELMxxSetSF_TSoisno);
  set2D("t_soisno",   ELMxxSetTSoisno);
  set2D("fact",       ELMxxSetSF_Fact);
  set2D("fact",       ELMxxSetFact);

  // Patch int
  set1DI_0b("patch_column",   ELMxxSetSF_PatchColumn);
  set1DI_0b("patch_column",   ELMxxSetPatchColumn);
  set1DI_0b("patch_landunit", ELMxxSetSF_PatchLandunit);
  set1DI_0b("patch_landunit", ELMxxSetPatchLandunit);
  set1DI("frac_veg_nosno",    ELMxxSetSF_FracVegNosno);
  set1DI("frac_veg_nosno",    ELMxxSetFracVegNosno);
  set1DI("patch_active",      ELMxxSetSF_PatchActive);
  set1DI("patch_active",      ELMxxSetPatchActive);
  set1DI("is_on_soil_col",    ELMxxSetSF_IsOnSoilCol);
  set1DI("is_on_soil_col",    ELMxxSetIsOnSoilCol);
  set1DI("is_on_crop_col",    ELMxxSetSF_IsOnCropCol);
  set1DI("is_on_crop_col",    ELMxxSetIsOnCropCol);

  // Patch double
  set1D("wtcol",            ELMxxSetSF_Wtcol);
  set1D("wtcol",            ELMxxSetWtcol);
  set1D("sabg_soil",        ELMxxSetSF_SabgSoil);
  set1D("sabg_soil",        ELMxxSetSabgSoil);
  set1D("sabg_snow",        ELMxxSetSF_SabgSnow);
  set1D("sabg_snow",        ELMxxSetSabgSnow);
  set1D("sabg",             ELMxxSetSF_Sabg);
  set1D("dlrad",            ELMxxSetSF_Dlrad);
  set1D("dlrad",            ELMxxSetDlrad);
  set1D("ulrad",            ELMxxSetSF_Ulrad);
  set1D("ulrad",            ELMxxSetUlrad);
  set1D("cgrnds",           ELMxxSetSF_Cgrnds);
  set1D("cgrnds",           ELMxxSetCgrnds);
  set1D("cgrndl",           ELMxxSetSF_Cgrndl);
  set1D("cgrndl",           ELMxxSetCgrndl);
  set1D("eflx_sh_veg",      ELMxxSetSF_EflxShVeg);
  set1D("eflx_sh_veg",      ELMxxSetEflxShVeg);
  set1D("qflx_evap_veg",    ELMxxSetSF_QflxEvapVeg);
  set1D("qflx_evap_veg",    ELMxxSetQflxEvapVeg);
  set1D("qflx_tran_veg",    ELMxxSetSF_QflxTranVeg);
  set1D("qflx_tran_veg",    ELMxxSetQflxTranVeg);
  set1D("eflx_wasteheat",   ELMxxSetSF_EflxWasteheat);
  set1D("eflx_wasteheat",   ELMxxSetEflxWasteheat);
  set1D("eflx_heat_from_ac", ELMxxSetSF_EflxHeatFromAc);
  set1D("eflx_heat_from_ac", ELMxxSetEflxHeatFromAc);
  set1D("eflx_traffic",     ELMxxSetSF_EflxTraffic);
  set1D("eflx_traffic",     ELMxxSetEflxTraffic);

  // Patch in/out
  set1D("eflx_sh_grnd",     ELMxxSetSF_EflxShGrnd);
  set1D("eflx_sh_grnd",     ELMxxSetEflxShGrnd);
  set1D("qflx_evap_soi",    ELMxxSetSF_QflxEvapSoi);
  set1D("qflx_evap_soi",    ELMxxSetQflxEvapSoi);
  set1D("qflx_ev_snow",     ELMxxSetSF_QflxEvSnow);
  set1D("qflx_ev_snow",     ELMxxSetQflxEvSnow);
  set1D("qflx_ev_soil",     ELMxxSetSF_QflxEvSoil);
  set1D("qflx_ev_soil",     ELMxxSetQflxEvSoil);
  set1D("qflx_ev_h2osfc",   ELMxxSetSF_QflxEvH2osfc);
  set1D("qflx_ev_h2osfc",   ELMxxSetQflxEvH2osfc);
  set1D("eflx_lwrad_out",   ELMxxSetSF_EflxLwradOut);
  set1D("eflx_lwrad_out",   ELMxxSetEflxLwradOut);
  set1D("eflx_lwrad_net",   ELMxxSetSF_EflxLwradNet);
  set1D("eflx_lwrad_net",   ELMxxSetEflxLwradNet);
  set1D("eflx_lwrad_net_u", ELMxxSetSF_EflxLwradNetU);
  set1D("eflx_lwrad_net_u", ELMxxSetEflxLwradNetU);
  set1D("qflx_snwcp_liq",   ELMxxSetSF_QflxSnwcpLiq);
  set1D("qflx_snwcp_liq",   ELMxxSetQflxSnwcpLiq);
  set1D("qflx_snwcp_ice",   ELMxxSetSF_QflxSnwcpIce);
  set1D("qflx_snwcp_ice",   ELMxxSetQflxSnwcpIce);

  // Landunit + filters
  set1DI("urbpoi", ELMxxSetSF_Urbpoi);
  set1DI("urbpoi", ELMxxSetSharedUrbpoi);
  {
    auto it = inp.find("nolakec");
    if (it != inp.end()) {
      bi = it->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetSF_FilterNolakec(c.elm, bi.data(), c.sfNFC, &c.ierr),
                &c.ierr);
    }
  }
  {
    auto it = inp.find("nolakep");
    if (it != inp.end()) {
      bi = it->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetSF_FilterNolakep(c.elm, bi.data(), c.sfNFP, &c.ierr),
                &c.ierr);
    }
  }

  ELMxxCall(ELMxxComputeSoilFluxesNatural(c.elm, &c.ierr), &c.ierr);
}

// =================================================================
//  SurfRunInfil
// =================================================================

static void runSurfRunInfil(Ctx &c, int ts) {
  if (c.sriNC == 0) return;
  auto srinp   = c.reader->get_inputs("surfrun", ts);
  auto hydrinp = c.reader->get_inputs("hydro", ts);
  auto hydSnap = c.reader->get_snapshots("hydro_after_snow", ts);
  if (srinp.empty()) return;

  std::vector<int> bi;

  // Lookup: surfrun > hydro_after_snow > hydro
  auto findVar = [&](const char *v) -> const elmxx::DiagRecord* {
    auto it = srinp.find(v);
    if (it != srinp.end()) return it->second;
    auto it2 = hydSnap.find(v);
    if (it2 != hydSnap.end()) return it2->second;
    auto it3 = hydrinp.find(v);
    if (it3 != hydrinp.end()) return it3->second;
    return nullptr;
  };
  auto set1D = [&](const char *v, auto fn) {
    auto rec = findVar(v); if (!rec) return;
    ELMxxCall(fn(c.elm, rec->data1d.data(), rec->n1, &c.ierr), &c.ierr);
  };
  auto set1DI = [&](const char *v, auto fn) {
    auto rec = findVar(v); if (!rec) return;
    ELMxxCall(fn(c.elm, rec->idata.data(), rec->n1, &c.ierr), &c.ierr);
  };
  auto set2D = [&](const char *v, auto fn) {
    auto rec = findVar(v); if (!rec) return;
    int sz[2] = {rec->n1, rec->n2};
    auto cm = toColMajor(rec->data2d, rec->n1, rec->n2);
    ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
  };
  auto set2D_soil = [&](const char *v, auto fn) {
    auto rec = findVar(v); if (!rec) return;
    int d2 = rec->n2;
    if (d2 > NLEVGRND) {
      int nsnow = d2 - NLEVGRND;
      int sz[2] = {rec->n1, NLEVGRND};
      auto cm = extractSoilColMajor(rec->data2d, rec->n1, d2, nsnow, NLEVGRND);
      ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
    } else {
      int sz[2] = {rec->n1, d2};
      auto cm = toColMajor(rec->data2d, rec->n1, d2);
      ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
    }
  };

  set1DI("snl",     ELMxxSetSRI_Snl);
  set1DI("snl",     ELMxxSetSnl);
  set1DI("nlevbed", ELMxxSetSRI_Nlevbed);
  set1DI("nlevbed", ELMxxSetNlevbed);
  set2D_soil("dz",          ELMxxSetSRI_Dz);
  set2D_soil("dz",          ELMxxSetDzSoi);
  set2D("watsat",           ELMxxSetSRI_Watsat);
  set2D("watsat",           ELMxxSetWatsatSoi);
  set2D("hksat",            ELMxxSetSRI_Hksat);
  set2D("hksat",            ELMxxSetHksat);
  set2D_soil("h2osoi_liq",  ELMxxSetSRI_H2osoiLiq);
  set2D_soil("h2osoi_liq",  ELMxxSetH2osoiLiqSoi);
  set2D_soil("h2osoi_ice",  ELMxxSetSRI_H2osoiIce);
  set2D_soil("h2osoi_ice",  ELMxxSetH2osoiIceSoi);
  set1D("wtfact",           ELMxxSetSRI_Wtfact);
  set1D("wtfact",           ELMxxSetWtfact);
  set1D("zwt",              ELMxxSetSRI_Zwt);
  set1D("zwt",              ELMxxSetZwt);
  set1D("zwt_perched",      ELMxxSetSRI_ZwtPerched);
  set1D("zwt_perched",      ELMxxSetZwtPerched);
  set1D("frost_table",      ELMxxSetSRI_FrostTable);
  set1D("frost_table",      ELMxxSetFrostTable);
  set1D("h2osfc_thresh",    ELMxxSetSRI_H2osfcThresh);
  set1D("h2osfc_thresh",    ELMxxSetH2osfcThresh);
  set1D("topo_slope",       ELMxxSetSRI_TopoSlope);
  set1D("topo_slope",       ELMxxSetTopoSlope);
  set1D("h2osfc",           ELMxxSetSRI_H2osfc);
  set1D("h2osfc",           ELMxxSetH2osfc);
  set1D("frac_h2osfc",      ELMxxSetSRI_FracH2osfc);
  set1D("frac_h2osfc",      ELMxxSetFracH2osfc);
  set1D("frac_h2osfc_act",  ELMxxSetSRI_FracH2osfcAct);
  set1D("frac_h2osfc_act",  ELMxxSetFracH2osfcAct);
  set1D("frac_sno_eff",     ELMxxSetSRI_FracSnoEff);
  set1D("frac_sno_eff",     ELMxxSetFracSnoEff);
  set1D("qflx_top_soil",    ELMxxSetSRI_QflxTopSoil);
  set1D("qflx_top_soil",    ELMxxSetQflxTopSoil);
  set1D("qflx_evap_grnd",   ELMxxSetSRI_QflxEvapGrnd);
  set1D("qflx_evap_grnd",   ELMxxSetQflxEvapGrndCol);
  set1D("qflx_floodc",      ELMxxSetSRI_QflxFloodc);
  set1D("qflx_floodc",      ELMxxSetQflxFloodc);
  set1D("qflx_snow_h2osfc", ELMxxSetSRI_QflxSnowH2osfc);
  set1D("qflx_snow_h2osfc", ELMxxSetQflxSnowH2osfc);
  set1D("qflx_ev_soil",     ELMxxSetSRI_QflxEvSoil);
  set1D("qflx_ev_soil",     ELMxxSetQflxEvSoilCol);
  set1D("qflx_ev_h2osfc",   ELMxxSetSRI_QflxEvH2osfc);
  set1D("qflx_ev_h2osfc",   ELMxxSetQflxEvH2osfcCol);
  set1D("fover",             ELMxxSetSRI_Fover);

  // Filters (1-based → 0-based)
  {
    auto it = srinp.find("filter_hydrologyc");
    if (it != srinp.end()) {
      bi = it->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetSRI_FilterHydrologyc(c.elm, bi.data(), c.sriNFH,
                                              &c.ierr), &c.ierr);
    }
  }
  {
    auto it = srinp.find("filter_urbanc");
    if (it != srinp.end()) {
      bi = it->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetSRI_FilterUrbanc(c.elm, bi.data(), c.sriNFU, &c.ierr),
                &c.ierr);
    }
  }

  ELMxxCall(ELMxxComputeSurfRunInfilNatural(c.elm, &c.ierr), &c.ierr);
}

// =================================================================
//  RootWaterUpdate
// =================================================================

static void runRootWaterUpdate(Ctx &c, int ts) {
  if (c.rwuNC == 0 || c.rwuNP == 0) return;
  auto inp = c.reader->get_inputs("rootwu", ts);
  if (inp.empty()) return;

  std::vector<int> bi;

  auto set1D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    ELMxxCall(fn(c.elm, it->second->data1d.data(), it->second->n1, &c.ierr),
              &c.ierr);
  };
  auto set1DI = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    ELMxxCall(fn(c.elm, it->second->idata.data(), it->second->n1, &c.ierr),
              &c.ierr);
  };
  auto set1DI_0b = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    bi = it->second->idata;
    for (auto &x : bi) x -= 1;
    ELMxxCall(fn(c.elm, bi.data(), it->second->n1, &c.ierr), &c.ierr);
  };
  auto set2D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    int sz[2] = {it->second->n1, it->second->n2};
    auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
    ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
  };

  // nlevbed is in surfrun_in, not rootwu_in
  {
    auto sri = c.reader->get_inputs("surfrun", ts);
    auto it = sri.find("nlevbed");
    if (it != sri.end()) {
      ELMxxCall(ELMxxSetRWU_Nlevbed(c.elm, it->second->idata.data(),
                                    it->second->n1, &c.ierr), &c.ierr);
      ELMxxCall(ELMxxSetNlevbed(c.elm, it->second->idata.data(),
                                it->second->n1, &c.ierr), &c.ierr);
    }
  }
  set1DI("npfts",    ELMxxSetRWU_Npfts);
  set1DI("npfts",    ELMxxSetColNpfts);
  set1DI_0b("pfti",  ELMxxSetRWU_Pfti);
  set1DI_0b("pfti",  ELMxxSetColPfti);
  set2D("rootr_patch",          ELMxxSetRWU_RootrPatch);
  set2D("rootr_patch",          ELMxxSetRootrPatch);
  set1D("qflx_tran_veg_patch",  ELMxxSetRWU_QflxTranVegPatch);
  set1D("qflx_tran_veg_patch",  ELMxxSetQflxTranVeg);
  set1D("patch_wtcol",          ELMxxSetRWU_PatchWtcol);
  set1D("patch_wtcol",          ELMxxSetWtcol);
  {
    auto it = inp.find("patch_active");
    if (it != inp.end()) {
      ELMxxCall(ELMxxSetRWU_PatchActive(c.elm, it->second->idata.data(),
                                        c.rwuNP, &c.ierr), &c.ierr);
      ELMxxCall(ELMxxSetPatchActive(c.elm, it->second->idata.data(),
                                    c.rwuNP, &c.ierr), &c.ierr);
    }
    else {
      std::vector<int> allActive(c.rwuNP, 1);
      ELMxxCall(ELMxxSetRWU_PatchActive(c.elm, allActive.data(), c.rwuNP,
                                        &c.ierr), &c.ierr);
      ELMxxCall(ELMxxSetPatchActive(c.elm, allActive.data(), c.rwuNP,
                                    &c.ierr), &c.ierr);
    }
  }
  set1D("qflx_tran_veg_col", ELMxxSetRWU_QflxTranVegCol);
  set1D("qflx_tran_veg_col", ELMxxSetQflxTranVegCol);

  // filter_hydrologyc is in surfrun_in
  {
    auto sri = c.reader->get_inputs("surfrun", ts);
    auto it = sri.find("filter_hydrologyc");
    if (it != sri.end()) {
      bi = it->second->idata;
      for (auto &x : bi) x -= 1;
      ELMxxCall(ELMxxSetRWU_FilterHydrologyc(c.elm, bi.data(), c.rwuNFC,
                                              &c.ierr), &c.ierr);
      ELMxxCall(ELMxxSetSRI_FilterHydrologyc(c.elm, bi.data(), c.rwuNFC,
                                            &c.ierr), &c.ierr);
    }
  }

  ELMxxCall(ELMxxComputeRootWaterUpdateNatural(c.elm, &c.ierr), &c.ierr);
}

// =================================================================
//  HydrologyDrainage
// =================================================================

static void runHydrologyDrainage(Ctx &c, int ts) {
  if (c.hdNC == 0) return;
  auto inp = c.reader->get_inputs("hydrodrain", ts);
  if (inp.empty()) return;

  auto set1D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    ELMxxCall(fn(c.elm, it->second->data1d.data(), it->second->n1, &c.ierr),
              &c.ierr);
  };
  auto set2D = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    int sz[2] = {it->second->n1, it->second->n2};
    auto cm = toColMajor(it->second->data2d, it->second->n1, it->second->n2);
    ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
  };
  auto set2D_soil = [&](const char *v, auto fn) {
    auto it = inp.find(v); if (it == inp.end()) return;
    int d2 = it->second->n2;
    if (d2 > NLEVGRND) {
      int nsnow = d2 - NLEVGRND;
      int sz[2] = {it->second->n1, NLEVGRND};
      auto cm = extractSoilColMajor(it->second->data2d, it->second->n1, d2,
                                    nsnow, NLEVGRND);
      ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
    } else {
      int sz[2] = {it->second->n1, d2};
      auto cm = toColMajor(it->second->data2d, it->second->n1, d2);
      ELMxxCall(fn(c.elm, cm.data(), sz, &c.ierr), &c.ierr);
    }
  };

  // Column state (dynamic per timestep)
  set1D("h2ocan",                 ELMxxSetH2ocanCol);
  set1D("h2osno",                 ELMxxSetH2osno);
  set1D("h2osfc",                 ELMxxSetH2osfc);
  set1D("wa",                     ELMxxSetWa);
  set1D("begwb",                  ELMxxSetBegwb);
  set1D("total_plant_stored_h2o", ELMxxSetTotalPlantStoredH2o);
  set1D("h2osoi_liq_depth_intg",  ELMxxSetH2osoiLiqDepthIntg);
  set1D("h2osoi_ice_depth_intg",  ELMxxSetH2osoiIceDepthIntg);

  // Soil water (dynamic per timestep)
  set2D_soil("h2osoi_liq",  ELMxxSetHD_H2osoiLiq);
  set2D_soil("h2osoi_liq",  ELMxxSetH2osoiLiqSoi);
  set2D_soil("h2osoi_ice",  ELMxxSetHD_H2osoiIce);
  set2D_soil("h2osoi_ice",  ELMxxSetH2osoiIceSoi);

  // Flux inputs (dynamic per timestep)
  set1D("qflx_drain",         ELMxxSetQflxDrainIn);
  set1D("qflx_drain_perched", ELMxxSetQflxDrainPerchedIn);
  set1D("qflx_surf",          ELMxxSetQflxSurfIn);
  set1D("qflx_h2osfc_surf",   ELMxxSetQflxH2osfcSurfIn);
  set1D("qflx_infl",          ELMxxSetQflxInflIn);
  set1D("qflx_rsub_sat",      ELMxxSetQflxRsubSatIn);
  set1D("qflx_lnd2ocn",       ELMxxSetQflxLnd2ocnIn);
  set1D("qflx_qrgwl",         ELMxxSetQflxQrgwlIn);
  set1D("qflx_evap_tot",      ELMxxSetQflxEvapTotCol);
  set1D("qflx_snwcp_ice",     ELMxxSetQflxSnwcpIceCol);
  set1D("qflx_irrig",         ELMxxSetQflxIrrig);
  set1D("f_surf_col",         ELMxxSetFSurfCol);

  // Forcing (dynamic per timestep)
  set1D("forc_rain",    ELMxxSetHD_ForcRain);
  set1D("forc_snow",    ELMxxSetHD_ForcSnow);
  set1D("qflx_floodg",  ELMxxSetHD_QflxFloodg);

  ELMxxCall(ELMxxComputeHydrologyDrainageNatural(c.elm, &c.ierr), &c.ierr);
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

  // -- Create model --
  ELMxxCall(ELMxxCreate(c.nC, c.nP, c.nUL, &c.elm, &c.ierr), &c.ierr);
  ELMxxCall(ELMxxSetPatchColumn(c.elm, c.patchCol.data(), c.nP, &c.ierr),
            &c.ierr);
  c.initIO();

  if (mpi_rank == 0)
    std::cout << "ELMxx driver: " << c.nC << " natural cols, "
              << c.nP << " patches, " << c.nUL << " urban LUs, "
              << reader.num_timesteps() << " timesteps\n";

  setupInitialState(c);
  initSharedKernels(c);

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

    // Shared-kernel phases
    runSoilTemperature(c, ts);
    runSoilFluxes(c, ts);
    runSurfRunInfil(c, ts);
    runRootWaterUpdate(c, ts);
    runHydrologyDrainage(c, ts);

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
