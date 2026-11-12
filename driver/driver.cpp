/// @file driver.cpp
/// Standalone example driver: seeds the natural surface from an ELM
/// diagnostic binary, then steps it with kELMRunStep, the same call (and so
/// the same kernel order) the coupled model makes each step.
///
/// Natural surface only (owner, 2026-11-11). The lake and urban surfaces
/// are stepped by kELMRunStep on the coupled path's containers, which this
/// driver does not build; they are covered by the coupled twins, the
/// kelm_perf driver (E3SM side) and the CTest suite.
///
/// Every natural kernel steps, with the ground heat flux between the canopy
/// and soil blocks. What the driver does not compute it replays from the
/// binary each step, as it does the atmospheric forcing: SurfaceAlbedo's and
/// SNICAR's radiation state, the satellite phenology's leaf area and the
/// stomatal resistances (setReplayedState).
///
/// It reports soil temperature against ELM's after the first step (the same
/// starting state: a check of this setup, round-off when right) and after
/// the last (drift of the free-running column).
///
/// Architecture:
///   setupInitialState()     -- one-time properties, state, upstream data
///   initSharedKernels()     -- the soil and hydrology kernels' surface, as
///                              kelm_soil_kernel_init builds it
///   setAtmosphericForcing() -- per-timestep atmospheric forcing
///   setReplayedState()      -- per-timestep radiation, leaf area, rs
///   main()                  -- timestep loop: forcing, replay, kELMRunStep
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
#include <stdexcept>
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

/// Entity count of a diagnostic record: the first extent of a 2-D record,
/// the length of a 1-D (real or integer) one. The reader sets n1 for 2-D
/// records only, so reading n1 of a 1-D record gives 0 -- which is how this
/// driver's soil kernels came to see no columns.
template <typename R> static int nrec(const R &r) {
  if (r->ndims == 2) return r->n1;
  if (r->ndims == -1) return static_cast<int>(r->idata.size());
  return static_cast<int>(r->data1d.size());
}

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
  int stNC = 0;                 // soil and hydrology kernels: natural columns

  std::unique_ptr<NatIO> io;
  void initIO() {
    io = std::make_unique<NatIO>(elm, ierr, colIdx, patchIdx, nC, nP);
  }
};

// =================================================================
//  REPLAYED STATE: what the driver does not compute
// =================================================================

/// SurfaceAlbedo's and SNICAR's outputs (albedos, absorbed fractions, the
/// sun/shade canopy profile), the satellite phenology's leaf area and
/// Photosynthesis's stomatal resistances (per CanopyFluxes iteration), from
/// the binary at step ts. kELMRunStep runs phenology and SurfaceAlbedo only
/// with the inputs this driver does not seed, so it replays ELM's, every
/// step, as it does the atmospheric forcing. Holding the first step's values
/// instead froze a night-time radiation state for the whole run.
static void setReplayedState(Ctx &c, int ts) {
  auto &io = *c.io;
  auto ch = c.reader->get_inputs("canhydro", ts);
  auto sr = c.reader->get_inputs("surfrad",  ts);
  auto ss = c.reader->get_inputs("sunshade", ts);
  io.setP1D (ch, "elai", kELMSetElai);
  io.setP1D (ch, "esai", kELMSetEsai);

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
    auto cfiter = c.reader->get_snapshots("canflx_iter", ts);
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
}

// =================================================================
//  INITIAL STATE
// =================================================================

static void setupInitialState(Ctx &c) {
  auto ts0 = c.reader->timesteps()[0];
  auto ch  = c.reader->get_inputs("canhydro",  ts0);
  auto ct  = c.reader->get_inputs("cantemp",   ts0);
  auto cf  = c.reader->get_inputs("canflx",    ts0);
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
                nrec(it0->second), &c.ierr), &c.ierr);
    if (it1 != ct.end())
      kELMCall(kELMSetDisplarPft(c.elm, it1->second->data1d.data(),
                nrec(it1->second), &c.ierr), &c.ierr);
  }

  // -- Soil properties --
  io.setC1D (ct, "smpmin",      kELMSetSmpmin);
  io.setC1D (ch, "micro_sigma", kELMSetMicroSigma);
  io.setC2D (ct, "watsat", NLEVGRND, kELMSetWatsat);
  io.setC2D (ct, "watfc", NLEVGRND, kELMSetWatfc);
  io.setC2D (ct, "sucsat", NLEVGRND, kELMSetSucsat);
  io.setC2D (ct, "bsw", NLEVGRND, kELMSetBsw);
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
  io.setP1DI(ch, "frac_veg_nosno", kELMSetFracVegNosno);
  io.setC1D (ch, "n_melt",         kELMSetNMelt);
  io.setC1D (ch, "qflx_snow_melt", kELMSetQflxSnowMelt);
  io.setC1DI(ch, "do_capsnow",     kELMSetDoCapsnow);

  // -- Radiation state and leaf area: replayed every step (setReplayedState) --
  setReplayedState(c, ts0);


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

}

// =================================================================
//  SHARED-KERNEL INITIALIZATION
// =================================================================

static void initSharedKernels(Ctx &c) {
  // The soil and hydrology kernels' surface, as the coupled path builds it
  // (kelmSoilKernelMod :: kelm_soil_kernel_init), over kELM's packed natural
  // columns and patches; every value from the binary's first step, at the
  // natural column's full-domain index. kELMRunStep runs the natural
  // variants, which read naturalCol/naturalPatch and the shared metadata.
  const int ts0 = c.reader->timesteps()[0];
  const InputMap cm = c.reader->get_snapshots("colmeta", ts0);
  const InputMap th = c.reader->get_snapshots("soiltemp_therm", ts0);
  const InputMap st = c.reader->get_inputs("soiltemp", ts0);
  const InputMap ct = c.reader->get_inputs("cantemp", ts0);
  const InputMap sr = c.reader->get_inputs("surfrun", ts0);
  const InputMap hd = c.reader->get_inputs("hydrodrain", ts0);
  auto rec = [&](const InputMap &m, const char *what, const char *v) -> const kelm::DiagRecord & {
    auto it = m.find(v);
    if (it == m.end())
      throw std::runtime_error(std::string("driver: binary has no ") + what + ":" + v);
    return *it->second;
  };
  const int nC = c.nC, nP = c.nP;
  // Column fields, by natural column (full-domain index colIdx[k]).
  auto colI = [&](const kelm::DiagRecord &r) {
    std::vector<int> o(nC);
    for (int k = 0; k < nC; ++k) o[k] = r.idata[c.colIdx[k]];
    return o;
  };
  auto colR = [&](const kelm::DiagRecord &r) {
    std::vector<double> o(nC);
    for (int k = 0; k < nC; ++k) o[k] = r.data1d[c.colIdx[k]];
    return o;
  };
  // Layer j0 .. j0+n-1 of a (column, level) record, column-major (nC, n).
  auto layers = [&](const kelm::DiagRecord &r, int j0, int n) {
    std::vector<double> o(static_cast<size_t>(nC) * n);
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < nC; ++k) o[j * nC + k] = r.data2d[c.colIdx[k] * r.n2 + j0 + j];
    return o;
  };
  auto set2 = [&](auto fn, const std::vector<double> &v, int n2) {
    int sz[2] = {nC, n2};
    kELMCall(fn(c.elm, v.data(), sz, &c.ierr), &c.ierr);
  };
  auto setColR = [&](auto fn, const std::vector<double> &v) {
    kELMCall(fn(c.elm, v.data(), nC, &c.ierr), &c.ierr);
  };
  auto setColI = [&](auto fn, const std::vector<int> &v) {
    kELMCall(fn(c.elm, v.data(), nC, &c.ierr), &c.ierr);
  };

  // Gridcells: the natural columns' cells, numbered in order of appearance.
  std::vector<int> gc(nC);
  {
    const auto g = colI(rec(cm, "colmeta", "gridcell"));
    std::map<int, int> num;
    for (int k = 0; k < nC; ++k) {
      auto it = num.find(g[k]);
      if (it == num.end()) it = num.emplace(g[k], static_cast<int>(num.size())).first;
      gc[k] = it->second;
    }
  }
  const int nG = 1 + *std::max_element(gc.begin(), gc.end());

  kELMCall(kELMInitSharedMetadata(c.elm, nG, nG, nC, nP, nC, DTIME, &c.ierr), &c.ierr);
  std::vector<int> filtC(nC), filtP(nP);
  for (int k = 0; k < nC; ++k) filtC[k] = k;
  for (int p = 0; p < nP; ++p) filtP[p] = p;
  kELMCall(kELMSetSharedFilterNolakec(c.elm, filtC.data(), nC, &c.ierr), &c.ierr);
  kELMCall(kELMSetSharedFilterHydrologyc(c.elm, filtC.data(), nC, &c.ierr), &c.ierr);
  kELMCall(kELMSetSharedFilterNolakep(c.elm, filtP.data(), nP, &c.ierr), &c.ierr);
  {
    const double fover = rec(sr, "surfrun", "fover").data1d.at(0);
    std::vector<double> fv(nG, fover);
    kELMCall(kELMSetSharedFover(c.elm, fv.data(), nG, &c.ierr), &c.ierr);
  }

  // Column and patch metadata.
  const auto lunType = colI(rec(cm, "colmeta", "lunit_itype"));
  {
    std::vector<int> v = colI(rec(cm, "colmeta", "itype"));
    setColI(kELMSetColItype, v);
    for (int k = 0; k < nC; ++k) v[k] = (lunType[k] == ISTSOIL) ? 1 : 0;
    setColI(kELMSetColIsSoil, v);
    for (int k = 0; k < nC; ++k) v[k] = (lunType[k] == ISTCROP) ? 1 : 0;
    setColI(kELMSetColIsCrop, v);
    std::fill(v.begin(), v.end(), 1);
    setColI(kELMSetColActive, v);
    setColI(kELMSetLunItype, lunType);
    setColI(kELMSetColGridcell, gc);
    setColI(kELMSetColTopounit, gc);
    std::vector<int> npfts(nC, 0), pfti(nC, -1);
    for (int p = 0; p < nP; ++p) {
      const int k = c.patchCol[p];
      if (pfti[k] < 0) pfti[k] = p;
      ++npfts[k];
    }
    setColI(kELMSetColNpfts, npfts);
    setColI(kELMSetColPfti, pfti);
    setColI(kELMSetNlevbed, colI(rec(th, "soiltemp_therm", "nlevbed")));
  }
  {
    std::vector<int> v(nP, 1);
    kELMCall(kELMSetPatchActive(c.elm, v.data(), nP, &c.ierr), &c.ierr);
    for (int p = 0; p < nP; ++p) v[p] = (lunType[c.patchCol[p]] == ISTSOIL) ? 1 : 0;
    kELMCall(kELMSetIsOnSoilCol(c.elm, v.data(), nP, &c.ierr), &c.ierr);
    for (int p = 0; p < nP; ++p) v[p] = (lunType[c.patchCol[p]] == ISTCROP) ? 1 : 0;
    kELMCall(kELMSetIsOnCropCol(c.elm, v.data(), nP, &c.ierr), &c.ierr);
    std::fill(v.begin(), v.end(), 0);
    kELMCall(kELMSetPatchLandunit(c.elm, v.data(), nP, &c.ierr), &c.ierr);
  }

  // Soil geometry and state. The binary's z/dz/t/liq/ice are ELM's combined
  // snow+soil layers (-4..15: soil layer j at index NLEVSNO-1+j), zi its
  // interfaces (-5..15: zisoi(j) at NLEVSNO+j). The _p1 arrays get the soil
  // half only, as the coupled init gives them: their snow half and standing
  // water node are rebuilt from the split arrays every step.
  const auto &z = rec(st, "soiltemp", "z"), &dz = rec(st, "soiltemp", "dz");
  const auto &zi = rec(st, "soiltemp", "zi");
  const auto &tss = rec(ct, "cantemp", "t_soisno"), &liq = rec(ct, "cantemp", "h2osoi_liq");
  const auto &ice = rec(ct, "cantemp", "h2osoi_ice");
  const auto zS = layers(z, NLEVSNO, NLEVGRND), dzS = layers(dz, NLEVSNO, NLEVGRND);
  const auto ziS = layers(zi, NLEVSNO, NLEVGRND + 1);
  const auto tS = layers(tss, NLEVSNO, NLEVGRND), liqS = layers(liq, NLEVSNO, NLEVGRND);
  const auto iceS = layers(ice, NLEVSNO, NLEVGRND);
  auto p1 = [&](const std::vector<double> &soil, int nsoil, int nP1, int off) {
    std::vector<double> o(static_cast<size_t>(nC) * nP1, 0.0);
    for (int j = 0; j < nsoil; ++j)
      for (int k = 0; k < nC; ++k) o[(off + j) * nC + k] = soil[j * nC + k];
    return o;
  };
  set2(kELMSetDzP1, p1(dzS, NLEVGRND, NLEVTOT_P1, NLEVSNO + 1), NLEVTOT_P1);
  set2(kELMSetZP1, p1(zS, NLEVGRND, NLEVTOT_P1, NLEVSNO + 1), NLEVTOT_P1);
  set2(kELMSetTSoisnoP1, p1(tS, NLEVGRND, NLEVTOT_P1, NLEVSNO + 1), NLEVTOT_P1);
  set2(kELMSetH2osoiLiqP1, p1(liqS, NLEVGRND, NLEVTOT_P1, NLEVSNO + 1), NLEVTOT_P1);
  set2(kELMSetH2osoiIceP1, p1(iceS, NLEVGRND, NLEVTOT_P1, NLEVSNO + 1), NLEVTOT_P1);
  set2(kELMSetZiP1, p1(ziS, NLEVGRND + 1, NLEVTOT_P1 + 1, NLEVSNO + 1), NLEVTOT_P1 + 1);
  set2(kELMSetDzSoi, dzS, NLEVGRND);
  set2(kELMSetZcSoi, zS, NLEVGRND);
  set2(kELMSetZiSoi, ziS, NLEVGRND + 1);
  set2(kELMSetWatsatSoi, layers(rec(th, "soiltemp_therm", "watsat"), 0, NLEVGRND), NLEVGRND);
  set2(kELMSetHksat, layers(rec(sr, "surfrun", "hksat"), 0, NLEVGRND), NLEVGRND);
  set2(kELMSetTkmg, layers(rec(th, "soiltemp_therm", "tkmg"), 0, NLEVGRND), NLEVGRND);
  set2(kELMSetTkdry, layers(rec(th, "soiltemp_therm", "tkdry"), 0, NLEVGRND), NLEVGRND);
  set2(kELMSetTksatu, layers(rec(th, "soiltemp_therm", "tksatu"), 0, NLEVGRND), NLEVGRND);
  set2(kELMSetCsol, layers(rec(th, "soiltemp_therm", "csol"), 0, NLEVGRND), NLEVGRND);
  {
    // ELM's h2osoi_vol: liquid and ice volumes over the layer.
    constexpr double DENH2O = 1000.0, DENICE = 917.0;
    std::vector<double> vol(liqS.size());
    for (size_t i = 0; i < vol.size(); ++i)
      vol[i] = liqS[i] / (dzS[i] * DENH2O) + iceS[i] / (dzS[i] * DENICE);
    set2(kELMSetH2osoiVol, vol, NLEVGRND);
  }
  set2(kELMSetH2osoiLiqSoi, liqS, NLEVGRND);
  set2(kELMSetH2osoiIceSoi, iceS, NLEVGRND);

  // Hydrology statics and state (the coupled init's cold-start constants are
  // the binary's values here: it starts mid-run).
  setColR(kELMSetWtfact, colR(rec(sr, "surfrun", "wtfact")));
  setColR(kELMSetTopoSlope, colR(rec(sr, "surfrun", "topo_slope")));
  setColR(kELMSetWa, colR(rec(hd, "hydrodrain", "wa")));
  setColR(kELMSetZwt, colR(rec(sr, "surfrun", "zwt")));
  setColR(kELMSetZwtPerched, colR(rec(sr, "surfrun", "zwt_perched")));
  setColR(kELMSetFrostTable, colR(rec(sr, "surfrun", "frost_table")));
  setColR(kELMSetH2osfcThresh, colR(rec(sr, "surfrun", "h2osfc_thresh")));
  setColR(kELMSetFracH2osfcAct, colR(rec(sr, "surfrun", "frac_h2osfc_act")));
  const std::vector<double> zero(nC, 0.0);
  setColR(kELMSetDzH2osfc, zero);
  setColR(kELMSetEflxBot, zero);
  setColR(kELMSetQflxIrrig, zero);
  setColR(kELMSetQflxGlciceFrz, zero);
  setColR(kELMSetTotalPlantStoredH2o, zero);
  setColR(kELMSetQflxFloodc, zero);
  setColR(kELMSetFSurfCol, zero);
  c.stNC = nC;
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

  // -- Create model --
  kELMCall(kELMCreate(c.nC, c.nP, c.nUL, &c.elm, &c.ierr), &c.ierr);
  kELMCall(kELMSetPatchColumn(c.elm, c.patchCol.data(), c.nP, &c.ierr),
            &c.ierr);
  c.initIO();

  if (mpi_rank == 0)
    std::cout << "kELM driver: " << c.nC << " natural cols, "
              << c.nP << " patches (natural surface only), "
              << reader.num_timesteps() << " timesteps\n";

  setupInitialState(c);
  initSharedKernels(c);

  if (mpi_rank == 0)
    std::cout << "  Soil and hydrology kernels on " << c.stNC << " natural columns\n";

  // -- Kernels: the natural ones this binary seeds, in kELMRunStep's order --
  {
    int active[KELM_NKERNEL] = {0};
    for (int k : {KELM_K_BEGWATERBAL, KELM_K_CANHYDRO, KELM_K_CANSUNSHADE, KELM_K_SURFRAD,
                  KELM_K_CANTEMP, KELM_K_BAREGRND, KELM_K_CANFLUX, KELM_K_SOILTEMP,
                  KELM_K_SOILFLUX, KELM_K_SNOWWATER, KELM_K_SURFRUNOFF, KELM_K_ROOTWATER,
                  KELM_K_SOILWATER, KELM_K_WATERTABLE, KELM_K_SNOWLAYERS,
                  KELM_K_HYDRODRAIN, KELM_K_BALANCECHK})
      active[k - 1] = 1;
    kELMCall(kELMSetActiveKernels(c.elm, active, KELM_NKERNEL, &c.ierr), &c.ierr);
  }
  // The ground surface energy balance between the canopy and soil blocks
  // (Stefan-Boltzmann as E3SM's shr_const_mod has it).
  kELMCall(kELMSetGroundHeatFluxSb(c.elm, 5.670374419e-8, &c.ierr), &c.ierr);
  kELMStepInputs in{};
  in.dtime = DTIME;
  in.subgrid_built = 1;
  in.soil_built = 1;      // the other flags stay 0: no photosynthesis forcing,
                          // phenology, albedo, lake or urban

  // Soil temperature against ELM's own after the same step (soiltemp_out in
  // the binary): worst |dT| over the soil layers. After the first step both
  // models left the same state, so it checks this driver's setup; at the
  // last step it measures how far the free-running column has drifted.
  auto soilTempVsElm = [&](int ts, const char *when) {
    auto so = reader.get_outputs("soiltemp", ts);
    auto it = so.find("t_soisno");
    if (it == so.end()) return;
    std::vector<double> t(static_cast<size_t>(c.nC) * NLEVTOT);
    int sz[2] = {c.nC, NLEVTOT};
    kELMCall(kELMGetTSoisno(c.elm, t.data(), sz, &c.ierr), &c.ierr);
    double worst = 0.0, top = 0.0;
    for (int j = NLEVSNO; j < NLEVTOT; ++j)
      for (int k = 0; k < c.nC; ++k) {
        const double d = std::fabs(t[j * c.nC + k] - it->second->data2d[c.colIdx[k] * NLEVTOT + j]);
        worst = std::max(worst, d);
        if (j == NLEVSNO) top = std::max(top, d);
      }
    if (mpi_rank == 0)
      std::cout << "  " << when << " vs ELM: soil temperature |dT| max " << worst
                << " K (top soil layer " << top << " K)\n";
  };

  // -- Timestep loop --
  int nstep = 0;
  for (int ts : ts_all) {
    setAtmosphericForcing(c, ts);
    setReplayedState(c, ts);
    in.nstep = ++nstep;
    kELMCall(kELMRunStep(c.elm, &in, &c.ierr), &c.ierr);
    if (ts == ts_all.front()) soilTempVsElm(ts, "First step");
    if (ts == ts_all.back()) soilTempVsElm(ts, "Last step");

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
