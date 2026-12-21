/// @file kELMUrban.cpp
/// The urban landunit on the coupled path
/// (docs/data_structures.md §4).
///
/// The urban surface is one container, `urban` (UrbanData): one record per
/// packed urban landunit, with ELM's five urban columns -- roof, sunlit
/// wall, shaded wall, impervious road, pervious road -- each with its single
/// patch, as the members urban.roof .. urban.perviousRoad. A record holds
/// what its surface physically has: `rad` (the landunit kernels' radiation
/// and flux fields), `thermal` (layers), `energy` (surface energy balance,
/// heat-solve layouts, patch fluxes), and, on the roof and both roads,
/// `snowsoil` and `water`. The roads' soil is urban.imperviousRoadSoil /
/// perviousRoadSoil.
///
/// This file is the glue ELM's driver provides: each step it gathers the
/// cell's forcing, runs the urban branch of every module in ELM's order, and
/// moves values between a record's `rad` and its column fields at the points
/// ELM's kernels exchange them. Where kELM has a validated kernel it runs it
/// unchanged (U-D2 a), once per surface, over the active landunits: the
/// surface's UrbanSurfaceRef (main/UrbanSurface.h, urban types only) feeds
/// the urban view builders below, with column = patch = landunit. Walls skip the stages
/// that cannot act on them (precipitation, snow, runoff, infiltration, the
/// water balance); roof and impervious road skip the soil-water stages. The
/// urban branches kELM did not have -- CanopyHydrology, CanopyTemperature,
/// the ground heat flux, the building temperature and anthropogenic heat in
/// UrbanFluxes, urban thermal properties -- are ported here from ELM
/// (`// ELM:` on each).
///
/// Inactive landunits (0%-weight density types) take no physics: every loop
/// runs over the active filter, as ELM's do.
#include "kELM.h"
#include "main/ELMImpl.h"
#include "main/UrbanSurface.h"
#include "main/SnowIndexing.h"
#include "utils/Validation.h"
#include "biogeophys/QSat.h"
#include "biogeophys/CanopyHydrologyImpl.h"
#include "biogeophys/SoilTemperatureImpl.h"
#include "biogeophys/SoilFluxesImpl.h"
#include "biogeophys/SoilHydrologyImpl.h"
#include "biogeophys/SoilWaterMovementImpl.h"
#include "biogeophys/RootWaterUpdateImpl.h"
#include "biogeophys/HydrologyDrainageImpl.h"
#include "biogeophys/BalanceCheckImpl.h"
#include "biogeophys/SnowHydrologyImpl.h"

#include <Kokkos_Core.hpp>
#include "utils/Timers.h"
#include <vector>
#include "utils/FortranPow.h"

struct _p_kELM : public KELM::_p_kELM {
  using KELM::_p_kELM::_p_kELM;
};

namespace KELM {

/// The C handle of a model object (every _p_kELM is created as one).
inline kELMType Handle(_p_kELM &e) { return static_cast<::_p_kELM *>(&e); }

void ComputeUrbanRadiation(_p_kELM &elm, const UrbanData *U);
void ComputeUrbanFluxes(_p_kELM &elm, const UrbanData *U);
void ComputeUrbanAlbedo(_p_kELM &elm, const UrbanData *U);

namespace {

constexpr int S_ROOF = 0, S_SUNW = 1, S_SHDW = 2, S_IMPR = 3, S_PERR = 4;
constexpr int NSURF = 5;
/// The surfaces that hold snow and water (UrbanSurfaceData records).
constexpr int WET[3] = {S_ROOF, S_IMPR, S_PERR};
constexpr int NWET = 3;
/// WET[i] where a kernel needs it (a namespace-scope array is host memory).
KOKKOS_INLINE_FUNCTION int WetSurface(int i) {
  return i == 0 ? S_ROOF : (i == 1 ? S_IMPR : S_PERR);
}

KOKKOS_INLINE_FUNCTION bool IsRoofOrWall(int ct) {
  return ct == ICOL_ROOF || ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL;
}

KOKKOS_INLINE_FUNCTION
const UrbanSurfaceRadData &Rad(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.rad;
  case S_SUNW: return u.sunlitWall.rad;
  case S_SHDW: return u.shadedWall.rad;
  case S_IMPR: return u.imperviousRoad.rad;
  default:     return u.perviousRoad.rad;
  }
}
KOKKOS_INLINE_FUNCTION
const UrbanSurfaceEnergyData &Energy(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.energy;
  case S_SUNW: return u.sunlitWall.energy;
  case S_SHDW: return u.shadedWall.energy;
  case S_IMPR: return u.imperviousRoad.energy;
  default:     return u.perviousRoad.energy;
  }
}
KOKKOS_INLINE_FUNCTION
const ThermalLayerData &Thermal(const UrbanData &u, int s) {
  switch (s) {
  case S_ROOF: return u.roof.thermal;
  case S_SUNW: return u.sunlitWall.thermal;
  case S_SHDW: return u.shadedWall.thermal;
  case S_IMPR: return u.imperviousRoad.thermal;
  default:     return u.perviousRoad.thermal;
  }
}
/// The road soil surface s reads: the roads' own, the stand-in elsewhere.
const UrbanRoadSoilData &RoadSoil(const _p_kELM &e, int s) {
  return (s == S_IMPR) ? e.urban.imperviousRoadSoil
       : (s == S_PERR) ? e.urban.perviousRoadSoil
       : e.urbanAux.noRoadSoil[s];
}

/// The roof's or a road's record (s in WET).
KOKKOS_INLINE_FUNCTION
const UrbanSurfaceData &Wet(const UrbanData &u, int s) {
  return (s == S_ROOF) ? u.roof : (s == S_IMPR) ? u.imperviousRoad : u.perviousRoad;
}

/// Surface s's reference: its record's members (stand-ins in urbanAux for
/// those it lacks), constant topology, landunit forcing, the active filter.
// kELM-only: ELM's urban column kernels see urban columns through filters
UrbanSurfaceRef MakeUrbanSurfaceRefImpl(_p_kELM &e, int s) {
  const auto &a = e.urbanAux;
  const auto &u = e.urban;
  const int n = e.numUrbanLandunits;
  const bool wall = (s == S_SUNW || s == S_SHDW);
  UrbanSurfaceRef r;
  r.surface = s;
  r.thermal = Thermal(u, s);
  r.snowsoil = wall ? a.wallSnow[s - 1] : Wet(u, s).snowsoil;
  r.energy = Energy(u, s);
  r.water = wall ? a.wallWater[s - 1] : Wet(u, s).water;
  r.soil = RoadSoil(e, s);
  r.itype = a.itype[s];
  r.active = u.active;
  r.gridcell = u.gridcell;
  r.ident = a.ident;
  r.oneI = a.oneI;
  r.zeroI = a.zeroI;
  r.oneR = a.oneR;
  r.lunItype = u.itype;
  r.nlevbed = u.nlevbed;
  r.forcLwDown = u.forcLwDown;
  r.forcPbot = u.forcPbot;
  r.forcQ = u.forcQ;
  r.forcRho = u.forcRho;
  r.forcTh = u.forcTh;
  r.forcU = u.forcU;
  r.forcV = u.forcV;
  r.forcRain = u.forcRain;
  r.forcSnow = u.forcSnow;
  r.forcHgtT = u.forcHgtT;
  r.forcSolad = u.forcSolad;
  r.forcSolai = u.forcSolai;
  r.nc = n;
  r.np = n;
  r.numLandunits = n;
  r.numFilterNoLakeC = a.numActive;
  r.numFilterNoLakeP = a.numActive;
  r.numFilterUrbanC = a.numActive;
  r.numFilterHydrologyC = (s == S_PERR) ? a.numActive : 0;  // urban hydrologyc: the pervious road
  r.filter_nolakec = a.filter_active;
  r.filter_nolakep = a.filter_active;
  r.filter_urbanc = a.filter_active;
  r.filter_hydrologyc = a.filter_active;
  r.urbpoi = u.urbpoi;
  r.t_grnd0 = a.t_grnd0;
  r.tinc = a.tinc;
  r.egsmax = a.egsmax;
  r.topsoil_evap_tot = a.topsoil_evap_tot;
  r.egirat = a.egirat;
  r.fact_out = a.fact_out[s];
  r.fn_out = a.fn_out[s];
  return r;
}

} // namespace

UrbanSurfaceRef MakeUrbanSurfaceRef(_p_kELM &e, int s) { return MakeUrbanSurfaceRefImpl(e, s); }

// ═══════════════════════════════════════════════════════════════════════
// The urban records on the device
// ═══════════════════════════════════════════════════════════════════════
//
// Why: the urban kernels captured `urban` (about a thousand views),
// `urbanAux` or a surface reference (about 250) by value, so every launch
// passed tens of KB to the GPU, which CUDA can only do through a copy to
// device memory that the launch waits on, and copied the struct on the
// host first, one reference count per view. Launched per surface, several
// times per phase, that was most of the urban time on 4 GPUs (global f09
// mixed dataset, 2026-11-09). The kernels now read device copies of the
// records through pointers (utils/DeviceStructCopy.h), and where the
// surfaces are independent one launch covers all of them.

namespace {

/// The five surface references, made on the host from `urban` and
/// `urbanAux` and copied to the device; remade only when either changed.
struct UrbanRefCache {
  unsigned long urbanGen = 0, auxGen = 0;
  bool made = false;
  UrbanSurfaceRef ref[NSURF];
  const UrbanSurfaceRef *R = nullptr;
  DeviceStructCopy<UrbanSurfaceRef> refsDevice{"urbanRefs_device"};
  DeviceStructCopy<SoilFluxesData> soilFluxesDevice{"urbanSoilFluxes_device"};
  DeviceStructCopy<SoilTemperatureData> soilTemperatureDevice{"urbanSoilTemperature_device"};
  DeviceStructCopy<SurfaceRunoffInfiltrationData> runoffDevice{"urbanRunoff_device"};
  DeviceStructCopy<HydrologyDrainageData> drainageDevice{"urbanDrainage_device"};
};

/// What an urban driver's kernels read, by pointer, and its host views.
struct UrbanDevice {
  const UrbanData *U = nullptr;               // device copy of e.urban
  const _p_kELM::UrbanAux *A = nullptr;      // device copy of e.urbanAux
  const UrbanSurfaceRef *R = nullptr;         // device, the NSURF references
  const UrbanSurfaceRef *ref = nullptr;       // host, the same references
  int nl = 0;                                 // urban landunits
  int na = 0;                                 // active ones (the filter's length)
  UrbanRefCache *cache = nullptr;
};

UrbanDevice Device(_p_kELM &e) {
  if (!e.urbanRefCache) e.urbanRefCache = std::make_shared<UrbanRefCache>();
  auto &c = *static_cast<UrbanRefCache *>(e.urbanRefCache.get());
  UrbanDevice d;
  d.U = e.urbanDevice.Sync(&e.urban);
  d.A = e.urbanAuxDevice.Sync(&e.urbanAux);
  if (!c.made || c.urbanGen != e.urbanDevice.Generation() ||
      c.auxGen != e.urbanAuxDevice.Generation()) {
    for (int s = 0; s < NSURF; ++s) c.ref[s] = MakeUrbanSurfaceRefImpl(e, s);
    c.R = c.refsDevice.Sync(c.ref, NSURF);
    c.urbanGen = e.urbanDevice.Generation();
    c.auxGen = e.urbanAuxDevice.Generation();
    c.made = true;
  }
  d.R = c.R;
  d.ref = c.ref;
  d.nl = e.numUrbanLandunits;
  d.na = e.urbanAux.numActive;
  d.cache = &c;
  return d;
}

} // namespace

// ═══════════════════════════════════════════════════════════════════════
// The column kernels' view builders for an urban surface record: the
// natural builders' (kELM.cpp) assignments, each field taken from the
// record member that holds it (docs/data_structures.md §4.4). Kept in step
// with the natural builders by construction: generated from them.
// ═══════════════════════════════════════════════════════════════════════

void RefreshCombinedUrban(const UrbanDevice &dv) {
  // Only the active landunits, the ones every urban kernel runs over: no
  // reader takes a zero-weight landunit's combined layers (history skips
  // it, as ELM's c2g does). Copying every landunit on the rank, 20 layers
  // of 12 arrays, was memory-bound and cost more than the physics kernels:
  // 4.4 s of the urban steps' 7.4 s over two months of the global f09
  // mixed dataset (2026-11-08). Every surface in one launch: each writes
  // only its own record.
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  Kokkos::parallel_for("RefreshCombinedFromSplitUrban", NSURF * na,
                       KOKKOS_LAMBDA(const int i) {
    const UrbanSurfaceRef &s = R[i / na];
    const int c = s.filter_urbanc(i % na);
    for (int j = 0; j < NLEVSNO; ++j) {
      const int sj = ElmSnowSlot(j);
      s.energy.t_soisno(c, j)   = s.snowsoil.t_soisno_sno(c, sj);
      s.water.h2osoi_liq(c, j)  = s.snowsoil.h2osoi_liq_sno(c, sj);
      s.water.h2osoi_ice(c, j)  = s.snowsoil.h2osoi_ice_sno(c, sj);
      s.energy.dz(c, j)         = s.snowsoil.dz_sno(c, sj);
    }
    // The surface's own layers: NLEVGRND on a natural column or road,
    // nlevurb on a roof or wall, whose deeper combined slots stay as seeded.
    const int nlev = s.thermal.nlev;
    for (int j = 0; j < nlev; ++j) {
      s.energy.t_soisno(c, NLEVSNO + j)  = s.thermal.t_soisno_soi(c, j);
      s.water.h2osoi_liq(c, NLEVSNO + j) = s.snowsoil.h2osoi_liq_soi(c, j);
      s.water.h2osoi_ice(c, NLEVSNO + j) = s.snowsoil.h2osoi_ice_soi(c, j);
      s.energy.dz(c, NLEVSNO + j)        = s.thermal.dz_soi(c, j);
    }
  });
  Kokkos::fence();
}

SoilWaterData BuildSoilWaterViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  (void)elm;
  SoilWaterData d;

  d.numCols = s.nc;

  d.watsat = s.soil.watsat_soi;
  d.hksat  = s.soil.hksat;
  d.bsw    = s.soil.bsw;
  d.sucsat = s.soil.sucsat;

  // SOIL-ONLY geometry. Not dz_p1/z_p1/zi_p1: those carry a standing-water
  // slot between the snow and the soil, so soil layer j sits one slot further
  // down there. Mixing the two shifts the column with no error.
  d.dz = s.thermal.dz_soi;
  d.zc = s.thermal.zc_soi;
  d.zi = s.thermal.zi_soi;

  d.h2osoi_liq   = s.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice   = s.snowsoil.h2osoi_ice_soi;
  d.h2osoi_vol   = s.water.h2osoi_vol;
  d.eff_porosity = s.soil.eff_porosity;
  d.t_soisno     = s.thermal.t_soisno_soi;

  d.hk  = s.soil.hk;
  d.smp = s.soil.smp;
  d.jwt = s.soil.jwt;
  d.zwt = s.soil.zwt;

  d.qflx_infl    = s.water.qflx_infl;
  d.qflx_rootsoi = s.soil.qflx_rootsoi;

  d.qcharge      = s.soil.qcharge;
  d.qflx_deficit = s.soil.qflx_deficit;

  d.amx  = s.soil.sw_amx;
  d.bmx  = s.soil.sw_bmx;
  d.cmx  = s.soil.sw_cmx;
  d.rmx  = s.soil.sw_rmx;
  d.dwat = s.soil.sw_dwat;

  return d;
}

SoilTemperatureData BuildSoilTemperatureViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  SoilTemperatureData d;

  d.numCols = s.nc;
  d.dtime = elm->dtime;

  d.dz = s.energy.dz_p1;
  d.z = s.energy.z_p1;
  d.zi = s.energy.zi_p1;

  d.snl = s.snowsoil.snl;
  d.t_h2osfc = s.energy.t_h2osfc;
  d.h2osno = s.snowsoil.h2osno;
  d.snow_depth = s.snowsoil.snow_depth;
  d.qflx_snofrz_lyr = s.energy.qflx_snofrz_lyr;
  d.imelt = s.snowsoil.imelt;
  d.frac_sno_eff = s.snowsoil.frac_sno_eff;
  d.frac_h2osfc = s.water.frac_h2osfc;
  d.h2osfc = s.water.h2osfc;
  d.int_snow = s.snowsoil.int_snow;
  // dz_h2osfc/c_h2osfc are now written by the kernel, not read by it: ELM
  // recomputes both inside SoilTemperature every step. The dz_h2osfc view had
  // no producer other than the 0.0 that kelm_soil_kernel_init seeds, which
  // is what made c_h2osfc zero and the standing-water solve meaningless (G20).
  d.dz_h2osfc = s.energy.dz_h2osfc;
  d.c_h2osfc = s.energy.c_h2osfc;

  d.t_soisno = s.energy.t_soisno_p1;
  d.h2osoi_liq = s.water.h2osoi_liq_p1;
  d.h2osoi_ice = s.water.h2osoi_ice_p1;

  d.watsat = s.soil.watsat;
  d.tkmg = s.soil.tkmg;
  d.tkdry = s.soil.tkdry;
  d.tksatu = s.soil.tksatu;
  d.csol = s.soil.csol;
  d.sucsat = s.soil.sucsat;
  d.bsw = s.soil.bsw;
  d.nlevbed = s.nlevbed;

  d.hs_soil = s.energy.hs_soil;
  d.hs_top_snow = s.energy.hs_top_snow;
  d.hs_h2osfc = s.energy.hs_h2osfc;
  d.dhsdT = s.energy.dhsdT;
  d.sabg_lyr = s.energy.sabg_lyr_col;
  d.eflx_bot = s.energy.eflx_bot;

  d.col_itype = s.itype;
  d.col_is_soil = s.zeroI;
  d.col_is_crop = s.zeroI;
  d.lun_itype = s.lunItype;

  d.t_building = s.energy.t_building;
  d.thk_urban = s.energy.thk_urban;
  d.cv_urban = s.energy.cv_urban;

  d.t_soisno_out = s.energy.t_soisno_p1;
  d.t_h2osfc_out = s.energy.t_h2osfc;
  d.h2osoi_liq_out = s.water.h2osoi_liq_p1;
  d.h2osoi_ice_out = s.water.h2osoi_ice_p1;
  d.xmf = s.energy.xmf;
  // PhaseChangeH2osfc is ELM's only producer of these two, and it had no port
  // at all -- so SoilFluxes' errsoi has been reading them with no producer.
  // Inert while h2osfc == 0; not inert on 1x1_glc.
  d.xmf_h2osfc = s.energy.xmf_h2osfc;
  d.qflx_h2osfc_to_ice = s.energy.qflx_h2osfc_to_ice;
  d.eflx_h2osfc_to_snow = s.energy.eflx_h2osfc_to_snow;
  // PhaseChange is ELM's only producer of these (SoilTemperatureMod.F90:1563,
  // 1623). SnowWater reads qflx_snomelt to build qflx_top_soil and
  // CanopyHydrology reads qflx_snow_melt; both had been reading zeros.
  d.qflx_snomelt = s.snowsoil.qflx_snomelt;
  d.qflx_snow_melt = s.snowsoil.qflx_snow_melt;
  d.t_grnd_out = s.energy.t_grnd;
  d.eflx_building_heat = s.energy.eflx_building_heat;
  d.fact_out = s.fact_out;
  d.fn_out = s.fn_out;

  return d;
}

SoilFluxesData BuildSoilFluxesViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  SoilFluxesData d;

  d.numCols = s.nc;
  d.numPatches = s.np;
  d.numLandunits = s.numLandunits;
  d.numFilterC = s.numFilterNoLakeC;
  d.numFilterP = s.numFilterNoLakeP;
  d.dtime = elm->dtime;

  d.snl = s.snowsoil.snl;
  d.col_itype = s.itype;
  d.frac_sno_eff = s.snowsoil.frac_sno_eff;
  d.frac_sno = s.snowsoil.frac_sno;
  d.frac_h2osfc = s.water.frac_h2osfc;
  d.h2osfc = s.water.h2osfc;
  d.t_grnd = s.energy.t_grnd;
  d.t_h2osfc = s.energy.t_h2osfc;
  d.t_h2osfc_bef = s.energy.t_h2osfc_bef;
  d.emg = s.energy.emg;
  d.htvp = s.energy.htvp;
  d.xmf = s.energy.xmf;
  d.xmf_h2osfc = s.energy.xmf_h2osfc;
  d.c_h2osfc = s.energy.c_h2osfc;
  d.eflx_building_heat = s.energy.eflx_building_heat;
  d.eflx_h2osfc_to_snow = s.energy.eflx_h2osfc_to_snow;
  d.forc_lwrad = s.forcLwDown;
  d.do_capsnow = s.snowsoil.do_capsnow;
  d.col_npfts = s.oneI;
  d.col_pfti = s.ident;

  d.h2osoi_ice = s.water.h2osoi_ice;
  d.h2osoi_liq = s.water.h2osoi_liq;
  // t_ssbef, NOT tssbef. Two arrays existed: t_ssbef is the one the model
  // maintains -- CanopyTemperature and ComputePreSoilTemperature both write
  // it, and kELMGetTSsbef reads it -- while tssbef was written only by
  // kELMSetTssbef, which nothing in the coupled path calls. SoilFluxes read
  // the unwritten one, so t_grnd0 came out 0 and tinc became t_grnd itself
  // (267.55 instead of -6.45). The correction tinc*cgrndl then ADDED
  // 1.35e-03 to a 5.9e-05 evaporation, which is the whole of G6.
  d.tssbef = s.energy.t_ssbef;
  d.t_soisno = s.energy.t_soisno;
  d.fact = s.energy.fact;

  d.patch_column = s.ident;
  d.patch_landunit = s.ident;
  d.frac_veg_nosno = s.zeroI;
  d.patch_active = s.active;
  d.is_on_soil_col = s.zeroI;
  d.is_on_crop_col = s.zeroI;
  d.wtcol = s.oneR;
  d.sabg_soil = s.energy.sabg_soil;
  d.sabg_snow = s.energy.sabg_snow;
  d.sabg = s.energy.sabg;
  d.dlrad = s.energy.dlrad;
  d.ulrad = s.energy.ulrad;
  d.cgrnds = s.energy.cgrnds;
  d.cgrndl = s.energy.cgrndl;
  d.eflx_sh_veg = s.energy.eflx_sh_veg;
  d.qflx_evap_veg = s.water.qflx_evap_veg;
  d.qflx_tran_veg = s.water.qflx_tran_veg;
  d.eflx_wasteheat = s.energy.eflx_wasteheat;
  d.eflx_heat_from_ac = s.energy.eflx_heat_from_ac;
  d.eflx_traffic = s.energy.eflx_traffic;

  d.urbpoi = s.urbpoi;
  d.filter_nolakec = s.filter_nolakec;
  d.filter_nolakep = s.filter_nolakep;

  d.eflx_sh_grnd = s.energy.eflx_sh_grnd;
  d.qflx_evap_soi = s.water.qflx_evap_soi;
  d.qflx_ev_snow = s.water.qflx_ev_snow;
  d.qflx_ev_soil = s.water.qflx_ev_soil;
  d.qflx_ev_h2osfc = s.water.qflx_ev_h2osfc;
  d.eflx_lwrad_out = s.energy.eflx_lwrad_out;
  d.eflx_lwrad_net = s.energy.eflx_lwrad_net;
  d.qflx_snwcp_liq = s.water.qflx_snwcp_liq;
  d.qflx_snwcp_ice = s.water.qflx_snwcp_ice;

  d.eflx_sh_tot = s.energy.eflx_sh_tot;
  d.eflx_lh_tot = s.energy.eflx_lh_tot;
  d.eflx_lh_vege = s.energy.eflx_lh_vege;
  d.eflx_lh_vegt = s.energy.eflx_lh_vegt;
  d.eflx_lh_grnd = s.energy.eflx_lh_grnd;
  d.eflx_soil_grnd = s.energy.eflx_soil_grnd;
  d.qflx_evap_tot = s.water.qflx_evap_tot;
  d.qflx_evap_can = s.water.qflx_evap_can;
  d.qflx_snwcp_ice_col = s.water.qflx_snwcp_ice_col;
  d.qflx_snwcp_liq_col = s.water.qflx_snwcp_liq_col;
  d.qflx_evap_tot_col = s.water.qflx_evap_tot_col;
  d.h2ocan = s.water.h2ocan;
  d.h2ocan_col = s.water.h2ocan_col;
  d.qflx_evap_grnd = s.water.qflx_evap_grnd;
  d.qflx_sub_snow = s.water.qflx_sub_snow;
  d.qflx_dew_snow = s.water.qflx_dew_snow;
  d.qflx_dew_grnd = s.water.qflx_dew_grnd;
  // Column counterparts of the ground-evaporation family (Pass 7's p2c).
  // These are the views SurfaceRunoffInfiltration's Infiltration and dew/sublimation
  // renewal read; ComputeSnowWater used to be their only producer.
  d.qflx_evap_grnd_col = s.snowsoil.qflx_evap_grnd_col;
  d.qflx_sub_snow_col = s.snowsoil.qflx_sub_snow;
  d.qflx_dew_snow_col = s.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd_col = s.snowsoil.qflx_dew_grnd;
  d.qflx_ev_soil_col = s.water.qflx_ev_soil_col;
  d.qflx_ev_h2osfc_col = s.water.qflx_ev_h2osfc_col;
  d.errsoi_patch = s.energy.errsoi_patch;

  d.errsoi_col = s.energy.errsoi_col;

  d.t_grnd0 = s.t_grnd0;
  d.tinc = s.tinc;
  d.egsmax = s.egsmax;
  d.topsoil_evap_tot = s.topsoil_evap_tot;
  d.egirat = s.egirat;

  return d;
}

SurfaceRunoffInfiltrationData BuildSurfaceRunoffInfiltrationViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  SurfaceRunoffInfiltrationData d;

  d.numCols = s.nc;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterHydro = s.numFilterHydrologyC;
  d.numFilterUrban = s.numFilterUrbanC;

  d.origflag = elm->origflag;
  d.h2osfcflag = elm->h2osfcflag;
  d.e_ice = elm->e_ice;
  d.pc = elm->pc;
  d.mu = elm->mu;
  d.dtime = elm->dtime;
  d.pondmx_urban = elm->pondmx_urban;
  d.use_modified_infil = elm->use_modified_infil;

  d.ctype = s.itype;
  d.col_gridcell = s.gridcell;
  d.snl = s.snowsoil.snl;
  d.nlevbed = s.nlevbed;
  d.col_is_soil = s.zeroI;
  d.col_is_crop = s.zeroI;

  d.dz = s.thermal.dz_soi;
  d.watsat = s.soil.watsat_soi;
  d.hksat = s.soil.hksat;
  d.h2osoi_liq = s.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.snowsoil.h2osoi_ice_soi;

  d.wtfact = s.soil.wtfact;
  d.zwt = s.soil.zwt;
  d.zwt_perched = s.soil.zwt_perched;
  d.frost_table = s.soil.frost_table;
  d.h2osfc_thresh = s.water.h2osfc_thresh;
  d.topo_slope = s.soil.topo_slope;
  d.h2osfc = s.water.h2osfc;
  d.frac_h2osfc = s.water.frac_h2osfc;
  d.frac_h2osfc_act = s.water.frac_h2osfc_act;
  d.frac_sno_eff = s.snowsoil.frac_sno_eff;

  d.qflx_top_soil = s.snowsoil.qflx_top_soil;
  d.qflx_evap_grnd = s.snowsoil.qflx_evap_grnd_col;
  d.qflx_sub_snow  = s.snowsoil.qflx_sub_snow;
  d.qflx_dew_snow  = s.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd  = s.snowsoil.qflx_dew_grnd;
  d.qflx_floodc = s.water.qflx_floodc;
  d.qflx_snow_h2osfc = s.water.qflx_snow_h2osfc;
  d.qflx_ev_soil = s.water.qflx_ev_soil_col;
  d.qflx_ev_h2osfc = s.water.qflx_ev_h2osfc_col;

  d.fover = elm->cell.fover;
  d.filter_hydrologyc = s.filter_hydrologyc;
  d.filter_urbanc = s.filter_urbanc;

  d.qflx_surf = s.water.qflx_surf;
  d.fsat = s.water.fsat;
  d.fcov = s.water.fcov;
  d.fracice = s.soil.fracice;
  d.icefrac = s.soil.icefrac;
  d.eff_porosity = s.soil.eff_porosity;
  d.qflx_infl = s.water.qflx_infl;
  d.qflx_h2osfc_surf = s.water.qflx_h2osfc_surf;
  d.qflx_gross_infl_soil = s.water.qflx_gross_infl_soil;
  d.qflx_gross_evap_soil = s.water.qflx_gross_evap_soil;

  return d;
}

RootWaterUpdateData BuildRootWaterUpdateViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  (void)elm;
  RootWaterUpdateData d;

  d.numCols = s.nc;
  d.numPatches = s.np;
  d.numFilterC = s.numFilterHydrologyC;

  d.nlevbed = s.nlevbed;
  d.npfts = s.oneI;
  d.pfti = s.ident;

  d.rootr_patch = s.water.rootr_patch;
  d.qflx_tran_veg_patch = s.water.qflx_tran_veg;
  d.patch_wtcol = s.oneR;
  d.patch_active = s.active;

  d.qflx_tran_veg_col = s.water.qflx_tran_veg_col;
  d.filter_hydrologyc = s.filter_hydrologyc;

  d.rootr_col = s.soil.rootr_col;
  d.qflx_rootsoi = s.soil.qflx_rootsoi;

  return d;
}

BalanceCheckData BuildBalanceCheckViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  BalanceCheckData d;

  d.numCols = s.nc;
  d.numFilterC = s.numFilterNoLakeC;

  d.filter_nolakec = s.filter_nolakec;
  d.ctype = s.itype;
  d.col_npfts = s.oneI;
  d.col_pfti = s.ident;

  d.h2ocan = s.water.h2ocan;
  d.wtcol = s.oneR;

  d.h2ocan_col = s.water.h2ocan_col;
  d.h2osno = s.snowsoil.h2osno;
  d.h2osfc = s.water.h2osfc;
  d.wa = s.soil.wa;
  d.h2osoi_liq = s.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.snowsoil.h2osoi_ice_soi;
  d.total_plant_stored_h2o = s.water.total_plant_stored_h2o;

  d.begwb = s.water.begwb;

  // ── ColWaterBalanceCheck ──
  d.numFilterP = s.numFilterNoLakeP;
  d.numTopounits = elm->numTopounits;
  d.numGridcells = elm->numGridcells;
  d.dtime = elm->dtime;

  d.filter_nolakep = s.filter_nolakep;
  d.col_active = s.active;
  d.col_topounit = s.gridcell;
  d.col_gridcell = s.gridcell;
  d.patch_active = s.active;
  d.patch_column = s.ident;

  d.endwb = s.water.endwb;
  d.forc_rain = elm->cell.forc_rain;
  d.forc_snow = elm->cell.forc_snow;
  d.qflx_floodg = elm->cell.qflx_floodg;
  d.qflx_evap_tot = s.water.qflx_evap_tot_col;
  d.qflx_surf = s.water.qflx_surf;
  d.qflx_h2osfc_surf = s.water.qflx_h2osfc_surf;
  d.qflx_qrgwl = s.water.qflx_qrgwl;
  d.qflx_drain = s.water.qflx_drain;
  d.qflx_drain_perched = s.water.qflx_drain_perched;
  d.qflx_snwcp_ice = s.water.qflx_snwcp_ice_col;
  d.qflx_lnd2ocn = s.water.qflx_lnd2ocn;

  d.errh2o = s.water.errh2o;
  d.dwb = s.water.dwb;
  d.wbal_inv = s.water.wbal_inv;

  // ── Snow mass balance ──
  d.snl = s.snowsoil.snl;
  d.do_capsnow = s.snowsoil.do_capsnow;
  d.h2osno_old = s.water.h2osno_old;
  d.frac_sno_eff = s.snowsoil.frac_sno_eff;
  d.qflx_prec_grnd = s.water.qflx_prec_grnd_col;
  d.qflx_snow_grnd = s.snowsoil.qflx_snow_grnd;
  d.qflx_rain_grnd = s.snowsoil.qflx_rain_grnd;
  d.qflx_snow_h2osfc = s.water.qflx_snow_h2osfc;
  d.qflx_h2osfc_to_ice = s.energy.qflx_h2osfc_to_ice;
  d.qflx_dew_snow = s.snowsoil.qflx_dew_snow;
  d.qflx_dew_grnd = s.snowsoil.qflx_dew_grnd;
  d.qflx_sub_snow = s.snowsoil.qflx_sub_snow;
  d.qflx_evap_grnd = s.snowsoil.qflx_evap_grnd_col;
  d.qflx_snow_melt = s.snowsoil.qflx_snow_melt;
  d.qflx_snwcp_liq = s.water.qflx_snwcp_liq_col;
  d.qflx_sl_top_soil = s.snowsoil.qflx_sl_top_soil;

  d.errh2osno = s.water.errh2osno;
  d.snow_sources = s.water.snow_sources;
  d.snow_sinks = s.water.snow_sinks;

  d.forc_lwrad = s.forcLwDown;
  d.forc_solad = s.forcSolad;
  d.forc_solai = s.forcSolai;
  d.fsa = s.energy.fsa;
  d.fsr = s.energy.fsr;
  d.sabv = s.energy.sabv;
  d.sabg_chk = s.energy.sabg_chk;
  d.eflx_lwrad_out = s.energy.eflx_lwrad_out;
  d.eflx_lwrad_net = s.energy.eflx_lwrad_net;
  d.eflx_sh_tot = s.energy.eflx_sh_tot;
  d.eflx_lh_tot = s.energy.eflx_lh_tot;
  d.eflx_soil_grnd = s.energy.eflx_soil_grnd;

  d.errsol = s.energy.errsol;
  d.errlon = s.energy.errlon;
  d.errseb = s.energy.errseb;
  d.netrad = s.energy.netrad;

  return d;
}

SoilHydrologyData BuildSoilHydrologyViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  SoilHydrologyData d;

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
  d.nlevbed = s.nlevbed;
  d.snl = s.snowsoil.snl;
  d.lun_urbpoi = s.urbpoi;

  d.dz = s.thermal.dz_soi;
  d.z = s.thermal.zc_soi;
  d.zi = s.thermal.zi_soi;

  d.watsat = s.soil.watsat_soi;
  d.sucsat = s.soil.sucsat;
  d.bsw = s.soil.bsw;
  d.hksat = s.soil.hksat;
  d.eff_porosity = s.soil.eff_porosity;
  d.hkdepth = s.soil.hkdepth;
  d.topo_slope = s.soil.topo_slope;

  d.h2osoi_liq = s.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.snowsoil.h2osoi_ice_soi;
  d.h2osoi_vol = s.water.h2osoi_vol;
  d.icefrac = s.soil.icefrac;
  d.t_soisno = s.thermal.t_soisno_soi;
  d.zwt = s.soil.zwt;
  d.zwt_perched = s.soil.zwt_perched;
  d.frost_table = s.soil.frost_table;
  d.wa = s.soil.wa;
  d.h2osfc = s.water.h2osfc;

  d.qcharge = s.soil.qcharge;
  d.frac_h2osfc = s.water.frac_h2osfc;
  d.qflx_dew_grnd = s.snowsoil.qflx_dew_grnd;
  d.qflx_dew_snow = s.snowsoil.qflx_dew_snow;
  d.qflx_sub_snow = s.snowsoil.qflx_sub_snow;
  d.qflx_drain = s.water.qflx_drain;
  d.qflx_drain_perched = s.water.qflx_drain_perched;
  d.qflx_rsub_sat = s.water.qflx_rsub_sat;
  d.qflx_lnd2ocn = s.water.qflx_lnd2ocn;
  d.qflx_qrgwl = s.water.qflx_qrgwl;
  d.qflx_snwcp_ice = s.water.qflx_snwcp_ice_col;
  d.qflx_snwcp_liq = s.water.qflx_snwcp_liq_col;

  return d;
}

HydrologyDrainageData BuildHydrologyDrainageViewUrban(kELMType elm, const UrbanSurfaceRef &s) {
  HydrologyDrainageData d;

  d.numCols = s.nc;
  d.numTopounits = elm->shared.numTopounits;
  d.numGridcells = elm->shared.numGridcells;
  d.numFilterC = s.numFilterNoLakeC;
  d.dtime = elm->dtime;

  d.ctype = s.itype;
  d.lun_itype = s.lunItype;
  d.lun_urbpoi = s.urbpoi;
  d.col_is_soil = s.zeroI;
  d.col_is_crop = s.zeroI;
  d.col_active = s.active;
  d.col_topounit = s.gridcell;
  d.col_gridcell = s.gridcell;

  d.h2ocan = s.water.h2ocan_col;
  d.h2osno = s.snowsoil.h2osno;
  d.h2osfc = s.water.h2osfc;
  d.wa = s.soil.wa;
  d.begwb = s.water.begwb;
  d.total_plant_stored_h2o = s.water.total_plant_stored_h2o;

  d.dz = s.thermal.dz_soi;
  d.h2osoi_liq = s.snowsoil.h2osoi_liq_soi;
  d.h2osoi_ice = s.snowsoil.h2osoi_ice_soi;

  d.qflx_evap_tot = s.water.qflx_evap_tot_col;
  d.qflx_irrig = s.water.qflx_irrig;
  d.f_surf_col = s.water.f_surf_col;

  d.forc_rain = elm->cell.forc_rain;
  d.forc_snow = elm->cell.forc_snow;
  d.qflx_floodg = elm->cell.qflx_floodg;
  d.filter_nolakec = s.filter_nolakec;

  d.h2osoi_liq_depth_intg = s.water.h2osoi_liq_depth_intg;
  d.h2osoi_ice_depth_intg = s.water.h2osoi_ice_depth_intg;
  // These aliased the *_in slots until 2026-09-01, which was correct only
  // while nothing on the coupled path produced them: the *_in slots are fed
  // by kELMSet* setters that exist for the isolated replay harness and that
  // the Fortran side never calls, so this kernel was computing qflx_runoff
  // from a set of identically-zero inputs. SurfaceRunoffInfiltration produces the first
  // three, and the WaterTable/Drainage port now produces the rest, so point
  // at the real state. The replay test is unaffected -- it builds its own
  // HydrologyDrainageData and calls HydrologyDrainageNatural directly.
  d.qflx_drain = s.water.qflx_drain;
  d.qflx_drain_perched = s.water.qflx_drain_perched;
  d.qflx_surf = s.water.qflx_surf;
  d.qflx_h2osfc_surf = s.water.qflx_h2osfc_surf;
  d.qflx_infl = s.water.qflx_infl;
  d.qflx_rsub_sat = s.water.qflx_rsub_sat;
  d.qflx_lnd2ocn = s.water.qflx_lnd2ocn;
  d.qflx_qrgwl = s.water.qflx_qrgwl;
  d.qflx_snwcp_ice = s.water.qflx_snwcp_ice_col;

  d.h2osoi_vol = s.water.h2osoi_vol;
  d.endwb = s.water.endwb;
  d.qflx_runoff = s.water.qflx_runoff;
  d.qflx_glcice_frz = s.water.qflx_glcice_frz;
  d.qflx_irr_demand = s.water.qflx_irr_demand;

  return d;
}

/// One column of a surface: its state into the solve's _p1 layout.
KOKKOS_INLINE_FUNCTION
void ExpandSoilTemperatureColumnUrban(const UrbanSurfaceRef &r, const int c) {
  const int nlev = r.thermal.nlev;
  // Counterpart of the collapse below. SoilTemperature works in the _p1
  // layout -- snow[0..NLEVSNO-1], a standing-surface-water node at NLEVSNO,
  // then soil -- and _p1 was written only by the init push and by
  // SoilTemperature itself. Nothing carried SoilWater's updates back into it,
  // so its phase change ran on a soil column that drifted from the real one
  // for the whole run (H9). 1x1_brazil never freezes, so it could not show
  // this; a freezing case would.
  constexpr int nlevsno = NLEVSNO;
  for (int j = 0; j < nlevsno; ++j) {
    const int sj = ElmSnowSlot(j);   // _p1 is ELM-ordered
    r.energy.t_soisno_p1(c, j)   = r.snowsoil.t_soisno_sno(c, sj);
    r.water.h2osoi_liq_p1(c, j) = r.snowsoil.h2osoi_liq_sno(c, sj);
    r.water.h2osoi_ice_p1(c, j) = r.snowsoil.h2osoi_ice_sno(c, sj);
  }
  // The standing-surface-water node: liquid is h2osfc, no ice, and it
  // sits at the surface-water temperature.
  r.energy.t_soisno_p1(c, nlevsno)   = r.energy.t_h2osfc(c);
  r.water.h2osoi_liq_p1(c, nlevsno) = r.water.h2osfc(c);
  r.water.h2osoi_ice_p1(c, nlevsno) = 0.0;

  // The surface's own layers (thermal.nlev: NLEVGRND, or nlevurb on a
  // roof or wall); deeper _p1 slots keep their spval.
  for (int j = 0; j < nlev; ++j) {
    const int pj = nlevsno + 1 + j;
    r.energy.t_soisno_p1(c, pj)   = r.thermal.t_soisno_soi(c, j);
    r.water.h2osoi_liq_p1(c, pj) = r.snowsoil.h2osoi_liq_soi(c, j);
    r.water.h2osoi_ice_p1(c, pj) = r.snowsoil.h2osoi_ice_soi(c, j);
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
  r.energy.zi_p1(c, nlevsno) = 0.0;
  const int nsnow = -r.snowsoil.snl(c);
  for (int sslot = 0; sslot < nsnow; ++sslot) {
    const int e = ElmSnowSlot(sslot);   // _p1 is ELM-ordered
    const double dzs = r.snowsoil.dz_sno(c, sslot);
    const double dz_geom = (sslot == nsnow - 1)
        ? dzs - r.snowsoil.dz_snowf_top(c) : dzs;
    r.energy.dz_p1(c, e) = dzs;
    r.energy.z_p1(c, e)  = r.energy.zi_p1(c, e + 1) - 0.5 * dz_geom;
    r.energy.zi_p1(c, e) = r.energy.zi_p1(c, e + 1) - dz_geom;
  }
  r.snowsoil.dz_snowf_top(c) = 0.0;
  for (int sslot = nsnow; sslot < nlevsno; ++sslot) {
    const int e = ElmSnowSlot(sslot);
    r.energy.dz_p1(c, e) = 0.0;
    r.energy.z_p1(c, e)  = 0.0;
    r.energy.zi_p1(c, e) = 0.0;
  }
  const double dz_ssw = r.water.h2osfc(c) / 1000.0;
  r.energy.dz_p1(c, nlevsno) = dz_ssw;
  r.energy.z_p1(c, nlevsno)  = 0.5 * dz_ssw;
}

/// One column of a surface: the solve's _p1 result back to its state.
KOKKOS_INLINE_FUNCTION
void CollapseSoilTemperatureColumnUrban(const UrbanSurfaceRef &r, const int c) {
  const int nlev = r.thermal.nlev;
  const auto &fact_out = r.fact_out;
  constexpr int nlevsno = NLEVSNO;
  constexpr int nlevgrnd = NLEVGRND;
  for (int j = 0; j < nlevsno; ++j) {
    r.energy.t_soisno(c, j) = r.energy.t_soisno_p1(c, j);
    r.water.h2osoi_liq(c, j) = r.water.h2osoi_liq_p1(c, j);
    r.water.h2osoi_ice(c, j) = r.water.h2osoi_ice_p1(c, j);
    r.energy.fact(c, j) = fact_out(c, j);
  }

  for (int j = 0; j < nlevgrnd; ++j) {
    const int old_idx = nlevsno + j;
    const int new_idx = nlevsno + 1 + j;
    r.energy.t_soisno(c, old_idx) = r.energy.t_soisno_p1(c, new_idx);
    r.water.h2osoi_liq(c, old_idx) = r.water.h2osoi_liq_p1(c, new_idx);
    r.water.h2osoi_ice(c, old_idx) = r.water.h2osoi_ice_p1(c, new_idx);
    r.energy.fact(c, old_idx) = fact_out(c, new_idx);
  }

  // Scatter to the split views as well. Without this SoilTemperature's
  // phase-change result never reaches the _soi arrays SoilWater reads --
  // the Fortran round-trip was the only thing reconciling them, and the
  // device carried two disagreeing copies of the soil column.
  for (int j = 0; j < nlevsno; ++j) {
    const int sj = ElmSnowSlot(j);   // _p1 is ELM-ordered
    r.snowsoil.t_soisno_sno(c, sj)   = r.energy.t_soisno_p1(c, j);
    r.snowsoil.h2osoi_liq_sno(c, sj) = r.water.h2osoi_liq_p1(c, j);
    r.snowsoil.h2osoi_ice_sno(c, sj) = r.water.h2osoi_ice_p1(c, j);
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
    r.thermal.t_soisno_soi(c, j)   = r.energy.t_soisno_p1(c, new_idx);
    r.snowsoil.h2osoi_liq_soi(c, j) = r.water.h2osoi_liq_p1(c, new_idx);
    r.snowsoil.h2osoi_ice_soi(c, j) = r.water.h2osoi_ice_p1(c, new_idx);
  }
}

// ═══════════════════════════════════════════════════════════════════════
// Init: filters, constant topology, stand-ins, scratch
// ═══════════════════════════════════════════════════════════════════════

/// The active landunits (ELM's filter_urbanc for each surface; the pervious
/// road's are also its urban hydrologyc), from urban.active as the driver
/// seeded it; the constant topology; the stand-ins for members a surface
/// does not carry; per-call scratch.
// ELM: filterMod :: setFilters (urban members)
void UrbanBuildFilters(_p_kELM &e) {
  auto &a = e.urbanAux;
  const int nl = e.numUrbanLandunits;
  const int n = nl > 0 ? nl : 1;
  auto act = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), e.urban.active);
  std::vector<int> all;
  for (int k = 0; k < nl; ++k)
    if (act(k) != 0) all.push_back(k);
  a.numActive = static_cast<int>(all.size());
  a.filter_active = Array1DI4("urb_filter_active", all.empty() ? 1 : all.size());
  {
    auto h = Kokkos::create_mirror_view(a.filter_active);
    for (size_t i = 0; i < all.size(); ++i) h(i) = all[i];
    Kokkos::deep_copy(a.filter_active, h);
  }
  a.ident = Array1DI4("urb_ident", n);
  {
    auto h = Kokkos::create_mirror_view(a.ident);
    for (int k = 0; k < n; ++k) h(k) = k;
    Kokkos::deep_copy(a.ident, h);
  }
  for (int s = 0; s < NSURF; ++s) {
    a.itype[s] = Array1DI4("urb_itype", n);
    Kokkos::deep_copy(a.itype[s], ICOL_ROOF + s);   // 71..75, ELM's column order
  }
  a.oneI = Array1DI4("urb_oneI", n);
  Kokkos::deep_copy(a.oneI, 1);
  a.zeroI = Array1DI4("urb_zeroI", n);
  Kokkos::deep_copy(a.zeroI, 0);
  a.oneR = Array1DReal("urb_oneR", n);
  Kokkos::deep_copy(a.oneR, 1.0);

  // A wall holds no snow and no water: zero, snl 0, and CanopyHydrology's
  // urban frac_sno_eff = 1 (the walls no longer run CanopyHydrology).
  for (int w = 0; w < 2; ++w) {
    a.wallSnow[w] = SnowSoilColumnData(n, NLEVURB);
    Kokkos::deep_copy(a.wallSnow[w].frac_sno_eff, 1.0);
    a.wallWater[w] = UrbanSurfaceWaterData(n);
  }
  // Roof and walls have no road soil: ELM's spval soil properties (the roof's
  // and walls' columns in ELM's soilstate/soilhydrology types).
  for (int i = 0; i < 3; ++i) {
    UrbanRoadSoilData r(n);
    for (auto v : {r.watsat, r.watsat_soi, r.bsw, r.sucsat, r.hksat, r.watfc, r.tkmg,
                   r.tkdry, r.tksatu, r.csol, r.watdry, r.watopt})
      Kokkos::deep_copy(v, SPVAL);
    for (auto v : {r.wa, r.zwt, r.zwt_perched, r.frost_table, r.soilalpha_u})
      Kokkos::deep_copy(v, SPVAL);
    a.noRoadSoil[i] = r;
  }

  a.t_grnd0 = Array1DR8("urb_t_grnd0", n);
  a.tinc = Array1DR8("urb_tinc", n);
  a.egsmax = Array1DR8("urb_egsmax", n);
  a.topsoil_evap_tot = Array1DR8("urb_topsoil_evap_tot", n);
  a.egirat = Array1DR8("urb_egirat", n);
  for (int s = 0; s < NSURF; ++s) {
    a.fact_out[s] = Array2DR8("urb_fact_out", n, NLEVTOT_P1);
    a.fn_out[s] = Array2DR8("urb_fn_out", n, NLEVTOT_P1);
  }
  a.built = true;
}

// ═══════════════════════════════════════════════════════════════════════
// Top of step: forcing and the water inventory
// ═══════════════════════════════════════════════════════════════════════

/// The cell's static surface parameters (surfdata- and slope-derived; ELM
/// sets them per column, identically for every column of a cell), from
/// `cell`. Copied at the first urban step, because the driver pushes them
/// only then (kelm_soil_kernel_init), after urban init. hkdepth is ELM's
/// fdrain default, 0.4 m, which UrbanRoadSoilData carries from construction.
void UrbanCopyCellStatics(_p_kELM &e) {
  const int nl = e.numUrbanLandunits;
  const auto cell = e.cell;
  const auto u = e.urban;
  const auto &a = e.urbanAux;
  const UrbanRoadSoilData soils[5] = {a.noRoadSoil[0], a.noRoadSoil[1], a.noRoadSoil[2],
                                      u.imperviousRoadSoil, u.perviousRoadSoil};
  for (const auto &rs : soils) {
    Kokkos::parallel_for("UrbanCellStaticsSoil", nl, KOKKOS_LAMBDA(const int k) {
      const int g = u.gridcell(k);
      rs.topo_slope(k) = cell.topo_slope(g);
      rs.wtfact(k)     = cell.wtfact(g);
      rs.smpmin(k)     = cell.smpmin(g);
    });
  }
  for (int s = 0; s < NSURF; ++s) {
    const auto en = Energy(u, s);
    Kokkos::parallel_for("UrbanCellStaticsEnergy", nl, KOKKOS_LAMBDA(const int k) {
      en.eflx_bot(k) = 0.0;
    });
  }
  // The heat solve's _p1 slots below a roof's or wall's layers (it has
  // nlevurb of the NLEVGRND soil slots): spval, as ELM leaves them, and never
  // written (the expand/collapse run over the surface's own layers). Set at
  // the first urban step, so a run without urban physics keeps them 0; on a
  // continue run they equal the restart's.
  for (int s = 0; s < NSURF; ++s) {
    if (Thermal(u, s).nlev == NLEVGRND) continue;
    const int nlev = Thermal(u, s).nlev;
    const auto en = Energy(u, s);
    const bool wet = (s == S_ROOF);
    const auto wa = wet ? Wet(u, s).water : UrbanSurfaceWaterData();
    Kokkos::parallel_for("UrbanDeepP1", nl, KOKKOS_LAMBDA(const int k) {
      for (int j = nlev; j < NLEVGRND; ++j) {
        en.t_soisno_p1(k, NLEVSNO + 1 + j) = SPVAL;
        if (wet) {
          wa.h2osoi_liq_p1(k, NLEVSNO + 1 + j) = SPVAL;
          wa.h2osoi_ice_p1(k, NLEVSNO + 1 + j) = SPVAL;
        }
      }
    });
  }

  for (int s : WET) {
    const auto ss = Wet(u, s).snowsoil;
    const auto wa = Wet(u, s).water;
    Kokkos::parallel_for("UrbanCellStaticsWet", nl, KOKKOS_LAMBDA(const int k) {
      ss.n_melt(k) = cell.n_melt(u.gridcell(k));
      wa.qflx_irrig(k) = 0.0;
      wa.total_plant_stored_h2o(k) = 0.0;
    });
  }
  Kokkos::fence();
}

/// The urban surface's forcing, taken on the device from its cell
/// (`cell`). Forcing heights are ELM's urban ones, forc_hgt + z_0_town +
/// z_d_town (CanopyTemperature, urbpoi branch).
// ELM: CanopyTemperatureMod :: CanopyTemperature (forc_hgt_*_patch, urbpoi)
void UrbanGatherForcing(_p_kELM &e) {
  if (!e.urbanPhysicsOn) UrbanCopyCellStatics(e);
  e.urbanPhysicsOn = true;
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const CellData *Cl = e.cellDevice.Sync(&e.cell);
  const int nl = dv.nl;
  const bool finetop = e.useFinetopRad;
  Kokkos::parallel_for("UrbanGatherForcing", nl,
      KOKKOS_LAMBDA(const int k) {
        const UrbanData &u = *U;
        const CellData &cell = *Cl;
        const int g = u.gridcell(k);
        const double hgt = cell.forc_hgt(g);
        u.forcT(k)      = cell.forc_t(g);
        u.forcTh(k)     = cell.forc_th(g);
        u.forcQ(k)      = cell.forc_q(g);
        u.forcPbot(k)   = cell.forc_pbot(g);
        u.forcRho(k)    = cell.forc_rho(g);
        u.forcU(k)      = cell.forc_u(g);
        u.forcV(k)      = cell.forc_v(g);
        u.forcLwDown(k) = cell.forc_lwrad(g);
        u.forcRain(k)   = cell.forc_rain(g);
        u.forcSnow(k)   = cell.forc_snow(g);
        u.forcHgtU(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        u.forcHgtT(k)   = hgt + u.z0Town(k) + u.zDTown(k);
        for (int b = 0; b < NUMRAD; ++b) {
          u.forcSolad(k, b) = cell.forc_solad(g, b);
          u.forcSolai(k, b) = cell.forc_solai(g, b);
        }
        // Plane-parallel: UrbanRadiation's and urban fsr's forcing. With
        // fineTOP off the cell's *_pp views are not kept, and PP is the
        // forcing itself (ELM's UrbanRadiation copies top_af into *_pp).
        u.forcLwDownPP(k) = finetop ? cell.forc_lwrad_pp(g) : cell.forc_lwrad(g);
        for (int b = 0; b < NUMRAD; ++b) {
          u.forcSoladPP(k, b) = finetop ? cell.forc_solad_pp(g, b) : cell.forc_solad(g, b);
          u.forcSolaiPP(k, b) = finetop ? cell.forc_solai_pp(g, b) : cell.forc_solai(g, b);
        }
      });
  {
    Kokkos::parallel_for("UrbanGatherForcingWet", NWET * nl,
        KOKKOS_LAMBDA(const int i) {
          const UrbanData &u = *U;
          const CellData &cell = *Cl;
          const auto &ss = Wet(u, WetSurface(i / nl)).snowsoil;
          const int k = i % nl;
          const int g = u.gridcell(k);
          // ELM elm_drv_init: the snow layers' ice fraction at the start of
          // the step, which compaction's non-soil melt branch reads.
          for (int sl = 0; sl < -ss.snl(k); ++sl)
            ss.frac_iceold(k, ElmSnowSlot(sl)) = ss.h2osoi_ice_sno(k, sl) /
                (ss.h2osoi_liq_sno(k, sl) + ss.h2osoi_ice_sno(k, sl));
          ss.forc_t_col(k) = cell.forc_t(g);
          for (int a = 0; a < NFORCAER; ++a) ss.forc_aer(k, a) = cell.forc_aer(g, a);
        });
  }
  Kokkos::fence();
}

/// Water inventory at the top of the step, through the same inventory the
/// natural columns use (BalanceCheckImpl), whose urban branches -- roof and
/// impervious road hold snow and their layers only, the roof over nlevurb
/// -- were already ELM's. Walls hold no water.
// ELM: BalanceCheckMod :: BeginColWaterBalance (urban branches)
void UrbanBeginWaterBalance(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  for (int s : WET) {
    auto d = BuildBalanceCheckViewUrban(Handle(e), dv.ref[s]);
    BeginColWaterBalanceColumn(d);
  }
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyHydrology (roof and roads; the walls receive no precipitation)
// ═══════════════════════════════════════════════════════════════════════

/// No canopy: precipitation reaches the ground directly. The column part is
/// the natural kernel's, run with ELM's urban differences (uniform new-snow
/// depth, frac_sno_eff = 1); surface water is never held on urban columns
/// (FracH2OSfc's non-soil branch).
// ELM: CanopyHydrologyMod :: CanopyHydrology (urbpoi), FracH2OSfc (non-soil)
void UrbanCanopyHydrology(_p_kELM &e, double dtime) {
  const UrbanDevice dv = Device(e);
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  {
    Kokkos::parallel_for("UrbanCanopyHydrology", NWET * na,
        KOKKOS_LAMBDA(const int i) {
          const UrbanSurfaceRef &r = R[WetSurface(i / na)];
          const int c = r.filter_urbanc(i % na);
          const int p = r.ident(c);
          const double rain = r.forcRain(p);
          const double snow = r.forcSnow(p);
          const bool cap = r.snowsoil.do_capsnow(c) != 0;
          r.water.h2ocan(p) = 0.0;
          r.water.qflx_prec_intr(p) = 0.0;
          r.water.qflx_prec_grnd(p) = rain + snow;
          r.water.qflx_snow_grnd_patch(p) = cap ? 0.0 : snow;
          r.water.qflx_rain_grnd_patch(p) = cap ? 0.0 : rain;
          // Capped precipitation leaves as snow-capping runoff; set every
          // step as ELM does (CanopyHydrologyMod.F90:439-447), so the dew
          // SoilFluxes adds under capping does not carry over.
          r.water.qflx_snwcp_liq(p) = cap ? rain : 0.0;
          r.water.qflx_snwcp_ice(p) = cap ? snow : 0.0;
          r.water.fwet(p) = 0.0;
          r.water.fdry(p) = 0.0;
          // p2c, one patch of weight 1 per column
          r.snowsoil.qflx_snow_grnd(c) = r.water.qflx_snow_grnd_patch(p);
          r.snowsoil.qflx_rain_grnd(c) = r.water.qflx_rain_grnd_patch(p);
          r.water.qflx_prec_grnd_col(c) = r.water.qflx_prec_grnd(p);
          r.water.qflx_floodc(c) = 0.0;     // no flood coupling
          CanopyHydrologyColumn(c, r.snowsoil, dtime, /*urbpoi=*/true);
          r.water.frac_h2osfc(c) = 0.0;
          r.water.frac_h2osfc_act(c) = 0.0;
        });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanRadiation (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// The kernel reads each surface's t_grnd (as the previous step left it --
/// ELM runs UrbanRadiation before CanopyTemperature), emissivity and snow
/// fraction from its record and writes its longwave and absorbed solar there;
/// then per surface what else ELM's UrbanRadiation writes, and the reflected
/// solar SurfaceRadiation computes for urban patches from UrbanAlbedo's patch
/// albedos.
// ELM: UrbanRadiationMod :: UrbanRadiation; SurfaceRadiationMod :: SurfaceRadiation (urban fsr)
void UrbanRadiationCoupled(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const int nl = dv.nl;
  ComputeUrbanRadiation(e, U);

  {
    Kokkos::parallel_for("UrbanRadiationPatch", NSURF * nl, KOKKOS_LAMBDA(const int i) {
      const UrbanData &u = *U;
      const auto &en = Energy(u, i / nl);
      const int k = i % nl;
      if (u.active(k) == 0) return;
      en.sabv(k)  = 0.0;
      en.fsa(k)   = en.sabv(k) + en.sabg(k);
      en.fsr_vis_d(k) = en.albd(k, 0) * u.forcSoladPP(k, 0);
      en.fsr_nir_d(k) = en.albd(k, 1) * u.forcSoladPP(k, 1);
      en.fsr_vis_i(k) = en.albi(k, 0) * u.forcSolaiPP(k, 0);
      en.fsr_nir_i(k) = en.albi(k, 1) * u.forcSolaiPP(k, 1);
      en.fsr(k) = en.fsr_vis_d(k) + en.fsr_nir_d(k) + en.fsr_vis_i(k) + en.fsr_nir_i(k);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// CanopyTemperature (urban branch)
// ═══════════════════════════════════════════════════════════════════════

// ELM: CanopyTemperatureMod :: CanopyTemperature (urban columns and patches)
void UrbanCanopyTemperature(_p_kELM &e) {
  TimerStart("kELM::Urban::MakeRef", 2);
  const UrbanDevice dv = Device(e);
  TimerStop("kELM::Urban::MakeRef", 2);
  TimerStart("kELM::Urban::Refresh", 2);
  RefreshCombinedUrban(dv);
  TimerStop("kELM::Urban::Refresh", 2);
  const UrbanData *U = dv.U;
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  {
    KELM_TIMER("kELM::CanopyTemperature::UrbanKernel", 2);
    Kokkos::parallel_for("UrbanCanopyTemperature", NSURF * na,
        KOKKOS_LAMBDA(const int i) {
          const UrbanData &u = *U;
          const UrbanSurfaceRef &r = R[i / na];
          const auto &rs = r.soil;            // RoadSoil(e, s)
          const int c = r.filter_urbanc(i % na);
          const int ct = r.itype(c);
          const int snl = r.snowsoil.snl(c);

          // Saved temperatures; roof and wall layers below nlevurb do not exist.
          for (int j = 0; j < NLEVTOT; ++j) {
            const bool absent = IsRoofOrWall(ct) && j >= NLEVSNO + NLEVURB;
            r.energy.t_ssbef(c, j) = absent ? SPVAL : r.energy.t_soisno(c, j);
          }
          r.energy.t_h2osfc_bef(c) = r.energy.t_h2osfc(c);

          // Ground temperature: the snow/soil blend (frac_h2osfc is 0 here).
          const double fse = r.snowsoil.frac_sno_eff(c);
          const double fh2o = r.water.frac_h2osfc(c);
          const int jtop = NLEVSNO + snl;                 // ELM-ordered top layer
          const double t1 = r.energy.t_soisno(c, NLEVSNO);
          double tg;
          if (snl < 0) {
            tg = fse * r.energy.t_soisno(c, jtop) + (1.0 - fse - fh2o) * t1 + fh2o * r.energy.t_h2osfc(c);
          } else {
            tg = (1.0 - fh2o) * t1 + fh2o * r.energy.t_h2osfc(c);
          }
          r.energy.t_grnd(c) = tg;

          // Humidity reduction per surface.
          const double fsno = r.snowsoil.frac_sno(c);
          double qred = 1.0;
          if (ct == ICOL_ROAD_PERV) {
            double hr = 0.0;
            const int nlb = r.nlevbed(c);
            for (int j = 0; j < nlb; ++j) {
              const double dzj = r.thermal.dz_soi(c, j);
              double fac = 0.0;
              if (r.thermal.t_soisno_soi(c, j) >= TFRZ) {
                const double vol_ice = Kokkos::fmin(r.soil.watsat(c, j),
                                                    r.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE));
                const double effp = r.soil.watsat(c, j) - vol_ice;
                const double vol_liq = Kokkos::fmin(effp, r.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O));
                fac = Kokkos::fmin(Kokkos::fmax(vol_liq - rs.watdry(c, j), 0.0) /
                                   (rs.watopt(c, j) - rs.watdry(c, j)), 1.0);
              }
              rs.rootr_road_perv(c, j) = rs.rootfr_road_perv(c, j) * fac;
              hr += rs.rootr_road_perv(c, j);
            }
            qred = (1.0 - fsno) * hr + fsno;
            if (hr > 0.0) {
              for (int j = 0; j < NLEVSOI; ++j) rs.rootr_road_perv(c, j) /= hr;
            }
            rs.soilalpha_u(c) = qred;
          } else if (ct == ICOL_SUNWALL || ct == ICOL_SHADEWALL) {
            qred = 0.0;
            rs.soilalpha_u(c) = SPVAL;
          } else {                                        // roof, impervious road
            qred = 1.0;
            rs.soilalpha_u(c) = SPVAL;
          }

          const double pbot = r.forcPbot(c);
          const double qbot = r.forcQ(c);
          double es, esdT, qsatg, qsatgdT;
          QSat(tg, pbot, es, esdT, qsatg, qsatgdT);
          double qg = qred * qsatg;
          double dqgdT = qred * qsatgdT;
          if (qsatg > qbot && qbot > qred * qsatg) {
            qg = qbot;
            dqgdT = 0.0;
          }
          r.energy.qg(c) = qg;
          r.energy.dqgdT(c) = dqgdT;
          r.energy.qg_snow(c) = qg;
          r.energy.qg_soil(c) = qg;
          r.energy.qg_h2osfc(c) = qg;

          // emg: urban columns keep their cold-start surface emissivity.
          // htvp from the top layer's phase.
          const double liq_top = (snl < 0) ? r.snowsoil.h2osoi_liq_sno(c, -snl - 1) : r.snowsoil.h2osoi_liq_soi(c, 0);
          const double ice_top = (snl < 0) ? r.snowsoil.h2osoi_ice_sno(c, -snl - 1) : r.snowsoil.h2osoi_ice_soi(c, 0);
          r.energy.htvp(c) = (liq_top <= 0.0 && ice_top > 0.0) ? HSUB : HVAP;
          r.energy.z0mg(c) = (fsno > 0.0) ? ZSNO : ZLND;
          r.energy.z0hg(c) = r.energy.z0mg(c);
          r.energy.z0qg(c) = r.energy.z0mg(c);
          r.energy.zii(c) = 1000.0;
          r.energy.thv(c) = r.forcTh(c) * (1.0 + 0.61 * qbot);

          // Patch: flux accumulators zeroed, as for every no-lake patch.
          const int p = r.ident(c);
          r.energy.eflx_sh_tot(p) = 0.0;
          r.energy.eflx_lh_tot(p) = 0.0;
          r.energy.eflx_sh_veg(p) = 0.0;
          r.water.qflx_evap_tot(p) = 0.0;
          r.water.qflx_evap_veg(p) = 0.0;
          r.water.qflx_tran_veg(p) = 0.0;
          r.energy.cgrnd(p) = 0.0;
          r.energy.cgrnds(p) = 0.0;
          r.energy.cgrndl(p) = 0.0;
          r.energy.thm(p) = u.forcT(c) + 0.0098 * r.forcHgtT(p);
        });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanFluxes (coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Inputs the kernel takes from the surfaces (t_grnd, qg, dqgdT as
/// CanopyTemperature left them; ELM's roof/impervious-road wet fractions;
/// the pervious road's frac_sno and soilalpha_u), the kernel, then what
/// ELM's UrbanFluxes writes beyond it: the per-patch fluxes and derivatives,
/// stress, 2 m values, the pervious road's root fractions, the building
/// temperature, and the landunit anthropogenic heat (urban_hac = 'ON':
/// air-conditioning heat, no waste heat; urban_traffic off).
// ELM: UrbanFluxesMod :: UrbanFluxes
void UrbanFluxesCoupled(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const UrbanSurfaceRef *R = dv.R;
  const int nl = dv.nl;
  const int na = dv.na;
  const double pondmx_urban = e.pondmx_urban;

  Kokkos::parallel_for("UrbanFluxesPrep", nl, KOKKOS_LAMBDA(const int k) {
    const UrbanData &u = *U;
    if (u.active(k) == 0) return;
    // ELM's fwet from snow depth, else from the top layer's water against
    // pondmx_urban (ELM's literal 0.666666666666 exponent).
    for (int s = 0; s < 2; ++s) {
      const SnowSoilColumnData &ss = (s == 0) ? u.roof.snowsoil : u.imperviousRoad.snowsoil;
      double fwet;
      if (ss.snow_depth(k) > 0.0) {
        fwet = Kokkos::fmin(ss.snow_depth(k) / 0.05, 1.0);
      } else {
        fwet = Kokkos::pow(Kokkos::fmax(0.0, ss.h2osoi_liq_soi(k, 0) + ss.h2osoi_ice_soi(k, 0))
                           / pondmx_urban, 0.666666666666);
        fwet = Kokkos::fmin(fwet, 1.0);
      }
      if (s == 0) u.fwetRoof(k) = fwet; else u.fwetImproad(k) = fwet;
    }
  });
  Kokkos::fence();

  ComputeUrbanFluxes(e, U);

  {
    Kokkos::parallel_for("UrbanFluxesPost", NSURF * na, KOKKOS_LAMBDA(const int i) {
      const UrbanData &u = *U;
      const int s = i / na;
      const UrbanSurfaceRef &r = R[s];
      const auto &rs = r.soil;              // RoadSoil(e, s)
      const bool perv = (s == S_PERR);
      const bool wall = (s == S_SUNW || s == S_SHDW);
      const int k = r.filter_urbanc(i % na);
      const int c = k;
      const int p = r.ident(c);
      const double rho = u.forcRho(k);
      r.energy.ram1(p)  = u.ramu(k);
      r.energy.ulrad(p) = 0.0;
      r.energy.dlrad(p) = 0.0;
      r.energy.cgrnd(p)  = r.energy.cgrnds(p) + r.energy.cgrndl(p) * r.energy.htvp(c);
      r.energy.taux(p) = -rho * u.forcU(k) / u.ramu(k);
      r.energy.tauy(p) = -rho * u.forcV(k) / u.ramu(k);
      r.energy.eflx_sh_snow(p)   = 0.0;
      r.energy.eflx_sh_soil(p)   = 0.0;
      r.energy.eflx_sh_h2osfc(p) = 0.0;
      r.energy.eflx_sh_tot(p)    = r.energy.eflx_sh_grnd(p);
      if (wall) r.water.qflx_evap_soi(p) = 0.0;  // walls exchange no moisture
      if (perv) r.water.qflx_evap_veg(p) = r.water.qflx_tran_veg(p);
      for (int j = 0; j < NLEVGRND; ++j)
        r.water.rootr_patch(p, j) = perv ? rs.rootr_road_perv(c, j) : 0.0;
      // 2 m values are the canyon air's.
      r.energy.t_ref2m(p)   = u.taf(k);
      r.energy.q_ref2m(p)   = u.qaf(k);
      double es, esdT, qs, qsdT;
      QSat(r.energy.t_ref2m(p), u.forcPbot(k), es, esdT, qs, qsdT);
      r.energy.rh_ref2m(p)   = Kokkos::fmin(100.0, r.energy.q_ref2m(p) / qs * 100.0);
      r.energy.t_veg(p) = u.forcT(k);
    });
  }

  Kokkos::parallel_for("UrbanBuildingTemperature", nl, KOKKOS_LAMBDA(const int k) {
    const UrbanData &u = *U;
    if (u.active(k) == 0) return;
    // Building temperature from the inner roof and wall layers.
    const double wr = u.wtRoof(k);
    const double hwr = u.canyonHWR(k);
    const double ht = u.htRoof(k);
    const double t_roof_in = u.roof.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double t_sun_in  = u.sunlitWall.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double t_shd_in  = u.shadedWall.thermal.t_soisno_soi(k, NLEVURB - 1);
    const double lngth_roof = (ht / hwr) * wr / (1.0 - wr);
    u.tBuilding(k) = (ht * (t_shd_in + t_sun_in) + lngth_roof * t_roof_in)
                   / (2.0 * ht + lngth_roof);

    // Anthropogenic heat, urban_hac = 'ON': air-conditioning heat from last
    // step's SoilTemperature, no waste heat; traffic off (factor 0).
    const double ac_roof = Kokkos::fabs(u.roof.energy.eflx_urban_ac(k));
    const double ac_sun  = Kokkos::fabs(u.sunlitWall.energy.eflx_urban_ac(k));
    const double ac_shd  = Kokkos::fabs(u.shadedWall.energy.eflx_urban_ac(k));
    u.eflxWasteheat(k) = 0.0;
    u.eflxHeatFromAc(k) = wr * ac_roof + (1.0 - wr) * (hwr * (ac_sun + ac_shd));
    u.eflxTraffic(k) = (1.0 - wr) * (1.0 - u.wtRoadPerv(k)) * u.eflxTrafficFactor(k);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilTemperature (every urban surface)
// ═══════════════════════════════════════════════════════════════════════

/// ELM's SoilTemperature urban path, in its order: the building temperature
/// held to its set points (which turns air conditioning or heating on); the
/// urban ground heat flux and its derivative; the urban layer thermal
/// properties; the solve (SoilTemperatureUrban, validated by replay); then
/// the air-conditioning and heating fluxes from the building heat flux.
/// Each phase runs once per surface. The walls' solve is SoilTemperatureUrban's
/// roof/wall branch, called for each wall on its own record, so a wall solver
/// with more layers can replace it there alone.
// ELM: SoilTemperatureMod :: SoilTemperature (urban), ComputeGroundHeatFluxAndDeriv (urbpoi), SoilThermProp (urban)
void UrbanSoilTemperature(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const UrbanSurfaceRef *R = dv.R;
  const int nl = dv.nl;
  const int na = dv.na;
  const double sb = SB;

  // Building temperature set points.
  Kokkos::parallel_for("UrbanBuildingSetPoints", nl, KOKKOS_LAMBDA(const int k) {
    const UrbanData &u = *U;
    if (u.active(k) == 0) return;
    u.coolOn(k) = 0;
    u.heatOn(k) = 0;
    if (u.tBuilding(k) > u.tBuildingMax(k)) {
      u.tBuilding(k) = u.tBuildingMax(k);
      u.coolOn(k) = 1;
    } else if (u.tBuilding(k) < u.tBuildingMin(k)) {
      u.tBuilding(k) = u.tBuildingMin(k);
      u.heatOn(k) = 1;
    }
  });
  Kokkos::fence();

  RefreshCombinedUrban(dv);

  {
    Kokkos::parallel_for("UrbanGroundHeatAndThermProp", NSURF * na,
        KOKKOS_LAMBDA(const int i) {
          const UrbanData &u = *U;
          const int s = i / na;
          const UrbanSurfaceRef &r = R[s];
          const auto &S = Rad(u, s);
          const auto &en = Energy(u, s);
          const int c = r.filter_urbanc(i % na);
          const int k = c;                  // column = landunit inside a record
          const int p = r.ident(c);
          const int ct = r.itype(c);
          const int snl = r.snowsoil.snl(c);
          const double wr = u.wtRoof(k);

          // ── Ground heat flux: urban columns use the net longwave (urban
          //    columns exchange it with each other) and add anthropogenic heat
          //    on the roads.
          const bool road = (ct == ICOL_ROAD_PERV || ct == ICOL_ROAD_IMPERV);
          r.energy.eflx_wasteheat(p)    = road ? u.eflxWasteheat(k) / (1.0 - wr) : 0.0;
          r.energy.eflx_heat_from_ac(p) = road ? u.eflxHeatFromAc(k) / (1.0 - wr) : 0.0;
          r.energy.eflx_traffic(p)      = road ? u.eflxTraffic(k) / (1.0 - wr) : 0.0;
          const double htvp = r.energy.htvp(c);
          const double gnet = r.energy.sabg(p) + r.energy.dlrad(p) - r.energy.eflx_lwrad_net(p)
              - (r.energy.eflx_sh_grnd(p) + r.water.qflx_evap_soi(p) * htvp + r.water.qflx_tran_veg(p) * HVAP)
              + r.energy.eflx_wasteheat(p) + r.energy.eflx_heat_from_ac(p) + r.energy.eflx_traffic(p);
          en.eflx_gnet(p) = gnet;
          en.eflx_anthro(p) = r.energy.eflx_wasteheat(p) + r.energy.eflx_traffic(p);
          const double tg = r.energy.t_grnd(c);
          const double dlwrad_emit = 4.0 * r.energy.emg(c) * sb * ElmPow3(tg);
          en.dgnetdT(p) = -r.energy.cgrnd(p) - dlwrad_emit;
          r.energy.hs_soil(c) = gnet;
          r.energy.hs_top_snow(c) = gnet;
          r.energy.hs_h2osfc(c) = gnet;
          r.energy.dhsdT(c) = en.dgnetdT(p);
          // Absorbed solar goes to the top active layer (_p1 slots: snow
          // ELM-ordered, soil layer 1 past the standing-water node).
          for (int j = 0; j < NLEVTOT; ++j) r.energy.sabg_lyr_col(c, j) = 0.0;
          r.energy.sabg_lyr_col(c, (snl < 0) ? (NLEVSNO + snl) : (NLEVSNO + 1)) = r.energy.sabg(p);
          r.energy.sabg_chk(p) = r.energy.sabg(p);

          // ── Urban layer thermal properties for the first nlevurb layers:
          //    roof and walls prescribed; impervious road prescribed over its
          //    top nlev_improad layers; soil (Johansen, de Vries) otherwise.
          en.t_building(c) = u.tBuilding(k);
          for (int js = 0; js < NLEVURB; ++js) {
            const double dzj = r.thermal.dz_soi(c, js);
            const bool prescribed = IsRoofOrWall(ct) ||
                (ct == ICOL_ROAD_IMPERV && js < u.nlevImproad(k));
            double thk, cv;
            const double liq = r.snowsoil.h2osoi_liq_soi(c, js);
            const double ice = r.snowsoil.h2osoi_ice_soi(c, js);
            if (prescribed) {
              thk = S.tkLayer(k, js);
              cv  = S.cvLayer(k, js) * dzj;
            } else {
              const double ws = r.soil.watsat(c, js);
              if (js + 1 > r.nlevbed(c)) {
                thk = 3.0;                                     // ELM thk_bedrock
              } else {
                const double satw = Kokkos::fmin(1.0, (liq / DENH2O + ice / DENICE) / (dzj * ws));
                if (satw > 0.1e-6) {
                  const double dke = (r.thermal.t_soisno_soi(c, js) >= TFRZ)
                                   ? Kokkos::fmax(0.0, Kokkos::log10(satw) + 1.0) : satw;
                  const double fl = (liq / (DENH2O * dzj)) /
                                    (liq / (DENH2O * dzj) + ice / (DENICE * dzj));
                  const double dksat = r.soil.tkmg(c, js) * Kokkos::pow(TKWAT, fl * ws)
                                     * Kokkos::pow(TKICE, (1.0 - fl) * ws);
                  thk = dke * dksat + (1.0 - dke) * r.soil.tkdry(c, js);
                } else {
                  thk = r.soil.tkdry(c, js);
                }
              }
              cv = r.soil.csol(c, js) * (1.0 - ws) * dzj + (ice * CPICE + liq * CPLIQ);
            }
            // Thin snow on a layerless column adds to layer 1's capacity.
            if (js == 0 && snl == 0 && r.snowsoil.h2osno(c) > 0.0) cv += CPICE * r.snowsoil.h2osno(c);
            en.thk_urban(c, js) = thk;
            en.cv_urban(c, js) = cv;
          }
          r.energy.xmf_h2osfc(c) = 0.0;
          r.energy.eflx_h2osfc_to_snow(c) = 0.0;
          r.energy.qflx_h2osfc_to_ice(c) = 0.0;
          r.snowsoil.qflx_snomelt(c) = 0.0;
          r.snowsoil.qflx_snow_melt(c) = 0.0;
        });
  }
  Kokkos::fence();

  // Expand, solve, collapse: one launch for every surface's landunits. Each
  // step reads and writes only its own column of its own surface (fact_out /
  // fn_out are per surface), so a column runs the three in sequence. The
  // solve is ELM's filter_urbanc: active landunits only.
  {
    SoilTemperatureData d[NSURF];
    for (int s = 0; s < NSURF; ++s) d[s] = BuildSoilTemperatureViewUrban(Handle(e), dv.ref[s]);
    const SoilTemperatureData *D = dv.cache->soilTemperatureDevice.Sync(d, NSURF);
    const int nl = dv.nl;
    Kokkos::parallel_for("SoilTemperatureUrban", NSURF * nl, KOKKOS_LAMBDA(const int i) {
      const int s = i / nl, c = i % nl;
      const UrbanSurfaceRef &r = R[s];
      ExpandSoilTemperatureColumnUrban(r, c);
      if (U->active(c) != 0) SoilTemperatureUrban(c, D[s]);
      CollapseSoilTemperatureColumnUrban(r, c);
    });
    Kokkos::fence();
  }

  // Air conditioning / heating from the building heat flux.
  {
    Kokkos::parallel_for("UrbanAcHeat", NSURF * na, KOKKOS_LAMBDA(const int i) {
      const UrbanData &u = *U;
      const auto &en = Energy(u, i / na);
      const int k = R[0].filter_urbanc(i % na);
      const double bh = en.eflx_building_heat(k);
      en.eflx_urban_ac(k)   = (u.coolOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
      en.eflx_urban_heat(k) = (u.coolOn(k) == 0 && u.heatOn(k) != 0) ? Kokkos::fabs(bh) : 0.0;
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// SoilFluxes (every urban surface)
// ═══════════════════════════════════════════════════════════════════════

// ELM: SoilFluxesMod :: SoilFluxes (urbpoi branches)
void UrbanSoilFluxes(_p_kELM &e) {
  TimerStart("kELM::Urban::MakeRef", 2);
  const UrbanDevice dv = Device(e);
  TimerStop("kELM::Urban::MakeRef", 2);
  TimerStart("kELM::Urban::Refresh", 2);
  RefreshCombinedUrban(dv);
  TimerStop("kELM::Urban::Refresh", 2);
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  {
    // The surfaces' kernel data, made from the cached references and
    // copied to the device when they change: one launch for every surface.
    TimerStart("kELM::SoilFluxes::UrbanBuild", 2);
    SoilFluxesData d[NSURF];
    for (int s = 0; s < NSURF; ++s) d[s] = BuildSoilFluxesViewUrban(Handle(e), dv.ref[s]);
    const SoilFluxesData *D = dv.cache->soilFluxesDevice.Sync(d, NSURF);
    TimerStop("kELM::SoilFluxes::UrbanBuild", 2);
    KELM_TIMER("kELM::SoilFluxes::UrbanKernel", 2);
    SoilFluxesUrban(D, NSURF, dv.nl);
  }
  // Column transpiration, RootWaterUpdate's driver (one patch per column).
  {
    Kokkos::parallel_for("UrbanTranVegCol", NWET * na, KOKKOS_LAMBDA(const int i) {
      const UrbanSurfaceRef &r = R[WetSurface(i / na)];
      const int c = r.filter_urbanc(i % na);
      r.water.qflx_tran_veg_col(c) = r.water.qflx_tran_veg(r.ident(c));
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyNoDrainage (roof and roads)
// ═══════════════════════════════════════════════════════════════════════

/// Snow water and the water reaching the surface (qflx_top_soil).
// ELM: SnowHydrologyMod :: SnowWater (urban columns), AerosolMod :: AerosolFluxes
void UrbanSnowWater(_p_kELM &e, double dtime) {
  const UrbanDevice dv = Device(e);
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  {
    const bool modal_aer = e.modalAer;
    Kokkos::parallel_for("UrbanSnowWater", NWET * na, KOKKOS_LAMBDA(const int i) {
      const UrbanSurfaceRef &r = R[WetSurface(i / na)];
      const int c = r.filter_urbanc(i % na);
      const int p = r.ident(c);
      r.snowsoil.qflx_sub_snow(c)      = r.water.qflx_sub_snow(p);
      r.snowsoil.qflx_dew_snow(c)      = r.water.qflx_dew_snow(p);
      r.snowsoil.qflx_dew_grnd(c)      = r.water.qflx_dew_grnd(p);
      r.snowsoil.qflx_evap_grnd_col(c) = r.water.qflx_evap_grnd(p);
      SnowWaterColumn(c, r.snowsoil, dtime);
      AerosolFluxesColumn(c, r.snowsoil, modal_aer, dtime);
    });
  }
  Kokkos::fence();
}

/// Surface runoff: saturation excess on the pervious road (hydrologyc),
/// ponding to pondmx_urban and shedding on roof and impervious road;
/// infiltration on the pervious road only.
// ELM: SoilHydrologyMod :: SurfaceRunoff, Infiltration (urban columns)
void UrbanSurfaceRunoffInfiltration(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  // ZeroSurfaceRunoffInfiltrationOutputs, SurfaceRunoff, SurfaceRunoffUrban,
  // Infiltration<RoadPerv> and InfiltrationUrbanNonPervious for every wet
  // surface in one launch: each pass reads and writes only its column of its
  // own surface, so a column runs them in sequence. Their filters are the
  // active landunits (hydrologyc: the pervious road's only).
  SurfaceRunoffInfiltrationData d[NWET];
  for (int w = 0; w < NWET; ++w)
    d[w] = BuildSurfaceRunoffInfiltrationViewUrban(Handle(e), dv.ref[WetSurface(w)]);
  const SurfaceRunoffInfiltrationData *D = dv.cache->runoffDevice.Sync(d, NWET);
  const UrbanData *U = dv.U;
  const int nl = dv.nl;
  Kokkos::parallel_for("UrbanSurfaceRunoffInfiltration", NWET * nl, KOKKOS_LAMBDA(const int i) {
    const SurfaceRunoffInfiltrationData &s = D[i / nl];
    const int c = i % nl;
    ZeroSurfaceRunoffInfiltrationColumn(c, s);
    if (U->active(c) == 0) return;
    const bool hydro = s.numFilterHydro > 0, urb = s.numFilterUrban > 0;
    if (hydro) SurfaceRunoffColumn(c, s);
    if (urb) SurfaceRunoffUrbanColumn(c, s);
    if (hydro) InfiltrationColumn<InfilMode::RoadPerv>(c, s);
    if (urb) InfiltrationUrbanNonPerviousColumn(c, s);
  });
  Kokkos::fence();
}

/// Root extraction and the Richards solve, pervious road only.
// ELM: SoilWaterMovementMod :: SoilWater (filter_hydrologyc, urban member)
void UrbanSoilWater(_p_kELM &e, double dtime) {
  const UrbanSurfaceRef &s = Device(e).ref[S_PERR];
  if (s.numFilterHydrologyC == 0) return;
  auto r = BuildRootWaterUpdateViewUrban(Handle(e), s);
  RootWaterUpdate(r);
  auto d = BuildSoilWaterViewUrban(Handle(e), s);
  d.numFilter = s.numFilterHydrologyC;
  d.filter = s.filter_hydrologyc;
  ComputeHydraulicProperties(d);
  SetupHydrologyTridiagonal(d, dtime);
  SolveHydrologyTridiagonal(d);
  UpdateSoilWater(d, dtime);
}

/// The water table on the pervious road, then ELM's condensation renewal of
/// the top layer: pervious road and, separately, roof and impervious road,
/// snow-free columns only.
// ELM: SoilHydrologyMod :: WaterTable (urban members, condensation blocks)
void UrbanWaterTable(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  {
    const UrbanSurfaceRef &s = dv.ref[S_PERR];
    if (s.numFilterHydrologyC > 0) {
      auto d = BuildSoilHydrologyViewUrban(Handle(e), s);
      WaterTableColumn(d);
    }
  }
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  const double dt = e.dtime;
  {
    Kokkos::parallel_for("UrbanCondensation", NWET * na, KOKKOS_LAMBDA(const int i) {
      const UrbanSurfaceRef &r = R[WetSurface(i / na)];
      const int c = r.filter_urbanc(i % na);
      const int ct = r.itype(c);
      if (r.snowsoil.snl(c) + 1 < 1) return;
      if (ct == ICOL_ROAD_PERV) {
        const double fh2o = r.water.frac_h2osfc(c);
        r.snowsoil.h2osoi_liq_soi(c, 0) += (1.0 - fh2o) * r.snowsoil.qflx_dew_grnd(c) * dt;
        r.snowsoil.h2osoi_ice_soi(c, 0) += (1.0 - fh2o) * r.snowsoil.qflx_dew_snow(c) * dt;
        if (r.snowsoil.qflx_sub_snow(c) * dt > r.snowsoil.h2osoi_ice_soi(c, 0)) {
          r.snowsoil.qflx_sub_snow(c) = r.snowsoil.h2osoi_ice_soi(c, 0) / dt;
          r.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
        } else {
          r.snowsoil.h2osoi_ice_soi(c, 0) -= (1.0 - fh2o) * r.snowsoil.qflx_sub_snow(c) * dt;
        }
      } else if (ct == ICOL_ROOF || ct == ICOL_ROAD_IMPERV) {
        r.snowsoil.h2osoi_liq_soi(c, 0) += r.snowsoil.qflx_dew_grnd(c) * dt;
        r.snowsoil.h2osoi_ice_soi(c, 0) += r.snowsoil.qflx_dew_snow(c) * dt;
        if (r.snowsoil.qflx_sub_snow(c) * dt > r.snowsoil.h2osoi_ice_soi(c, 0)) {
          r.snowsoil.qflx_sub_snow(c) = r.snowsoil.h2osoi_ice_soi(c, 0) / dt;
          r.snowsoil.h2osoi_ice_soi(c, 0) = 0.0;
        } else {
          r.snowsoil.h2osoi_ice_soi(c, 0) -= r.snowsoil.qflx_sub_snow(c) * dt;
        }
      }
    });
  }
  Kokkos::fence();
}

/// Compaction, combine, divide on the urban snow, then the tail of
/// HydrologyNoDrainage: t_grnd re-weighted from the settled layers (every
/// surface, walls included) and the volumetric water updated (roof over
/// nlevurb); then ELM's driver-level Bonan snow fraction for urban columns.
// ELM: SnowHydrologyMod :: SnowCompaction, CombineSnowLayers, DivideSnowLayers; HydrologyNoDrainage (t_grnd, h2osoi_vol); elm_driver (urban frac_sno)
void UrbanSnowLayers(_p_kELM &e, double dtime) {
  const UrbanDevice dv = Device(e);
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  {
    const bool modal_aer = e.modalAer;
    Kokkos::parallel_for("UrbanSnowLayers", NSURF * na, KOKKOS_LAMBDA(const int i) {
      const int s = i / na;
      const UrbanSurfaceRef &r = R[s];
      const bool wet = (s == S_ROOF || s == S_IMPR || s == S_PERR);
      const int c = r.filter_urbanc(i % na);
      if (wet) {
        SnowCompactionColumn(c, r.snowsoil, dtime, /*soil=*/false);
        CombineSnowLayersColumn(c, r.snowsoil, dtime);
        DivideSnowLayersColumn(c, r.snowsoil, modal_aer);
      }

      const int snl = r.snowsoil.snl(c);
      const double fse = r.snowsoil.frac_sno_eff(c);
      const double fh2o = r.water.frac_h2osfc(c);
      const double t1 = r.thermal.t_soisno_soi(c, 0);
      if (snl < 0) {
        r.energy.t_grnd(c) = fse * r.snowsoil.t_soisno_sno(c, -snl - 1) + (1.0 - fse - fh2o) * t1
                      + fh2o * r.energy.t_h2osfc(c);
      } else {
        r.energy.t_grnd(c) = (1.0 - fh2o) * t1 + fh2o * r.energy.t_h2osfc(c);
      }
      if (!wet) return;
      const int nl = IsRoofOrWall(r.itype(c)) ? NLEVURB : NLEVGRND;
      for (int j = 0; j < nl; ++j) {
        const double dzj = r.thermal.dz_soi(c, j);
        r.water.h2osoi_vol(c, j) = r.snowsoil.h2osoi_liq_soi(c, j) / (dzj * DENH2O)
                             + r.snowsoil.h2osoi_ice_soi(c, j) / (dzj * DENICE);
      }

      // ELM's driver, right after LakeHydrology (elm_driver.F90, "Fraction of
      // soil covered by snow"): urban columns take Bonan (1996),
      // frac_sno = min(snow_depth/0.05, 1). Nothing urban runs between the end
      // of HydrologyNoDrainage and that point, and the t_grnd above uses
      // frac_sno_eff (1 on urban), so it lands here unchanged.
      r.snowsoil.frac_sno(c) = Kokkos::fmin(r.snowsoil.snow_depth(c) / 0.05, 1.0);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// HydrologyDrainage (roof and roads)
// ═══════════════════════════════════════════════════════════════════════

/// Drainage on the pervious road; none from roof and impervious road, whose
/// capped snow liquid becomes qflx_qrgwl; then the common pass (endwb,
/// runoff, the urban runoff split).
// ELM: SoilHydrologyMod :: Drainage (urban members); HydrologyDrainageMod :: HydrologyDrainage
void UrbanHydrologyDrainage(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  {
    const UrbanSurfaceRef &s = dv.ref[S_PERR];
    if (s.numFilterHydrologyC > 0) {
      auto sh = BuildSoilHydrologyViewUrban(Handle(e), s);
      DrainageColumn(sh);
    }
  }
  // No drainage from roof and impervious road (WET's first two), then
  // HydrologyDrainageUrban, for every wet surface in one launch: each step
  // reads and writes only its column of its own surface. The filter is the
  // active landunits.
  HydrologyDrainageData d[NWET];
  for (int w = 0; w < NWET; ++w)
    d[w] = BuildHydrologyDrainageViewUrban(Handle(e), dv.ref[WetSurface(w)]);
  const HydrologyDrainageData *D = dv.cache->drainageDevice.Sync(d, NWET);
  const UrbanSurfaceRef *R = dv.R;
  const UrbanData *U = dv.U;
  const int nl = dv.nl;
  Kokkos::parallel_for("UrbanHydrologyDrainage", NWET * nl, KOKKOS_LAMBDA(const int i) {
    const int w = i / nl, c = i % nl;
    const bool active = U->active(c) != 0;
    if (active && w < 2) {
      const UrbanSurfaceRef &r = R[WetSurface(w)];
      r.water.qflx_drain(c) = 0.0;
      r.water.qflx_lnd2ocn(c) = 0.0;
      r.water.qflx_qrgwl(c) = r.water.qflx_snwcp_liq_col(c);
    }
    HydrologyDrainageColumn(c, active, D[w], 1);
  });
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// BalanceCheck (urban surfaces)
// ═══════════════════════════════════════════════════════════════════════

/// Water (roof and roads): ELM's errh2o; snow: the natural snow-mass check's
/// terms (ELM's is_soil-or-urban branch). Energy (every surface): ELM's
/// urban surface balance (net longwave, anthropogenic heat); the solar and
/// longwave checks are spval over urban, as in ELM.
// ELM: BalanceCheckMod :: ColWaterBalanceCheck, BalanceCheck (urbpoi branches)
void UrbanBalanceCheck(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const UrbanSurfaceRef *R = dv.R;
  const int na = dv.na;
  const auto fr = e.cell.forc_rain;
  const auto fs = e.cell.forc_snow;
  const auto fg = e.cell.qflx_floodg;
  const double dt = e.dtime;
  for (int s : WET) {
    auto d = BuildBalanceCheckViewUrban(Handle(e), dv.ref[s]);
    ColWaterBalanceCheckColumn(d);          // snow-mass check, and errh2o below is redone
  }
  {
    Kokkos::parallel_for("UrbanWaterBalanceCheck", NWET * na, KOKKOS_LAMBDA(const int i) {
      const UrbanSurfaceRef &r = R[WetSurface(i / na)];
      const int c = r.filter_urbanc(i % na);
      const int t = r.gridcell(c);
      const int g = r.gridcell(c);
      const double rain = fr(t);
      const double snow = fs(t);
      r.water.errh2o(c) = (r.water.endwb(c) - r.water.begwb(c)) -
          (rain + snow + fg(g) - r.water.qflx_evap_tot_col(c) - r.water.qflx_surf(c) -
           r.water.qflx_h2osfc_surf(c) - r.water.qflx_qrgwl(c) - r.water.qflx_drain(c) -
           r.water.qflx_drain_perched(c) - r.water.qflx_snwcp_ice_col(c) - r.water.qflx_lnd2ocn(c)) * dt;
      r.water.dwb(c) = (r.water.endwb(c) - r.water.begwb(c)) / dt;
    });
  }
  {
    Kokkos::parallel_for("UrbanEnergyBalanceCheck", NSURF * na, KOKKOS_LAMBDA(const int i) {
      const auto &en = Energy(*U, i / na);
      const int p = R[0].filter_urbanc(i % na);
      en.errsol(p) = SPVAL;
      en.errlon(p) = SPVAL;
      en.errseb(p) = en.sabv(p) + en.sabg(p) - en.eflx_lwrad_net(p)
                   - en.eflx_sh_tot(p) - en.eflx_lh_tot(p) - en.eflx_soil_grnd(p)
                   + en.eflx_wasteheat(p) + en.eflx_heat_from_ac(p) + en.eflx_traffic(p);
      en.netrad(p) = en.fsa(p) - en.eflx_lwrad_net(p);
    });
  }
  Kokkos::fence();
}

// ═══════════════════════════════════════════════════════════════════════
// UrbanAlbedo (end of step, coupled)
// ═══════════════════════════════════════════════════════════════════════

/// Next-step albedo: coszen from the cell (the albedo pass's own, L-G2); the kernel reads each surface's snow mass and fraction
/// from its record and writes there the patch and column albedos, which next
/// step's radiation reads for the reflected solar.
// ELM: UrbanAlbedoMod :: UrbanAlbedo
void UrbanSurfaceAlbedo(_p_kELM &e) {
  const UrbanDevice dv = Device(e);
  const UrbanData *U = dv.U;
  const auto coszen = e.cell.coszen;
  const int nl = dv.nl;
  Kokkos::parallel_for("UrbanAlbedoPrep", nl, KOKKOS_LAMBDA(const int k) {
    const UrbanData &u = *U;
    if (u.active(k) == 0) return;
    u.coszen(k) = coszen(u.gridcell(k));
  });
  Kokkos::fence();

  ComputeUrbanAlbedo(e, U);
}

} // namespace KELM

// ═══════════════════════════════════════════════════════════════════════
// C API
// ═══════════════════════════════════════════════════════════════════════

namespace {
template <class F>
void UrbanCall(kELMType elm, kELMErrorCode *status, F &&f) {
  if (!KELM::ValidateInputs(elm, status)) return;
  try {
    if (elm->urbanSurfaceAllocated && elm->urbanAux.built &&
        elm->numUrbanLandunits > 0) {
      f(*elm);
    }
    *status = KELM_SUCCESS;
  } catch (...) {
    *status = KELM_ERR_INTERNAL;
  }
}
} // namespace

extern "C" {

/// The urban surface records are allocated with the model (one per
/// landunit, kELMCreate); this marks them coupled. numCols/numPatches are
/// the driver's 5-per-landunit column and patch counts, checked against it.
void kELMAllocateUrbanSurface(kELMType elm, int numCols, int numPatches,
                               kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  if (numCols != 5 * elm->numUrbanLandunits || numPatches != numCols) {
    *status = KELM_ERR_INVALID_ARGUMENT;   // five columns per landunit, one patch each
    return;
  }
  try {
    elm->AllocateUrbanSurface();
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMUrbanBuildFilters(kELMType elm, kELMErrorCode *status) {
  if (!KELM::ValidateInputs(elm, status)) return;
  if (!elm->urbanSurfaceAllocated) { *status = KELM_ERR_INVALID_ARGUMENT; return; }
  try {
    KELM::UrbanBuildFilters(*elm);
    *status = KELM_SUCCESS;
  } catch (...) { *status = KELM_ERR_INTERNAL; }
}

void kELMUrbanGatherForcing(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::GatherForcing::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanGatherForcing(e); });
}
void kELMComputeBeginWaterBalanceUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::BeginWaterBalance::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanBeginWaterBalance(e); });
}
void kELMComputeCanopyHydrologyUrban(kELMType elm, double dtime, kELMErrorCode *status) {
  KELM_TIMER("kELM::CanopyHydrology::Urban", 1);
  UrbanCall(elm, status, [dtime](KELM::_p_kELM &e) { KELM::UrbanCanopyHydrology(e, dtime); });
}
void kELMComputeUrbanRadiationUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::Radiation::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanRadiationCoupled(e); });
}
void kELMComputeCanopyTemperatureUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::CanopyTemperature::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanCanopyTemperature(e); });
}
void kELMComputeUrbanFluxesUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::UrbanFluxes::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanFluxesCoupled(e); });
}
void kELMComputeSoilTemperatureUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::SoilTemperature::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanSoilTemperature(e); });
}
void kELMComputeSoilFluxesUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::SoilFluxes::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanSoilFluxes(e); });
}
void kELMComputeSnowWaterUrban(kELMType elm, double dtime, kELMErrorCode *status) {
  KELM_TIMER("kELM::SnowWater::Urban", 1);
  UrbanCall(elm, status, [dtime](KELM::_p_kELM &e) { KELM::UrbanSnowWater(e, dtime); });
}
void kELMComputeSurfaceRunoffInfiltrationUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::SurfaceRunoff::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanSurfaceRunoffInfiltration(e); });
}
void kELMComputeSoilWaterUrban(kELMType elm, double dtime, kELMErrorCode *status) {
  KELM_TIMER("kELM::SoilWater::Urban", 1);
  UrbanCall(elm, status, [dtime](KELM::_p_kELM &e) { KELM::UrbanSoilWater(e, dtime); });
}
void kELMComputeWaterTableUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::WaterTable::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanWaterTable(e); });
}
void kELMComputeSnowLayersUrban(kELMType elm, double dtime, kELMErrorCode *status) {
  KELM_TIMER("kELM::SnowLayers::Urban", 1);
  UrbanCall(elm, status, [dtime](KELM::_p_kELM &e) { KELM::UrbanSnowLayers(e, dtime); });
}
void kELMComputeHydrologyDrainageUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::HydrologyDrainage::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanHydrologyDrainage(e); });
}
void kELMComputeWaterBalanceCheckUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::BalanceCheck::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanBalanceCheck(e); });
}
void kELMComputeSurfaceAlbedoUrban(kELMType elm, kELMErrorCode *status) {
  KELM_TIMER("kELM::SurfaceAlbedo::Urban", 1);
  UrbanCall(elm, status, [](KELM::_p_kELM &e) { KELM::UrbanSurfaceAlbedo(e); });
}

} // extern "C"
