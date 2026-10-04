#ifndef ELMXX_SNOW_SNICAR_TABLES_LOADER_H
#define ELMXX_SNOW_SNICAR_TABLES_LOADER_H

/// @file SnowSnicarTablesLoader.h
/// Host-side loader for the pure-snow SNICAR Mie tables.
///
/// Reads the fixture written by tools/extract_snicar_optics.py: magic
/// 'SNICOPT1', int32 nbands, int32 nradii, then six (nbands, nradii)
/// C-ordered float64 arrays in the order
///   ss_alb_drc, asm_prm_drc, ext_cff_mss_drc,
///   ss_alb_dfs, asm_prm_dfs, ext_cff_mss_dfs
///
/// Deliberately not a NetCDF reader. ELMxx has no NetCDF dependency and the
/// coupled model will get these tables pushed across from Fortran, which
/// already reads fsnowoptics; this exists so tests can run standalone.

#include "biogeophys/SnowSnicarRTData.h"
#include "biogeophys/SnowSnicarAgeData.h"

#include <Kokkos_Core.hpp>

#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ELMXX {

/// Load the tables into `opt`. Throws std::runtime_error on any mismatch --
/// a silently half-loaded optics table would show up as a plausible-looking
/// albedo, which is exactly the kind of failure that is hard to trace back.
inline void LoadSnicarOptics(const std::string &path, SnicarOptics &opt) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("SNICAR optics: cannot open " + path);

  char magic[8];
  f.read(magic, 8);
  if (!f || std::memcmp(magic, "SNICOPT1", 8) != 0)
    throw std::runtime_error("SNICAR optics: bad magic in " + path);

  std::int32_t nbnd = 0, nrds = 0;
  f.read(reinterpret_cast<char *>(&nbnd), 4);
  f.read(reinterpret_cast<char *>(&nrds), 4);
  if (!f || nbnd != NUMRAD_SNW || nrds != IDX_MIE_SNW_MX)
    throw std::runtime_error("SNICAR optics: expected " +
                             std::to_string(NUMRAD_SNW) + "x" +
                             std::to_string(IDX_MIE_SNW_MX) + ", got " +
                             std::to_string(nbnd) + "x" + std::to_string(nrds));

  opt.allocate();

  const std::size_t n = static_cast<std::size_t>(nbnd) * nrds;
  std::vector<double> buf(n);

  auto fill = [&](Array2DR8 dev) {
    f.read(reinterpret_cast<char *>(buf.data()),
           static_cast<std::streamsize>(n * sizeof(double)));
    if (!f) throw std::runtime_error("SNICAR optics: truncated " + path);
    auto h = Kokkos::create_mirror_view(dev);
    for (int b = 0; b < nbnd; ++b)
      for (int r = 0; r < nrds; ++r)
        h(b, r) = buf[static_cast<std::size_t>(b) * nrds + r];
    Kokkos::deep_copy(dev, h);
  };

  fill(opt.ss_alb_drc);
  fill(opt.asm_prm_drc);
  fill(opt.ext_cff_mss_drc);
  fill(opt.ss_alb_dfs);
  fill(opt.asm_prm_dfs);
  fill(opt.ext_cff_mss_dfs);
}

/// Load the aerosol Mie tables into an `opt` that LoadSnicarOptics has
/// already allocated. Fixture from tools/extract_snicar_tables.py aerosol:
/// magic 'SNICAER1', shape (prop=3, species=8, band=5), then ss_alb, asm_prm,
/// ext_cff_mss, each species-major in AerosolMasses' order (bcphi, bcpho,
/// ocphi, ocpho, dust1-4).
inline void LoadSnicarAerosolOptics(const std::string &path, SnicarOptics &opt) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("SNICAR aerosol: cannot open " + path);

  char magic[8];
  f.read(magic, 8);
  if (!f || std::memcmp(magic, "SNICAER1", 8) != 0)
    throw std::runtime_error("SNICAR aerosol: bad magic in " + path);

  std::int32_t nprop = 0, naer = 0, nbnd = 0;
  f.read(reinterpret_cast<char *>(&nprop), 4);
  f.read(reinterpret_cast<char *>(&naer), 4);
  f.read(reinterpret_cast<char *>(&nbnd), 4);
  if (!f || nprop != 3 || naer != NAER_SNW || nbnd != NUMRAD_SNW)
    throw std::runtime_error("SNICAR aerosol: unexpected table shape in " + path);
  if (opt.ss_alb_aer.extent(0) != static_cast<std::size_t>(NAER_SNW))
    throw std::runtime_error("SNICAR aerosol: load the snow optics first");

  std::vector<double> buf(static_cast<std::size_t>(naer) * nbnd);
  auto fill = [&](Array2DR8 dev) {
    f.read(reinterpret_cast<char *>(buf.data()),
           static_cast<std::streamsize>(buf.size() * sizeof(double)));
    if (!f) throw std::runtime_error("SNICAR aerosol: truncated " + path);
    auto h = Kokkos::create_mirror_view(dev);
    for (int a = 0; a < naer; ++a)
      for (int b = 0; b < nbnd; ++b)
        h(a, b) = buf[static_cast<std::size_t>(a) * nbnd + b];
    Kokkos::deep_copy(dev, h);
  };
  fill(opt.ss_alb_aer);
  fill(opt.asm_prm_aer);
  fill(opt.ext_cff_mss_aer);
}

/// Load the grain-aging best-fit tables from the fixture written by
/// tools/extract_snicar_tables.py (magic 'SNICAGE1', then three
/// [T][Tgrd][rhos] float64 arrays: tau, kappa, drdsdt0).
inline void LoadSnowAgeTables(const std::string &path, SnowAgeTables &t) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("SNICAR aging: cannot open " + path);

  char magic[8];
  f.read(magic, 8);
  if (!f || std::memcmp(magic, "SNICAGE1", 8) != 0)
    throw std::runtime_error("SNICAR aging: bad magic in " + path);

  std::int32_t nT = 0, nG = 0, nR = 0;
  f.read(reinterpret_cast<char *>(&nT), 4);
  f.read(reinterpret_cast<char *>(&nG), 4);
  f.read(reinterpret_cast<char *>(&nR), 4);
  if (!f || nT != IDX_T_MAX || nG != IDX_TGRD_MAX || nR != IDX_RHOS_MAX)
    throw std::runtime_error("SNICAR aging: unexpected table shape in " + path);

  t.allocate();

  const std::size_t n = static_cast<std::size_t>(nT) * nG * nR;
  std::vector<double> buf(n);

  auto fill = [&](Array3DR8 dev) {
    f.read(reinterpret_cast<char *>(buf.data()),
           static_cast<std::streamsize>(n * sizeof(double)));
    if (!f) throw std::runtime_error("SNICAR aging: truncated " + path);
    auto h = Kokkos::create_mirror_view(dev);
    for (int a = 0; a < nT; ++a)
      for (int b = 0; b < nG; ++b)
        for (int cc = 0; cc < nR; ++cc)
          h(a, b, cc) = buf[(static_cast<std::size_t>(a) * nG + b) * nR + cc];
    Kokkos::deep_copy(dev, h);
  };

  fill(t.tau);
  fill(t.kappa);
  fill(t.drdt0);
}

} // namespace ELMXX

#endif // ELMXX_SNOW_SNICAR_TABLES_LOADER_H
