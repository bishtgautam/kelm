#!/usr/bin/env python3
"""Extract the SNICAR lookup tables ELMxx needs into compact binaries.

TWO TABLES:

  optics  snicar_optics_5bnd_*.nc -> snicar_optics_snow_5bnd.bin  (353 KB)
          Six (5,1471) arrays: single-scatter albedo, asymmetry parameter and
          mass extinction cross-section, for direct and diffuse incidence.

          Only the ICE arrays are taken. The same file carries Mie parameters
          for black carbon, organic carbon and four dust bins; measured on
          1x1_glc those aerosols move snow albedo by 0.0021 visible / 0.0003
          NIR, against a 0.31 error in the constant they replace, so the port
          runs clean-snow and does not need them.

  aging   snicar_drdt_bst_fit_*.nc -> snicar_aging.bin            (65 KB)
          Three (11,31,8) arrays -- tau, kappa, drdsdt0 -- indexed by
          [temperature][temperature gradient][density]. The NetCDF declares
          them (T, dTdz, sno_dns) in C order, which is the same memory as
          Fortran's snowage_tau(rhos, Tgrd, T); this writes C order, so a
          reader indexes [T_idx][Tgrd_idx][rhos_idx].

WHY ncdump AND NOT netCDF4: neither netCDF4, h5py nor scipy is available in
this environment. -p 17,17 prints enough significant digits for an exact
double round-trip.

Both outputs are magic + int32 dims + C-ordered float64 payloads.
"""
import subprocess, re, struct, sys
import numpy as np

OPTICS_NAMES = ['ss_alb_ice_drc', 'asm_prm_ice_drc', 'ext_cff_mss_ice_drc',
                'ss_alb_ice_dfs', 'asm_prm_ice_dfs', 'ext_cff_mss_ice_dfs']
OPTICS_SHAPE = (5, 1471)

AGING_NAMES = ['tau', 'kappa', 'drdsdt0']
AGING_SHAPE = (11, 31, 8)


def read_var(ncfile, name, shape):
    """Pull one variable out of ncdump text and reshape it in C order."""
    txt = subprocess.run(['ncdump', '-p', '17,17', '-v', name, ncfile],
                         capture_output=True, text=True, check=True).stdout
    body = txt.split('data:', 1)[1]
    m = re.search(re.escape(name) + r'\s*=\s*(.*?);', body, re.S)
    if m is None:
        raise SystemExit(f'{name}: not found in {ncfile}')
    vals = [float(x) for x in m.group(1).replace('\n', ' ').split(',')]
    a = np.array(vals, dtype='<f8')
    n = int(np.prod(shape))
    if a.size != n:
        raise SystemExit(f'{name}: got {a.size} values, expected {n}')
    return a.reshape(shape)


def write_fixture(outfile, magic, shape, arrays):
    with open(outfile, 'wb') as out:
        out.write(magic)
        for d in shape:
            out.write(struct.pack('<i', d))
        for a in arrays:
            out.write(np.ascontiguousarray(a, dtype='<f8').tobytes())


def extract_optics(ncfile, outfile):
    arrays = [read_var(ncfile, n, OPTICS_SHAPE) for n in OPTICS_NAMES]
    write_fixture(outfile, b'SNICOPT1', OPTICS_SHAPE, arrays)


def extract_aging(ncfile, outfile):
    arrays = [read_var(ncfile, n, AGING_SHAPE) for n in AGING_NAMES]
    write_fixture(outfile, b'SNICAGE1', AGING_SHAPE, arrays)


if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[1] not in ('optics', 'aging'):
        raise SystemExit(f'usage: {sys.argv[0]} optics|aging <in.nc> <out.bin>')
    (extract_optics if sys.argv[1] == 'optics' else extract_aging)(
        sys.argv[2], sys.argv[3])
