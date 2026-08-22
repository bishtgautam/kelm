#!/usr/bin/env python3
"""Extract the pure-snow SNICAR optics tables into a compact binary.

WHY ONLY SIX ARRAYS. The SNICAR optics file also carries Mie parameters for
black carbon, organic carbon and four dust bins. Measured on 1x1_glc, those
aerosols move snow albedo by 0.0021 (visible) and 0.0003 (NIR) on average,
against a 0.31 error from the constant they are replacing -- so the first
port runs with zero aerosol and needs only the ice tables.

WHY ncdump AND NOT netCDF4. Neither netCDF4, h5py nor scipy is available in
this environment; ncdump is. -p 17,17 prints enough significant digits for
an exact double round-trip.

Output: magic 'SNICOPT1', int32 nbands(5), int32 nradii(1471), then the six
(5,1471) C-ordered float64 arrays in the order listed in NAMES.
"""
import subprocess, re, struct, sys
import numpy as np

NAMES = ['ss_alb_ice_drc', 'asm_prm_ice_drc', 'ext_cff_mss_ice_drc',
         'ss_alb_ice_dfs', 'asm_prm_ice_dfs', 'ext_cff_mss_ice_dfs']
NBND, NRDS = 5, 1471


def extract(ncfile, outfile):
    arrs = []
    for n in NAMES:
        txt = subprocess.run(['ncdump', '-p', '17,17', '-v', n, ncfile],
                             capture_output=True, text=True, check=True).stdout
        body = txt.split('data:', 1)[1]
        m = re.search(re.escape(n) + r'\s*=\s*(.*?);', body, re.S)
        vals = [float(x) for x in m.group(1).replace('\n', ' ').split(',')]
        a = np.array(vals, dtype='<f8')
        if a.size != NBND * NRDS:
            raise SystemExit(f'{n}: got {a.size} values, expected {NBND*NRDS}')
        arrs.append(a.reshape(NBND, NRDS))
    with open(outfile, 'wb') as out:
        out.write(b'SNICOPT1')
        out.write(struct.pack('<ii', NBND, NRDS))
        for a in arrs:
            out.write(np.ascontiguousarray(a, dtype='<f8').tobytes())


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit(f'usage: {sys.argv[0]} <snicar_optics.nc> <out.bin>')
    extract(sys.argv[1], sys.argv[2])
