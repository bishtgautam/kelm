#!/usr/bin/env python3
"""Generate kELM's CNZero list from ELM's SetValues routines.

ELM's CNZero (EcosystemDynMod :: EcosystemDynNoLeaching1) calls
veg_cf/veg_nf/veg_pf_SetValues on the soil patches and col_cf/col_nf/
col_pf_SetValues on the soil columns with 0. Those routines zero a
hand-picked subset of each flux type: some flux members are zeroed, others
persist from step to step (annsum_npp, lag_npp, ...) or are written before
they are read. kELM's CNZero must zero exactly ELM's set (BGC plan §3a.4),
so the set is read from ELM rather than retyped.

For every view of the BGC containers (data_types/Bgc*Data.h, expanded into
dotted paths as the restart registry expands them) the ELM member it holds
is read from its `// ELM:` comment, choosing the name owned by the record's
ELM instance (bgcPatch.nf.* -> veg_nf%, bgcColumn.cnstate.* ->
cnstate_vars%, ...). Each SetValues body is parsed for its assignments
`this%m(...) = value_*`, with the enclosing do-loop bounds and if-guards:
  - guards are evaluated for the supported configuration (no FATES, crop,
    PFLOTRAN; see CONFIG); a container member zeroed only under a guard that
    is decided at run time (the first-step block) fails generation;
  - a loop bound must be the view's allocated extent (d.nlevdecomp_full,
    d.ndecomp_pools, ...), or generation fails.

Output, src/biogeochem/CNZero.inc, one line per container view:

    KELM_CNZERO_2("bgccol:nf.nutrient.net_min_vr", "col_nf%net_nmin_vr",
                  bgcColumn.nf.nutrient.net_min_vr, nlevdecomp_full)
    KELM_CNZERO_KEEP("bgccol:nf.nutrient.potential_immob_vr",
                     "col_nf%potential_immob_vr", bgcColumn.nf.nutrient.potential_immob_vr)

KELM_CNZERO_1/2/3 (rank, with the BgcDims extents ELM's loops cover) are the
views CNZero zeroes; KELM_CNZERO_KEEP the views it leaves alone. cnstate and
the state types are always KEEP: CNZero touches only the six flux types.
The first string is the restart registry's name, the second ELM's label in
the BGC diagnostic binary.

ELM's source is read from ../../../elm/src (the E3SM tree this submodule
sits in) unless --elm DIR is given. `--check` (a CTest when the E3SM tree is
present) fails when the checked-in list is out of date.

Usage:
    gen_bgc_cnzero.py [--elm DIR]            # rewrite src/biogeochem/CNZero.inc
    gen_bgc_cnzero.py [--elm DIR] --check    # exit 1 if it would change
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_restart_registry as reg  # noqa: E402

ROOT = reg.ROOT
OUT = os.path.join(ROOT, 'src', 'biogeochem', 'CNZero.inc')

# (header, struct, member, tag, {record: ELM instance})
CONTAINERS = [
    ('BgcPatchData.h', 'BgcPatchData', 'bgcPatch', 'bgcpatch',
     {'cs': 'veg_cs', 'cf': 'veg_cf', 'ns': 'veg_ns', 'nf': 'veg_nf', 'ps': 'veg_ps',
      'pf': 'veg_pf', 'cnstate': 'cnstate_vars', 'canopy': 'canopystate_vars',
      'biophys': None}),  # energyflux_vars%btran2_patch: no CNZero either
    ('BgcColumnData.h', 'BgcColumnData', 'bgcColumn', 'bgccol',
     {'cs': 'col_cs', 'cf': 'col_cf', 'ns': 'col_ns', 'nf': 'col_nf', 'ps': 'col_ps',
      'pf': 'col_pf', 'cnstate': 'cnstate_vars', 'ch4': 'ch4_vars',
      # B7a biophysics state and statics: ELM keeps them in canopystate_vars,
      # top_af, grc_pp, soilstate_vars, cnstate_vars and col_pp, none of which
      # CNZero touches. None: not CNZero's, and not listed.
      'biophys': None}),
]

# ELM instance -> (file under elm/src, SetValues routine). CNZero calls these.
ROUTINES = {
    'veg_cf': ('data_types/VegetationDataType.F90', 'veg_cf_setvalues'),
    'veg_nf': ('data_types/VegetationDataType.F90', 'veg_nf_setvalues'),
    'veg_pf': ('data_types/VegetationDataType.F90', 'veg_pf_setvalues'),
    'col_cf': ('data_types/ColumnDataType.F90', 'col_cf_setvalues'),
    'col_nf': ('data_types/ColumnDataType.F90', 'col_nf_setvalues'),
    'col_pf': ('data_types/ColumnDataType.F90', 'col_pf_setvalues'),
}

# The supported configuration (BGC plan §1). RUNTIME marks a guard decided
# while the model runs.
RUNTIME = object()
CONFIG = {
    'use_fates': False, 'use_crop': False, 'crop_prog': False, 'use_pflotran': False,
    'pf_cmode': False, 'use_c13': False, 'use_c14': False,
    'nstep_mod == 0': RUNTIME, 'is_first_restart_step()': RUNTIME,
}

# Members ELM zeroes only on the first step, where zeroing at every step
# gives the same values; each with the reason. Any other first-step zeroing
# is an error.
FIRST_STEP_AS_EVERY_STEP = {
    # A misindented loop in col_nf_setvalues puts it inside the first-step
    # block (C and P are zeroed every step). Only SoilLittVertTransp writes
    # it, and it overwrites every non-CWD pool on levels 1..nlevdecomp; the
    # CWD pool and the deeper levels keep the first step's 0.
    'col_nf%decomp_npools_transport_tendency',
    # The same misindented block. Only FireFluxes writes it, and it sets
    # every pool on levels 1..nlevdecomp each step (0 first, then the burned
    # part); the deeper levels keep the first step's 0.
    'col_nf%m_decomp_npools_to_fire_vr',
}

ELM_NAME = re.compile(r'\b(\w+)%(\w+)\b')
ALLOC_ALL = re.compile(r'ALLOCATE_DEVICE_VIEW\w*\(\s*(\w+)\s*,\s*\w+\s*,([^)]*)\)')
VIEW_LINE = re.compile(r'DECLARE_DEVICE_VIEW\(\s*\w+\s*,\s*(\w+)\s*\)\s*//\s*ELM:\s*(.*)')


def raw_structs(path, seen=None):
    """{struct name: body text, comments kept} (as reg.parse_structs)."""
    seen = set() if seen is None else seen
    if path in seen:
        return {}
    seen.add(path)
    text = open(path).read()
    out = {}
    for inc in reg.INCLUDE.findall(text):
        out.update(raw_structs(os.path.join(reg.INC, inc), seen))
    for m in re.finditer(r'^struct\s+(\w+)\s*\{', text, re.M):
        depth, i = 1, m.end()
        while depth and i < len(text):
            depth += {'{': 1, '}': -1}.get(text[i], 0)
            i += 1
        out[m.group(1)] = text[m.end():i - 1]
    return out


def view_info(body):
    """{view: (ELM names, [extents after the first])} of one struct body."""
    names, ext = {}, {}
    for line in body.split('\n'):
        v = VIEW_LINE.search(line)
        if v:
            elm = v.group(2).split('\u2014')[0]  # names come before the em dash
            names[v.group(1)] = ELM_NAME.findall(elm)
    for name, args in ALLOC_ALL.findall(body):
        ext.setdefault(name, [a.strip() for a in args.split(',')][1:])
    return {k: (names.get(k, []), ext.get(k)) for k in set(names) | set(ext)}


def eval_guard(cond):
    """True, False or RUNTIME for a Fortran if-condition."""
    c = cond.strip()
    hit_runtime = False
    for k in sorted(CONFIG, key=len, reverse=True):
        if k in c:
            if CONFIG[k] is RUNTIME:
                hit_runtime = True
                c = c.replace(k, 'False')
            else:
                c = c.replace(k, str(CONFIG[k]))
    c = (c.replace('.not.', ' not ').replace('.and.', ' and ').replace('.or.', ' or ')
         .replace('.true.', 'True').replace('.false.', 'False'))
    if re.search(r'[A-Za-z_]\w*', re.sub(r'\b(True|False|not|and|or)\b', '', c)):
        sys.exit(f'gen_bgc_cnzero: unknown guard "{cond}": add it to CONFIG')
    return RUNTIME if hit_runtime else bool(eval(c))  # noqa: S307 (only literals left)


def zeroed(elm_src, inst):
    """{member: (loop bounds by index position, active)} of one SetValues
    routine; active is True, False or RUNTIME."""
    fname, routine = ROUTINES[inst]
    src = open(os.path.join(elm_src, fname)).read()
    m = re.search(r'^\s*subroutine\s+' + routine + r'\b(.*?)^\s*end\s+subroutine', src,
                  re.S | re.I | re.M)
    if not m:
        sys.exit(f'{routine} not found in {fname}')
    stack = []  # ('do', var, upper) | ('if', state)
    out = {}
    for raw in m.group(1).split('\n'):
        line = raw.split('!')[0].strip()
        low = line.lower()
        if not line:
            continue
        d = re.match(r'do\s+(\w+)\s*=\s*\w+\s*,\s*(\w+)', low)
        if d:
            stack.append(('do', d.group(1), d.group(2)))
            continue
        if re.match(r'end\s*do\b', low):
            stack.pop()
            continue
        i = re.match(r'if\s*\((.*)\)\s*then$', low)
        if i:
            stack.append(('if', eval_guard(i.group(1))))
            continue
        if low.startswith('else'):
            st = stack[-1][1]
            stack[-1] = ('if', RUNTIME if st is RUNTIME else not st)
            continue
        if re.match(r'end\s*if\b', low):
            stack.pop()
            continue
        a = re.match(r'this\s*%\s*(\w+)\s*\(([^)]*)\)\s*=', line, re.I)
        if not a:
            continue
        loops = {e[1]: e[2] for e in stack if e[0] == 'do'}
        guards = [e[1] for e in stack if e[0] == 'if']
        active = (False if False in guards else RUNTIME if RUNTIME in guards else True)
        idx = [x.strip().lower() for x in a.group(2).split(',')]
        bounds = [loops.get(x) for x in idx[1:]]
        mem = a.group(1).lower()
        prev = out.get(mem)
        if prev is None or prev[1] is not True:
            out[mem] = (bounds, active)
    return out


def generate(elm_src):
    zero = {inst: zeroed(elm_src, inst) for inst in ROUTINES}
    lines = ['// GENERATED by tools/gen_bgc_cnzero.py from ELM\'s *_SetValues -- do not edit.',
             '// The BGC container views ELM\'s CNZero zeroes (KELM_CNZERO_<rank>, with the',
             '// BgcDims extents ELM\'s loops cover) and those it leaves alone (KELM_CNZERO_KEEP).',
             '// Checked in sync by a CTest when the E3SM tree is present.']
    errors = []
    for header, struct, member, tag, inst_of in CONTAINERS:
        structs = reg.parse_structs(os.path.join(reg.INC, header))
        raw = raw_structs(os.path.join(reg.INC, header))
        info = {s: view_info(b) for s, b in raw.items()}
        for path, owner in reg.fields(structs, struct, ''):
            rec = path.split('.')[0]
            inst = inst_of[rec]
            if inst is None:
                continue
            view = path.split('.')[-1]
            names, ext = info[owner].get(view, ([], None))
            mine = [n for o, n in names if o == inst]
            # ELM's sat/unsat pairs (ch4_vars): one record per fraction
            sub = path.split('.')[1] if path.count('.') >= 2 else ''
            if len(mine) > 1 and sub in ('sat', 'unsat'):
                mine = [n for n in mine if re.search('_' + sub + r'_col$', n)]
            name = f'{tag}:{path}'
            if len(mine) != 1:
                errors.append(f'{name}: its // ELM: comment names no single {inst}% member')
                continue
            label = f'{inst}%{mine[0]}'
            z = zero.get(inst, {}).get(mine[0].lower())
            if z is None or z[1] is False:
                lines.append(f'KELM_CNZERO_KEEP("{name}", "{label}", {member}.{path})')
                continue
            if z[1] is RUNTIME and label not in FIRST_STEP_AS_EVERY_STEP:
                errors.append(f'{name}: ELM zeroes {label} only on the first step')
                continue
            bounds, rank = z[0], 1 + len(z[0])
            dims = []
            for b, e in zip(bounds, ext or []):
                if b is None or e != f'd.{b}':
                    errors.append(f'{name}: ELM zeroes {label} over {b}, kELM allocates {e}')
                dims.append(b)
            if ext is None or len(ext) + 1 != rank:
                errors.append(f'{name}: rank {rank} in ELM, extents {ext} in kELM')
                continue
            args = ''.join(f', {d}' for d in dims)
            lines.append(f'KELM_CNZERO_{rank}("{name}", "{label}", {member}.{path}{args})')
    if errors:
        sys.exit('gen_bgc_cnzero:\n  ' + '\n  '.join(errors))
    return '\n'.join(lines) + '\n'


def summary(text):
    nz = len(re.findall(r'^KELM_CNZERO_\d', text, re.M))
    nk = len(re.findall(r'^KELM_CNZERO_KEEP', text, re.M))
    return f'{nz} zeroed, {nk} kept'


if __name__ == '__main__':
    elm = os.path.join(ROOT, '..', '..', '..', 'elm', 'src')
    if '--elm' in sys.argv:
        elm = sys.argv[sys.argv.index('--elm') + 1]
    new = generate(os.path.abspath(elm))
    if '--check' in sys.argv:
        old = open(OUT).read() if os.path.exists(OUT) else ''
        if old != new:
            sys.exit('CNZero.inc is out of date with ELM\'s SetValues or the BGC '
                     'containers: run tools/gen_bgc_cnzero.py')
        print(f'CNZero.inc in sync ({summary(new)})')
    else:
        open(OUT, 'w').write(new)
        print(f'wrote {OUT} ({summary(new)})')
