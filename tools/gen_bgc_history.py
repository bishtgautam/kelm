#!/usr/bin/env python3
"""Generate kELM's BGC history masterlist from ELM's hist_addfld calls (B10).

ELM registers its BGC history fields in the C/N/P state and flux types
(VegetationDataType, ColumnDataType: veg_/col_/grc_ cs cf ns nf ps pf
*_init), CNStateType :: InitHistory and CH4Mod :: InitHistory. Each call
names the field, its units, long name, averaging flag and the member it
points at (`ptr_patch=this%leafc`, or a `data1dptr => this%x(:,l)` set just
before). This reads those calls and maps each member to the BGC container
view that holds it through CNZero.inc, whose second string is ELM's label
for every view (gen_bgc_cnzero.py derives it from the `// ELM:` comments).

The per-pool fields ELM builds in loops (LITR1C, SOIL1C_vr, LITR1C_TO_SOIL1C,
SMINN_TO_SOIL1N_L1, SOIL1_HR, M_LITR1C_TO_LEACHING, ...) are expanded from
DecompCascadeCNMod's pool and transition tables, as ELM's loops build them.

Which fields are on by default is not parsed from ELM's guards: it is the
reference list tools/bgc_h0_fields.txt, read off the ELM twin's h0
(B10: "read the list off the twin's h0, not guessed"). Every field there must
be either generated or listed MISSING with a reason, or generation fails.

Output, src/main/BgcHistory.inc:

    KELM_BGC_HIST_1("GPP", PATCH_TO_COL, bgcPatch.cf.gpp, -1, "gC/m^2/s", "gross primary production", AVG, ZERO, true)
    KELM_BGC_HIST_2("SOIL1C_vr", COL, bgcColumn.cs.base.decomp_pools_vr, 4, "levdcmp", "gC/m^3", "SOIL1 C (vertically resolved)", AVG, ZERO, true)
    KELM_BGC_HIST_MISSING("CH4PROD", "ch4_vars (sat/unsat sum)", "no single container member")

The fourth argument is the slice along the view's last extent (pool or
transition, 0-based), -1 for the whole view. The one before last is what the field holds over the
lake, urban and glacier landunits (tools/bgc_h0_rules.txt, read off ELM's h0;
MISSING when not listed).

Usage:
    gen_bgc_history.py [--elm DIR]            # rewrite src/main/BgcHistory.inc
    gen_bgc_history.py [--elm DIR] --check    # exit 1 if it would change
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'src', 'main', 'BgcHistory.inc')
CNZERO = os.path.join(ROOT, 'src', 'biogeochem', 'CNZero.inc')
H0 = os.path.join(HERE, 'bgc_h0_fields.txt')
RULES = os.path.join(HERE, 'bgc_h0_rules.txt')

# The routines that register BGC fields, and the ELM instance `this` is.
INIT_INST = {f'{e}_{k}_init': f'{e}_{k}' for e in ('veg', 'col', 'grc')
             for k in ('cs', 'cf', 'ns', 'nf', 'ps', 'pf')}
FILE_INST = {'CNStateType.F90': 'cnstate_vars', 'CH4Mod.F90': 'ch4_vars'}

# Fields ELM computes that kELM's configuration fixes, or that kELM does
# not hold yet: (reason). Every one is in ELM's default h0.
KNOWN_MISSING = {}

FLAG = {'A': 'AVG', 'I': 'INST', 'X': 'MAX', 'M': 'MIN'}


def die(msg):
    sys.exit('gen_bgc_history: ' + msg)


def joined_lines(path):
    """[(first line number, statement)] with continuations joined, comments cut."""
    out, buf, start = [], '', 0
    for i, raw in enumerate(open(path, errors='replace').read().split('\n'), 1):
        line = re.sub(r"!(?=(?:[^']*'[^']*')*[^']*$)", '\0', raw).split('\0')[0]
        if not buf:
            start = i
        s = line.rstrip()
        if s.endswith('&'):
            buf += s[:-1] + ' '
            continue
        buf += line.lstrip('& ') if buf else line
        out.append((start, buf))
        buf = ''
    return out


def kwarg(args, k):
    m = re.search(r'\b' + k + r"\s*=\s*('([^']*)'|\"([^\"]*)\"|([\w%:(),\s]+?)(?=,\s*\w+\s*=|$))",
                  args, re.I)
    if not m:
        return None
    return (m.group(2) if m.group(2) is not None else
            m.group(3) if m.group(3) is not None else m.group(4)).strip()


def hist_calls(elm):
    """Every hist_addfld1d/2d/_decomp call in a BGC init routine."""
    out = []
    for dirpath, _, files in os.walk(elm):
        for fn in files:
            if not fn.endswith('.F90'):
                continue
            path = os.path.join(dirpath, fn)
            sub, ptrs = None, {}
            for ln, st in joined_lines(path):
                m = re.match(r'\s*(?:\w+\s+)*subroutine\s+(\w+)', st, re.I)
                if m:
                    sub, ptrs = m.group(1).lower(), {}
                    continue
                m = re.match(r'\s*(data[12]dptr)\s*=>\s*(.+?)\s*$', st, re.I)
                if m:
                    ptrs[m.group(1).lower()] = m.group(2)
                    continue
                m = re.search(r'call\s+hist_addfld(1d|2d|_decomp)\s*\((.*)\)\s*$', st, re.I)
                if not m:
                    continue
                inst = INIT_INST.get(sub) or (FILE_INST.get(fn) if sub == 'inithistory' else None)
                if inst is None:
                    continue
                args = m.group(2)
                ptr, level = None, None
                for k, lv in (('ptr_patch', 'PATCH_TO_COL'), ('ptr_col', 'COL'), ('ptr_gcell', 'GCELL'),
                              ('ptr_lnd', 'GCELL'), ('ptr_lunit', 'LUNIT')):
                    v = kwarg(args, k)
                    if v:
                        ptr, level = ptrs.get(v.lower(), v), lv
                        break
                # A name built with // ('PLANT_NDEMAND'//trim(vr_suffix)) is not
                # a literal: its loop family is in dynamic_fields, or it is unused.
                literal = re.search(r"\bfname\s*=\s*'\w+'\s*(,|$)", args, re.I)
                # 'SMIN_NO3'//trim(vr_suffix): vr_suffix is '_vr' when nlevdecomp_full > 1.
                vr = re.search(r"\bfname\s*=\s*'(\w+)'\s*//\s*trim\s*\(\s*vr_suffix\s*\)\s*(,|$)", args, re.I)
                fname = kwarg(args, 'fname') if literal else (vr.group(1) + '_vr' if vr else None)
                out.append(dict(file=fn, line=ln, sub=sub, inst=inst, fname=fname,
                                units=kwarg(args, 'units') or '', long_name=kwarg(args, 'long_name') or '',
                                avgflag=(kwarg(args, 'avgflag') or 'A').upper(),
                                type2d=kwarg(args, 'type2d'), ptr=ptr, level=level,
                                twod=m.group(1) != '1d'))
    return out


def cascade(elm):
    """CTC pool and transition tables from DecompCascadeCNMod (century off)."""
    text = open(os.path.join(elm, 'biogeochem', 'DecompCascadeCNMod.F90')).read()
    text = text.split('subroutine init_decompcascade_cn', 1)[1].split('end subroutine', 1)[0]
    # elm_varpar's CTC litter/CWD indices (use_century_decomp off).
    idx = {'i_met_lit': 1, 'i_cel_lit': 2, 'i_lig_lit': 3, 'i_cwd': 4}
    idx.update({k: int(v) for k, v in re.findall(r'\b(i_\w+)\s*=\s*(\d+)', text)})
    idx.update({k: idx[v] for k, v in re.findall(r'\b(i_\w+)\s*=\s*(i_\w+)', text) if v in idx})

    def table(name):
        return {idx[k]: v for k, v in re.findall(name + r"\s*\((i_\w+)\)\s*=\s*'([^']*)'", text)}

    def itable(name):
        return {idx[k]: idx[v] for k, v in re.findall(name + r'\s*\((i_\w+)\)\s*=\s*(i_\w+)', text)}

    hist = table('decomp_pool_name_history')
    short = table('decomp_pool_name_short')
    longn = table('decomp_pool_name_long')
    cwd = {idx[k] for k in re.findall(r'is_cwd\s*\((i_\w+)\)\s*=\s*\.true\.', text)}
    donor, recv = itable('cascade_donor_pool'), itable('cascade_receiver_pool')
    for t in (hist, short, longn):
        t.pop(0, None)  # i_atm, the terminal sink
    if sorted(hist) != list(range(1, 9)) or sorted(donor) != list(range(1, 10)):
        die('DecompCascadeCNMod: expected 8 pools and 9 transitions')
    return hist, short, longn, cwd, donor, recv


def dynamic_fields(elm):
    """The loop-built families, as ELM's col_*_init loops name them:
    (name, ELM label, slice (0-based), level, twod, units, long_name)."""
    hist, short, longn, cwd, donor, recv = cascade(elm)
    out = []
    E = {'C': ('col_cs', 'col_cf', 'gC'), 'N': ('col_ns', 'col_nf', 'gN'), 'P': ('col_ps', 'col_pf', 'gP')}
    for e, (s, f, g) in E.items():
        el = e.lower()
        for q in range(1, 9):
            P = hist[q]
            out.append((f'{P}{e}_vr', f'{s}%decomp_{el}pools_vr', q - 1, True, f'{g}/m^3',
                        f'{P} {e} (vertically resolved)'))
            out.append((f'{P}{e}', f'{s}%decomp_{el}pools', q - 1, False, f'{g}/m^2', f'{P} {e}'))
            out.append((f'{P}{e}_1m', f'{s}%decomp_{el}pools_1m', q - 1, False, f'{g}/m^2',
                        f'{P} {e} to 1 meter'))
            if q not in cwd:
                if e == 'C':
                    out.append((f'M_{P}C_TO_LEACHING', f'{f}%decomp_cpools_leached', q - 1, False,
                                'gC/m^2/s', f'{P} C leaching loss'))
                else:
                    out.append((f'M_{P}{e}_TO_LEACHING', f'{f}%decomp_{el}pools_leached', q - 1, False,
                                f'{g}/m^2/s', f'{P} {e} leaching loss'))
                    out.append((f'{P}{e}_TNDNCY_VERT_TRANS', f'{f}%decomp_{el}pools_transport_tendency',
                                q - 1, True, f'{g}/m^3/s',
                                f'{longn[q]} {e} tendency due to vertical transport'))
        for l in range(1, 10):
            D, R = donor[l], recv[l]
            if e == 'C':
                if D not in cwd:
                    ntr = sum(1 for k in donor if donor[k] == D)
                    nm = f'{hist[D]}_HR' if ntr == 1 else f'{hist[D]}_HR_{hist[R] if R else ""}'
                    out.append((nm, 'col_cf%decomp_cascade_hr', l - 1, False, 'gC/m^2/s',
                                f'Het. Resp. from {longn[D]}'))
                if R != 0:
                    out.append((f'{hist[D]}C_TO_{hist[R]}C', 'col_cf%decomp_cascade_ctransfer', l - 1, False,
                                'gC/m^2/s', f'decomp. of {longn[D]} C to {longn[R]} C'))
            else:
                if D not in cwd:
                    nm = (f'SMIN{e}_TO_{hist[R]}{e}_{short[D]}' if R != 0 else f'{hist[D]}{e}_TO_SMIN{e}')
                    out.append((nm, f'{f}%decomp_cascade_smin{el}_flux', l - 1, False, f'{g}/m^2',
                                f'mineral {e} flux for decomp. of {hist[D]}'))
                if R != 0:
                    out.append((f'{hist[D]}{e}_TO_{hist[R]}{e}', f'{f}%decomp_cascade_{el}transfer', l - 1,
                                False, f'{g}/m^2', f'decomp. of {longn[D]} {e} to {longn[R]} {e}'))
    return out


def container_labels():
    """{ELM label (lower case): C++ member expression} from CNZero.inc."""
    out = {}
    for m in re.finditer(r'KELM_CNZERO_\w+\("([^"]+)", "([^"]+)", ([\w.]+)', open(CNZERO).read()):
        out[m.group(2).lower()] = m.group(3)
    return out


def reference():
    rows = {}
    for line in open(H0):
        if line.startswith('#') or not line.strip():
            continue
        n, dims, units, cm, ln = [x.strip() for x in line.split('|', 4)]
        rows[n] = dict(dims=dims, units=units, cell_methods=cm, long_name=ln)
    return rows


def surface_rules():
    rows = {}
    for line in open(RULES):
        if line.startswith('#') or not line.strip():
            continue
        n, rule = [x.strip() for x in line.split('|')]
        if rule not in ('ZERO', 'MISSING', 'LAKE_ZERO', 'CELL'):
            die(f'{RULES}: unknown rule {rule} for {n}')
        rows[n] = rule
    return rows


def cstr(s):
    return '"' + s.replace('\\', '\\\\').replace('"', '\\"') + '"'


def generate(elm):
    labels = container_labels()
    ref = reference()
    rules = surface_rules()
    fields, missing, seen = [], [], set()
    lines = ['// GENERATED by tools/gen_bgc_history.py from ELM\'s hist_addfld calls -- do not edit.',
             '// The BGC history masterlist (B10): KELM_BGC_HIST_1 (column or patch-to-column),',
             '// KELM_BGC_HIST_2 (the same, x levdcmp), each a container view, sliced along its',
             '// last extent when the slice is >= 0; KELM_BGC_HIST_MISSING for default-h0 fields',
             '// with no container member. Default-active = in tools/bgc_h0_fields.txt.']

    def add(name, label, slc, level, twod, units, long_name, flag, origin):
        if name in seen or name.startswith(('C13_', 'C14_')):
            return
        expr = labels.get(label.lower())
        active = name in ref
        if expr is None or level in ('GCELL', 'LUNIT'):
            if active:
                why = KNOWN_MISSING.get(name, f'{level} member' if level in ('GCELL', 'LUNIT')
                                        else 'no container member')
                missing.append(f'KELM_BGC_HIST_MISSING({cstr(name)}, {cstr(label)}, {cstr(why)})')
                seen.add(name)
            return
        seen.add(name)
        if active:
            # What ELM wrote, quirks included ('... P to soil 2 N', 'LITR1to SOIL1').
            units, long_name = ref[name]['units'], ref[name]['long_name']
        rule = rules.get(name, 'MISSING')
        if twod:
            fields.append(f'KELM_BGC_HIST_2({cstr(name)}, {level}, {expr}, {slc}, {cstr(twod)}, {cstr(units)}, '
                          f'{cstr(long_name)}, {FLAG.get(flag, "AVG")}, {rule}, {"true" if active else "false"})')
        else:
            fields.append(f'KELM_BGC_HIST_1({cstr(name)}, {level}, {expr}, {slc}, {cstr(units)}, '
                          f'{cstr(long_name)}, {FLAG.get(flag, "AVG")}, {rule}, {"true" if active else "false"})')

    for c in hist_calls(elm):
        fn = c['fname']
        if fn is None or not re.fullmatch(r'\w+', fn):
            continue  # a loop-built name: dynamic_fields
        ptr = c['ptr'] or ''
        m = re.fullmatch(r'this%(\w+)(?:\(\s*:\s*(?:,\s*:\s*)?\))?', ptr.strip())
        label = f"{c['inst']}%{m.group(1)}" if m else f"{c['inst']} ({ptr.strip()})"
        twod = c['type2d'] if c['twod'] else None
        if twod not in (None, 'levdcmp', 'levgrnd'):
            continue  # other 2-D types (pft, fire levels): not in the BGC h0
        add(fn, label, -1, c['level'], twod, c['units'], c['long_name'], c['avgflag'],
            f"{c['file']}:{c['line']}")
    for name, label, slc, twod, units, ln in dynamic_fields(elm):
        add(name, label, slc, 'COL', 'levdcmp' if twod else None, units, ln, 'A', 'cascade')

    # Every reference field in the BGC types must be accounted for.
    bgc_inst = set(INIT_INST.values()) | set(FILE_INST.values())
    produced = {re.search(r'\("(\w+)"', l).group(1) for l in fields + missing}
    elm_bgc = set()
    for c in hist_calls(elm):
        if c['fname'] and re.fullmatch(r'\w+', c['fname']):
            elm_bgc.add(c['fname'])
    elm_bgc |= {d[0] for d in dynamic_fields(elm)}
    unaccounted = sorted(n for n in ref if n in elm_bgc and n not in produced)
    if unaccounted:
        die('reference fields from the BGC types neither generated nor MISSING: ' + ' '.join(unaccounted))
    lines += sorted(fields) + sorted(missing)
    return '\n'.join(lines) + '\n'


def main():
    args = sys.argv[1:]
    elm = os.path.join(ROOT, '..', '..', '..', 'elm', 'src')
    if '--elm' in args:
        elm = args[args.index('--elm') + 1]
    text = generate(os.path.abspath(elm))
    nf = sum(1 for l in text.split('\n') if l.startswith(('KELM_BGC_HIST_1', 'KELM_BGC_HIST_2')))
    na = sum(1 for l in text.split('\n') if l.startswith('KELM_BGC_HIST_') and l.rstrip().endswith('true)'))
    nm = sum(1 for l in text.split('\n') if l.startswith('KELM_BGC_HIST_MISSING'))
    if '--check' in args:
        if not os.path.exists(OUT) or open(OUT).read() != text:
            die(f'{OUT} is out of date: run tools/gen_bgc_history.py')
        print(f'BgcHistory.inc up to date ({nf} fields, {na} default-active, {nm} missing)')
        return
    open(OUT, 'w').write(text)
    print(f'wrote {OUT}: {nf} fields, {na} default-active, {nm} missing')


if __name__ == '__main__':
    main()
