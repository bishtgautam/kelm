#!/usr/bin/env python3
"""Generate the restart registry's field list from the state-container headers.

The registry lists every device view in the containers below: the restart
writer and reader iterate it, and the driver also uses it to seed views by
name. Writing that list by hand is how a new view gets silently left out, so
it is generated instead, and `--check` (run as a CTest) fails when the
checked-in list and the headers disagree.

Not every view is written to the restart file (2026-11-25; the first design
wrote all of them, 211 GB for region05). Each view has a restart CLASS from
tools/restart_classes.txt: STATE views are written and read, INIT views are
set at initialisation on every run, SCRATCH views are recomputed every step.
Every non-TOPO view must match a rule there, so a new view cannot be left
out of the restart without someone deciding it.

Each container header is parsed for its struct definitions, together with
the data_types/ headers it includes. A struct's DECLARE_DEVICE_VIEW(type,
name) lines become fields; a member whose type is another parsed struct
(UrbanData's `roof`, `viewFactors`; NaturalColumnData's `thermal`,
`snowsoil`, ...) is expanded recursively into dotted paths.

Output, one line per view, consumed by src/main/Restart.cpp:

    KELM_RESTART_FIELD("natcol:t_grnd", naturalCol.t_grnd, NATCOL, STATE)

The third argument is the view's ENTITY KIND -- what its leading index runs
over -- taken from the first extent of its ALLOCATE_DEVICE_VIEW* call in the
struct that declares it, and mapped through KIND_OF_EXTENT. The Fortran writer uses it to give every entity
a global position (global cell, then occurrence within the cell), which is what
makes a restart independent of the PE layout. TOPO views hold rank-local
indices (col_gridcell, filters, ...): they are rebuilt at init from the
subgrid and are neither written nor read. A view whose first extent is not in
the table fails generation -- classify it, never guess.

Usage:
    gen_restart_registry.py            # rewrite src/main/RestartRegistry.inc
    gen_restart_registry.py --check    # exit 1 if it would change
"""
import fnmatch
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INC = os.path.join(ROOT, 'src', 'data_types')
OUT = os.path.join(ROOT, 'src', 'main', 'RestartRegistry.inc')
CLASSES = os.path.join(ROOT, 'tools', 'restart_classes.txt')
CLASS_NAMES = ('STATE', 'INIT', 'SCRATCH')

# (header, top-level struct, member of _p_kELM, tag used in field names).
# Persistent state only: per-call scratch (SnicarData, SnowAgeData, the
# per-kernel *Data structs) and tables re-read at init are deliberately absent.
CONTAINERS = [
    # Cell-level state every surface reads: forcing, derived, statics.
    ('CellData.h',             'CellData',             'cell',         'cell'),
    ('NaturalColumnData.h',    'NaturalColumnData',    'naturalCol',   'natcol'),
    ('NaturalPatchData.h',     'NaturalPatchData',     'naturalPatch', 'natpatch'),
    ('SharedKernelMetadata.h', 'SharedKernelMetadata', 'shared',       'shared'),
    # The urban surface: landunit fields and one record per surface (roof,
    # walls, roads), every view indexed by urban landunit (plan B, §7.6).
    ('UrbanData.h',            'UrbanData',            'urban',        'urban'),
    ('LakeColumnData.h',       'LakeColumnData',       'lakeCol',      'lakecol'),
    # The glacier surface: one column and its bare-ice patch per glacier
    # landunit (glacier plan, G1).
    ('GlacierColumnData.h',    'GlacierColumnData',    'glacier',      'glccol'),
    # BGC mode (BGC plan §3a): C/N/P records on the natural patches and
    # columns. Unallocated (size 0, skipped) unless kELMAllocateBgc ran.
    ('BgcPatchData.h',         'BgcPatchData',         'bgcPatch',     'bgcpatch'),
    ('BgcColumnData.h',        'BgcColumnData',        'bgcColumn',    'bgccol'),
    # The crop surface (crop plan C4): second instances of the natural and
    # BGC types over the crop columns and patches. Unallocated (size 0,
    # skipped) unless kELMAllocateCrop ran. Their restart classes are the
    # natural containers' (CLASS_TAG): a crop column is a soil column.
    ('NaturalColumnData.h',    'NaturalColumnData',    'cropCol',       'cropcol'),
    ('NaturalPatchData.h',     'NaturalPatchData',     'cropPatch',     'croppatch'),
    ('BgcPatchData.h',         'BgcPatchData',         'cropBgcPatch',  'cropbgcpatch'),
    ('BgcColumnData.h',        'BgcColumnData',        'cropBgcColumn', 'cropbgccol'),
    # Crop-only patch members (CP-9): irrigation state (C6), then the crop
    # phenology, allocation and grain (C7-C9). Unallocated unless crop mode.
    ('CropPatchData.h',        'CropPatchData',        'crop',          'crop'),
    ('CropPatchData.h',        'CropColumnData',       'cropColumn',    'cropcolumn'),
    # Transient land use. Unallocated unless kELMSetDynPftSlices ran.
    ('DynPftData.h',           'DynPftData',           'dynPft',        'dynpft'),
    # Its BGC part: unallocated unless BGC is on too.
    ('DynPftBgcData.h',        'DynPftBgcPatchData',   'dynPftBgcPatch',  'dynbgcpatch'),
    ('DynPftBgcData.h',        'DynPftBgcColumnData',  'dynPftBgcColumn', 'dynbgccol'),
    # Transient crop areas: the column weights in force.
    ('DynCropData.h',          'DynCropData',          'dynCrop',         'dyncrop'),
]
# Tags whose views take their restart class from another tag's lines in
# restart_classes.txt (same type, same physics, different entities).
CLASS_TAG = {'cropcol': 'natcol', 'croppatch': 'natpatch',
             'cropbgcpatch': 'bgcpatch', 'cropbgccol': 'bgccol'}
# LakePersistentData (lakeState) is NOT here: since Stage 6.5 the coupled path
# holds lake state in lakeCol, and lakeState serves only the
# standalone replay tests, like the per-kernel *Data structs.

# (tag, first allocation extent) -> entity kind. Kind names match
# kELMRestartKind in kELM.h.
KIND_OF_EXTENT = {
    ('natcol',   'numColumns'):            'NATCOL',
    ('natpatch', 'numPatches'):            'NATPATCH',
    ('shared',   'numCols'):               'NATCOL',
    ('shared',   'num_gridcells'):         'CELL',
    ('shared',   'num_topounits'):         'CELL',     # one topounit per cell
    ('shared',   'numLandunits'):          'LANDUNIT',
    ('shared',   'num_filter_nolakec'):    'TOPO',
    ('shared',   'num_filter_nolakep'):    'TOPO',
    ('shared',   'num_filter_hydrologyc'): 'TOPO',
    ('shared',   'num_filter_urbanc'):     'TOPO',
    ('urban',    'nLandunits'):            'URBLUN',
    ('urban',    'numLandunits'):          'URBLUN',
    # Shared surface structs (ThermalLayerData, SnowSoilColumnData) take
    # their entity count as `n`; the container they sit in says what it is.
    ('natcol',   'n'):                     'NATCOL',
    ('natpatch', 'n'):                     'NATPATCH',
    ('cell',     'n'):                     'CELL',
    ('urban',    'n'):                     'URBLUN',
    ('lakecol',  'nc'):                    'LAKECOL',
    ('glccol',   'nc'):                    'GLCCOL',
    ('glccol',   'n'):                     'GLCCOL',
    # The BGC records take their entity count as `n`; the containers are
    # indexed by natural patch and natural column.
    ('bgcpatch', 'n'):                     'NATPATCH',
    ('bgccol',   'n'):                     'NATCOL',
    # The crop surface: the natural types' extents, over crop entities.
    ('cropcol',      'numColumns'):        'CROPCOL',
    ('cropcol',      'n'):                 'CROPCOL',
    ('croppatch',    'numPatches'):        'CROPPATCH',
    ('croppatch',    'n'):                 'CROPPATCH',
    ('cropbgcpatch', 'n'):                 'CROPPATCH',
    ('cropbgccol',   'n'):                 'CROPCOL',
    ('crop',         'n'):                 'CROPPATCH',
    ('cropcolumn',   'n'):                 'CROPCOL',
    ('cropcolumn',   'nc'):                'CROPCOL',
    ('dynpft',   'numPatches'):            'NATPATCH',
    ('dynpft',   'numColumns'):            'NATCOL',
    ('dynbgcpatch', 'n'):                  'NATPATCH',
    ('dynbgcpatch', 'np'):                 'NATPATCH',
    ('dynbgccol',   'n'):                  'NATCOL',
    ('dynbgccol',   'nc'):                 'NATCOL',
    ('dyncrop',     'numNat'):             'NATCOL',
    ('dyncrop',     'numCrop'):            'CROPCOL',
}

# Views holding rank-local subgrid indices, whatever their extent.
TOPO_VIEWS = {'col_gridcell', 'col_topounit', 'col_pfti',
              'patch_column', 'patch_landunit', 'col_natcol', 'col_landunit',
              'natcol', 'gridcell'}

ALLOC = re.compile(r'ALLOCATE_DEVICE_VIEW\w*\(\s*(\w+)\s*,\s*\w+\s*,\s*(\w+)')

VIEW = re.compile(r'DECLARE_DEVICE_VIEW\(\s*(\w+)\s*,\s*(\w+)\s*\)')
MEMBER = re.compile(r'^\s*(\w+)\s+(\w+)\s*;')


def strip_comments(text):
    text = re.sub(r'/\*.*?\*/', '', text, flags=re.S)
    return re.sub(r'//[^\n]*', '', text)


INCLUDE = re.compile(r'#include\s+"data_types/(\w+\.h)"')


def parse_structs(path, seen=None):
    """{struct name: body text} for every top-level struct in the header and
    in the data_types/ headers it includes."""
    seen = set() if seen is None else seen
    if path in seen:
        return {}
    seen.add(path)
    raw = open(path).read()
    structs = {}
    for inc in INCLUDE.findall(raw):
        structs.update(parse_structs(os.path.join(INC, inc), seen))
    text = strip_comments(raw)
    for m in re.finditer(r'\bstruct\s+(\w+)\s*\{', text):
        depth, i = 1, m.end()
        while depth and i < len(text):
            depth += {'{': 1, '}': -1}.get(text[i], 0)
            i += 1
        structs[m.group(1)] = text[m.end():i - 1]
    return structs


def fields(structs, name, prefix):
    """[(dotted path, declaring struct)] for every view under struct name."""
    out = []
    body = structs[name]
    # Only the struct's own members: drop any nested function bodies so a
    # local `Foo bar;` inside a method is not mistaken for a member.
    flat, depth = [], 0
    for ch in body:
        if ch == '{':
            depth += 1
        elif ch == '}':
            depth -= 1
        elif depth == 0:
            flat.append(ch)
    flat = ''.join(flat)
    for line in flat.split('\n'):
        v = VIEW.search(line)
        if v:
            out.append((prefix + v.group(2), name))
            continue
        m = MEMBER.match(line)
        if m and m.group(1) in structs and m.group(1) != name:
            out.extend(fields(structs, m.group(1), prefix + m.group(2) + '.'))
    return out


def first_extents(body, sname):
    """{view name: first allocation extent} within one struct's body."""
    ext = {}
    for name, e in ALLOC.findall(body):
        if ext.setdefault(name, e) != e:
            sys.exit(f'{sname}: {name} is allocated with first extent '
                     f'{ext[name]} and {e}')
    return ext


def kind_of(header, tag, path, ext):
    leaf = path.split('.')[-1]
    if leaf in TOPO_VIEWS:
        return 'TOPO'
    if leaf not in ext:
        sys.exit(f'{header}: no ALLOCATE_DEVICE_VIEW* found for {path}')
    k = KIND_OF_EXTENT.get((tag, ext[leaf]))
    if k is None:
        sys.exit(f'{header}: {path} is allocated over {ext[leaf]}, which '
                 f'KIND_OF_EXTENT does not classify for "{tag}"')
    return k


def read_classes():
    """[(class, pattern, line number)] from restart_classes.txt, in order."""
    rules = []
    for ln, raw in enumerate(open(CLASSES), 1):
        words = raw.split('#', 1)[0].split()
        if not words:
            continue
        if words[0] not in CLASS_NAMES or len(words) < 2:
            sys.exit(f'{CLASSES}:{ln}: expected a class ({", ".join(CLASS_NAMES)}) '
                     'and at least one pattern')
        rules += [(words[0], p, ln) for p in words[1:]]
    return rules


def generate():
    rules = read_classes()
    used = set()
    unmatched = []
    lines = ['// GENERATED by tools/gen_restart_registry.py -- do not edit.',
             '// Every container device view and its restart class '
             '(tools/restart_classes.txt);',
             '// checked in sync by a CTest.']
    for header, struct, member, tag in CONTAINERS:
        hpath = os.path.join(INC, header)
        structs = parse_structs(hpath)
        if struct not in structs:
            sys.exit(f'{header}: struct {struct} not found')
        ext = {s: first_extents(b, s) for s, b in structs.items()}
        for path, owner in fields(structs, struct, ''):
            k = kind_of(header, tag, path, ext[owner])
            name = f'{tag}:{path}'
            cname = f'{CLASS_TAG.get(tag, tag)}:{path}'
            if k == 'TOPO':
                cls = 'INIT'
            else:
                cls = None
                for i, (c, pat, _) in enumerate(rules):
                    if fnmatch.fnmatchcase(cname, pat):
                        cls = c
                        used.add(i)
                        break
                if cls is None:
                    unmatched.append(name)
                    continue
            lines.append(f'KELM_RESTART_FIELD("{name}", {member}.{path}, {k}, {cls})')
    if unmatched:
        sys.exit(f'{CLASSES}: no restart class for {len(unmatched)} view(s):\n  ' +
                 '\n  '.join(unmatched))
    stale = [f'{CLASSES}:{ln}: {pat}' for i, (_, pat, ln) in enumerate(rules)
             if i not in used]
    if stale:
        sys.exit('restart class pattern(s) matching no view (or shadowed by an '
                 'earlier line):\n  ' + '\n  '.join(stale))
    return '\n'.join(lines) + '\n'


def summary(text):
    n = {c: text.count(f', {c})\n') for c in CLASS_NAMES}
    return ', '.join(f'{v} {c}' for c, v in n.items())


if __name__ == '__main__':
    new = generate()
    if '--check' in sys.argv:
        old = open(OUT).read() if os.path.exists(OUT) else ''
        if old != new:
            sys.exit('RestartRegistry.inc is out of date with the container '
                     'headers: run tools/gen_restart_registry.py')
        print(f'RestartRegistry.inc in sync ({summary(new)})')
    else:
        open(OUT, 'w').write(new)
        print(f'wrote {OUT} ({summary(new)})')
