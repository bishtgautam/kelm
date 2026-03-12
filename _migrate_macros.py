import re
import sys

TYPE_MAP = {
    ('double', '*'):  ('1DR8',  'Array1DR8'),
    ('double', '**'): ('2DR8',  'Array2DR8'),
    ('int', '*'):     ('1DI4',  'Array1DI4'),
    ('int', '**'):    ('2DI4',  'Array2DI4'),
}

files = [
    ('include/private/SoilTemperatureData.h', 'SOILTEMP_DECLARE_DEVICE_VIEW', 'SOILTEMP_ALLOCATE_DEVICE_VIEW'),
    ('include/private/SoilFluxesData.h', 'SOILFLX_DECLARE_DEVICE_VIEW', 'SOILFLX_ALLOCATE_DEVICE_VIEW'),
    ('include/private/SurfRunInfilData.h', 'SURFRUNINFL_DECLARE_VIEW', 'SURFRUNINFL_ALLOCATE_VIEW'),
    ('include/private/HydrologyDrainageData.h', 'HYDRODRAIN_DECLARE_VIEW', 'HYDRODRAIN_ALLOCATE_VIEW'),
]

for fpath, decl_name, alloc_name in files:
    with open(fpath) as f:
        lines = f.readlines()

    out = []
    i = 0
    while i < len(lines):
        line = lines[i]

        # Add KokkosViewMacros.h include after DataTypes.h
        if '#include "private/DataTypes.h"' in line:
            out.append(line)
            out.append('#include "private/KokkosViewMacros.h"\n')
            i += 1
            continue

        # Remove the comment block before macro definitions
        if '// ' in line and ('Kokkos view type aliases' in line or 'Use MemLayout' in line):
            while i < len(lines) and not lines[i].startswith('#define'):
                i += 1
            # Skip #define DECLARE (multi-line macro)
            if i < len(lines) and decl_name in lines[i]:
                while i < len(lines) and lines[i].rstrip().endswith('\\'):
                    i += 1
                i += 1  # skip last line
                if i < len(lines) and lines[i].strip() == '':
                    i += 1
            # Skip #define ALLOCATE (multi-line macro)
            if i < len(lines) and alloc_name in lines[i]:
                while i < len(lines) and lines[i].rstrip().endswith('\\'):
                    i += 1
                i += 1  # skip last line
            continue

        # Remove #undef lines
        if line.startswith('#undef') and (decl_name in line or alloc_name in line):
            i += 1
            continue

        # Replace DECLARE calls
        decl_pat = re.compile(r'^(\s*)' + re.escape(decl_name) + r'\((\w+),\s*(\*+),\s*(\w+)\);?(.*)')
        m = decl_pat.match(line)
        if m:
            indent, ctype, dim, name, rest = m.groups()
            key = (ctype, dim)
            if key in TYPE_MAP:
                suffix, _ = TYPE_MAP[key]
                out.append(f'{indent}DECLARE_DEVICE_VIEW({suffix}, {name});{rest}\n')
                i += 1
                continue

        # Replace ALLOCATE calls
        alloc_pat = re.compile(r'^(\s*)' + re.escape(alloc_name) + r'\((\w+),\s*(\*+),\s*(\w+),\s*(.+?)\);?(.*)')
        m = alloc_pat.match(line)
        if m:
            indent, ctype, dim, name, args, rest = m.groups()
            key = (ctype, dim)
            if key in TYPE_MAP:
                _, atype = TYPE_MAP[key]
                out.append(f'{indent}ALLOCATE_DEVICE_VIEW_UNINIT({name}, {atype}, {args.rstrip()}){rest}\n')
                i += 1
                continue

        out.append(line)
        i += 1

    with open(fpath, 'w') as f:
        f.writelines(out)

    print(f'Migrated: {fpath}')
