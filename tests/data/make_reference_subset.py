#!/usr/bin/env python3
"""Cut an ELM diagnostic recording (ELMDIAG1) down to a few timesteps.

A full recording from the instrumented ELM is hundreds of MB. kELM's tests
read only a handful of timesteps, so the copy shipped in tests/data keeps just
those. Records are copied byte for byte: the subset holds exactly the values
the full recording holds at the kept timesteps, so a test gives the same result
against either file.

Usage:
    python3 make_reference_subset.py FULL.bin OUT.bin --steps 0,1,10,50,100,200
    python3 make_reference_subset.py FULL.bin OUT.bin --steps all \
        --labels watertable_,drainage_,colmeta

--steps   comma-separated timesteps and ranges (e.g. 0-10,50), or "all"
--labels  keep only records whose label starts with one of these
          comma-separated prefixes (default: every record)

The format is documented in src/utils/DiagnosticReader.h. Only the Python
standard library is used.
"""

import argparse
import struct
import sys

MAGIC = b"ELMDIAG1"


def parse_steps(text):
    if text == "all":
        return None
    steps = set()
    for part in text.split(","):
        part = part.strip()
        if "-" in part:
            lo, hi = part.split("-")
            steps.update(range(int(lo), int(hi) + 1))
        elif part:
            steps.add(int(part))
    return steps


def read_exact(f, n, what):
    buf = f.read(n)
    if len(buf) != n:
        raise ValueError(f"truncated file while reading {what}")
    return buf


def records(f, label_len):
    """Yield (timestep, label, raw_bytes) for each record, raw_bytes complete."""
    while True:
        head = f.read(4)
        if not head:
            return
        if len(head) < 4:
            raise ValueError("truncated record header")
        ts = struct.unpack("<i", head)[0]
        label = read_exact(f, label_len, "label")
        ndims_b = read_exact(f, 4, "ndims")
        ndims = struct.unpack("<i", ndims_b)[0]
        if ndims == 0:
            body = read_exact(f, 8, "scalar")
        elif ndims == 1:
            n_b = read_exact(f, 4, "size")
            n = struct.unpack("<i", n_b)[0]
            body = n_b + read_exact(f, 8 * n, "1-D data")
        elif ndims == 2:
            n_b = read_exact(f, 8, "shape")
            n1, n2 = struct.unpack("<ii", n_b)
            body = n_b + read_exact(f, 8 * n1 * n2, "2-D data")
        elif ndims == -1:
            n_b = read_exact(f, 4, "size")
            n = struct.unpack("<i", n_b)[0]
            body = n_b + read_exact(f, 4 * n, "integer data")
        else:
            raise ValueError(f"unknown ndims={ndims} at timestep {ts}")
        name = label.decode("ascii", "replace").strip()
        yield ts, name, head + label + ndims_b + body


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--steps", required=True)
    ap.add_argument("--labels", default="")
    args = ap.parse_args()

    steps = parse_steps(args.steps)
    prefixes = tuple(p for p in args.labels.split(",") if p)

    kept_steps, n_in, n_out = set(), 0, 0
    with open(args.input, "rb") as fin, open(args.output, "wb") as fout:
        if fin.read(8) != MAGIC:
            sys.exit(f"{args.input}: not an ELMDIAG1 file")
        label_len_b = read_exact(fin, 4, "label length")
        label_len = struct.unpack("<i", label_len_b)[0]
        fout.write(MAGIC + label_len_b)
        for ts, name, raw in records(fin, label_len):
            n_in += 1
            if steps is not None and ts not in steps:
                continue
            if prefixes and not name.startswith(prefixes):
                continue
            fout.write(raw)
            kept_steps.add(ts)
            n_out += 1

    if steps is not None and steps - kept_steps:
        missing = ",".join(str(s) for s in sorted(steps - kept_steps))
        sys.exit(f"requested timesteps not in {args.input}: {missing}")
    print(f"kept {n_out} of {n_in} records, timesteps "
          f"{','.join(str(s) for s in sorted(kept_steps))}")


if __name__ == "__main__":
    main()
