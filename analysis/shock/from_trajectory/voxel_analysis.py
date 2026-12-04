"""One frame of a LAMMPS text dump -> per-voxel properties in an HDF5 file.

For trajectories already on disk; a new run computes its voxels itself (``../insitu_voxels.py``).
The sums and the h5 come from the same code (``../voxel_sums.py``, ``../voxel_frame.py``).

Input: a LAMMPS ``dump custom`` text file holding one or more frames (the whole
trajectory may be one file). Atoms may come in any order. Columns are found by name on
the ``ITEM: ATOMS`` line; required: ``type x y z vx vy vz`` (unscaled, metal units).
Pressure needs the forces ``fx fy fz``; without them the pressure datasets are left out
with a warning. The box must be orthogonal. Types: 1 Si, 2 O, 3 H.

    python voxel_analysis.py --index TRAJ          # writes TRAJ.frames: timestep offset length
    python voxel_analysis.py TRAJ OUT.h5 --frame K --y-center Y --z-center Z [--workers N]

A frame is read in byte ranges by ``--workers`` processes. Every per-voxel quantity is
built from per-voxel sums, so atom order does not matter and memory is set by the grid,
not the atom count.
"""

import argparse
import io
import multiprocessing
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voxel_frame import write_frame_h5  # noqa: E402
from voxel_sums import (FORCE_COLUMNS, REQUIRED_COLUMNS, accumulate_atoms,  # noqa: E402
                        frame_spec, new_accumulators)

DEFAULT_CHUNK_BYTES = 256 << 20


# --------------------------------------------------------------------------- frame index

def build_index(path, block=64 << 20):
    """Return [(timestep, offset, length)] for every frame of a dump file."""
    key = b"ITEM: TIMESTEP"
    offsets = []
    with open(path, "rb") as f:
        pos, tail = 0, b""
        while True:
            buf = f.read(block)
            if not buf:
                break
            data = tail + buf
            base = pos - len(tail)
            i = data.find(key)
            while i >= 0:
                at = base + i
                if (not offsets or at > offsets[-1]) and (at == 0 or data[i - 1:i] == b"\n"):
                    offsets.append(at)
                i = data.find(key, i + 1)
            pos += len(buf)
            tail = data[-len(key):]
        size = pos
        frames = []
        for k, off in enumerate(offsets):
            f.seek(off)
            f.readline()
            step = int(f.readline())
            end = offsets[k + 1] if k + 1 < len(offsets) else size
            frames.append((step, off, end - off))
    return frames


def write_index(path, frames):
    with open(path, "w") as f:
        for step, off, length in frames:
            f.write(f"{step} {off} {length}\n")


def read_index(path):
    with open(path) as f:
        return [tuple(int(v) for v in line.split()) for line in f if line.strip()]


def frame_range(traj, frame, index_file=None):
    """(timestep, offset, length) of one frame, from the index file when it exists."""
    index_file = index_file or traj + ".frames"
    if os.path.exists(index_file) and os.path.getmtime(index_file) >= os.path.getmtime(traj):
        frames = read_index(index_file)
    else:
        frames = build_index(traj)
    if frame is None:
        if len(frames) != 1:
            raise SystemExit(f"{traj} has {len(frames)} frames; pass --frame")
        frame = 0
    if not 0 <= frame < len(frames):
        raise SystemExit(f"frame {frame} out of range: {traj} has {len(frames)} frames")
    return frames[frame]


def read_header(path, offset, length):
    """Parse a frame's 9 header lines; return the frame's metadata and data byte range."""
    with open(path, "rb") as f:
        f.seek(offset)
        lines = [f.readline() for _ in range(9)]
        first_atom = f.readline()
    tags = ((0, b"ITEM: TIMESTEP"), (2, b"ITEM: NUMBER OF ATOMS"), (4, b"ITEM: BOX BOUNDS"),
            (8, b"ITEM: ATOMS"))
    for k, tag in tags:
        if not lines[k].startswith(tag):
            raise SystemExit(f"bad dump header at byte {offset}: expected {tag.decode()!r}, "
                             f"got {lines[k][:40]!r}")
    lo, hi = [], []
    for k in (5, 6, 7):
        vals = lines[k].split()
        if len(vals) != 2:
            raise SystemExit("triclinic boxes are not supported (bounds line has tilt factors)")
        lo.append(float(vals[0]))
        hi.append(float(vals[1]))
    periodic = [f.startswith(b"p") for f in lines[4].split()[3:6]]
    columns = [c.decode() for c in lines[8].split()[2:]]
    header_bytes = sum(len(l) for l in lines)
    nfields = len(first_atom.rstrip(b"\r\n").split(b" ")) if first_atom.strip() else len(columns)
    if nfields not in (len(columns), len(columns) + 1):
        raise SystemExit(f"atom lines have {nfields} fields for {len(columns)} columns; "
                         "fields must be separated by single spaces")
    return dict(timestep=int(lines[1]), n_atoms=int(lines[3]), lo=lo, hi=hi, periodic=periodic,
                columns=columns,
                nfields=nfields, data_start=offset + header_bytes, data_end=offset + length)


# --------------------------------------------------------------------------- accumulation

def _line_start(f, pos, start, end):
    """The first line start at or after pos, within [start, end]."""
    if pos <= start:
        return start
    if pos >= end:
        return end
    f.seek(pos - 1)
    f.readline()
    return min(f.tell(), end)


def _chunks(f, start, end, chunk_bytes):
    pos = start
    while pos < end:
        f.seek(pos)
        buf = f.read(min(chunk_bytes, end - pos))
        if pos + len(buf) < end and not buf.endswith(b"\n"):
            buf += f.readline()
        pos += len(buf)
        yield buf


def _accumulate(spec):
    """Per-voxel sums and rod atoms for the byte range [spec['start'], spec['end'])."""
    sums, si_top, keep = new_accumulators(spec)
    schema = {f"c{i}": pl.Float64 for i in range(spec["nfields"])}
    used = [f"c{i}" for i in spec["used"]]
    with open(spec["path"], "rb") as f:
        for buf in _chunks(f, spec["start"], spec["end"], spec["chunk_bytes"]):
            df = pl.read_csv(io.BytesIO(buf), separator=" ", has_header=False, schema=schema,
                             quote_char=None)
            if df.select(used).null_count().sum_horizontal().item():
                raise ValueError("malformed atom line (missing value) in the dump")
            a = df.select(used).to_numpy()
            c = {name: a[:, k] for k, name in enumerate(spec["used_names"])}
            accumulate_atoms(c, spec, sums, si_top, keep)
    keep = {k: (np.concatenate(v) if v else np.empty((0, 3))) for k, v in keep.items()}
    return sums, si_top, keep


def _combine(results):
    total = None
    for sums, si_top, keep in results:
        if total is None:
            total = (sums, si_top, {k: [v] for k, v in keep.items()})
            continue
        for k in sums:
            total[0][k] += sums[k]
        np.maximum(total[1], si_top, out=total[1])
        for k, v in keep.items():
            total[2][k].append(v)
    sums, si_top, keep = total
    return sums, si_top, {k: np.concatenate(v) for k, v in keep.items()}


def accumulate_frame(traj, header, spec, workers, chunk_bytes):
    start, end = header["data_start"], header["data_end"]
    with open(traj, "rb") as f:
        cuts = [_line_start(f, start + (end - start) * k // workers, start, end)
                for k in range(workers + 1)]
    pieces = [dict(spec, path=traj, start=a, end=b, chunk_bytes=chunk_bytes)
              for a, b in zip(cuts[:-1], cuts[1:]) if b > a]
    if not pieces:
        pieces = [dict(spec, path=traj, start=start, end=start, chunk_bytes=chunk_bytes)]
    if workers == 1 or len(pieces) == 1:
        return _combine(_accumulate(p) for p in pieces)
    # spawn, not fork: polars runs its own threads, which fork does not copy safely
    os.environ.setdefault("POLARS_MAX_THREADS", "1")
    with multiprocessing.get_context("spawn").Pool(len(pieces)) as pool:
        return _combine(pool.imap_unordered(_accumulate, pieces))


# --------------------------------------------------------------------------- main

def analyse_frame(traj, out, frame, y_center, z_center, workers=1,
                  chunk_bytes=DEFAULT_CHUNK_BYTES, index_file=None):
    step, offset, length = frame_range(traj, frame, index_file)
    hdr = read_header(traj, offset, length)
    cols = hdr["columns"]
    missing = [c for c in REQUIRED_COLUMNS if c not in cols]
    if missing:
        raise SystemExit(f"dump is missing columns {missing}; has {cols}")
    has_forces = all(c in cols for c in FORCE_COLUMNS)
    if not has_forces:
        print(f"WARNING: no force columns {list(FORCE_COLUMNS)} in the dump; pressure, "
              "virial_pressure are not written", file=sys.stderr)
    used_names = list(REQUIRED_COLUMNS) + (list(FORCE_COLUMNS) if has_forces else [])
    used = [cols.index(c) for c in used_names]

    spec = frame_spec(hdr["lo"], hdr["hi"], hdr["periodic"], y_center, z_center, has_forces)
    spec.update(nfields=hdr["nfields"], used=used, used_names=used_names)
    sums, si_top, keep = accumulate_frame(traj, hdr, spec, workers, chunk_bytes)
    n_read = int(sums["count"].sum())
    if n_read != hdr["n_atoms"]:
        raise SystemExit(f"read {n_read} atoms but the header says {hdr['n_atoms']}")
    write_frame_h5(out, hdr["timestep"], hdr["n_atoms"], spec, sums, si_top, keep)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", help="LAMMPS text dump (one or more frames)")
    p.add_argument("out", nargs="?", help="output .h5 (not with --index)")
    p.add_argument("--index", action="store_true", help="write the frame index and exit")
    p.add_argument("--index-file", help="frame index path (default TRAJ.frames)")
    p.add_argument("--frame", type=int, help="frame number, 0-based (required for multi-frame files)")
    p.add_argument("--y-center", type=float, help="rod centre y: the bubble's axis (Å)")
    p.add_argument("--z-center", type=float, help="rod centre z: the bubble's axis (Å)")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--chunk-bytes", type=int, default=DEFAULT_CHUNK_BYTES)
    a = p.parse_args(argv)
    if a.index:
        frames = build_index(a.traj)
        write_index(a.index_file or a.traj + ".frames", frames)
        print(f"{len(frames)} frames indexed")
        return
    needed = ("out", "y_center", "z_center")
    missing = [n for n in needed if getattr(a, n) is None]
    if missing:
        p.error("missing: " + ", ".join(missing))
    analyse_frame(a.traj, a.out, a.frame, a.y_center, a.z_center, workers=max(1, a.workers),
                  chunk_bytes=max(1, a.chunk_bytes), index_file=a.index_file)


if __name__ == "__main__":
    main()
