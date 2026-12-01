"""One frame of a LAMMPS text dump -> per-voxel properties in an HDF5 file.

Input: a LAMMPS ``dump custom`` text file holding one or more frames (the whole
trajectory may be one file). Atoms may come in any order. Columns are found by name on
the ``ITEM: ATOMS`` line; required: ``type x y z vx vy vz`` (unscaled, metal units).
Pressure needs the per-atom virial, ``compute s all stress/atom NULL virial`` dumped as
``c_s[1] c_s[2] c_s[3]`` (``--stress-columns``); without those columns the pressure
datasets are left out with a warning. The box must be orthogonal. Types: 1 Si, 2 O, 3 H.

    python voxel_analysis.py --index TRAJ          # writes TRAJ.frames: timestep offset length
    python voxel_analysis.py TRAJ OUT.h5 --frame K --y-center Y --z-center Z \\
        --bubble-x-center X --bubble-radius R --compressed-density-threshold RHO [--workers N]

A frame is read in byte ranges by ``--workers`` processes. Every per-voxel quantity is
built from per-voxel sums (``np.bincount``), so atom order does not matter and memory is
set by the grid, not the atom count. Values are raw: smoothing is for visualization only
(``shock_vis_pyvista.py``). The jet tip is finished across frames by ``merge_h5.py``.
"""

import argparse
import io
import math
import multiprocessing
import os
import sys

import h5py
import numpy as np
import polars as pl
from scipy.spatial import cKDTree

VOXEL_SIZE = 10.0  # Å

SI_TYPE, O_TYPE, H_TYPE = 1, 2, 3
TYPE_TO_MASS = np.array([0.0, 28.085, 15.999, 1.008])  # amu, indexed by type

# Unit conversions (LAMMPS metal units: Å, Å/ps, eV, amu, bar)
K_B = 8.617333e-5                  # eV/K
AMU_ANGS2_PS2_TO_EV = 1.0364e-4    # amu·(Å/ps)² -> eV
EV_A3_TO_GPA = 160.2176            # eV/Å³ -> GPa
AMU_A3_TO_G_CM3 = 1.6605           # amu/Å³ -> g/cm³
BAR_TO_GPA = 1.0e-4                # stress/atom is bar·Å³; divided by Å³ -> bar

# Hydronium: O with >= 3 H assigned to it (each H to its nearest O within OH_CUTOFF)
HYDRONIUM_VOXEL_X = 10.0   # Å, x bin
HYDRONIUM_VOXEL_Y = 50.0   # Å, rod cross-section in y
HYDRONIUM_VOXEL_Z = 50.0   # Å, rod cross-section in z
HYDRONIUM_PADDING = 1.3    # Å, H collected this far outside the rod; O twice as far
OH_CUTOFF = 1.2            # Å

# Jet tip (see stack_tips)
JET_TIP_DENSITY_THRESHOLD = 0.3   # g/cm³ of water atoms: water vs the bubble's void
JET_SCAN_MARGIN = 20.0            # Å above the bubble top where each stack's scan starts
SI_O_CUTOFF = 2.0                 # Å, an O this close to a Si is silica, not water

REQUIRED_COLUMNS = ("type", "x", "y", "z", "vx", "vy", "vz")
DEFAULT_STRESS_COLUMNS = ("c_s[1]", "c_s[2]", "c_s[3]")
DEFAULT_CHUNK_BYTES = 256 << 20

# Per-voxel sums every worker accumulates
SUMS = ("count", "count_O", "count_Si", "mass", "mass_H", "mvx", "mvy", "mvz", "mv2",
        "speed", "speed_O", "stress_trace")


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
    columns = [c.decode() for c in lines[8].split()[2:]]
    header_bytes = sum(len(l) for l in lines)
    nfields = len(first_atom.rstrip(b"\r\n").split(b" ")) if first_atom.strip() else len(columns)
    if nfields not in (len(columns), len(columns) + 1):
        raise SystemExit(f"atom lines have {nfields} fields for {len(columns)} columns; "
                         "fields must be separated by single spaces")
    return dict(timestep=int(lines[1]), n_atoms=int(lines[3]), lo=lo, hi=hi, columns=columns,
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


def _in_box(x, y, z, box):
    (x0, x1), (y0, y1), (z0, z1) = box
    return (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1) & (z >= z0) & (z <= z1)


def _accumulate(spec):
    """Per-voxel sums and rod atoms for the byte range [spec['start'], spec['end'])."""
    nx, ny, nz = spec["shape"]
    nv = nx * ny * nz
    sums = {k: np.zeros(nv) for k in SUMS}
    si_top = np.full(ny * nz, -np.inf)
    keep = {k: [] for k in ("hyd_O", "hyd_H", "jet_O", "jet_Si")}
    schema = {f"c{i}": pl.Float64 for i in range(spec["nfields"])}
    xlo, ylo, zlo = spec["lo"]
    vs = spec["voxel_size"]
    with open(spec["path"], "rb") as f:
        for buf in _chunks(f, spec["start"], spec["end"], spec["chunk_bytes"]):
            df = pl.read_csv(io.BytesIO(buf), separator=" ", has_header=False, schema=schema,
                             quote_char=None)
            used = [f"c{i}" for i in spec["used"]]
            if df.select(used).null_count().sum_horizontal().item():
                raise ValueError("malformed atom line (missing value) in the dump")
            a = df.select(used).to_numpy()
            c = {name: a[:, k] for k, name in enumerate(spec["used_names"])}
            types = c["type"].astype(np.int64)
            if types.size and (types.min() < 1 or types.max() >= len(TYPE_TO_MASS)):
                raise ValueError(f"atom types must be 1..{len(TYPE_TO_MASS) - 1}")
            x, y, z = c["x"], c["y"], c["z"]
            ix = np.clip(np.floor((x - xlo) / vs).astype(np.int64), 0, nx - 1)
            iy = np.clip(np.floor((y - ylo) / vs).astype(np.int64), 0, ny - 1)
            iz = np.clip(np.floor((z - zlo) / vs).astype(np.int64), 0, nz - 1)
            lin = (ix * ny + iy) * nz + iz
            m = TYPE_TO_MASS[types]
            vx, vy, vz = c["vx"], c["vy"], c["vz"]
            v2 = vx * vx + vy * vy + vz * vz
            speed = np.sqrt(v2)
            is_o, is_si, is_h = types == O_TYPE, types == SI_TYPE, types == H_TYPE

            def add(name, w=None, sel=None):
                idx = lin if sel is None else lin[sel]
                ww = w if (w is None or sel is None) else w[sel]
                sums[name] += np.bincount(idx, weights=ww, minlength=nv)

            add("count")
            add("count_O", sel=is_o)
            add("count_Si", sel=is_si)
            add("mass", m)
            add("mass_H", m, is_h)
            add("mvx", m * vx)
            add("mvy", m * vy)
            add("mvz", m * vz)
            add("mv2", m * v2)
            add("speed", speed)
            add("speed_O", speed, is_o)
            if spec["stress"]:
                add("stress_trace", c["s1"] + c["s2"] + c["s3"])
            if is_si.any():
                np.maximum.at(si_top, (iy * nz + iz)[is_si], x[is_si])
            for name, sel, box in (("hyd_O", is_o, spec["hyd_O_box"]),
                                   ("hyd_H", is_h, spec["hyd_H_box"]),
                                   ("jet_O", is_o, spec["jet_O_box"]),
                                   ("jet_Si", is_si, spec["jet_Si_box"])):
                if box is None:
                    continue
                s = sel & _in_box(x, y, z, box)
                if s.any():
                    keep[name].append(np.column_stack([x[s], y[s], z[s]]))
    keep = {k: (np.concatenate(v) if v else np.empty((0, 3))) for k, v in keep.items()}
    return sums, si_top, keep


def _combine(results):
    total = None
    for sums, si_top, keep in results:
        if total is None:
            total = (sums, si_top, {k: [v] for k, v in keep.items()})
            continue
        for k in SUMS:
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


# --------------------------------------------------------------------------- per-voxel values

def voxel_volumes(lo, hi, shape, vs):
    edges = [np.minimum(vs, (h - l) - np.arange(n) * vs) for l, h, n in zip(lo, hi, shape)]
    return (edges[0][:, None, None] * edges[1][None, :, None] * edges[2][None, None, :]).ravel()


def voxel_properties(sums, V, has_stress):
    """Per-voxel values (flat arrays) from the per-voxel sums. Empty voxels are NaN."""
    n = sums["count"]
    occ = n > 0
    M = sums["mass"]
    with np.errstate(invalid="ignore", divide="ignore"):
        vcom = np.stack([sums["mvx"], sums["mvy"], sums["mvz"]], axis=1) / M[:, None]
        flow_ke = M * np.sum(vcom ** 2, axis=1)                    # M|v_COM|², amu Å²/ps²
        thermal_ke = np.maximum(sums["mv2"] - flow_ke, 0.0)        # Σm|v - v_COM|²
        out = {
            "density": M / V * AMU_A3_TO_G_CM3,
            "number_density": n / V,
            "temperature": np.where(n > 1, thermal_ke * AMU_ANGS2_PS2_TO_EV
                                    / ((3 * n - 3) * K_B), np.nan),
            "avg_speed": sums["speed"] / n,
            "avg_O_speed": np.where(sums["count_O"] > 0, sums["speed_O"] / sums["count_O"], np.nan),
            "flow_pressure": flow_ke * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
            "v_COM": vcom,
        }
        if has_stress:
            virial = -sums["stress_trace"] / (3 * V) * BAR_TO_GPA
            kinetic = thermal_ke * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA
            out["virial_pressure"] = virial
            out["pressure"] = kinetic + virial
    for k, v in out.items():
        if v.ndim == 1:
            v[~occ] = np.nan
        else:
            v[~occ, :] = np.nan
    out["voxel_type"] = np.where(~occ, 0, np.where(sums["count_Si"] > 0, 2, 1)).astype(np.uint8)
    return out


# --------------------------------------------------------------------------- hydronium

def hydronium_boxes(y_center, z_center):
    hy = (y_center - HYDRONIUM_VOXEL_Y / 2, y_center + HYDRONIUM_VOXEL_Y / 2)
    hz = (z_center - HYDRONIUM_VOXEL_Z / 2, z_center + HYDRONIUM_VOXEL_Z / 2)

    def pad(p):
        return ((-np.inf, np.inf), (hy[0] - p, hy[1] + p), (hz[0] - p, hz[1] + p))
    return pad(2 * HYDRONIUM_PADDING), pad(HYDRONIUM_PADDING), (hy, hz)


def detect_hydronium(o_xyz, h_xyz, rod_yz, xlo, n_hx):
    """Hydronium count per x bin: rod O atoms with >= 3 H, each H given only to its nearest O."""
    counts = np.zeros(n_hx, dtype=np.int32)
    if len(o_xyz) == 0 or len(h_xyz) < 3:
        return counts
    dist, nearest = cKDTree(o_xyz).query(h_xyz, k=1, distance_upper_bound=OH_CUTOFF)
    bonded = np.isfinite(dist)
    n_h = np.bincount(nearest[bonded], minlength=len(o_xyz))
    (y0, y1), (z0, z1) = rod_yz
    in_rod = ((o_xyz[:, 1] >= y0) & (o_xyz[:, 1] <= y1)
              & (o_xyz[:, 2] >= z0) & (o_xyz[:, 2] <= z1))
    ox = o_xyz[in_rod & (n_h >= 3), 0]
    bins = np.clip(np.floor((ox - xlo) / HYDRONIUM_VOXEL_X).astype(np.int64), 0, n_hx - 1)
    np.add.at(counts, bins, 1)
    return counts


# --------------------------------------------------------------------------- jet tip

def rod_stacks(lo, shape, vs, y_center, z_center, radius):
    """(iy, iz) of every voxel stack whose (y, z) centre lies within radius of the axis."""
    _, ny, nz = shape
    yc = lo[1] + (np.arange(ny) + 0.5) * vs
    zc = lo[2] + (np.arange(nz) + 0.5) * vs
    inside = (yc[:, None] - y_center) ** 2 + (zc[None, :] - z_center) ** 2 <= radius ** 2
    iy, iz = np.nonzero(inside)
    return iy.astype(np.int32), iz.astype(np.int32)


def jet_boxes(lo, vs, stacks):
    iy, iz = stacks
    if iy.size == 0:
        return None, None
    y0, y1 = lo[1] + iy.min() * vs, lo[1] + (iy.max() + 1) * vs
    z0, z1 = lo[2] + iz.min() * vs, lo[2] + (iz.max() + 1) * vs
    o_box = ((-np.inf, np.inf), (y0, y1), (z0, z1))
    p = SI_O_CUTOFF
    si_box = ((-np.inf, np.inf), (y0 - p, y1 + p), (z0 - p, z1 + p))
    return o_box, si_box


def water_density(mass_h, o_xyz, si_xyz, lo, shape, vs, V, stacks):
    """Mass density (g/cm³) of water atoms only (H, and O with no Si within SI_O_CUTOFF),
    on the rod stacks; NaN elsewhere. Empty rod voxels are 0."""
    nx, ny, nz = shape
    water_o = o_xyz
    if len(o_xyz) and len(si_xyz):
        d, _ = cKDTree(si_xyz).query(o_xyz, k=1, distance_upper_bound=SI_O_CUTOFF)
        water_o = o_xyz[~np.isfinite(d)]
    ix = np.clip(np.floor((water_o[:, 0] - lo[0]) / vs).astype(np.int64), 0, nx - 1)
    iy = np.clip(np.floor((water_o[:, 1] - lo[1]) / vs).astype(np.int64), 0, ny - 1)
    iz = np.clip(np.floor((water_o[:, 2] - lo[2]) / vs).astype(np.int64), 0, nz - 1)
    mass_o = np.bincount((ix * ny + iy) * nz + iz, minlength=nx * ny * nz) * TYPE_TO_MASS[O_TYPE]
    rho = ((mass_h + mass_o) / V * AMU_A3_TO_G_CM3).reshape(shape)
    in_rod = np.zeros((ny, nz), dtype=bool)
    in_rod[stacks] = True
    rho[:, ~in_rod] = np.nan
    return rho


def stack_tips(rho, si_surface, stacks, lo, vs, bubble_x_center, radius, compressed_threshold):
    """Each rod stack's jet tip x and mode, scanning in −x from above the bubble.

    The scan runs from JET_SCAN_MARGIN above the bubble top down to (not into) the stack's
    Si-surface voxel. Mode 1: the dense run (water > JET_TIP_DENSITY_THRESHOLD) from the top
    ends in a gap before the silica; the tip is the run's last voxel (the bubble's upper
    wall). Mode 2: no gap; the tip is the last voxel of the first run of water above
    compressed_threshold (NaN if there is none). Mode 0: no dense water in the scan.
    """
    nx = rho.shape[0]
    ix_start = int(np.clip(math.floor((bubble_x_center + radius + JET_SCAN_MARGIN - lo[0]) / vs),
                           0, nx - 1))
    tips = np.full(len(stacks[0]), np.nan)
    modes = np.zeros(len(stacks[0]), dtype=np.int8)
    for s, (iy, iz) in enumerate(zip(*stacks)):
        surf = si_surface[iy, iz]
        ix_si = int(np.clip(math.floor((surf - lo[0]) / vs), 0, nx - 1)) if np.isfinite(surf) else -1
        scan = np.arange(ix_start, ix_si, -1)
        if scan.size == 0:
            continue
        r = rho[scan, iy, iz]
        tip = _run_end(r > JET_TIP_DENSITY_THRESHOLD)
        if tip is None:
            continue
        if tip + 1 < scan.size:
            tips[s], modes[s] = lo[0] + (scan[tip] + 0.5) * vs, 1
            continue
        modes[s] = 2
        tip = _run_end(r > compressed_threshold)
        if tip is not None:
            tips[s] = lo[0] + (scan[tip] + 0.5) * vs
    return tips, modes


def _run_end(flags):
    """Index of the last element of the first run of True, or None."""
    if not flags.any():
        return None
    k = int(np.argmax(flags))
    while k + 1 < flags.size and flags[k + 1]:
        k += 1
    return k


# --------------------------------------------------------------------------- main

def analyse_frame(traj, out, frame, y_center, z_center, bubble_x_center, bubble_radius,
                  compressed_threshold, workers=1, chunk_bytes=DEFAULT_CHUNK_BYTES,
                  stress_columns=DEFAULT_STRESS_COLUMNS, index_file=None):
    step, offset, length = frame_range(traj, frame, index_file)
    hdr = read_header(traj, offset, length)
    cols = hdr["columns"]
    missing = [c for c in REQUIRED_COLUMNS if c not in cols]
    if missing:
        raise SystemExit(f"dump is missing columns {missing}; has {cols}")
    has_stress = all(c in cols for c in stress_columns)
    if not has_stress:
        print(f"WARNING: no stress columns {list(stress_columns)} in the dump; pressure, "
              "virial_pressure are not written", file=sys.stderr)
    used_names = list(REQUIRED_COLUMNS) + (["s1", "s2", "s3"] if has_stress else [])
    used = [cols.index(c) for c in REQUIRED_COLUMNS]
    if has_stress:
        used += [cols.index(c) for c in stress_columns]

    lo, hi = hdr["lo"], hdr["hi"]
    vs = VOXEL_SIZE
    shape = tuple(math.ceil((h - l) / vs) for l, h in zip(lo, hi))
    nx, ny, nz = shape
    n_hx = math.ceil((hi[0] - lo[0]) / HYDRONIUM_VOXEL_X)
    hyd_o_box, hyd_h_box, hyd_rod = hydronium_boxes(y_center, z_center)
    stacks = rod_stacks(lo, shape, vs, y_center, z_center, bubble_radius)
    jet_o_box, jet_si_box = jet_boxes(lo, vs, stacks)
    spec = dict(shape=shape, lo=lo, voxel_size=vs, nfields=hdr["nfields"],
                used=used, used_names=used_names, stress=has_stress,
                hyd_O_box=hyd_o_box, hyd_H_box=hyd_h_box, jet_O_box=jet_o_box,
                jet_Si_box=jet_si_box)

    sums, si_top, keep = accumulate_frame(traj, hdr, spec, workers, chunk_bytes)
    n_read = int(sums["count"].sum())
    if n_read != hdr["n_atoms"]:
        raise SystemExit(f"read {n_read} atoms but the header says {hdr['n_atoms']}")

    V = voxel_volumes(lo, hi, shape, vs)
    props = voxel_properties(sums, V, has_stress)
    si_surface = np.where(np.isfinite(si_top), si_top, np.nan).reshape(ny, nz)
    si_mask = np.zeros(shape, dtype=np.uint8)
    yz = np.argwhere(np.isfinite(si_surface))
    if len(yz):
        six = np.clip(np.floor((si_surface[yz[:, 0], yz[:, 1]] - lo[0]) / vs).astype(int), 0, nx - 1)
        si_mask[six, yz[:, 0], yz[:, 1]] = 1
    si_max_x = float(np.nanmax(si_surface)) if len(yz) else np.nan
    rho_w = water_density(sums["mass_H"], keep["jet_O"], keep["jet_Si"], lo, shape, vs, V, stacks)
    tips, modes = stack_tips(rho_w, si_surface, stacks, lo, vs, bubble_x_center, bubble_radius,
                             compressed_threshold)
    if np.isfinite(tips).any():
        k = int(np.nanargmin(tips))
        raw_tip, raw_mode = tips[k], modes[k]
    else:
        raw_tip, raw_mode = np.nan, 0
    hydronium = detect_hydronium(keep["hyd_O"], keep["hyd_H"], hyd_rod, lo[0], n_hx)

    tmp = out + ".tmp"
    with h5py.File(tmp, "w") as h5:
        for name, val in props.items():
            if name == "voxel_type":
                h5.create_dataset(name, data=val.reshape(shape))
            elif name == "v_COM":
                h5.create_dataset(name, data=val.reshape(shape + (3,)).astype(np.float32))
            else:
                h5.create_dataset(name, data=val.reshape(shape).astype(np.float32))
        h5.create_dataset("water_density", data=rho_w.astype(np.float32))
        h5.create_dataset("si_surface", data=si_surface.astype(np.float32))
        h5.create_dataset("si_surface_mask", data=si_mask)
        h5.create_dataset("si_max_x", data=si_max_x)
        h5.create_dataset("hydronium_count", data=hydronium)
        h5.create_dataset("jet_stack_iy", data=stacks[0])
        h5.create_dataset("jet_stack_iz", data=stacks[1])
        h5.create_dataset("jet_stack_tip_x", data=tips)
        h5.create_dataset("jet_stack_mode", data=modes)
        h5.create_dataset("jet_tip_raw_x", data=raw_tip)
        h5.create_dataset("jet_tip_raw_mode", data=np.int8(raw_mode))
        attrs = dict(
            timestep=hdr["timestep"], N=hdr["n_atoms"],
            xlo=lo[0], xhi=hi[0], ylo=lo[1], yhi=hi[1], zlo=lo[2], zhi=hi[2],
            voxel_size=vs, nx=nx, ny=ny, nz=nz,
            si_type=SI_TYPE, o_type=O_TYPE, h_type=H_TYPE,
            n_hydronium_x=n_hx, hydronium_voxel_x=HYDRONIUM_VOXEL_X,
            hydronium_y_center=y_center, hydronium_z_center=z_center,
            jet_bubble_x_center=bubble_x_center, jet_tip_bubble_radius=bubble_radius,
            jet_tip_density_threshold=JET_TIP_DENSITY_THRESHOLD,
            jet_compressed_density_threshold=compressed_threshold,
            has_pressure=has_stress, stress_columns=" ".join(stress_columns),
        )
        for k, v in attrs.items():
            h5.attrs[k] = v
    os.replace(tmp, out)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", help="LAMMPS text dump (one or more frames)")
    p.add_argument("out", nargs="?", help="output .h5 (not with --index)")
    p.add_argument("--index", action="store_true", help="write the frame index and exit")
    p.add_argument("--index-file", help="frame index path (default TRAJ.frames)")
    p.add_argument("--frame", type=int, help="frame number, 0-based (required for multi-frame files)")
    p.add_argument("--y-center", type=float, help="bubble axis y (Å)")
    p.add_argument("--z-center", type=float, help="bubble axis z (Å)")
    p.add_argument("--bubble-x-center", type=float, help="bubble centre x (Å)")
    p.add_argument("--bubble-radius", type=float, help="initial bubble radius (Å)")
    p.add_argument("--compressed-density-threshold", type=float,
                   help="water density (g/cm³) above which water counts as the compressed jet")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--chunk-bytes", type=int, default=DEFAULT_CHUNK_BYTES)
    p.add_argument("--stress-columns", default=",".join(DEFAULT_STRESS_COLUMNS),
                   help="the three diagonal per-atom stress columns, comma-separated")
    a = p.parse_args(argv)
    if a.index:
        frames = build_index(a.traj)
        write_index(a.index_file or a.traj + ".frames", frames)
        print(f"{len(frames)} frames indexed")
        return
    needed = ("out", "y_center", "z_center", "bubble_x_center", "bubble_radius",
              "compressed_density_threshold")
    missing = [n for n in needed if getattr(a, n) is None]
    if missing:
        p.error("missing: " + ", ".join(missing))
    if a.bubble_radius <= 0:
        p.error("--bubble-radius must be > 0")
    analyse_frame(a.traj, a.out, a.frame, a.y_center, a.z_center, a.bubble_x_center,
                  a.bubble_radius, a.compressed_density_threshold, workers=max(1, a.workers),
                  chunk_bytes=max(1, a.chunk_bytes),
                  stress_columns=tuple(a.stress_columns.split(",")), index_file=a.index_file)


if __name__ == "__main__":
    main()
