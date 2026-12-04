"""Per-voxel sums over a set of atoms: the part of the shock analysis every atom goes through.

Used by the LAMMPS run itself (``insitu_voxels.py``, on every MPI rank) and by the reader of old
trajectories (``from_trajectory/voxel_analysis.py``). Needs only numpy, so that thousands of ranks
can load it quickly. ``voxel_frame.py`` turns the sums into a frame's h5.

Atoms are columns of a dict: ``type x y z vx vy vz`` and, for the pressure, ``fx fy fz`` (metal
units, unscaled). Types: 1 Si, 2 O, 3 H.
"""

import math

import numpy as np

VOXEL_SIZE = 10.0  # Å

SI_TYPE, O_TYPE, H_TYPE = 1, 2, 3
TYPE_TO_MASS = np.array([0.0, 28.085, 15.999, 1.008])  # amu, indexed by type

# The rod on the bubble's axis: hydronium counts and the water density the jet tip is found in.
# Hydronium: O with >= 3 H assigned to it (each H to its nearest O within OH_CUTOFF)
HYDRONIUM_VOXEL_X = 10.0   # Å, x bin
HYDRONIUM_VOXEL_Y = 50.0   # Å, rod cross-section in y
HYDRONIUM_VOXEL_Z = 50.0   # Å, rod cross-section in z
HYDRONIUM_PADDING = 1.3    # Å, H collected this far outside the rod; O twice as far
OH_CUTOFF = 1.2            # Å
SI_O_CUTOFF = 2.0          # Å, an O this close to a Si is silica, not water

REQUIRED_COLUMNS = ("type", "x", "y", "z", "vx", "vy", "vz")
FORCE_COLUMNS = ("fx", "fy", "fz")

# The sums per voxel. Positions are relative to the voxel's own corner, so that the virial's
# r·f - r_COM·F does not lose digits at large x.
SUMS = ("count", "count_O", "count_Si", "mass", "mvx", "mvy", "mvz", "mv2", "speed", "speed_O")
FORCE_SUMS = ("mrx", "mry", "mrz", "fx", "fy", "fz", "rf")
ROD_ATOMS = ("O", "H", "Si")


def sum_names(spec):
    return SUMS + (FORCE_SUMS if spec["forces"] else ())


def rod_bounds(y_center, z_center):
    return ((y_center - HYDRONIUM_VOXEL_Y / 2, y_center + HYDRONIUM_VOXEL_Y / 2),
            (z_center - HYDRONIUM_VOXEL_Z / 2, z_center + HYDRONIUM_VOXEL_Z / 2))


def rod_boxes(rod_yz):
    """Where each element's rod atoms are collected: the rod, padded so that every H near the
    rod's O, every O near those H, and every Si near the rod's O is present."""
    (y0, y1), (z0, z1) = rod_yz

    def pad(p):
        return ((-np.inf, np.inf), (y0 - p, y1 + p), (z0 - p, z1 + p))
    return {"O": pad(2 * HYDRONIUM_PADDING), "H": pad(HYDRONIUM_PADDING), "Si": pad(SI_O_CUTOFF)}


def in_rod(xyz, rod_yz):
    (y0, y1), (z0, z1) = rod_yz
    return (xyz[:, 1] >= y0) & (xyz[:, 1] <= y1) & (xyz[:, 2] >= z0) & (xyz[:, 2] <= z1)


def _in_box(x, y, z, box):
    (x0, x1), (y0, y1), (z0, z1) = box
    return (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1) & (z >= z0) & (z <= z1)


def frame_spec(lo, hi, periodic, y_center, z_center, has_forces):
    """The grid and rod of a frame, as the functions here and in voxel_frame.py need them."""
    rod_yz = rod_bounds(y_center, z_center)
    return dict(lo=tuple(lo), hi=tuple(hi), periodic=tuple(periodic), voxel_size=VOXEL_SIZE,
                shape=tuple(math.ceil((h - l) / VOXEL_SIZE) for l, h in zip(lo, hi)),
                forces=has_forces, rod_yz=rod_yz, rod_boxes=rod_boxes(rod_yz))


def _locate(c, spec):
    """Positions wrapped into the box (an atom may sit just outside a periodic edge until LAMMPS
    next rebuilds its neighbour list), and each atom's voxel index along x, y and z."""
    pos, idx = [], []
    for name, lo, hi, periodic, n in zip("xyz", spec["lo"], spec["hi"], spec["periodic"], spec["shape"]):
        x = c[name]
        if periodic:
            x = np.where(x < lo, x + (hi - lo), np.where(x >= hi, x - (hi - lo), x))
        pos.append(x)
        idx.append(np.clip(np.floor((x - lo) / spec["voxel_size"]).astype(np.int64), 0, n - 1))
    return pos, idx


def _terms(c, spec, types, pos, idx):
    """(name, weight per atom or None, selected atoms or None) of every sum, one at a time."""
    m = TYPE_TO_MASS[types]
    vx, vy, vz = c["vx"], c["vy"], c["vz"]
    v2 = vx * vx + vy * vy + vz * vz
    speed = np.sqrt(v2)
    is_o = types == O_TYPE
    yield "count", None, None
    yield "count_O", None, is_o
    yield "count_Si", None, types == SI_TYPE
    yield "mass", m, None
    yield "mvx", m * vx, None
    yield "mvy", m * vy, None
    yield "mvz", m * vz, None
    yield "mv2", m * v2, None
    yield "speed", speed, None
    yield "speed_O", speed, is_o
    if spec["forces"]:
        r = [p - lo - i * spec["voxel_size"] for p, lo, i in zip(pos, spec["lo"], idx)]
        f = [c[k] for k in FORCE_COLUMNS]
        for k, rk in zip(("mrx", "mry", "mrz"), r):
            yield k, m * rk, None
        for k, fk in zip(FORCE_COLUMNS, f):
            yield k, fk, None
        yield "rf", r[0] * f[0] + r[1] * f[1] + r[2] * f[2], None


def new_accumulators(spec):
    """Empty (sums on the full grid, highest Si x per (y, z) column, rod atoms)."""
    nx, ny, nz = spec["shape"]
    return ({k: np.zeros(nx * ny * nz) for k in sum_names(spec)}, np.full(ny * nz, -np.inf),
            {k: [] for k in ROD_ATOMS})


def _types(c):
    types = c["type"].astype(np.int64)
    if types.size and (types.min() < 1 or types.max() >= len(TYPE_TO_MASS)):
        raise ValueError(f"atom types must be 1..{len(TYPE_TO_MASS) - 1}")
    return types


def _surface_and_rod(spec, types, pos, idx, si_top, keep):
    is_si = types == SI_TYPE
    np.maximum.at(si_top, (idx[1] * spec["shape"][2] + idx[2])[is_si], pos[0][is_si])
    for name, t in (("O", O_TYPE), ("H", H_TYPE), ("Si", SI_TYPE)):
        s = (types == t) & _in_box(*pos, spec["rod_boxes"][name])
        if s.any():
            keep[name].append(np.column_stack([p[s] for p in pos]))


def _bin(index, n, w, sel):
    if sel is not None:
        index, w = index[sel], (None if w is None else w[sel])
    return np.bincount(index, weights=w, minlength=n)


def accumulate_atoms(c, spec, sums, si_top, keep):
    """Add atoms to full-grid accumulators (from new_accumulators)."""
    _, ny, nz = spec["shape"]
    types = _types(c)
    pos, idx = _locate(c, spec)
    lin = (idx[0] * ny + idx[1]) * nz + idx[2]
    for name, w, sel in _terms(c, spec, types, pos, idx):
        sums[name] += _bin(lin, sums[name].size, w, sel)
    _surface_and_rod(spec, types, pos, idx, si_top, keep)


def touched_voxels(c, spec, si_top, keep):
    """The sums for only the voxels these atoms are in: (voxel numbers, array (sums, voxels)),
    sums in the order of sum_names. Memory follows the atoms, not the grid."""
    _, ny, nz = spec["shape"]
    types = _types(c)
    pos, idx = _locate(c, spec)
    voxels, index = np.unique((idx[0] * ny + idx[1]) * nz + idx[2], return_inverse=True)
    part = np.array([_bin(index, voxels.size, w, sel) for _, w, sel in _terms(c, spec, types, pos, idx)])
    _surface_and_rod(spec, types, pos, idx, si_top, keep)
    return voxels, part
