"""Streamlines of the voxel velocity v_COM at chosen frames of a bubble collapse.

    python velocity_lines.py trajectory.h5 --steps 20000,30000 --out lines/
    python velocity_lines.py voxel_output/output_20000.h5 voxel_output/output_30000.h5 --steps 20000,30000

The input is a trajectory.h5 from merge_h5.py or per-frame output_<step>.h5 files. Only the steps named are
traced; each gives lines/velocity_lines_<step>.vtp (ParaView, OVITO or render_velocity_lines.py open it).

Field: v_COM at the voxel centres, trilinear between them (VTK's streamline tracer, RK4-5, steps of at most a
quarter voxel). An empty voxel (voxel_type 0) has velocity 0, and each line is cut where the interpolated water
occupancy falls below 1/2, so lines end on the bubble wall or the piston gap and never cross them.

Seeds (default): on the wall of the bubble at step 0, --seed-offset (1 Å) outside it, where rays from its centre
in directions spread evenly over the cap within --seed-cap (45°) of --cap-axis (+x, upstream) leave it, so the
lines form a round bundle. Lines are traced forward, with the flow, from the seeds (--direction), so they start
on the bubble surface. The wall is where the mask's trilinear interpolation crosses 1/2. The bubble is the
largest connected group of empty voxels that touches neither x face (the gap behind the piston touches one).
y and z are not treated as periodic. Speeds are stored in km/s (1 Å/ps = 0.1 km/s). A line also ends where it
is slower than --min-speed (default 0.75 km/s), and a seed slower than that gives none.
"""

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy import ndimage

GRID_ATTRS = ('nx', 'ny', 'nz', 'xlo', 'ylo', 'zlo', 'voxel_size')
KMS_PER_ANGSTROM_PS = 0.1
MAX_STEP_VOXELS = 0.25          # largest integration step, in voxels
DEFAULT_MIN_SPEED_KMS = 0.75    # lines end below this speed (the scripts' and the viewer's default)
DEFAULT_DIRECTION = 'forward'   # with the flow from the seeds; backward runs upstream to the mirror wall
WATER_CUTOFF = 0.5              # lines end where the interpolated occupancy falls below this
GOLDEN_ANGLE = np.pi * (3.0 - np.sqrt(5.0))
DEFAULT_CAP_DEG = 45.0          # seeds on the cap within this angle of the cap axis
DEFAULT_CAP_AXIS = (1.0, 0.0, 0.0)   # +x: the side the shock and the jet come from


# ----------------------------------------------------------------------------------------------- frames

class Frame:
    """One frame of a trajectory.h5 (index into its time axis) or of an output_<step>.h5 (index None)."""

    def __init__(self, h5, index, step):
        self.h5, self.index, self.step = h5, index, int(step)

    def read(self, name):
        ds = self.h5[name]
        return np.asarray(ds[self.index] if self.index is not None else ds[()])


class FrameSet:
    """Frames by MD step from one trajectory.h5 or any number of output_<step>.h5, on one grid."""

    def __init__(self, paths):
        paths = [Path(p) for p in ([paths] if isinstance(paths, (str, Path)) else paths)]
        if not paths:
            raise ValueError("no input files")
        self.files, frames, grid = [], [], None
        for path in paths:
            h5 = h5py.File(path, 'r')
            self.files.append(h5)
            g = {k: float(h5.attrs[k]) for k in GRID_ATTRS}
            if grid is None:
                grid = g
            else:
                differ = [k for k in GRID_ATTRS if not np.isclose(g[k], grid[k])]
                if differ:
                    raise ValueError(f"{path} is on another grid ({', '.join(differ)})")
            if 'timestep' in h5 and isinstance(h5['timestep'], h5py.Dataset) and h5['timestep'].ndim == 1:
                frames += [Frame(h5, i, s) for i, s in enumerate(h5['timestep'][()])]
            else:
                frames.append(Frame(h5, None, h5.attrs['timestep']))
        self.frames = sorted(frames, key=lambda f: f.step)
        steps = [f.step for f in self.frames]
        if len(set(steps)) != len(steps):
            raise ValueError("the same step appears twice in the inputs")
        self.shape = tuple(int(grid[k]) for k in ('nx', 'ny', 'nz'))
        self.lo = np.array([grid['xlo'], grid['ylo'], grid['zlo']])
        self.voxel_size = grid['voxel_size']
        self.paths = paths

    @property
    def steps(self):
        return [f.step for f in self.frames]

    def by_step(self, step):
        for f in self.frames:
            if f.step == int(step):
                return f
        raise KeyError(f"step {step} is not in the inputs (have {self.steps[0]}..{self.steps[-1]})")

    def require_steps(self, steps):
        """Stop, before any work, if a step asked for is not in the inputs."""
        missing = [s for s in steps if s not in set(self.steps)]
        if missing:
            raise SystemExit(f"steps not in the inputs: {', '.join(map(str, missing))} "
                             f"(the inputs have {len(self.steps)} frames, steps {self.steps[0]}..{self.steps[-1]})")

    def centres(self, axis):
        """Voxel centres along an axis, Å."""
        return self.lo[axis] + (np.arange(self.shape[axis]) + 0.5) * self.voxel_size

    def close(self):
        for h5 in self.files:
            h5.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def box_slices(fs, box):
    """Voxel slices whose centres lie in box ((x0, x1), (y0, y1), (z0, z1)) Å; the whole grid for None."""
    if box is None:
        return tuple(slice(0, n) for n in fs.shape)
    out = []
    for axis, (a, b) in enumerate(box):
        idx = np.flatnonzero((fs.centres(axis) >= min(a, b)) & (fs.centres(axis) <= max(a, b)))
        if len(idx) < 2:
            raise ValueError(f"the box holds fewer than 2 voxel centres along axis {'xyz'[axis]}")
        out.append(slice(int(idx[0]), int(idx[-1]) + 1))
    return tuple(out)


# ------------------------------------------------------------------------------------------------ field

def field_from_arrays(v_com, voxel_type, origin, spacing):
    """pyvista ImageData with the velocity at the voxel centres (point data 'velocity', Å/ps) and the water
    occupancy ('water', 1 or 0). origin is the first voxel centre. Empty voxels (voxel_type 0, or NaN v_COM)
    have velocity 0."""
    import pyvista as pv
    v_com = np.asarray(v_com, dtype=np.float64)
    empty = (np.asarray(voxel_type) == 0) | np.isnan(v_com).any(axis=-1)
    v = np.where(empty[..., None], 0.0, v_com)
    img = pv.ImageData(dimensions=v.shape[:3], origin=tuple(float(o) for o in origin),
                       spacing=(float(spacing),) * 3)
    img.point_data['velocity'] = np.stack([v[..., k].ravel(order='F') for k in range(3)], axis=1)
    img.point_data['water'] = (~empty).astype(np.float64).ravel(order='F')
    img.set_active_vectors('velocity')
    return img


def smooth_velocity(v_com, voxel_type):
    """The viewer's 7³ NaN-aware box mean of v_COM (shock_vis_pyvista.smooth_for_display)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from shock_vis_pyvista import smooth_for_display
    return smooth_for_display('v_COM', v_com, voxel_type)


def frame_field(fs, frame, box=None, smooth=False):
    """The velocity field of one frame, in Å, limited to box. Smoothing is done on the whole grid first."""
    v = frame.read('v_COM')
    vt = frame.read('voxel_type')
    if smooth:
        v = smooth_velocity(v, vt)
    sl = box_slices(fs, box)
    origin = [fs.centres(a)[sl[a].start] for a in range(3)]
    return field_from_arrays(v[sl], vt[sl], origin, fs.voxel_size)


# ------------------------------------------------------------------------------------------------ seeds

def cavity_mask(voxel_type):
    """Boolean mask of the largest connected group of empty voxels touching neither x face (the bubble; the gap
    behind the piston touches one)."""
    labels, n = ndimage.label(np.asarray(voxel_type) == 0)
    if n == 0:
        raise ValueError("no empty voxels: no cavity")
    touching = set(np.unique(labels[0])) | set(np.unique(labels[-1]))
    sizes = ndimage.sum_labels(np.ones_like(labels), labels, index=np.arange(1, n + 1))
    candidates = [(s, i + 1) for i, s in enumerate(sizes) if (i + 1) not in touching]
    if not candidates:
        raise ValueError("every empty region touches an x face: no cavity")
    return labels == max(candidates)[1]


def find_cavity(voxel_type, lo, voxel_size):
    """(centre Å, radius Å, count) of the bubble (cavity_mask): its centroid, and R = (3V/4π)^(1/3)."""
    mask = cavity_mask(voxel_type)
    count = int(mask.sum())
    idx = np.argwhere(mask)
    centre = np.asarray(lo) + (idx.mean(axis=0) + 0.5) * voxel_size
    radius = (3.0 * count / (4.0 * np.pi)) ** (1.0 / 3.0) * voxel_size
    return centre, radius, int(count)


def sphere_seeds(centre, radius, n, half_band=None):
    """n points on a Fibonacci lattice on a sphere, with y as its pole axis. With half_band, all n lie within
    half_band of the plane y = centre_y (a uniform y is a uniform area on a sphere, Archimedes)."""
    h = radius if half_band is None else min(half_band, radius)
    i = np.arange(n)
    y = -h + (i + 0.5) * (2.0 * h / n)
    rho = np.sqrt(np.maximum(radius ** 2 - y ** 2, 0.0))
    phi = i * GOLDEN_ANGLE
    pts = np.stack([rho * np.cos(phi), y, rho * np.sin(phi)], axis=1)
    return pts + np.asarray(centre, dtype=np.float64)


def cap_seeds(centre, radius, n, half_angle_deg=DEFAULT_CAP_DEG, axis=DEFAULT_CAP_AXIS):
    """n points on a Fibonacci lattice on the spherical cap within half_angle_deg of axis. The cosine of the
    angle to the axis is uniform (a uniform area, Archimedes); 180° is the whole sphere."""
    a = np.asarray(axis, dtype=np.float64)
    a /= np.linalg.norm(a)
    e1 = np.cross(a, [0.0, 0.0, 1.0] if abs(a[2]) < 0.9 else [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(a, e1)
    i = np.arange(n)
    cos_t = 1.0 - (i + 0.5) * (1.0 - np.cos(np.radians(half_angle_deg))) / n
    sin_t = np.sqrt(np.maximum(1.0 - cos_t ** 2, 0.0))
    phi = i * GOLDEN_ANGLE
    d = (cos_t[:, None] * a + (sin_t * np.cos(phi))[:, None] * e1 + (sin_t * np.sin(phi))[:, None] * e2)
    return np.asarray(centre, dtype=np.float64) + radius * d


def surface_points(mask, lo, voxel_size, centre, directions, offset=0.0):
    """Where a ray from centre along each direction first leaves the cavity: the point where the trilinear
    interpolation of the mask (1 in the cavity, 0 out) crosses 1/2, which is where the lines end on the wall
    (velocity_lines.streamlines), moved offset Å further out along the ray. The first crossing is taken, so a
    folded wall gives its innermost layer. Raises if the centre is not in the cavity."""
    from scipy.interpolate import RegularGridInterpolator
    mask = np.asarray(mask, dtype=np.float64)
    axes = [lo[a] + (np.arange(mask.shape[a]) + 0.5) * voxel_size for a in range(3)]
    occ = RegularGridInterpolator(axes, mask, bounds_error=False, fill_value=0.0)
    centre = np.asarray(centre, dtype=np.float64)
    d = np.atleast_2d(np.asarray(directions, dtype=np.float64))
    d = d / np.linalg.norm(d, axis=1, keepdims=True)
    if occ(centre[None])[0] <= 0.5:
        raise ValueError("the cavity's centre is not inside it: rays from it cannot find its wall")
    dt = 0.1 * voxel_size
    t = np.arange(0.0, np.linalg.norm(np.array(mask.shape) * voxel_size) + dt, dt)
    vals = occ(centre + t[None, :, None] * d[:, None, :]).reshape(len(d), len(t))
    out = vals <= 0.5
    if not out.any(axis=1).all():
        raise ValueError("a ray never leaves the cavity")
    k = out.argmax(axis=1)                           # first sample outside; bisect between it and the one before
    a, b = t[k - 1], t[k]
    for _ in range(40):
        m = 0.5 * (a + b)
        inside = occ(centre + m[:, None] * d) > 0.5
        a, b = np.where(inside, m, a), np.where(inside, b, m)
    return centre + (0.5 * (a + b) + offset)[:, None] * d


def plane_seeds(fs, x, n, box=None):
    """About n seeds on a square lattice in the plane at x, over the box's (or grid's) y and z centres."""
    sl = box_slices(fs, box)
    y = fs.centres(1)[sl[1]]
    z = fs.centres(2)[sl[2]]
    k = max(int(np.ceil(np.sqrt(n))), 1)
    yy, zz = np.meshgrid(np.linspace(y[0], y[-1], k), np.linspace(z[0], z[-1], k), indexing='ij')
    return np.stack([np.full(yy.size, float(x)), yy.ravel(), zz.ravel()], axis=1)


# ---------------------------------------------------------------------------------------------- tracing

def _cells(poly):
    """(point ids) of each polyline cell of a PolyData."""
    lines, out, i = np.asarray(poly.lines), [], 0
    while i < len(lines):
        k = int(lines[i])
        out.append(lines[i + 1:i + 1 + k])
        i += 1 + k
    return out


def streamlines(field, seeds, max_length=None, min_speed_kms=0.0, direction='both'):
    """Streamlines through field from each seed, both ways, cut where the water occupancy falls below 1/2 or the
    speed below min_speed_kms. PolyData with one polyline per seed and direction; point data 'speed_kms', cell
    data 'seed_id' and 'direction' (+1 forward, -1 backward). A seed outside the water, or slower than the
    minimum, gives no line. direction: 'forward' (with the flow), 'backward' or 'both'."""
    import pyvista as pv
    if direction not in ('forward', 'backward', 'both'):
        raise ValueError(f"direction must be forward, backward or both, not {direction!r}")
    seeds = np.atleast_2d(np.asarray(seeds, dtype=np.float64))
    spacing = float(field.spacing[0])
    min_speed = float(min_speed_kms) / KMS_PER_ANGSTROM_PS          # Å/ps
    if max_length is None:
        max_length = float(np.linalg.norm(np.subtract(field.bounds[1::2], field.bounds[0::2])))
    traced = field.streamlines_from_source(        # VTK stops below half the minimum, so a line always holds a
        pv.PolyData(seeds), vectors='velocity', integrator_type=45, integration_direction=direction,   # point past it
        initial_step_length=0.1, step_unit='cl', min_step_length=0.001, max_step_length=MAX_STEP_VOXELS,
        max_steps=int(4 * max_length / spacing / MAX_STEP_VOXELS) + 100, terminal_speed=max(0.5 * min_speed, 1e-9),
        max_error=1e-8, max_length=float(max_length), compute_vorticity=False, interpolator_type='point')

    points, lines, seed_ids, directions, speed = [], [], [], [], []
    n_pts = 0
    for cell, ids in enumerate(_cells(traced)):
        sid = int(traced.cell_data['SeedIds'][cell])
        pts = traced.points[ids]
        water = traced.point_data['water'][ids]
        vel = traced.point_data['velocity'][ids]
        spd = np.linalg.norm(vel, axis=1)
        if len(ids) < 2 or water[0] < WATER_CUTOFF or spd[0] < min_speed:
            continue
        direction = -1 if np.dot(vel[0], pts[1] - pts[0]) < 0 else 1
        stop = np.flatnonzero((water < WATER_CUTOFF) | (spd < min_speed))
        if len(stop):                       # end where the occupancy crosses 1/2 or the speed the minimum,
            j = int(stop[0])                # between the last good point and the first bad one (linear along
            f = 1.0                         # the step), at whichever crossing comes first
            if water[j] < WATER_CUTOFF:
                f = min(f, (water[j - 1] - WATER_CUTOFF) / (water[j - 1] - water[j]))
            if spd[j] < min_speed:
                f = min(f, (spd[j - 1] - min_speed) / (spd[j - 1] - spd[j]))
            pts = np.vstack([pts[:j], pts[j - 1] + f * (pts[j] - pts[j - 1])])
            vel = np.vstack([vel[:j], vel[j - 1] + f * (vel[j] - vel[j - 1])])
        keep = len(pts)
        points.append(pts)
        speed.append(np.linalg.norm(vel, axis=1) * KMS_PER_ANGSTROM_PS)
        lines.append(np.concatenate([[keep], np.arange(n_pts, n_pts + keep)]))
        seed_ids.append(sid)
        directions.append(direction)
        n_pts += keep
    if not points:
        return pv.PolyData()
    out = pv.PolyData(np.concatenate(points), lines=np.concatenate(lines))
    out.point_data['speed_kms'] = np.concatenate(speed)
    out.cell_data['seed_id'] = np.asarray(seed_ids, dtype=np.int64)
    out.cell_data['direction'] = np.asarray(directions, dtype=np.int8)
    return out


def line_points(poly):
    """[(seed_id, direction, points (N, 3))] of a streamlines() result."""
    if poly.n_points == 0:
        return []
    return [(int(poly.cell_data['seed_id'][c]), int(poly.cell_data['direction'][c]), poly.points[ids])
            for c, ids in enumerate(_cells(poly))]


# ---------------------------------------------------------------------------------------- shared CLI

def parse_steps(text):
    return [int(s) for s in str(text).split(',') if s.strip()]


def parse_box(values):
    if values is None:
        return None
    v = [float(x) for x in values]
    return ((v[0], v[1]), (v[2], v[3]), (v[4], v[5]))


def add_common_arguments(p):
    p.add_argument('inputs', nargs='+', help="trajectory.h5, or output_<step>.h5 files")
    p.add_argument('--steps', required=True, type=parse_steps,
                   help="comma-separated MD steps to draw; only these are traced")
    p.add_argument('--box', nargs=6, metavar=('X0', 'X1', 'Y0', 'Y1', 'Z0', 'Z1'),
                   help="limit the field to this box (Å); default the whole grid")
    p.add_argument('--smooth', action='store_true', help="the viewer's 7³ NaN-aware mean of v_COM first")
    p.add_argument('--max-length', type=float, help="longest line each way, Å (default the box diagonal)")
    p.add_argument('--direction', choices=('forward', 'backward', 'both'), default=DEFAULT_DIRECTION,
                   help="trace with the flow from the seeds (default forward), against it, or both")
    p.add_argument('--min-speed', type=float, default=DEFAULT_MIN_SPEED_KMS,
                   help=f"km/s: a line ends where it is slower (default {DEFAULT_MIN_SPEED_KMS}; 0 for none)")
    s = p.add_argument_group('seeds (default: a sphere around the bubble at step 0)')
    s.add_argument('--n-seeds', type=int, default=400)
    s.add_argument('--seed-offset', type=float, default=1.0,
                   help="Å outside the step-0 bubble's wall, along the ray from its centre (default 1)")
    s.add_argument('--seed-cap', type=float, default=DEFAULT_CAP_DEG, metavar='DEG',
                   help=f"seed the cap within this angle of --cap-axis (default {DEFAULT_CAP_DEG:g}; 180 = whole sphere)")
    s.add_argument('--cap-axis', nargs=3, type=float, default=list(DEFAULT_CAP_AXIS), metavar=('X', 'Y', 'Z'),
                   help="direction of the cap's centre from the bubble's (default +x, upstream)")
    s.add_argument('--seed-band', type=float,
                   help="whole sphere only (--seed-cap 180): keep seeds within this many Å of the plane y = centre")
    s.add_argument('--bubble-center', nargs=3, type=float, metavar=('X', 'Y', 'Z'), help="Å; skips detection")
    s.add_argument('--bubble-radius', type=float, help="Å; skips detection")
    s.add_argument('--cavity-frame', help="h5 file whose cavity is the bubble (default the step-0 frame)")
    s.add_argument('--seed-plane', type=float, metavar='X', help="seed a y-z plane at this x (Å) instead")
    s.add_argument('--seed-file', help="text file of seed points x y z (Å) instead")


def cavity_frame_path(fs, args):
    """The file whose voxel_type holds the bubble: --cavity-frame, the step-0 frame of the inputs, or
    output_0.h5 beside the first per-frame input."""
    if args.cavity_frame:
        return args.cavity_frame
    if 0 in fs.steps:
        return None
    sibling = fs.paths[0].parent / 'output_0.h5'
    if sibling.exists():
        return sibling
    raise SystemExit("no step-0 frame to find the bubble in: pass --cavity-frame, or --bubble-center and "
                     "--bubble-radius, or --seed-plane / --seed-file")


def step0_voxel_type(fs, args):
    path = cavity_frame_path(fs, args)
    if path is None:
        return fs.by_step(0).read('voxel_type')
    with FrameSet([path]) as cf:
        return cf.frames[0].read('voxel_type')


def bubble(fs, args):
    """(centre Å, radius Å) of the bubble, from the flags or detected at step 0."""
    centre = None if args.bubble_center is None else np.asarray(args.bubble_center, dtype=float)
    radius = args.bubble_radius
    if centre is None or radius is None:
        c, r, _ = find_cavity(step0_voxel_type(fs, args), fs.lo, fs.voxel_size)
        centre = c if centre is None else centre
        radius = r if radius is None else radius
    return centre, float(radius)


def seeds_from_args(fs, args):
    if args.seed_file:
        return np.atleast_2d(np.loadtxt(args.seed_file, dtype=float))[:, :3]
    if args.seed_plane is not None:
        return plane_seeds(fs, args.seed_plane, args.n_seeds, parse_box(args.box))
    if args.seed_band is not None and args.seed_cap < 180.0:
        raise SystemExit("--seed-band is for the whole sphere: add --seed-cap 180")
    if args.bubble_center is not None or args.bubble_radius is not None:     # a sphere given by hand
        centre, radius = bubble(fs, args)
        r = radius + args.seed_offset
        if args.seed_band is not None:
            return sphere_seeds(centre, r, args.n_seeds, args.seed_band)
        return cap_seeds(centre, r, args.n_seeds, args.seed_cap, args.cap_axis)
    return step0_surface_seeds(step0_voxel_type(fs, args), fs.lo, fs.voxel_size, args.n_seeds, args.seed_cap,
                               args.cap_axis, args.seed_offset, args.seed_band)


def step0_surface_seeds(voxel_type, lo, voxel_size, n, cap_deg=DEFAULT_CAP_DEG, axis=DEFAULT_CAP_AXIS,
                        offset=1.0, half_band=None):
    """Seeds on the wall of the step-0 bubble: rays from its centroid in n directions spread evenly over the cap
    (or, with half_band Å, over the band of the sphere of its radius R about the plane y = centre), each stopped
    offset Å outside the wall (surface_points)."""
    mask = cavity_mask(voxel_type)
    centre, radius, _ = find_cavity(voxel_type, lo, voxel_size)
    if half_band is not None:
        directions = sphere_seeds(np.zeros(3), radius, n, half_band)
    else:
        directions = cap_seeds(np.zeros(3), 1.0, n, cap_deg, axis)
    return surface_points(mask, lo, voxel_size, centre, directions, offset)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_arguments(p)
    p.add_argument('--out', default='velocity_lines', help="output folder (default velocity_lines/)")
    args = p.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with FrameSet(args.inputs) as fs:
        fs.require_steps(args.steps)
        seeds = seeds_from_args(fs, args)
        for step in args.steps:
            field = frame_field(fs, fs.by_step(step), parse_box(args.box), args.smooth)
            lines = streamlines(field, seeds, args.max_length, args.min_speed, args.direction)
            path = out / f'velocity_lines_{step}.vtp'
            lines.save(path)
            n = 0 if lines.n_points == 0 else lines.n_cells
            print(f"step {step}: {n} lines from {len(seeds)} seeds -> {path}")


if __name__ == '__main__':
    main()
