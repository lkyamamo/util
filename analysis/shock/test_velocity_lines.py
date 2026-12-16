"""Verification of velocity_lines.py and the viewer's streamlines (see README ## Verification).

Every comparison is on generated voxel files whose streamlines are known by construction (uniform flow, solid-body
rotation, a linear field, a cavity in a flow), or on a second integrator (scipy solve_ivp on a trilinear interpolant
written here). Real 0328 frames are used only to check they are read correctly, when SHOCK_REAL_VOXELS names a
folder of output_<step>.h5 files; without it that test is skipped.
"""

import os
from pathlib import Path

import h5py
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator

from testkit import load_script, run_script

HERE = Path(__file__).resolve().parent
VL_PATH = HERE / "velocity_lines.py"
vl = load_script(VL_PATH, "velocity_lines")              # the name the viewer imports it by
vis = load_script(HERE / "shock_vis_pyvista.py", "shock_vis_for_lines")

VS = 10.0


# --------------------------------------------------------------------------------------------- builders

def centres(lo, n):
    return lo + (np.arange(n) + 0.5) * VS


def grid_points(lo, shape):
    """(nx, ny, nz, 3) voxel centres, Å."""
    axes = [centres(lo[a], shape[a]) for a in range(3)]
    return np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1)


def attrs(lo, shape):
    return dict(nx=shape[0], ny=shape[1], nz=shape[2], xlo=lo[0], ylo=lo[1], zlo=lo[2],
                xhi=lo[0] + shape[0] * VS, yhi=lo[1] + shape[1] * VS, zhi=lo[2] + shape[2] * VS, voxel_size=VS)


def write_frame(path, step, v, vt, lo):
    v = np.where((vt == 0)[..., None], np.nan, v)
    with h5py.File(path, 'w') as h5:
        h5.create_dataset('v_COM', data=v.astype(np.float32))
        h5.create_dataset('voxel_type', data=vt.astype(np.uint8))
        h5.create_dataset('density', data=np.where(vt == 0, np.nan, 1.0).astype(np.float32))
        for k, val in attrs(lo, vt.shape).items():
            h5.attrs[k] = val
        h5.attrs['timestep'] = step
    return path


def write_trajectory(path, steps, vs, vts, lo):
    with h5py.File(path, 'w') as h5:
        h5.create_dataset('timestep', data=np.asarray(steps, dtype=np.int64))
        h5.create_dataset('v_COM', data=np.stack([np.where((t == 0)[..., None], np.nan, v)
                                                  for v, t in zip(vs, vts)]).astype(np.float32))
        h5.create_dataset('voxel_type', data=np.stack(vts).astype(np.uint8))
        h5.create_dataset('density', data=np.stack([np.where(t == 0, np.nan, 1.0) for t in vts]).astype(np.float32))
        for k, val in attrs(lo, vts[0].shape).items():
            h5.attrs[k] = val
    return path


def field(v, vt, lo):
    return vl.field_from_arrays(v, vt, origin=[centres(lo[a], 1)[0] for a in range(3)], spacing=VS)


def rotation(lo, shape, omega, c):
    """v = Ω ẑ × (r − c)."""
    r = grid_points(lo, shape) - np.asarray(c)
    return np.stack([-omega * r[..., 1], omega * r[..., 0], np.zeros(shape)], axis=-1)


def water(shape):
    return np.ones(shape, dtype=np.uint8)


def one_way(poly, direction=1):
    return [pts for _, d, pts in vl.line_points(poly) if d == direction]


def curve_gap(p, q):
    """Largest distance from a point of p to the polyline q (its segments, not only its points)."""
    a, b = q[:-1], q[1:]
    ab = b - a
    t_ = np.clip(np.einsum('pk,sk->ps', p, ab) - np.einsum('sk,sk->s', a, ab), 0, None)
    t_ = np.clip(t_ / np.maximum(np.einsum('sk,sk->s', ab, ab), 1e-30), 0.0, 1.0)
    nearest = a[None] + t_[..., None] * ab[None]
    return float(np.min(np.linalg.norm(p[:, None, :] - nearest, axis=-1), axis=1).max())


def collapse_case(lo=(0.0, 0.0, 0.0), shape=(40, 30, 30)):
    """A cavity of radius 60 Å at the box centre in water flowing −x at 20 Å/ps, plus a radial inflow
    u = −U (R/r)² toward the cavity and a jet along the axis on its upstream side."""
    lo = np.asarray(lo, dtype=float)
    c = lo + np.array(shape) * VS / 2.0
    r = grid_points(lo, shape) - c
    d = np.linalg.norm(r, axis=-1)
    v = np.zeros(shape + (3,))
    v[..., 0] = -20.0
    v -= 30.0 * (60.0 / np.maximum(d, 1.0))[..., None] ** 2 * r / np.maximum(d, 1.0)[..., None]
    rho = np.hypot(r[..., 1], r[..., 2])
    v[..., 0] -= 40.0 * np.exp(-(rho / 25.0) ** 2) * (r[..., 0] > 0)
    vt = np.where(d < 60.0, 0, 1).astype(np.uint8)
    return v, vt, lo, c


# ------------------------------------------------------------------------------------------ known answer

@pytest.mark.parametrize('direction, signs', [('forward', [1]), ('backward', [-1]), ('both', [-1, 1])])
def test_direction_chooses_the_lines_from_each_seed(direction, signs):
    lo, shape = np.zeros(3), (20, 8, 8)
    v = np.zeros(shape + (3,))
    v[..., 0] = -30.0                                                        # flow along −x
    seeds = [[150.0, 40.0, 40.0], [120.0, 30.0, 50.0]]
    lines = vl.line_points(vl.streamlines(field(v, water(shape), lo), seeds, direction=direction))
    assert sorted(d for _, d, _ in lines) == sorted(signs * 2)
    for sid, d, pts in lines:
        assert np.allclose(pts[0], seeds[sid])                               # every line starts at its seed
        assert np.sign(pts[-1, 0] - pts[0, 0]) == -d                         # forward goes along v (−x)
    with pytest.raises(ValueError, match='direction'):
        vl.streamlines(field(v, water(shape), lo), seeds, direction='up')


def test_uniform_flow_gives_a_straight_line_to_the_box_face():
    lo, shape = np.zeros(3), (20, 8, 8)
    v = np.zeros(shape + (3,))
    v[..., 0] = 50.0
    lines = vl.streamlines(field(v, water(shape), lo), [[42.0, 41.0, 37.0]])
    fwd, back = one_way(lines, 1)[0], one_way(lines, -1)[0]
    assert np.allclose(fwd[:, 1:], [41.0, 37.0], atol=1e-6) and np.allclose(back[:, 1:], [41.0, 37.0], atol=1e-6)
    step = vl.MAX_STEP_VOXELS * VS          # VTK stops when the next step would leave the grid
    assert centres(0.0, 20)[-1] - step <= fwd[-1, 0] <= centres(0.0, 20)[-1]
    assert centres(0.0, 20)[0] <= back[-1, 0] <= centres(0.0, 20)[0] + step
    assert np.allclose(lines['speed_kms'], 5.0, atol=1e-6)                  # 50 Å/ps = 5 km/s


def test_solid_body_rotation_stays_on_its_circle():
    lo, shape, c = np.zeros(3), (30, 30, 4), np.array([150.0, 150.0, 20.0])
    v = rotation(lo, shape, 0.2, c)
    rho = 80.0
    lines = vl.streamlines(field(v, water(shape), lo), [c + [rho, 0, 0]], max_length=2 * np.pi * rho)
    pts = one_way(lines, 1)[0]
    radius = np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1])
    assert np.abs(radius - rho).max() < 0.5 and np.abs(radius - rho).max() / rho < 0.01
    assert np.allclose(pts[:, 2], c[2], atol=1e-6)                           # in the plane normal to Ω
    angle = np.unwrap(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0]))
    assert angle[-1] == pytest.approx(2 * np.pi, abs=0.02)                    # one full turn, counter-clockwise


def test_linear_field_line_is_the_analytic_parabola():
    # v = (u0, k x, 0): dy/dx = k x / u0, so y = y0 + k (x² − x0²) / (2 u0); trilinear is exact on it
    lo, shape = np.zeros(3), (30, 20, 4)
    u0, k = 20.0, 0.004
    g = grid_points(lo, shape)
    v = np.stack([np.full(shape, u0), k * g[..., 0], np.zeros(shape)], axis=-1)
    x0, y0 = 30.0, 20.0
    pts = one_way(vl.streamlines(field(v, water(shape), lo), [[x0, y0, 20.0]]), 1)[0]
    expected = y0 + k * (pts[:, 0] ** 2 - x0 ** 2) / (2 * u0)
    assert np.abs(pts[:, 1] - expected).max() < 0.1
    assert pts[-1, 0] > 200.0                                                 # it travelled


def test_lines_end_on_an_empty_sphere_and_never_enter_it():
    lo, shape = np.zeros(3), (30, 20, 20)
    c, R = np.array([150.0, 100.0, 100.0]), 50.0
    d = np.linalg.norm(grid_points(lo, shape) - c, axis=-1)
    vt = np.where(d < R, 0, 1).astype(np.uint8)
    v = np.zeros(shape + (3,))
    v[..., 0] = -30.0
    seeds = [[280.0, 100.0 + dy, 100.0 + dz] for dy in (-20, 0, 20) for dz in (-20, 0, 20)]
    occupancy = RegularGridInterpolator([centres(lo[a], shape[a]) for a in range(3)], vt.astype(float))
    lines = one_way(vl.streamlines(field(v, vt, lo), seeds), 1)
    assert len(lines) == len(seeds)
    for pts in lines:
        dist = np.linalg.norm(pts - c, axis=1)
        assert dist.min() > R - VS                                            # never inside by a voxel
        assert R - VS <= dist[-1] <= R + VS                                   # ends on the surface
        assert occupancy(pts).min() >= 0.5 - 1e-6                            # never past occupancy 1/2
    on_axis = lines[4]                                                        # seed (280, 100, 100)
    assert on_axis[-1, 0] == pytest.approx(200.0, abs=1e-3)                   # midway from 205 (water) to 195


def test_seeds_inside_the_cavity_give_no_lines():
    v, vt, lo, c = collapse_case()
    assert vl.streamlines(field(v, vt, lo), [c, c + [5, 5, 5]]).n_points == 0


def test_cavity_is_found_and_the_piston_gap_ignored():
    lo, shape = np.array([-37.0, 0.0, 0.0]), (60, 40, 40)
    c = np.array([250.0, 205.0, 195.0])
    d = np.linalg.norm(grid_points(lo, shape) - c, axis=-1)
    vt = np.where(d < 15 * VS, 0, 1).astype(np.uint8)
    vt[-8:] = 0                                                                # the gap behind the piston
    centre, radius, count = vl.find_cavity(vt, lo, VS)
    assert np.abs(centre - c).max() <= VS / 2
    assert abs(radius - 15 * VS) <= VS
    assert count == int((d < 15 * VS)[:-8].sum())


def test_no_cavity_is_an_error():
    vt = water((10, 6, 6))
    vt[-2:] = 0
    with pytest.raises(ValueError):
        vl.find_cavity(vt, np.zeros(3), VS)


def test_seed_positions_in_angstrom_map_to_the_right_voxel(tmp_path):
    # vx = 0.1 (x + 100) at each voxel centre: the speed at a seed is linear in its Å position, so the
    # origin and spacing are read right only if the speed at x is 0.01 (x + 100) km/s
    lo, shape = np.array([-37.0, 0.0, 0.0]), (20, 6, 6)
    g = grid_points(lo, shape)
    v = np.zeros(shape + (3,))
    v[..., 0] = 0.1 * (g[..., 0] + 100.0)
    with vl.FrameSet([write_frame(tmp_path / 'output_0.h5', 0, v, water(shape), lo)]) as fs:
        f = vl.frame_field(fs, fs.by_step(0))
        assert np.allclose(f.origin, lo + VS / 2) and np.allclose(f.spacing, VS) and f.dimensions == shape
        lines = vl.streamlines(f, [[11.3, 30.0, 30.0]])
    first = lines.points[0]
    assert np.allclose(first, [11.3, 30.0, 30.0])
    assert lines['speed_kms'][0] == pytest.approx(0.01 * (11.3 + 100.0), rel=1e-5)


@pytest.mark.parametrize('axis', [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, -2.0, 0.5)])
def test_cap_seeds_cover_the_cap_evenly(axis):
    c, R, theta, n = np.array([10.0, 20.0, 30.0]), 50.0, 40.0, 2000
    s = vl.cap_seeds(c, R, n, theta, axis)
    a = np.asarray(axis) / np.linalg.norm(axis)
    d = (s - c) / R
    assert len(s) == n and np.allclose(np.linalg.norm(s - c, axis=1), R)
    ang = np.degrees(np.arccos(np.clip(d @ a, -1, 1)))
    assert ang.max() <= theta + 1e-9
    mean = d.mean(axis=0)
    assert np.degrees(np.arccos(mean @ a / np.linalg.norm(mean))) < 0.5    # centred on the axis
    half = np.degrees(np.arccos(1 - (1 - np.cos(np.radians(theta))) / 2))  # halves the cap's area
    assert abs((ang <= half).mean() - 0.5) < 0.01                          # even in area
    whole = vl.cap_seeds(c, R, n, 180.0, axis)                             # 180° is the whole sphere
    assert np.abs(whole.mean(axis=0) - c).max() < 0.5 and ((whole - c) @ a).min() < -R + 0.5


def test_cap_in_a_uniform_flow_gives_a_cylinder():
    lo, shape = np.zeros(3), (30, 20, 20)
    c, R, theta = np.array([120.0, 100.0, 100.0]), 40.0, 45.0
    v = np.zeros(shape + (3,))
    v[..., 0] = -30.0
    seeds = vl.cap_seeds(c, R, 60, theta)
    rho_seed = np.hypot(seeds[:, 1] - c[1], seeds[:, 2] - c[2])
    assert rho_seed.max() <= R * np.sin(np.radians(theta)) + 1e-9
    for sid, _, pts in vl.line_points(vl.streamlines(field(v, water(shape), lo), seeds)):
        rho = np.hypot(pts[:, 1] - c[1], pts[:, 2] - c[2])
        assert np.allclose(rho, rho_seed[sid], atol=1e-6)                  # straight, parallel to the axis


def mask_occupancy(mask, lo):
    """An independent trilinear interpolant of a voxel mask at the voxel centres (0 outside the grid)."""
    return RegularGridInterpolator([centres(lo[a], mask.shape[a]) for a in range(3)], mask.astype(float),
                                   bounds_error=False, fill_value=0.0)


def sphere_cavity(lo=(0.0, 0.0, 0.0), shape=(30, 30, 30), c=(155.0, 155.0, 155.0), R=50.0):
    lo = np.asarray(lo, dtype=float)
    vt = np.where(np.linalg.norm(grid_points(lo, shape) - np.asarray(c), axis=-1) < R, 0, 1).astype(np.uint8)
    return vt, lo, np.asarray(c)


def test_wall_seeds_on_a_spherical_cavity():
    vt, lo, c = sphere_cavity()                                              # c is a voxel centre
    mask = vl.cavity_mask(vt)
    on_x = vl.surface_points(mask, lo, VS, c, [[1.0, 0.0, 0.0]])[0]
    assert np.allclose(on_x, c + [45.0, 0, 0], atol=1e-6)                    # between +40 (empty) and +50 (water)
    assert np.allclose(vl.surface_points(mask, lo, VS, c, [[1.0, 0, 0]], offset=1.0)[0], c + [46.0, 0, 0])
    dirs = vl.cap_seeds(np.zeros(3), 1.0, 300, 180.0)
    wall = vl.surface_points(mask, lo, VS, c, dirs)
    assert np.allclose(mask_occupancy(mask, lo)(wall), 0.5, atol=1e-6)      # on the 1/2 surface everywhere
    r = np.linalg.norm(wall - c, axis=1)
    half_diag = VS * np.sqrt(3) / 2                                         # a voxelised sphere: within half
    assert np.abs(r - 50.0).max() <= half_diag                               # a voxel diagonal of R
    seeds = vl.step0_surface_seeds(vt, lo, VS, 200, offset=1.0)              # the default cap, 1 Å out
    to_x = np.degrees(np.arccos((seeds[:, 0] - c[0]) / np.linalg.norm(seeds - c, axis=1)))
    assert to_x.max() <= vl.DEFAULT_CAP_DEG + 1e-6
    v = np.zeros(vt.shape + (3,))
    v[..., 0] = -30.0
    assert len(one_way(vl.streamlines(field(v, vt, lo), seeds), -1)) == 200  # each starts in water: a line


def test_wall_seeds_on_a_cubic_cavity_meet_the_face_and_round_the_edge():
    lo, shape = np.zeros(3), (30, 30, 30)
    vt = np.ones(shape, dtype=np.uint8)
    vt[10:20, 10:20, 10:20] = 0                                              # centres 105..195 Å
    c = np.array([150.0, 150.0, 150.0])
    pts = vl.surface_points(vl.cavity_mask(vt), lo, VS, c, [[1.0, 0, 0], [1.0, 1.0, 0]])
    assert np.allclose(pts[0], [200.0, 150.0, 150.0], atol=1e-6)             # the face, midway 195 → 205
    edge = 195.0 + 10.0 * (1.0 - np.sqrt(0.5))                               # (1 − f)² = 1/2 on the diagonal
    assert np.allclose(pts[1], [edge, edge, 150.0], atol=1e-6)


def test_wall_seeds_ignore_the_piston_gap_and_need_the_centre_inside():
    vt, lo, c = sphere_cavity()
    gapped = vt.copy()
    gapped[-4:] = 0                                                          # empty slab at the top x face
    assert np.allclose(vl.step0_surface_seeds(gapped, lo, VS, 50), vl.step0_surface_seeds(vt, lo, VS, 50))
    with pytest.raises(ValueError, match='not inside'):
        vl.surface_points(vl.cavity_mask(vt), lo, VS, c + [80.0, 0, 0], [[1.0, 0, 0]])


def test_lines_end_at_the_minimum_speed():
    # vx = 0.1 x Å/ps along x: the speed is linear along the line, so a line traced toward smaller x reaches
    # 0.75 km/s (7.5 Å/ps) at exactly x = 75 Å; forward it speeds up and runs to the end of the grid
    lo, shape = np.zeros(3), (30, 4, 4)
    g = grid_points(lo, shape)
    v = np.zeros(shape + (3,))
    v[..., 0] = 0.1 * g[..., 0]
    f = field(v, water(shape), lo)
    lines = vl.streamlines(f, [[200.0, 20.0, 20.0]], min_speed_kms=0.75)
    back, fwd = one_way(lines, -1)[0], one_way(lines, 1)[0]
    assert back[-1, 0] == pytest.approx(75.0, abs=1e-3)
    assert lines['speed_kms'].min() == pytest.approx(0.75, abs=1e-4)
    assert fwd[-1, 0] >= centres(0.0, 30)[-1] - VS          # out of the grid (RK4-5's trial step leaves it early)
    assert vl.streamlines(f, [[50.0, 20.0, 20.0]], min_speed_kms=0.75).n_points == 0   # 0.5 km/s: no line
    assert one_way(vl.streamlines(f, [[200.0, 20.0, 20.0]]), -1)[0][-1, 0] < 75.0 - VS  # no minimum: further


def test_sphere_seeds_lie_on_the_sphere_and_in_the_band():
    c = np.array([10.0, 20.0, 30.0])
    s = vl.sphere_seeds(c, 50.0, 300)
    assert np.allclose(np.linalg.norm(s - c, axis=1), 50.0)
    assert np.abs(s.mean(axis=0) - c).max() < 1.0                              # spread evenly
    b = vl.sphere_seeds(c, 50.0, 100, half_band=5.0)
    assert len(b) == 100 and np.abs(b[:, 1] - c[1]).max() <= 5.0


# ---------------------------------------------------------------------------------------------- invariants

def test_cutting_the_box_leaves_the_lines_unchanged(tmp_path):
    lo, shape, c = np.zeros(3), (30, 30, 4), np.array([150.0, 150.0, 20.0])
    v = rotation(lo, shape, 0.2, c)
    with vl.FrameSet([write_frame(tmp_path / 'output_0.h5', 0, v, water(shape), lo)]) as fs:
        whole = vl.frame_field(fs, fs.by_step(0))
        cut = vl.frame_field(fs, fs.by_step(0), box=((40, 260), (40, 260), (0, 40)))
        assert cut.dimensions == (22, 22, 4)
        seed = [c + [60.0, 0, 0]]
        a = one_way(vl.streamlines(whole, seed, max_length=300), 1)[0]
        b = one_way(vl.streamlines(cut, seed, max_length=300), 1)[0]
    assert a.shape == b.shape and np.abs(a - b).max() < 1e-4


def test_scaling_the_velocity_leaves_the_line_shapes_unchanged():
    v, vt, lo, _ = collapse_case()
    seeds = [[370.0, 150.0 + dy, 150.0] for dy in (-40, -10, 20, 50)]
    a = one_way(vl.streamlines(field(v, vt, lo), seeds), 1)
    b = one_way(vl.streamlines(field(7.5 * v, vt, lo), seeds), 1)
    assert len(a) == len(b) == 4
    for p, q in zip(a, b):
        assert max(curve_gap(p, q), curve_gap(q, p)) < 0.1
        assert np.linalg.norm(p[-1] - q[-1]) < 0.1                            # both end on the same wall point


def test_seed_order_does_not_change_the_lines():
    v, vt, lo, _ = collapse_case()
    seeds = np.array([[370.0, 150.0 + dy, 150.0 + dz] for dy in (-40, 0, 40) for dz in (-30, 30)])
    a = vl.line_points(vl.streamlines(field(v, vt, lo), seeds))
    b = vl.line_points(vl.streamlines(field(v, vt, lo), seeds[::-1]))
    n = len(seeds)
    key_a = {(s, d): p for s, d, p in a}
    key_b = {(n - 1 - s, d): p for s, d, p in b}
    assert key_a.keys() == key_b.keys()
    for k in key_a:
        assert np.allclose(key_a[k], key_b[k], atol=1e-6)


# ------------------------------------------------------------------------------- independent implementation

def scipy_streamline(v, lo, shape, seed, length):
    """The streamline by solve_ivp (RK45) in arc length on a trilinear interpolant of the same voxel field."""
    axes = [centres(lo[a], shape[a]) for a in range(3)]
    interp = [RegularGridInterpolator(axes, v[..., k], method='linear') for k in range(3)]

    def rhs(_, x):
        u = np.array([f(x)[0] for f in interp])
        return u / np.linalg.norm(u)

    sol = solve_ivp(rhs, (0.0, length), np.asarray(seed, dtype=float), rtol=1e-9, atol=1e-9,
                    dense_output=True)
    return sol.sol(np.linspace(0.0, sol.t[-1], int(sol.t[-1] / 0.05) + 2)).T


@pytest.mark.parametrize('case', ['rotation', 'linear'])
def test_lines_match_solve_ivp_on_a_trilinear_interpolant(case):
    lo, shape = np.zeros(3), (30, 30, 4)
    if case == 'rotation':
        v = rotation(lo, shape, 0.2, [150.0, 150.0, 20.0])
        seed, length = [230.0, 150.0, 20.0], 400.0
    else:
        g = grid_points(lo, shape)
        v = np.stack([np.full(shape, 20.0), 0.004 * g[..., 0], 0.002 * g[..., 1]], axis=-1)
        seed, length = [30.0, 20.0, 18.0], 200.0
    ours = one_way(vl.streamlines(field(v, water(shape), lo), [seed], max_length=length), 1)[0]
    ref = scipy_streamline(v, lo, shape, seed, length)
    assert curve_gap(ours, ref) < 0.1


# -------------------------------------------------------------------------------------------- frames and CLI

def test_per_frame_files_are_ordered_by_step_and_checked_for_one_grid(tmp_path):
    lo, shape = np.zeros(3), (6, 4, 4)
    v = np.zeros(shape + (3,))
    paths = [write_frame(tmp_path / f'output_{s}.h5', s, v + s, water(shape), lo) for s in (300, 100, 200)]
    with vl.FrameSet(paths) as fs:
        assert fs.steps == [100, 200, 300]
        assert fs.by_step(200).read('v_COM')[0, 0, 0, 0] == 200
    other = write_frame(tmp_path / 'other.h5', 400, np.zeros((7, 4, 4, 3)), water((7, 4, 4)), lo)
    with pytest.raises(ValueError, match='another grid'):
        vl.FrameSet(paths + [other])


def test_trajectory_frames_are_read_by_step(tmp_path):
    lo, shape = np.zeros(3), (6, 4, 4)
    vs = [np.full(shape + (3,), float(s)) for s in (0, 100, 200)]
    with vl.FrameSet(write_trajectory(tmp_path / 't.h5', [0, 100, 200], vs, [water(shape)] * 3, lo)) as fs:
        assert fs.steps == [0, 100, 200]
        assert fs.by_step(100).read('v_COM')[1, 1, 1, 2] == 100.0
        with pytest.raises(KeyError):
            fs.by_step(150)


def test_cli_writes_only_the_steps_asked_and_finds_the_bubble_beside_them(tmp_path):
    v, vt, lo, c = collapse_case()
    frames = tmp_path / 'voxel_output'
    frames.mkdir()
    write_frame(frames / 'output_0.h5', 0, v, vt, lo)
    for s in (100, 200):
        write_frame(frames / f'output_{s}.h5', s, v, vt, lo)
    out = tmp_path / 'lines'
    proc = run_script(VL_PATH, frames / 'output_100.h5', frames / 'output_200.h5', '--steps', '200',
                      '--n-seeds', '60', '--out', out)
    assert sorted(p.name for p in out.iterdir()) == ['velocity_lines_200.vtp']
    assert '60 seeds' in proc.stdout
    import pyvista as pv
    lines = pv.read(out / 'velocity_lines_200.vtp')
    assert (lines.cell_data['direction'] == 1).all()                         # forward only, by default
    seeds = lines.points[[ids[0] for ids in vl._cells(lines)]]
    with pytest.raises(AssertionError, match='--seed-cap 180'):                  # the band is whole-sphere only
        run_script(VL_PATH, frames / 'output_100.h5', '--steps', '100', '--seed-band', '20', '--out', tmp_path / 'b')
    run_script(VL_PATH, frames / 'output_100.h5', '--steps', '100', '--seed-band', '20', '--seed-cap', '180',
               '--n-seeds', '20', '--out', tmp_path / 'b')
    with pytest.raises(AssertionError, match='steps not in the inputs: 150'):    # refused before any work
        run_script(VL_PATH, frames / 'output_100.h5', '--steps', '100,150', '--out', tmp_path / 'none')
    assert not (tmp_path / 'none').exists() or not any((tmp_path / 'none').iterdir())
    centre, radius, _ = vl.find_cavity(vt, lo, VS)                           # the voxelised R, 60.16 Å
    assert np.abs(centre - c).max() <= VS / 2
    d = (seeds - centre) / np.linalg.norm(seeds - centre, axis=1, keepdims=True)    # 1 Å outside the wall:
    assert np.allclose(mask_occupancy(vl.cavity_mask(vt), lo)(seeds - d), 0.5, atol=1e-4)
    cos_to_x = (seeds[:, 0] - centre[0]) / np.linalg.norm(seeds - centre, axis=1)   # on the default cap,
    assert np.degrees(np.arccos(cos_to_x)).max() <= vl.DEFAULT_CAP_DEG + 1e-3        # 45° about +x


# ----------------------------------------------------------------------------------------------- viewer

def test_viewer_lines_are_the_angstrom_lines_in_display_units(tmp_path):
    v, vt, lo, c = collapse_case(lo=(-37.0, 0.0, 0.0))
    path = write_trajectory(tmp_path / 't.h5', [0, 100], [v, v], [vt, vt], lo)
    with h5py.File(path, 'r') as h5:
        grid = vis.VoxelGrid(h5, ['density', 'v_COM'])
        assert np.abs(np.asarray(grid.cavity[0]) - c).max() <= VS / 2
        seeds = grid.streamline_seeds()
        display = vl.line_points(grid.streamlines(seeds))
        picked = grid.streamline_seeds(picked=(35, 15, 15))
    assert len(picked) == len(seeds) + vis.STREAMLINE_PICK_SEEDS
    with vl.FrameSet([path]) as fs:
        angstrom = vl.line_points(vl.streamlines(vl.frame_field(fs, fs.by_step(0)), lo + seeds * VS,
                                                 min_speed_kms=vl.DEFAULT_MIN_SPEED_KMS,
                                                 direction=vl.DEFAULT_DIRECTION))
    assert len(display) == len(angstrom) > 0
    for (s1, d1, p1), (s2, d2, p2) in zip(display, angstrom):
        assert (s1, d1) == (s2, d2) and np.allclose(lo + p1 * VS, p2, atol=1e-3)


# --------------------------------------------------------------------------------------------- regression

# Forward ends of the pinned seeds, from velocity_lines.py at the commit that added it (pyvista 0.49.2,
# VTK 9.7.2). Each is on the cavity wall, 60-63 Å from its centre (voxelised R 60.16 Å).
PINNED = np.array([[245.1, 110.0, 150.0],
                   [259.4, 134.0, 158.0],
                   [260.0, 150.0, 150.0],
                   [250.9, 171.0, 129.0],
                   [239.4, 196.1, 163.2]])


def test_pinned_collapse_lines():
    """Fixed seeds through the synthetic collapse: the end of each line, pinned. A change means the field
    building or the tracer's settings changed."""
    v, vt, lo, _ = collapse_case()
    seeds = [[370.0, 150.0 + dy, 150.0 + dz] for dy, dz in ((-60, 0), (-20, 10), (0, 0), (30, -30), (70, 20))]
    ends = np.array([p[-1] for _, d, p in vl.line_points(vl.streamlines(field(v, vt, lo), seeds)) if d == 1])
    assert np.allclose(ends, PINNED, atol=0.5)


# ------------------------------------------------------------------------------------------- real data

REAL = os.environ.get('SHOCK_REAL_VOXELS')


@pytest.mark.skipif(not REAL, reason="SHOCK_REAL_VOXELS is not set (a folder of 0328's output_<step>.h5)")
def test_real_frames_are_read_correctly():
    folder = Path(REAL)
    paths = sorted(folder.glob('output_*.h5'), key=lambda p: -int(p.stem.split('_')[1]))[:2]
    paths += [folder / 'output_0.h5']
    with vl.FrameSet(paths) as fs:
        assert fs.steps == sorted(fs.steps) and fs.steps[0] == 0
        with h5py.File(folder / 'output_0.h5', 'r') as h5:
            a = h5.attrs
            assert fs.shape == (a['nx'], a['ny'], a['nz']) == (104, 60, 60)
            assert fs.voxel_size == a['voxel_size'] == 10.0
            assert np.allclose(fs.lo, [a['xlo'], a['ylo'], a['zlo']]) and fs.lo[0] == pytest.approx(-1.0637, abs=1e-3)
        frame = fs.frames[-1]
        f = vl.frame_field(fs, frame)
        assert f.dimensions == fs.shape and np.allclose(f.origin, fs.lo + 5.0) and np.allclose(f.spacing, 10.0)
        v, vt = frame.read('v_COM'), frame.read('voxel_type')
        rng = np.random.default_rng(0)
        idx = np.stack([rng.integers(0, n, 200) for n in fs.shape], axis=1)
        nx, ny, _ = fs.shape
        for i, j, k in idx:
            pid = i + nx * (j + ny * k)                                       # VTK's point order, x fastest
            assert np.allclose(f.points[pid], fs.lo + (np.array([i, j, k]) + 0.5) * fs.voxel_size)
            want = np.zeros(3) if vt[i, j, k] == 0 else v[i, j, k]
            assert np.allclose(f.point_data['velocity'][pid], want, rtol=1e-6, atol=1e-6)
            assert f.point_data['water'][pid] == (vt[i, j, k] != 0)
        assert (np.isnan(v).any(axis=-1) == (vt == 0)).all()                  # empty is exactly NaN v_COM
        centre, radius, count = vl.find_cavity(fs.by_step(0).read('voxel_type'), fs.lo, fs.voxel_size)
        assert count == 12454
        assert np.abs(centre - [697.9, 300.0, 300.0]).max() <= 5.0 and radius == pytest.approx(143.8, abs=10.0)
        water_voxel = np.argwhere(vt == 1)[len(np.argwhere(vt == 1)) // 2]
        lines = vl.streamlines(f, [fs.lo + (water_voxel + 0.5) * fs.voxel_size])
        assert lines.n_points > 1 and np.isfinite(lines.points).all()
        hi = fs.lo + np.array(fs.shape) * fs.voxel_size
        assert (lines.points >= fs.lo).all() and (lines.points <= hi).all()
