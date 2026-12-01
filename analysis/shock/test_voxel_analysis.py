"""Verification of voxel_analysis.py (see analysis/shock/README.md, ## Verification).

Known answers on hand-built frames, invariants (atom order, workers and chunks,
translation, Galilean boost, mass and virial sums), an independent per-voxel loop on a
random system, and the regression against the pre-rework code's output on a real slice.
"""

import os
import random
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pytest
from scipy.ndimage import uniform_filter

from testkit import load_script, run_script, write_dump

HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "voxel_analysis.py"
DATA = HERE.parent / "testkit" / "data"
SLICE = DATA / "shock_SiOH0_interface_slice.lammpstrj"
BASELINE = DATA / "shock_SiOH0_interface_slice_baseline.h5"

va = load_script(SCRIPT, "voxel_analysis_under_test")

# unit constants, written out independently of the script
AMU_A3_TO_G_CM3 = 1.6605
AMU_ANGS2_PS2_TO_EV = 1.0364e-4
EV_A3_TO_GPA = 160.2176
K_B = 8.617333e-5
MASS = {1: 28.085, 2: 15.999, 3: 1.008}

COLS = ("id", "type", "x", "y", "z", "vx", "vy", "vz", "c_s[1]", "c_s[2]", "c_s[3]")
COLS_NO_STRESS = COLS[:8]
GRID_PROPS = ("density", "number_density", "temperature", "avg_speed", "avg_O_speed",
              "flow_pressure", "pressure", "virial_pressure")


def write_frame(path, atoms, box, columns=COLS, timestep=0):
    table = list(zip(*atoms))
    frame = {c: table[i] for i, c in enumerate(columns)}
    write_dump(path, [frame], box, columns, timesteps=[timestep])


def analyse(dump, out, workers=1, chunk_bytes=None, **kw):
    """Run the script as a subprocess (the real CLI, and the only way to use workers > 1)."""
    args = dict(y_center=30.0, z_center=30.0, bubble_x_center=20.0, bubble_radius=10.0,
                compressed_density_threshold=1.2)
    args.update(kw)
    cli = [dump, out, "--workers", workers]
    for k, v in args.items():
        if k == "frame":
            cli += ["--frame", v]
        else:
            cli += ["--" + k.replace("_", "-"), v]
    if chunk_bytes:
        cli += ["--chunk-bytes", chunk_bytes]
    proc = run_script(SCRIPT, *cli)
    return h5py.File(out, "r"), proc


def datasets(f):
    return {k: f[k][()] for k in f}


def assert_same(a, b, rtol=1e-6, skip=()):
    """Equal datasets; floats to 1e-6 relative (float32 storage: summation order changes the
    last bit), integers exactly."""
    assert sorted(a) == sorted(b)
    for k in a:
        if k in skip:
            continue
        x, y = np.asarray(a[k]), np.asarray(b[k])
        assert x.shape == y.shape, k
        if x.dtype.kind == "f":
            scale = np.nanmax(np.abs(y)) if np.isfinite(y).any() else 0.0
            assert np.allclose(x, y, rtol=rtol, atol=rtol * scale, equal_nan=True), k
        else:
            assert np.array_equal(x, y), k


# ----------------------------------------------------------------------------- known answer
# Box 50 x 60 x 60 Å (5 x 6 x 6 voxels). Five populated voxels.
BOX = ((0.0, 0.0, 0.0), (50.0, 60.0, 60.0))
#            id type   x     y     z     vx    vy   vz   s1        s2        s3
FRAME = [
    (1, 1,  5.0,  5.0,  5.0,   0.0, 0.0, 0.0, -3.0e5, -3.0e5, -3.0e5),   # Si       (0,0,0)
    (2, 2, 15.0, 25.0, 25.0,   0.0, 0.0, 0.0,  0.0,    0.0,    0.0),     # O  H3O+  (1,2,2)
    (3, 3, 15.0, 25.8, 25.0,   0.0, 0.0, 0.0,  0.0,    0.0,    0.0),
    (4, 3, 15.0, 25.0, 25.8,   0.0, 0.0, 0.0,  0.0,    0.0,    0.0),
    (5, 3, 15.8, 25.0, 25.0,   0.0, 0.0, 0.0,  0.0,    0.0,    0.0),
    (6, 2, 24.0, 25.0, 25.0,  10.0, 0.0, 0.0, -1.0e6, -2.0e6, -3.0e6),   # O        (2,2,2)
    (7, 2, 26.0, 25.0, 25.0, -10.0, 0.0, 0.0,  1.0e6,  0.0,    0.0),     # O
    (8, 2, 35.0, 35.0, 35.0,  35.0, 0.0, 0.0,  0.0,    0.0,    0.0),     # O        (3,3,3)
    (9, 2, 45.0, 35.0, 35.0,  40.0, 0.0, 0.0,  0.0,    0.0,    0.0),     # O+H moving together (4,3,3)
    (10, 3, 45.9, 35.0, 35.0, 40.0, 0.0, 0.0,  0.0,    0.0,    0.0),
]


def expected_voxel(atoms, V=1000.0):
    """Hand sums for one voxel: (type, v (3), stress trace) per atom."""
    m = [MASS[a[0]] for a in atoms]
    M = sum(m)
    n = len(atoms)
    vcom = [sum(mi * a[1][d] for mi, a in zip(m, atoms)) / M for d in range(3)]
    th = sum(mi * sum((a[1][d] - vcom[d]) ** 2 for d in range(3)) for mi, a in zip(m, atoms))
    speeds = [sum(c * c for c in a[1]) ** 0.5 for a in atoms]
    o_speeds = [s for s, a in zip(speeds, atoms) if a[0] == 2]
    virial = -sum(a[2] for a in atoms) / (3 * V) * 1e-4
    return {
        "density": M / V * AMU_A3_TO_G_CM3,
        "number_density": n / V,
        "temperature": th * AMU_ANGS2_PS2_TO_EV / ((3 * n - 3) * K_B) if n > 1 else float("nan"),
        "avg_speed": sum(speeds) / n,
        "avg_O_speed": sum(o_speeds) / len(o_speeds) if o_speeds else float("nan"),
        "flow_pressure": M * sum(c * c for c in vcom) * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
        "virial_pressure": virial,
        "pressure": virial + th * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
        "voxel_type": 2 if any(a[0] == 1 for a in atoms) else 1,
    }


def frame_expectations(frame):
    by_voxel = {}
    for a in frame:
        key = (int(a[2] // 10), int(a[3] // 10), int(a[4] // 10))
        by_voxel.setdefault(key, []).append((a[1], a[5:8], sum(a[8:11])))
    return {k: expected_voxel(v) for k, v in by_voxel.items()}


@pytest.fixture(scope="module")
def known(tmp_path_factory):
    d = tmp_path_factory.mktemp("known")
    write_frame(d / "dump", FRAME, BOX)
    f, proc = analyse(d / "dump", d / "out.h5")
    yield f, proc
    f.close()


def test_raw_voxel_properties(known, checker):
    f, proc = known
    assert "WARNING" not in proc.stderr
    exp = frame_expectations(FRAME)
    for vox, props in exp.items():
        for prop, value in props.items():
            got = f[prop][vox]
            checker.chk(f"{vox} {prop}", int(got) if prop == "voxel_type" else float(got),
                        value if prop == "voxel_type" else float(value),
                        tol=max(1e-6, 1e-5 * abs(value)))
    # an empty voxel: type 0, every property NaN
    checker.chk("empty voxel_type", int(f["voxel_type"][1, 0, 0]), 0)
    for prop in GRID_PROPS:
        checker.chk(f"empty {prop}", float(f[prop][1, 0, 0]), float("nan"))
    # the O+H voxel moving at 40 Å/ps: no temperature or kinetic pressure, only flow
    checker.chk("(4,3,3) T = 0", float(f["temperature"][4, 3, 3]), 0.0, tol=1e-6)
    checker.chk("(4,3,3) flow > 0", bool(f["flow_pressure"][4, 3, 3] > 0), True)
    checker.chk("si_surface", float(f["si_surface"][0, 0]), 5.0, tol=1e-5)
    checker.chk("si_max_x", float(f["si_max_x"][()]), 5.0, tol=1e-5)
    checker.chk("si_surface_mask", int(f["si_surface_mask"][()].sum()), 1)
    checker.chk("hydronium in bin 1", f["hydronium_count"][()].tolist(), [0, 1, 0, 0, 0])
    checker.chk("timestep attr", int(f.attrs["timestep"]), 0)
    checker.chk("has_pressure", bool(f.attrs["has_pressure"]), True)


def test_without_stress_columns_pressure_is_left_out(tmp_path, known):
    f_full, _ = known
    write_frame(tmp_path / "dump", [a[:8] for a in FRAME], BOX, COLS_NO_STRESS)
    f, proc = analyse(tmp_path / "dump", tmp_path / "out.h5")
    assert "WARNING" in proc.stderr and "stress" in proc.stderr
    assert "pressure" not in f and "virial_pressure" not in f
    full = datasets(f_full)
    del full["pressure"], full["virial_pressure"]
    assert_same(datasets(f), full)


# ----------------------------------------------------------------------------- hydronium

ROD = ((5.0, 55.0), (5.0, 55.0))   # y, z bounds of a 50 x 50 rod centred at (30, 30)


def _water(o, hs):
    return [o] + [tuple(np.add(o, h)) for h in hs]


def test_single_hydronium():
    atoms = _water((15.0, 30.0, 30.0), [(1.0, 0, 0), (-0.33, 0.94, 0), (-0.33, -0.47, 0.82)])
    o = np.array(atoms[:1])
    h = np.array(atoms[1:])
    assert va.detect_hydronium(o, h, ROD, 0.0, 5).tolist() == [0, 1, 0, 0, 0]


def test_shared_hydrogen_goes_to_the_nearer_oxygen_only():
    """O1 and O2 2.34 Å apart, each with two H of its own; the shared H is 1.15 Å from O1 and
    1.19 Å from O2. The old rule (any 3 H within 1.2 Å) counted both O as hydronium; with
    each H given only to its nearest O, O1 has 3 and O2 has 2: one hydronium, at O1."""
    o1, o2 = (25.0, 30.0, 30.0), (27.34, 30.0, 30.0)
    o = np.array([o1, o2])
    h = np.array([
        (26.15, 30.0, 30.0),                       # shared: 1.15 from O1, 1.19 from O2
        (24.67, 30.94, 30.0), (24.67, 29.53, 30.82),   # O1's own (1.0 Å)
        (27.67, 30.94, 30.0), (27.67, 29.53, 30.82),   # O2's own (1.0 Å)
    ])
    counts = va.detect_hydronium(o, h, ROD, 0.0, 5)
    assert counts.tolist() == [0, 0, 1, 0, 0]
    # the old rule, for the record: both O have 3 H within the cutoff
    d = np.linalg.norm(o[:, None, :] - h[None, :, :], axis=2)
    assert ((d <= va.OH_CUTOFF).sum(axis=1) >= 3).sum() == 2


def test_hydronium_with_an_h_in_the_padding_is_found(tmp_path):
    """Full run, so the collection boxes are tested: the O sits 0.2 Å inside the rod's +y
    edge (y = 55) and its third H 0.8 Å outside it."""
    o = (15.0, 54.8, 30.0)
    atoms = _water(o, [(0.0, 1.0, 0.0), (0.94, -0.33, 0.0), (-0.47, -0.33, 0.82)])
    frame = [(i + 1, 2 if i == 0 else 3) + tuple(a) + (0.0,) * 6 for i, a in enumerate(atoms)]
    write_frame(tmp_path / "dump", frame, BOX)
    f, _ = analyse(tmp_path / "dump", tmp_path / "out.h5")
    assert f["hydronium_count"][()].tolist() == [0, 1, 0, 0, 0]


# ----------------------------------------------------------------------------- jet tip
# Hand-built water-density grids; xlo = -37 so every x is checked in absolute coordinates.
# 12 x 5 x 5 voxels: x in [-37, 83), y and z in [0, 50). Axis (25, 25), R = 12: the rod is
# the centre stack and its four side neighbours (corners are 14.1 Å out).
LO = (-37.0, 0.0, 0.0)
SHAPE = (12, 5, 5)
VS = 10.0
BUBBLE_X, R = 33.0, 12.0          # scan starts at 33 + 12 + 20 = 65 Å -> ix 10
SI_X = -22.0                      # Si surface in ix 1; scans stop above it (ix 2)


def _x(ix):
    return LO[0] + (ix + 0.5) * VS


def _stacks():
    return va.rod_stacks(LO, SHAPE, VS, 25.0, 25.0, R)


def _tips(rho, thr=1.2):
    si = np.full(SHAPE[1:], SI_X)
    return va.stack_tips(rho, si, _stacks(), LO, VS, BUBBLE_X, R, thr)


def _bubble_grid():
    rho = np.zeros(SHAPE)
    rho[2:4] = 1.0          # water layer between the bubble and the silica
    rho[9:] = 1.0           # bulk water above the bubble; ix 4..8 empty (the bubble)
    return rho


def test_rod_is_the_circle_not_the_square():
    iy, iz = _stacks()
    assert sorted(zip(iy.tolist(), iz.tolist())) == [(1, 2), (2, 1), (2, 2), (2, 3), (3, 2)]


def test_bubble_at_rest_reports_its_top_wall_not_the_water_layer():
    tips, modes = _tips(_bubble_grid())
    assert modes.tolist() == [1] * 5
    assert np.allclose(tips, _x(9))          # 58 Å, not the layer at ix 2..3


def test_advanced_wall_in_the_middle_stack_is_the_lowest_tip():
    rho = _bubble_grid()
    rho[6:9, 2, 2] = 1.0                     # the jet: middle stack's wall now at ix 6
    tips, modes = _tips(rho)
    k = list(zip(*_stacks())).index((2, 2))
    assert modes[k] == 1 and tips[k] == pytest.approx(_x(6))     # 28 Å
    assert np.nanmin(tips) == pytest.approx(28.0)


def test_corner_stack_outside_the_circle_is_ignored():
    rho = _bubble_grid()
    rho[:, 1, 1] = 1.0                       # dense all the way down, in a corner stack
    rho[2:4, 1, 1] = 1.5
    tips, modes = _tips(rho)
    assert np.allclose(tips, _x(9)) and modes.tolist() == [1] * 5


def test_after_collapse_the_tip_is_the_end_of_the_compressed_water():
    rho = _bubble_grid()
    rho[4:9] = 1.0                           # no gap anywhere: bubble collapsed
    rho[6:, 2, 2] = 1.4                      # compressed jet water down to ix 6
    tips, modes = _tips(rho, thr=1.2)
    k = list(zip(*_stacks())).index((2, 2))
    assert modes.tolist() == [2] * 5
    assert tips[k] == pytest.approx(28.0)
    assert np.isnan(np.delete(tips, k)).all()    # gapless but not compressed: no tip


def test_water_density_excludes_silica_atoms(tmp_path):
    """Voxel (1, 2, 2) holds one Si, two O bonded to it (1.6 Å) and two water molecules;
    only the water's mass counts, and an empty rod voxel is 0, not NaN."""
    si = (15.0, 25.0, 25.0)
    atoms = [(1, si), (2, (16.6, 25.0, 25.0)), (2, (13.4, 25.0, 25.0))]
    for o in ((15.0, 22.0, 22.0), (15.0, 28.0, 28.0)):
        atoms += [(2, o), (3, (o[0] + 1.0, o[1], o[2])), (3, (o[0], o[1] + 1.0, o[2]))]
    frame = [(i + 1, t) + p + (0.0,) * 6 for i, (t, p) in enumerate(atoms)]
    write_frame(tmp_path / "dump", frame, BOX)
    f, _ = analyse(tmp_path / "dump", tmp_path / "out.h5", y_center=25.0, z_center=25.0,
                   bubble_radius=6.0)
    water = 2 * (MASS[2] + 2 * MASS[3])
    assert f["water_density"][1, 2, 2] == pytest.approx(water / 1000 * AMU_A3_TO_G_CM3, rel=1e-5)
    assert f["density"][1, 2, 2] > f["water_density"][1, 2, 2]
    assert f["water_density"][3, 2, 2] == 0.0                       # empty rod voxel
    assert np.isnan(f["water_density"][1, 0, 0])                     # outside the rod


def test_jet_tip_end_to_end_with_a_bubble(tmp_path):
    """A water slab with a bubble-shaped empty region above a silica layer, through the
    real reader: the stack tips are the bubble's top wall, in absolute x."""
    rng = np.random.default_rng(1)
    lo, hi = (-37.0, 0.0, 0.0), (83.0, 50.0, 50.0)
    pts = rng.uniform(lo, hi, size=(30000, 3))
    x = pts[:, 0]
    keep = ~((x >= 3.0) & (x < 53.0))                 # the bubble region: ix 4..8 empty
    pts = pts[keep]
    types = np.where(pts[:, 0] < -17.0, 1, np.where(rng.random(len(pts)) < 0.33, 2, 3))
    frame = [(i + 1, int(t)) + tuple(p) + (0.0,) * 6 for i, (t, p) in enumerate(zip(types, pts))]
    write_frame(tmp_path / "dump", frame, (lo, hi))
    f, _ = analyse(tmp_path / "dump", tmp_path / "out.h5", y_center=25.0, z_center=25.0,
                   bubble_x_center=BUBBLE_X, bubble_radius=R, compressed_density_threshold=5.0)
    assert f["jet_stack_mode"][()].tolist() == [1] * 5
    assert np.allclose(f["jet_stack_tip_x"][()], 58.0)
    assert float(f["jet_tip_raw_x"][()]) == pytest.approx(58.0)


# ----------------------------------------------------------------------------- frame index

def test_frame_index_and_frame_selection(tmp_path):
    frames = [FRAME, FRAME[:4], FRAME[:7]]
    singles = []
    for k, fr in enumerate(frames):
        write_frame(tmp_path / f"single{k}", fr, BOX, timestep=100 * (k + 1))
        singles.append((tmp_path / f"single{k}").read_bytes())
    joined = tmp_path / "traj"
    joined.write_bytes(b"".join(singles))
    run_script(SCRIPT, joined, "--index")
    index = va.read_index(str(joined) + ".frames")
    text = joined.read_bytes()
    offsets = []
    i = text.find(b"ITEM: TIMESTEP")
    while i >= 0:
        offsets.append(i)
        i = text.find(b"ITEM: TIMESTEP", i + 1)
    assert [o for _, o, _ in index] == offsets
    assert [s for s, _, _ in index] == [100, 200, 300]
    assert sum(n for _, _, n in index) == len(text)
    assert va.build_index(str(joined), block=17) == index          # matches straddling blocks
    for k in range(3):
        a, _ = analyse(joined, tmp_path / f"j{k}.h5", frame=k)
        b, _ = analyse(tmp_path / f"single{k}", tmp_path / f"s{k}.h5")
        assert_same(datasets(a), datasets(b), rtol=0)
    with pytest.raises(AssertionError, match="pass --frame"):
        analyse(joined, tmp_path / "x.h5")


# ----------------------------------------------------------------------------- invariants

SLICE_ARGS = dict(y_center=21.405, z_center=21.405, bubble_x_center=515.0, bubble_radius=20.0)


@pytest.fixture(scope="module")
def slice_out(tmp_path_factory):
    d = tmp_path_factory.mktemp("slice")
    f, _ = analyse(SLICE, d / "out.h5", **SLICE_ARGS)
    yield f
    f.close()


def _slice_lines():
    lines = SLICE.read_text().splitlines(keepends=True)
    return lines[:9], lines[9:]


def test_atom_order_does_not_matter(tmp_path, slice_out):
    head, atoms = _slice_lines()
    random.Random(3).shuffle(atoms)
    (tmp_path / "shuffled").write_text("".join(head + atoms))
    f, _ = analyse(tmp_path / "shuffled", tmp_path / "out.h5", **SLICE_ARGS)
    assert_same(datasets(f), datasets(slice_out))


@pytest.mark.parametrize("workers,chunk_lines", [(1, 3), (2, 7), (4, 1000), (3, 1)])
def test_workers_and_chunks_do_not_matter(tmp_path, slice_out, workers, chunk_lines):
    f, _ = analyse(SLICE, tmp_path / "out.h5", workers=workers, chunk_bytes=80 * chunk_lines,
                   **SLICE_ARGS)
    assert_same(datasets(f), datasets(slice_out))


def test_translation_shifts_positions_only(tmp_path, slice_out):
    shift = np.array([20.0, -10.0, 30.0])
    head, atoms = _slice_lines()
    for k, line in zip((5, 6, 7), head[5:8]):
        lo, hi = map(float, line.split())
        head[k] = f"{lo + shift[k - 5]:.6f} {hi + shift[k - 5]:.6f}\n"
    moved = []
    for line in atoms:
        p = line.split()
        xyz = np.array(p[2:5], dtype=float) + shift
        moved.append(" ".join(p[:2] + [f"{v:.5f}" for v in xyz] + p[5:]) + "\n")
    (tmp_path / "moved").write_text("".join(head + moved))
    args = dict(SLICE_ARGS, y_center=SLICE_ARGS["y_center"] + shift[1],
                z_center=SLICE_ARGS["z_center"] + shift[2],
                bubble_x_center=SLICE_ARGS["bubble_x_center"] + shift[0])
    f, _ = analyse(tmp_path / "moved", tmp_path / "out.h5", **args)
    a, b = datasets(f), datasets(slice_out)
    for k in ("si_surface", "si_max_x", "jet_stack_tip_x", "jet_tip_raw_x"):
        assert np.allclose(a.pop(k), b.pop(k) + shift[0], atol=2e-4, equal_nan=True), k
    assert_same(a, b)


def test_galilean_boost_changes_only_the_flow_term(tmp_path, known):
    f0, _ = known
    u = (30.0, -20.0, 10.0)
    boosted = [a[:5] + tuple(np.add(a[5:8], u)) + a[8:] for a in FRAME]
    write_frame(tmp_path / "dump", boosted, BOX)
    f, _ = analyse(tmp_path / "dump", tmp_path / "out.h5")
    for k in ("temperature", "pressure", "virial_pressure", "density"):
        assert np.allclose(f[k][()], f0[k][()], rtol=1e-5, atol=1e-6, equal_nan=True), k
    exp = frame_expectations(boosted)
    for vox, props in exp.items():
        assert f["flow_pressure"][vox] == pytest.approx(props["flow_pressure"], rel=1e-5)


# ----------------------------------------------------------------------------- independent implementation

def _random_system(n=2000, seed=7):
    rng = np.random.default_rng(seed)
    lo = np.array([-13.0, 4.0, 0.0])
    hi = lo + np.array([47.0, 53.0, 61.0])          # partial edge voxels in every direction
    pos = np.round(rng.uniform(lo, hi, (n, 3)), 4)
    types = rng.integers(1, 4, n)
    vel = np.round(rng.normal(0.0, 8.0, (n, 3)), 4)
    stress = np.round(rng.normal(0.0, 1.0e5, (n, 3)), 2)
    atoms = [(i + 1, int(types[i]), *pos[i], *vel[i], *stress[i]) for i in range(n)]
    return atoms, (tuple(lo), tuple(hi))


def test_reader_matches_a_direct_per_voxel_loop(tmp_path, checker):
    atoms, box = _random_system()
    write_frame(tmp_path / "dump", atoms, box)
    f, _ = analyse(tmp_path / "dump", tmp_path / "out.h5", workers=2, chunk_bytes=5000,
                   y_center=30.0, z_center=30.0, bubble_x_center=0.0, bubble_radius=10.0)
    lo, hi = np.array(box[0]), np.array(box[1])
    shape = tuple(int(np.ceil((h - l) / 10.0)) for l, h in zip(lo, hi))
    groups = {}
    for a in atoms:
        idx = tuple(min(int((a[2 + d] - lo[d]) // 10.0), shape[d] - 1) for d in range(3))
        groups.setdefault(idx, []).append(a)
    checked = 0
    for idx, group in groups.items():
        V = np.prod([min(10.0, (hi[d] - lo[d]) - idx[d] * 10.0) for d in range(3)])
        m = np.array([MASS[a[1]] for a in group])
        v = np.array([a[5:8] for a in group])
        s = np.array([a[8:11] for a in group])
        vcom = np.average(v, axis=0, weights=m)
        th = float(np.sum(m * np.sum((v - vcom) ** 2, axis=1)))
        speeds = np.linalg.norm(v, axis=1)
        is_o = np.array([a[1] == 2 for a in group])
        virial = -s.sum() / (3 * V) * 1e-4
        expect = {
            "density": m.sum() / V * AMU_A3_TO_G_CM3,
            "number_density": len(group) / V,
            "temperature": th * AMU_ANGS2_PS2_TO_EV / ((3 * len(group) - 3) * K_B) if len(group) > 1 else np.nan,
            "avg_speed": speeds.mean(),
            "avg_O_speed": speeds[is_o].mean() if is_o.any() else np.nan,
            "flow_pressure": m.sum() * vcom @ vcom * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
            "virial_pressure": virial,
            "pressure": virial + th * AMU_ANGS2_PS2_TO_EV / (3 * V) * EV_A3_TO_GPA,
        }
        for prop, val in expect.items():
            checker.chk(f"{idx} {prop}", float(f[prop][idx]), float(val), tol=max(1e-6, 1e-5 * abs(val)))
        for d in range(3):
            checker.chk(f"{idx} v_COM[{d}]", float(f["v_COM"][idx][d]), float(vcom[d]),
                        tol=max(1e-6, 1e-5 * abs(vcom[d])))
        checked += 1
    assert checked > 100
    # sums: mass and virial are conserved by the binning
    V_all = np.array([[[np.prod([min(10.0, (hi[d] - lo[d]) - i * 10.0) for d, i in enumerate((a, b, c))])
                        for c in range(shape[2])] for b in range(shape[1])] for a in range(shape[0])])
    total_mass = sum(MASS[a[1]] for a in atoms)
    dens = np.nan_to_num(f["density"][()].astype(float))
    assert (dens * V_all).sum() / AMU_A3_TO_G_CM3 == pytest.approx(total_mass, rel=1e-5)
    vir = np.nan_to_num(f["virial_pressure"][()].astype(float))
    assert (vir * V_all).sum() == pytest.approx(-sum(sum(a[8:11]) for a in atoms) / 3 * 1e-4, rel=1e-4)


def test_header_mismatch_and_bad_types_are_refused(tmp_path):
    write_frame(tmp_path / "dump", FRAME, BOX)
    text = (tmp_path / "dump").read_text().replace("NUMBER OF ATOMS\n10", "NUMBER OF ATOMS\n11")
    (tmp_path / "short").write_text(text)
    with pytest.raises(AssertionError, match="header says 11"):
        analyse(tmp_path / "short", tmp_path / "o.h5")
    bad = [a[:1] + (4,) + a[2:] if a[0] == 3 else a for a in FRAME]
    write_frame(tmp_path / "bad", bad, BOX)
    with pytest.raises(AssertionError, match="atom types"):
        analyse(tmp_path / "bad", tmp_path / "o.h5")


# ----------------------------------------------------------------------------- regression

def _old_smooth(arr):
    """The pre-rework voxel_analysis._smooth_3d, verbatim."""
    nan_mask = np.isnan(arr)
    filled = np.where(nan_mask, 0.0, arr)
    weights = np.where(nan_mask, 0.0, 1.0)
    smoothed = uniform_filter(filled, size=7, mode="constant", cval=0.0)
    counts = uniform_filter(weights, size=7, mode="constant", cval=0.0)
    return np.where(counts > 0, smoothed / counts, np.nan).astype(arr.dtype)


def test_regression_against_the_pre_rework_code(slice_out):
    """The new raw output, smoothed as the old code did, equals the old code's output on the
    same slice. Left out as intended changes: pressure (new definition), jet tip, hydronium."""
    with h5py.File(BASELINE, "r") as b:
        for k in ("density", "number_density", "temperature", "avg_speed", "avg_O_speed"):
            new = _old_smooth(slice_out[k][()])
            assert np.allclose(new, b[k][()], rtol=1e-5, atol=1e-7, equal_nan=True), k
        v = slice_out["v_COM"][()].copy()
        for d in range(3):
            v[..., d] = _old_smooth(v[..., d])
        scale = np.nanmax(np.abs(b["v_COM"][()]))
        assert np.allclose(v, b["v_COM"][()], rtol=1e-5, atol=1e-5 * scale, equal_nan=True)
        for k in ("voxel_type", "si_surface_mask"):
            assert np.array_equal(slice_out[k][()], b[k][()]), k
        assert np.allclose(slice_out["si_surface"][()], b["si_surface"][()], equal_nan=True)


# ----------------------------------------------------------------------------- slow

@pytest.mark.slow
def test_throughput_and_memory(tmp_path):
    """A synthetic 10⁷-atom frame (override with SHOCK_SLOW_ATOMS): atoms/s and peak RSS at
    1 and 8 workers. Passes if peak RSS <= (workers + 1) x accumulators + 1.5 GB per worker
    and throughput >= 2e6 atoms/s per worker."""
    import polars as pl
    n = int(os.environ.get("SHOCK_SLOW_ATOMS", 10_000_000))
    rng = np.random.default_rng(0)
    side = (n / 0.1) ** (1 / 3)
    lo, hi = np.zeros(3), np.full(3, side)
    df = pl.DataFrame({
        "id": np.arange(1, n + 1), "type": rng.integers(1, 4, n),
        **{c: rng.uniform(0, side, n).round(4) for c in ("x", "y", "z")},
        **{c: rng.normal(0, 8, n).round(4) for c in ("vx", "vy", "vz")},
        **{f"s{k}": rng.normal(0, 1e5, n).round(2) for k in (1, 2, 3)},
    })
    dump = tmp_path / "big"
    with open(dump, "w") as fh:
        fh.write(f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n")
        for d in range(3):
            fh.write(f"{lo[d]} {hi[d]}\n")
        fh.write("ITEM: ATOMS " + " ".join(COLS) + "\n")
    with open(dump, "ab") as fh:
        df.write_csv(fh, separator=" ", include_header=False)
    n_vox = int(np.ceil(side / 10.0)) ** 3
    acc_bytes = len(va.SUMS) * 8 * n_vox
    report = []
    for workers in (1, 8):
        out = tmp_path / f"o{workers}.h5"
        t0 = time.time()
        proc = subprocess.Popen([sys.executable, str(SCRIPT), str(dump), str(out), "--workers",
                                 str(workers), "--y-center", "0", "--z-center", "0",
                                 "--bubble-x-center", "0", "--bubble-radius", "10",
                                 "--compressed-density-threshold", "1.2"])
        import psutil
        peak = 0
        p = psutil.Process(proc.pid)
        while proc.poll() is None:
            try:
                rss = p.memory_info().rss + sum(c.memory_info().rss for c in p.children(recursive=True))
                peak = max(peak, rss)
            except psutil.Error:
                pass
            time.sleep(0.2)
        assert proc.returncode == 0
        dt = time.time() - t0
        rate = n / dt / workers
        report.append(f"workers={workers}: {dt:.1f} s, {n / dt:.3g} atoms/s, peak RSS {peak / 2**30:.2f} GB")
        assert peak <= (workers + 1) * (acc_bytes + 1.5 * 2**30), report[-1]
        assert rate >= 2e6, report[-1]
    print("\n".join(report))
