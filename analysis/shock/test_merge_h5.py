"""Verification of merge_h5.py (see analysis/shock/README.md, ## Verification).

The jet tip across frames (bubble stacks, the per-stack freeze, the stop at the silica) on
hand-built stack histories; the crater sphere fit on a surface carved with a known pit;
the grid check; and an end-to-end voxel_analysis -> merge run.
"""

from pathlib import Path

import h5py
import numpy as np
import pytest

from testkit import load_script, run_script, write_dump

HERE = Path(__file__).resolve().parent
MERGE = HERE / "merge_h5.py"
VOXEL = HERE / "voxel_analysis.py"
mh = load_script(MERGE, "merge_h5_under_test")

NAN = np.nan


# ----------------------------------------------------------------------------- jet tip

def test_freeze_reports_the_previous_tip_for_one_frame():
    tips = np.array([[80.0], [70.0], [NAN], [40.0]])
    modes = np.array([[1], [1], [2], [2]])
    tip, mode, collided, bubble = mh.finalize_jet_tip(tips, modes, np.full(4, -100.0), 10.0)
    assert np.allclose(tip, [80, 70, 70, 40])
    assert mode.tolist() == [1, 1, 3, 2]
    assert collided.tolist() == [0, 0, 0, 0] and bubble.tolist() == [True]


def test_pierced_middle_stack_keeps_the_frame_tip_at_its_frozen_wall():
    """The middle stack loses its gap before its water looks compressed; the outer stacks
    still show a higher wall. Without the per-stack freeze the tip would jump up to 90."""
    tips = np.array([[90.0, 80.0, 90.0], [90.0, 60.0, 90.0], [90.0, NAN, 90.0]])
    modes = np.array([[1, 1, 1], [1, 1, 1], [1, 2, 1]])
    tip, mode, _, _ = mh.finalize_jet_tip(tips, modes, np.full(3, -100.0), 10.0)
    assert np.allclose(tip, [80, 60, 60]) and mode.tolist() == [1, 1, 3]


def test_stack_without_a_gap_in_the_first_frame_is_ignored():
    tips = np.array([[90.0, NAN], [80.0, 10.0]])
    modes = np.array([[1, 2], [1, 2]])
    tip, _, _, bubble = mh.finalize_jet_tip(tips, modes, np.full(2, -100.0), 10.0)
    assert np.allclose(tip, [90, 80]) and bubble.tolist() == [True, False]


def test_tip_reaching_the_highest_si_stops_tracking():
    """si_max_x = 20, voxel 10 Å: the tip has hit the silica at <= 35 Å (its voxel holds or
    touches the highest Si). From that frame on: NaN and collided, even if a later frame
    has a tip above the silica again."""
    tips = np.array([[90.0], [60.0], [55.0], [40.0], [30.0], [50.0]])
    modes = np.array([[1], [1], [2], [2], [2], [2]])
    tip, mode, collided, _ = mh.finalize_jet_tip(tips, modes, np.full(6, 20.0), 10.0)
    assert np.allclose(tip, [90, 60, 60, 40, NAN, NAN], equal_nan=True)   # frame 2 frozen
    assert collided.tolist() == [0, 0, 0, 0, 1, 1] and mode.tolist() == [1, 1, 3, 2, 0, 0]
    # 36 Å is one voxel-and-a-half plus 1 Å above the Si: still tracked
    tip, _, collided, _ = mh.finalize_jet_tip(np.array([[36.0]]), np.array([[1]]),
                                              np.array([20.0]), 10.0)
    assert tip.tolist() == [36.0] and collided.tolist() == [0]


# ----------------------------------------------------------------------------- crater

def _frame_file(path, step, si_surface, nx, vs=10.0, stacks=1):
    ny, nz = si_surface.shape
    with h5py.File(path, "w") as f:
        f.create_dataset("si_surface", data=si_surface.astype(np.float32))
        mask = np.zeros((nx, ny, nz), dtype=np.uint8)
        yz = np.argwhere(np.isfinite(si_surface))
        mask[(si_surface[yz[:, 0], yz[:, 1]] // vs).astype(int), yz[:, 0], yz[:, 1]] = 1
        f.create_dataset("si_surface_mask", data=mask)
        f.create_dataset("si_max_x", data=float(np.nanmax(si_surface)))
        f.create_dataset("jet_stack_tip_x", data=np.full(stacks, 150.0))
        f.create_dataset("jet_stack_mode", data=np.ones(stacks, dtype=np.int8))
        for k, v in dict(timestep=step, nx=nx, ny=ny, nz=nz, xlo=0.0, xhi=nx * vs, ylo=0.0,
                         yhi=ny * vs, zlo=0.0, zhi=nz * vs, voxel_size=vs).items():
            f.attrs[k] = v


def test_crater_fit_recovers_a_carved_spherical_pit(tmp_path):
    """Flat surface at x = 100 Å with a pit carved by a sphere of R = 30 Å, depth 12 Å,
    centred on the bin centre (105, 105): every crater point lies on the sphere, so the fit
    returns R = 30, depth = 12 and crater radius sqrt(30² - 18²) = 24."""
    n, vs = 21, 10.0
    c = (np.arange(n) + 0.5) * vs
    d2 = (c[:, None] - 105.0) ** 2 + (c[None, :] - 105.0) ** 2
    R, depth, x_ref = 30.0, 12.0, 100.0
    cx = x_ref - depth + R
    surf = np.where(d2 < R ** 2 - (cx - x_ref) ** 2, cx - np.sqrt(np.maximum(R ** 2 - d2, 0)), x_ref)
    for k, step in enumerate((0, 100)):
        _frame_file(tmp_path / f"output_{step}.h5", step, surf, nx=20)
    out = tmp_path / "trajectory.h5"
    run_script(MERGE, tmp_path, out, "--initial-cutoff", "1.0", "--secondary-cutoff", "1.0",
               "--sphere-y-center", "105", "--sphere-z-center", "105")
    with h5py.File(out, "r") as f:
        cg = f["crater"]
        assert np.allclose(cg["reference_x"][()], x_ref, atol=1e-4)
        assert np.allclose(cg["sphere_radius"][()], R, atol=vs / 2)
        assert np.allclose(cg["depth"][()], depth, atol=vs / 2)
        assert np.allclose(cg["crater_radius"][()], 24.0, atol=vs / 2)
        assert np.allclose(cg["sphere_center"][()], [[cx, 105, 105]] * 2, atol=vs / 2)
        mask = cg["si_crater_mask"][()]
        assert mask.shape == (2, 20, n, n)
        assert mask[0].sum() == (surf < x_ref - 1.0).sum()
        assert f["timestep"][()].tolist() == [0, 100]


def test_merge_refuses_frames_on_different_grids(tmp_path):
    flat = np.full((5, 5), 50.0)
    _frame_file(tmp_path / "output_0.h5", 0, flat, nx=10)
    _frame_file(tmp_path / "output_1.h5", 1, flat, nx=11)
    with pytest.raises(AssertionError, match="does not match the first frame"):
        run_script(MERGE, tmp_path, tmp_path / "t.h5", "--initial-cutoff", "1",
                   "--secondary-cutoff", "1", "--sphere-y-center", "25", "--sphere-z-center", "25")


# ----------------------------------------------------------------------------- end to end

def test_voxel_frames_merge_into_a_trajectory(tmp_path):
    """Two frames through voxel_analysis.py, then the merge: frames ordered by timestep,
    every per-frame dataset gains a time axis, and the jet datasets are written."""
    cols = ("id", "type", "x", "y", "z", "vx", "vy", "vz")
    box = ((0.0, 0.0, 0.0), (50.0, 60.0, 60.0))
    rng = np.random.default_rng(0)
    for step in (2000, 1000):          # written out of order on purpose
        pos = rng.uniform(box[0], box[1], (300, 3))
        frame = {"id": np.arange(1, 301), "type": rng.integers(1, 4, 300),
                 "x": pos[:, 0], "y": pos[:, 1], "z": pos[:, 2],
                 "vx": rng.normal(0, 5, 300), "vy": rng.normal(0, 5, 300), "vz": rng.normal(0, 5, 300)}
        write_dump(tmp_path / f"dump.{step}", [frame], box, cols, timesteps=[step])
        h5dir = tmp_path / "h5"
        h5dir.mkdir(exist_ok=True)
        run_script(VOXEL, tmp_path / f"dump.{step}", h5dir / f"output_{step}.h5",
                   "--y-center", 30, "--z-center", 30, "--bubble-x-center", 25,
                   "--bubble-radius", 10, "--compressed-density-threshold", 1.2)
    out = tmp_path / "trajectory.h5"
    run_script(MERGE, tmp_path / "h5", out, "--initial-cutoff", "2", "--secondary-cutoff", "1",
               "--sphere-y-center", "30", "--sphere-z-center", "30")
    with h5py.File(out, "r") as f, h5py.File(tmp_path / "h5" / "output_1000.h5", "r") as first:
        assert f["timestep"][()].tolist() == [1000, 2000]
        for name in first:
            assert f[name].shape == (2,) + first[name].shape, name
        assert np.array_equal(f["density"][0], first["density"][()], equal_nan=True)
        for name in ("jet_tip_x", "jet_tip_mode", "jet_collided"):
            assert f[name].shape == (2,), name
        assert f["jet_bubble_stacks"].shape == first["jet_stack_mode"].shape
