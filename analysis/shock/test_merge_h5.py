"""Verification of merge_h5.py (see analysis/shock/README.md, ## Verification).

The jet tip (per frame, the freeze at the collapse, the stop at the silica) on hand-built
water-density profiles of the rod; the crater sphere fit on a surface carved with a known pit;
the grid check; and an end-to-end voxel_analysis -> merge run.
"""

from pathlib import Path

import h5py
import numpy as np
import pytest

from testkit import load_script, run_script, write_dump

HERE = Path(__file__).resolve().parent
MERGE = HERE / "merge_h5.py"
VOXEL = HERE / "from_trajectory" / "voxel_analysis.py"
mh = load_script(MERGE, "merge_h5_under_test")

NAN = np.nan


# ----------------------------------------------------------------------------- jet tip
# Rod profiles of 12 bins of 10 Å with xlo = -37 Å, so every x is checked in absolute
# coordinates. The rod's highest Si is at -22 Å (bin 1); the scan stops above it.
XLO, DX, SI = -37.0, 10.0, -22.0


def _x(ix):
    return XLO + (ix + 0.5) * DX


def _water():
    rho = np.ones(12)
    rho[:2] = 0.0                # the silica holds no water: not to be read as a gap
    return rho


def _bubble(wall=9):
    rho = _water()
    rho[4:wall] = 0.0            # the bubble; water below it in bins 2..3
    return rho


def _collapsed(end=6):
    rho = _water()
    rho[end:] = 1.4              # compressed water down to bin `end`
    return rho


def _tip(rho, thr=1.2):
    return mh.rod_tip(rho, SI, XLO, DX, thr)


def _finalize(profiles, si_max=-1000.0):
    T = len(profiles)
    return mh.finalize_jet_tip(np.array(profiles), np.full(T, SI), np.full(T, si_max), XLO, DX, 1.2)


def test_bubble_tip_is_its_upper_wall():
    assert _tip(_bubble()) == (_x(9), 1) == (58.0, 1)     # not the water below the bubble
    assert _tip(_bubble(wall=6)) == (28.0, 1)             # the wall advanced 30 Å


def test_empty_bins_behind_the_piston_are_skipped():
    rho = _bubble()
    rho[10:] = 0.0
    assert _tip(rho) == (58.0, 1)


def test_after_collapse_the_tip_is_the_end_of_the_compressed_water():
    assert _tip(_collapsed(6)) == (28.0, 2)
    tip, mode = _tip(_water())                         # no gap, nothing compressed
    assert np.isnan(tip) and mode == 2
    tip, mode = _tip(np.zeros(12))
    assert np.isnan(tip) and mode == 0


def test_freeze_reports_the_previous_tip_for_one_frame():
    tip, mode, collided = _finalize([_bubble(9), _bubble(7), _water(), _collapsed(5)])
    assert tip.tolist() == [58.0, 38.0, 38.0, 18.0]
    assert mode.tolist() == [1, 1, 3, 2] and collided.tolist() == [0, 0, 0, 0]


def test_tip_reaching_the_highest_si_stops_tracking():
    """Highest Si at 5 Å: the tip has hit it at <= 20 Å (1.5 bins). From that frame on NaN and
    collided, even if a later frame has a tip above the silica again."""
    tip, mode, collided = _finalize([_bubble(9), _bubble(7), _bubble(5), _bubble(9)], si_max=5.0)
    assert np.allclose(tip, [58, 38, NAN, NAN], equal_nan=True)
    assert mode.tolist() == [1, 1, 0, 0] and collided.tolist() == [0, 0, 1, 1]
    assert _finalize([_bubble(6)], si_max=12.9)[0].tolist() == [28.0]      # 28 > 12.9 + 15


# ----------------------------------------------------------------------------- crater

def _frame_file(path, step, si_surface, nx, vs=10.0):
    ny, nz = si_surface.shape
    with h5py.File(path, "w") as f:
        f.create_dataset("si_surface", data=si_surface.astype(np.float32))
        mask = np.zeros((nx, ny, nz), dtype=np.uint8)
        yz = np.argwhere(np.isfinite(si_surface))
        mask[(si_surface[yz[:, 0], yz[:, 1]] // vs).astype(int), yz[:, 0], yz[:, 1]] = 1
        f.create_dataset("si_surface_mask", data=mask)
        f.create_dataset("si_max_x", data=float(np.nanmax(si_surface)))
        f.create_dataset("rod_water_density", data=np.ones(nx))
        f.create_dataset("rod_si_max_x", data=float(np.nanmax(si_surface)))
        for k, v in dict(timestep=step, nx=nx, ny=ny, nz=nz, xlo=0.0, xhi=nx * vs, ylo=0.0,
                         yhi=ny * vs, zlo=0.0, zhi=nz * vs, voxel_size=vs, hydronium_voxel_x=vs).items():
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
               "--sphere-y-center", "105", "--sphere-z-center", "105",
               "--compressed-density-threshold", "1.2")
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
                   "--secondary-cutoff", "1", "--sphere-y-center", "25", "--sphere-z-center", "25",
                   "--compressed-density-threshold", "1.2")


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
                   "--y-center", 30, "--z-center", 30)
    out = tmp_path / "trajectory.h5"
    run_script(MERGE, tmp_path / "h5", out, "--initial-cutoff", "2", "--secondary-cutoff", "1",
               "--sphere-y-center", "30", "--sphere-z-center", "30",
               "--compressed-density-threshold", "1.2")
    with h5py.File(out, "r") as f, h5py.File(tmp_path / "h5" / "output_1000.h5", "r") as first:
        assert f["timestep"][()].tolist() == [1000, 2000]
        for name in first:
            assert f[name].shape == (2,) + first[name].shape, name
        assert np.array_equal(f["density"][0], first["density"][()], equal_nan=True)
        for name in ("jet_tip_x", "jet_tip_mode", "jet_collided"):
            assert f[name].shape == (2,), name


def test_merging_again_with_another_threshold_changes_only_the_jet_tip(tmp_path):
    """Collapsed frames with water at 1.1 over 1.0 g/cm³: no tip at a threshold of 1.2, a tip at
    1.05; every other dataset is identical."""
    surf = np.full((5, 5), 25.0)
    (tmp_path / "h5").mkdir()
    for step in (0, 1):
        path = tmp_path / "h5" / f"output_{step}.h5"
        _frame_file(path, step, surf, nx=12)
        with h5py.File(path, "a") as f:
            f["rod_water_density"][8:] = 1.1
    for name, thr in (("a", "1.2"), ("b", "1.05")):
        run_script(MERGE, tmp_path / "h5", tmp_path / f"{name}.h5", "--initial-cutoff", "1",
                   "--secondary-cutoff", "1", "--sphere-y-center", "25", "--sphere-z-center", "25",
                   "--compressed-density-threshold", thr)
    with h5py.File(tmp_path / "a.h5") as a, h5py.File(tmp_path / "b.h5") as b:
        assert np.isnan(a["jet_tip_x"][()]).all() and b["jet_tip_x"][()].tolist() == [85.0, 85.0]
        names = []
        a.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
        for n in names:
            if n != "jet_tip_x":
                assert np.array_equal(a[n][()], b[n][()], equal_nan=a[n].dtype.kind == "f"), n
