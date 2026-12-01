"""Verification of the display smoothing in shock_vis_pyvista.py (see README ## Verification).

Smoothing exists only in the viewer. These tests load the viewer module (its window opens
only in main()) and check smooth_3d, smooth_for_display and FrameSource on grids whose
smoothed values are known by construction.
"""

from pathlib import Path

import h5py
import numpy as np

from testkit import load_script

vis = load_script(Path(__file__).resolve().parent / "shock_vis_pyvista.py", "shock_vis_under_test")


def test_uniform_field_is_unchanged_including_the_edges():
    arr = np.full((9, 8, 10), 2.5, dtype=np.float32)
    assert np.allclose(vis.smooth_3d(arr), 2.5)


def test_a_single_value_spreads_over_the_kernel_box():
    arr = np.zeros((15, 15, 15))
    arr[7, 7, 7] = 343.0
    out = vis.smooth_3d(arr)
    box = out[4:11, 4:11, 4:11]
    assert np.allclose(box, 1.0)                      # 343 / 7³ everywhere within 3 voxels
    assert out[3, 7, 7] == 0.0 and out.sum() == 343.0  # nothing beyond; total kept


def test_nan_voxels_are_skipped_and_isolated_ones_stay_nan():
    arr = np.full((15, 15, 15), np.nan)
    arr[:5] = 2.0
    out = vis.smooth_3d(arr)
    assert np.allclose(out[:8], 2.0)                  # NaN neighbours do not dilute
    assert np.isnan(out[8:]).all()                    # no non-NaN voxel within 3


def test_density_counts_empty_voxels_as_zero():
    """Half the grid empty (voxel_type 0, density NaN), half at 1 g/cm³. At the boundary
    voxel ix = 7, the 7-voxel window ix 4..10 holds 4 filled voxels: 4/7, not 1 as the
    NaN-aware filter would give, so the void stays visible."""
    vtype = np.zeros((15, 6, 6), dtype=np.uint8)
    vtype[7:] = 1
    dens = np.where(vtype == 0, np.nan, 1.0).astype(np.float32)
    out = vis.smooth_for_display("density", dens, vtype)
    assert np.allclose(out[7], 4 / 7) and np.allclose(out[3], 0.0) and np.allclose(out[11:], 1.0)
    temp = np.where(vtype == 0, np.nan, 300.0).astype(np.float32)
    assert np.allclose(vis.smooth_for_display("temperature", temp, vtype)[7], 300.0)


def test_voxel_type_is_never_smoothed_and_v_com_is_per_component():
    vtype = np.random.default_rng(0).integers(0, 3, (6, 6, 6)).astype(np.uint8)
    assert vis.smooth_for_display("voxel_type", vtype, vtype) is vtype
    v = np.zeros((6, 6, 6, 3))
    v[..., 0], v[..., 1], v[..., 2] = 1.0, -2.0, 3.0
    out = vis.smooth_for_display("v_COM", v, vtype)
    assert np.allclose(out[..., 0], 1.0) and np.allclose(out[..., 2], 3.0)


def test_frame_source_reads_one_frame_and_toggles_smoothing():
    with h5py.File("frames.h5", "w", driver="core", backing_store=False) as h5:
        dens = np.zeros((3, 15, 6, 6), dtype=np.float32)
        dens[1, 7, 3, 3] = 343.0
        h5.create_dataset("density", data=dens)
        h5.create_dataset("voxel_type", data=np.ones((3, 15, 6, 6), dtype=np.uint8))
        src = vis.FrameSource(h5)
        raw = src.get("density", 1)
        assert raw[7, 3, 3] == 343.0 and src.get("density", 0).max() == 0.0
        src.smoothed = True
        sm = src.get("density", 1)
        assert sm[7, 3, 3] < 343.0 and np.isclose(sm[7, 3, 3], 343.0 / (7 * 6 * 6))
