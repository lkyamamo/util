"""Verification of render_velocity_lines.py (see README ## Verification).

The renderer is run off-screen on a generated collapse (test_velocity_lines.collapse_case). Pixels are not compared,
because they change with VTK versions; the checks are that only the steps asked for are drawn, at the size asked,
that the cut averages the voxels it says it does, and that a stored camera round-trips.
"""

import json
import struct
from pathlib import Path

import numpy as np
import pytest

from testkit import load_script, run_script

HERE = Path(__file__).resolve().parent
RENDER = HERE / "render_velocity_lines.py"
t = load_script(HERE / "test_velocity_lines.py", "velocity_lines_tests_for_render")
rv = load_script(RENDER, "render_velocity_lines_under_test")


def png_size(path):
    with open(path, 'rb') as f:
        head = f.read(24)
    assert head[:8] == b'\x89PNG\r\n\x1a\n'
    return struct.unpack('>II', head[16:24])


@pytest.fixture
def frames(tmp_path):
    v, vt, lo, c = t.collapse_case()
    folder = tmp_path / 'voxel_output'
    folder.mkdir()
    for s in (0, 100, 200):
        t.write_frame(folder / f'output_{s}.h5', s, v, vt, lo)
    return folder, c


def test_render_writes_a_png_per_step_asked_at_the_size_asked(tmp_path, frames):
    folder, _ = frames
    out = tmp_path / 'figs'
    view = tmp_path / 'view.json'
    proc = run_script(RENDER, *sorted(folder.glob('output_*.h5')), '--steps', '100,200', '--timestep-size',
                      '0.00025', '--n-seeds', '40', '--window-size', '320', '240', '--out', out,
                      '--save-view', view, '--label', 'synthetic')
    assert sorted(p.name for p in out.iterdir()) == ['velocity_lines_100.png', 'velocity_lines_200.png']
    for png in out.iterdir():
        assert png_size(png) == (320, 240) and png.stat().st_size > 1000
    assert 'lines' in proc.stdout
    cam = json.loads(view.read_text())
    assert set(cam) == {'position', 'focal_point', 'up', 'parallel_scale'}

    again = tmp_path / 'again'                                                 # the stored camera is accepted
    run_script(RENDER, folder / 'output_0.h5', '--steps', '0', '--timestep-size', '0.00025', '--n-seeds', '10',
               '--window-size', '200', '150', '--out', again, '--view', view)
    assert png_size(again / 'velocity_lines_0.png') == (200, 150)

    none = tmp_path / 'none'                                                  # a missing step: nothing drawn
    with pytest.raises(AssertionError, match='steps not in the inputs: 150'):
        run_script(RENDER, folder / 'output_0.h5', folder / 'output_100.h5', '--steps', '0,150',
                   '--timestep-size', '0.00025', '--out', none)
    assert not any(none.iterdir())


def test_render_traces_forward_by_default_and_passes_the_direction_on(tmp_path, frames):
    folder, _ = frames

    def n_lines(*extra):
        proc = run_script(RENDER, folder / 'output_0.h5', '--steps', '0', '--timestep-size', '0.00025',
                          '--n-seeds', '30', '--window-size', '160', '120', '--out', tmp_path / 'd', *extra)
        return int(proc.stdout.split(':')[1].split()[0])

    forward, both = n_lines(), n_lines('--direction', 'both')
    assert forward == n_lines('--direction', 'forward') and 0 < forward < both


def test_default_camera_is_the_xz_view_turned_and_raised(frames):
    folder, c = frames
    with t.vl.FrameSet([folder / 'output_0.h5']) as fs:
        flat = rv.default_camera(fs, c)
        tilted = rv.default_camera(fs, c, azimuth=25.0, elevation=15.0)
    d = np.subtract(flat['position'], flat['focal_point'])
    assert d[0] == pytest.approx(0.0, abs=1e-9) and d[2] == pytest.approx(0.0, abs=1e-9) and d[1] < 0
    assert flat['up'] == pytest.approx([0.0, 0.0, 1.0])
    d = np.subtract(tilted['position'], tilted['focal_point'])
    assert np.linalg.norm(d) == pytest.approx(np.linalg.norm(np.subtract(flat['position'], flat['focal_point'])))
    assert np.degrees(np.arctan2(d[0], -d[1])) == pytest.approx(25.0)                  # turned toward +x
    assert np.degrees(np.arcsin(d[2] / np.linalg.norm(d))) == pytest.approx(15.0)      # raised
    up = np.asarray(tilted['up'])
    assert np.dot(up, d) == pytest.approx(0.0, abs=1e-9) and up[2] > 0.9               # normal to the view, ~ +z


def test_cut_is_the_nan_aware_mean_of_the_voxels_beside_the_plane(tmp_path):
    lo, shape = np.zeros(3), (6, 9, 5)
    vt = np.ones(shape, dtype=np.uint8)
    vt[:, 4, 0] = 0                                                           # the centre layer empty in one row
    v = np.zeros(shape + (3,))
    path = t.write_frame(tmp_path / 'output_0.h5', 0, v, vt, lo)
    import h5py
    with h5py.File(path, 'a') as h5:                                         # density = the y index, 1 g/cm³ per voxel
        h5['density'][...] = np.broadcast_to(np.arange(shape[1])[None, :, None], shape).astype(np.float32)
        h5['density'][:, :, 1] = np.nan
    with t.vl.FrameSet([path]) as fs:
        cut = rv.cut_plane(fs, fs.by_step(0), 'density', y_centre=45.0, half_width=1)
    assert cut.dimensions == (6, 1, 5) and np.allclose(cut.origin, [5.0, 45.0, 5.0])
    m = cut.point_data['cut'].reshape((6, 5), order='F')
    assert np.allclose(m[:, 2:], 4.0)                                         # mean of layers 3, 4, 5
    assert np.allclose(m[:, 0], 4.0)                                          # layer 4 empty: (3 + 5) / 2
    assert np.isnan(m[:, 1]).all()                                            # all three NaN stays NaN
