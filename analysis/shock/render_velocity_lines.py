"""PNG figures of the velocity streamlines at chosen frames, rendered without a window (CARC or a laptop).

    python render_velocity_lines.py trajectory.h5 --steps 20000,30000 --timestep-size 0.00025 --out figs/
    python render_velocity_lines.py output_*.h5 --steps 30000 --timestep-size 0.00025 --cut-property pressure

Each step named gives figs/velocity_lines_<step>.png: the streamlines of velocity_lines.py as tubes coloured by
speed (km/s), over a translucent cut through the bubble's axis, the mean of --cut-property over the voxels within
--cut-half-width voxels of the plane y = bubble centre. Empty voxels are transparent in the cut. Only the steps
named are drawn. The default camera is the x-z view turned by --azimuth (25°) about z and raised by
--elevation (15°). --view reads a camera (JSON: position, focal_point, up, parallel_scale) so a series matches;
--save-view writes the one used.
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from velocity_lines import (FrameSet, add_common_arguments, bubble, frame_field, parse_box,  # noqa: E402
                            seeds_from_args, streamlines)


def cut_plane(fs, frame, prop, y_centre, half_width):
    """ImageData (nx, 1, nz) at y = y_centre: the NaN-aware mean of prop over the voxels within half_width
    voxels of the plane, point data 'cut'; NaN where every one of them is empty."""
    import pyvista as pv
    arr = frame.read(prop).astype(np.float64)
    if arr.ndim == 4:                                  # v_COM: its magnitude
        arr = np.linalg.norm(arr, axis=-1)
    vt = frame.read('voxel_type')
    arr = np.where(vt == 0, np.nan, arr)
    iy = int(np.clip(np.floor((y_centre - fs.lo[1]) / fs.voxel_size), 0, fs.shape[1] - 1))
    lo, hi = max(iy - half_width, 0), min(iy + half_width + 1, fs.shape[1])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)   # all-NaN columns stay NaN
        mean = np.nanmean(arr[:, lo:hi, :], axis=1)
    img = pv.ImageData(dimensions=(fs.shape[0], 1, fs.shape[2]),
                       origin=(fs.centres(0)[0], float(y_centre), fs.centres(2)[0]),
                       spacing=(fs.voxel_size,) * 3)
    img.point_data['cut'] = mean.ravel(order='F')
    return img


def default_camera(fs, centre, azimuth=0.0, elevation=0.0):
    """The x-z view from -y (z up, +x to the right; the viewer's starting view), turned by azimuth degrees about z
    (toward +x) and raised by elevation degrees. Up stays as close to +z as the view allows."""
    extent = np.array(fs.shape) * fs.voxel_size
    focal = np.array([fs.centres(0).mean(), float(centre[1]), fs.centres(2).mean()])
    az, el = np.radians(azimuth), np.radians(elevation)
    toward_camera = np.array([np.sin(az) * np.cos(el), -np.cos(az) * np.cos(el), np.sin(el)])
    up = np.array([0.0, 0.0, 1.0]) - np.sin(el) * toward_camera
    up /= np.linalg.norm(up)
    return {'position': (focal + 3.0 * float(extent.max()) * toward_camera).tolist(),
            'focal_point': focal.tolist(), 'up': up.tolist(),
            'parallel_scale': 0.55 * float(max(extent[0], extent[2]))}


def render_step(fs, step, seeds, centre, args, camera, out_png):
    import pyvista as pv
    frame = fs.by_step(step)
    lines = streamlines(frame_field(fs, frame, parse_box(args.box), args.smooth), seeds, args.max_length,
                        args.min_speed, args.direction)
    cut = cut_plane(fs, frame, args.cut_property, centre[1], args.cut_half_width)

    pl = pv.Plotter(off_screen=True, window_size=tuple(args.window_size))
    pl.set_background('black')
    pl.enable_parallel_projection()
    pl.add_mesh(cut, scalars='cut', cmap=args.cut_cmap, opacity=args.cut_opacity, nan_opacity=0.0,
                clim=args.cut_range, show_scalar_bar=True,
                scalar_bar_args={'title': args.cut_property, 'color': 'white', 'vertical': True,
                                 'position_x': 0.90, 'position_y': 0.15, 'height': 0.7})
    if lines.n_points:
        radius = args.tube_radius * fs.voxel_size
        clim = args.speed_range or (args.min_speed, float(lines['speed_kms'].max()))
        pl.add_mesh(lines.tube(radius=radius, n_sides=8), scalars='speed_kms', cmap=args.line_cmap,
                    clim=clim, show_scalar_bar=True,
                    scalar_bar_args={'title': 'speed (km/s)', 'color': 'white', 'vertical': True,
                                     'position_x': 0.02, 'position_y': 0.15, 'height': 0.7})
    time_ps = step * args.timestep_size
    text = f"t = {time_ps:.2f} ps  (step {step})"
    if args.label:
        text = f"{args.label}\n{text}"
    pl.add_text(text, position='upper_left', font_size=14, color='white')
    pl.camera.position = camera['position']
    pl.camera.focal_point = camera['focal_point']
    pl.camera.up = camera['up']
    pl.camera.parallel_scale = camera['parallel_scale']
    pl.screenshot(str(out_png))
    pl.close()
    return 0 if lines.n_points == 0 else lines.n_cells


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_common_arguments(p)
    p.add_argument('--timestep-size', type=float, required=True, help="MD step, ps (0328: 0.00025)")
    p.add_argument('--out', default='velocity_lines', help="output folder (default velocity_lines/)")
    p.add_argument('--cut-property', default='density', help="voxel dataset for the cut (default density)")
    p.add_argument('--cut-half-width', type=int, default=1, help="voxels each side of the plane (default 1)")
    p.add_argument('--cut-range', nargs=2, type=float, help="colour range of the cut")
    p.add_argument('--cut-opacity', type=float, default=0.5)
    p.add_argument('--cut-cmap', default='viridis')
    p.add_argument('--speed-range', nargs=2, type=float,
                   help="colour range of the lines, km/s (default --min-speed to the fastest)")
    p.add_argument('--line-cmap', default='turbo')
    p.add_argument('--tube-radius', type=float, default=0.15, help="voxels (default 0.15)")
    p.add_argument('--window-size', nargs=2, type=int, default=[1600, 1200])
    p.add_argument('--label', help="text above the time")
    p.add_argument('--view', help="camera JSON to use (overrides --azimuth and --elevation)")
    p.add_argument('--azimuth', type=float, default=25.0,
                   help="degrees the default camera turns about z from the x-z view (default 25)")
    p.add_argument('--elevation', type=float, default=15.0,
                   help="degrees the default camera is raised above the x-y plane (default 15)")
    p.add_argument('--save-view', help="write the camera used to this JSON")
    args = p.parse_args(argv)

    import pyvista as pv
    pv.OFF_SCREEN = True
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with FrameSet(args.inputs) as fs:
        fs.require_steps(args.steps)
        seeds = seeds_from_args(fs, args)
        if args.bubble_center is not None:
            centre = np.asarray(args.bubble_center, dtype=float)
        elif args.seed_plane is None and args.seed_file is None:
            centre, _ = bubble(fs, args)
        else:
            centre = np.array([fs.centres(a).mean() for a in range(3)])
        if args.view:
            camera = json.loads(Path(args.view).read_text())
        else:
            camera = default_camera(fs, centre, args.azimuth, args.elevation)
        if args.save_view:
            Path(args.save_view).write_text(json.dumps(camera, indent=2))
        for step in args.steps:
            png = out / f'velocity_lines_{step}.png'
            n = render_step(fs, step, seeds, centre, args, camera, png)
            print(f"step {step}: {n} lines -> {png}")


if __name__ == '__main__':
    main()
