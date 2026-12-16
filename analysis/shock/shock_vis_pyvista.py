"""Interactive 3D voxel viewer for trajectory.h5 (from merge_h5.py).

    python shock_vis_pyvista.py trajectory.h5

Frames are read from the file one at a time, so the trajectory never has to fit in memory.
The analysis stores raw values; smoothing exists only here, for display, toggled with 'b':
a NaN-aware 7-voxel box filter (smooth_3d). For density and number density an empty voxel
counts as 0 rather than NaN, so voids stay visible instead of being filled in by their
neighbours. Empty voxels (voxel_type 0) are never drawn.
"""

import argparse

import h5py
import numpy as np
from scipy.ndimage import uniform_filter

import velocity_lines

VOXEL_SIZE = 1.0
VOXEL_GAP  = 0.05   # fractional gap between voxels

PROPERTIES = ['density', 'pressure', 'virial_pressure', 'flow_pressure', 'temperature',
              'avg_speed', 'avg_O_speed', 'voxel_type', 'v_COM']

# Shown only in the voxel info panel (not cycled with Up/Down)
INFO_EXTRA_PROPERTIES = ['number_density']

ZERO_BASED_RANGE_PROPERTIES = {'density', 'temperature', 'avg_speed', 'avg_O_speed', 'flow_pressure'}

# Properties where an empty voxel is 0 (not undefined) when smoothing
EMPTY_IS_ZERO = {'density', 'number_density'}

SMOOTH_KERNEL_SIZE = 7   # voxels per axis: 3 neighbours each side + itself

# Percentile clip for auto display ranges: e.g. 1.0 uses 1st-99th percentile.
PERCENTILE_CLIP = 1.0
RANGE_SAMPLE_FRAMES = 8  # frames sampled to set the colour ranges

# Optional per-property display range in real units: (min, max) or None to use data range
PROPERTY_DISPLAY_RANGES = {
    'temperature': (0, 1000),
}

PLAY_SPEEDS_MS = [500, 250, 100, 50, 20]

ARROW_LENGTH_MIN = 0.5
ARROW_LENGTH_MAX = 3.0

STREAMLINE_SEEDS = 400        # on the sphere around the bubble at frame 0 (velocity_lines.py)
STREAMLINE_PICK_SEEDS = 50    # on a sphere of 1.5 voxels around a picked voxel

_CORNERS = np.array([
    [-1,-1,-1],[+1,-1,-1],[+1,+1,-1],[-1,+1,-1],
    [-1,-1,+1],[+1,-1,+1],[+1,+1,+1],[-1,+1,+1],
], dtype=np.float32) * 0.5

_FACES = np.array([
    [0,3,2,1],[4,5,6,7],  # -z, +z
    [0,1,5,4],[3,7,6,2],  # -y, +y
    [0,4,7,3],[1,2,6,5],  # -x, +x
], dtype=np.int32)

KEY_HELP = (
    "--- Navigation ---\n"
    "Right / Left   : next / prev frame\n"
    "Up / Down      : next / prev property\n"
    "Space          : play / pause\n"
    "f / g          : faster / slower playback\n"
    "0-9 + Return   : jump to timestep\n"
    "Escape         : cancel jump input\n"
    "b              : toggle smoothing (display only)\n"
    "--- Voxel Filter ---\n"
    "t              : toggle voxel type filter\n"
    "] / [          : increase / decrease voxel type\n"
    "--- Slicing ---\n"
    "k              : toggle slice\n"
    "x / y / z      : slice axis (yz / xz / xy)\n"
    ". / ,          : move slice forward / backward\n"
    "= / -          : thicker / thinner slice\n"
    "--- Overlays ---\n"
    "a              : toggle density opacity\n"
    "m              : toggle voxel mesh\n"
    "p              : toggle Si surface plane\n"
    "s              : toggle crater sphere cap\n"
    "c              : toggle crater/surface coloring (Si mode)\n"
    "v              : toggle velocity vectors\n"
    "< / >          : scale velocity arrows down / up\n"
    "l              : toggle streamlines (this frame)\n"
    "--- Voxel Inspection ---\n"
    "left-click     : select voxel, show its properties\n"
    "i              : clear voxel selection\n"
    "--- Camera ---\n"
    "F1/F2          : face +X / -X\n"
    "F3/F4          : face +Y / -Y\n"
    "F5/F6          : face +Z / -Z\n"
    "h              : toggle this help text"
)


# -----------------------------------------------------------------------
# smoothing (display only)

def smooth_3d(arr):
    """NaN-aware box smoothing: each voxel becomes the mean of the non-NaN voxels in the
    SMOOTH_KERNEL_SIZE³ box around it; a voxel with no non-NaN neighbour stays NaN."""
    nan_mask = np.isnan(arr)
    filled   = np.where(nan_mask, 0.0, arr)
    weights  = np.where(nan_mask, 0.0, 1.0)
    smoothed = uniform_filter(filled,  size=SMOOTH_KERNEL_SIZE, mode='constant', cval=0.0)
    counts   = uniform_filter(weights, size=SMOOTH_KERNEL_SIZE, mode='constant', cval=0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(counts > 0, smoothed / counts, np.nan).astype(arr.dtype)


def smooth_for_display(prop, arr, voxel_type):
    """Smoothed copy of one frame of a property. Empty voxels count as 0 for the
    EMPTY_IS_ZERO properties and are skipped (NaN-aware) for the rest; voxel_type is
    categorical and returned unchanged."""
    if prop == 'voxel_type':
        return arr
    if prop == 'v_COM':
        out = np.empty_like(arr)
        for i in range(3):
            out[..., i] = smooth_3d(arr[..., i])
        return out
    if prop in EMPTY_IS_ZERO:
        arr = np.where(voxel_type == 0, 0.0, arr).astype(arr.dtype)
    return smooth_3d(arr)


class FrameSource:
    """One frame at a time from the open trajectory, raw or smoothed, cached per frame."""

    def __init__(self, h5):
        self.h5 = h5
        self.smoothed = False
        self._t = None
        self._cache = {}

    def get(self, prop, t):
        if t != self._t:
            self._t, self._cache = t, {}
        key = (prop, self.smoothed)
        if key not in self._cache:
            raw = np.asarray(self.h5[prop][t])
            if self.smoothed:
                raw = smooth_for_display(prop, raw, np.asarray(self.h5['voxel_type'][t]))
            self._cache[key] = raw
        return self._cache[key]


class VoxelGrid:
    def __init__(self, h5, properties):
        self.frames = FrameSource(h5)
        self.properties = properties
        self.ntimesteps, self.nx, self.ny, self.nz = h5['density'].shape
        self.current_property  = 'density'
        self.current_timestep  = 0
        self.voxel_type_filter = None

        self.slice_enabled   = False
        self.slice_axis      = 'xy'
        self.slice_center    = 0
        self.slice_thickness = 1

        def opt(name):
            return h5[name] if name in h5 else None
        self.si_surface           = opt('si_surface')               # (T, ny, nz) Å
        self.si_surface_mask      = opt('si_surface_mask')          # (T, nx, ny, nz)
        self.si_crater_mask       = opt('crater/si_crater_mask')    # (T, nx, ny, nz)
        self.crater_reference_x   = opt('crater/reference_x')       # (T,) Å
        self.crater_sphere_center = opt('crater/sphere_center')     # (T, 3) Å
        self.crater_sphere_radius = opt('crater/sphere_radius')     # (T,) Å

        self.xlo = float(h5.attrs.get('xlo', 0.0))
        self.ylo = float(h5.attrs.get('ylo', 0.0))
        self.zlo = float(h5.attrs.get('zlo', 0.0))
        self.voxel_size_real = float(h5.attrs.get('voxel_size', 10.0))

        # the bubble at frame 0 (Å), and the streamline seeds on its wall (Å); None if there is no cavity
        try:
            vt0 = np.asarray(h5['voxel_type'][0])
            lo = (self.xlo, self.ylo, self.zlo)
            centre, radius, _ = velocity_lines.find_cavity(vt0, lo, self.voxel_size_real)
            self.cavity = (centre, radius)
            self.cavity_seeds = velocity_lines.step0_surface_seeds(vt0, lo, self.voxel_size_real, STREAMLINE_SEEDS)
        except ValueError:
            self.cavity = self.cavity_seeds = None

        # colour ranges from a sample of frames (the whole trajectory may not fit in memory)
        sample = np.unique(np.linspace(0, self.ntimesteps - 1,
                                       min(RANGE_SAMPLE_FRAMES, self.ntimesteps)).astype(int))
        self.ranges = {}
        for prop in properties:
            vals = []
            for t in sample:
                arr = np.asarray(h5[prop][t])
                if prop == 'v_COM':
                    arr = np.linalg.norm(arr, axis=-1)
                vals.append(arr[~np.isnan(arr)])
            valid = np.concatenate(vals) if vals else np.array([0.0])
            if valid.size == 0:
                valid = np.array([0.0])
            if PERCENTILE_CLIP > 0.0:
                lo = 0.0 if prop in ZERO_BASED_RANGE_PROPERTIES else float(np.percentile(valid, PERCENTILE_CLIP))
                hi = float(np.percentile(valid, 100.0 - PERCENTILE_CLIP))
            else:
                lo = 0.0 if prop in ZERO_BASED_RANGE_PROPERTIES else float(valid.min())
                hi = float(valid.max())
            self.ranges[prop] = (lo, hi)
        self.display_ranges = {p: PROPERTY_DISPLAY_RANGES.get(p) or self.ranges[p] for p in properties}

    def frame(self, prop, t=None):
        return self.frames.get(prop, self.current_timestep if t is None else t)

    def angstrom_to_display(self, x, y, z):
        dx = (x - self.xlo) / self.voxel_size_real * VOXEL_SIZE
        dy = (y - self.ylo) / self.voxel_size_real * VOXEL_SIZE
        dz = (z - self.zlo) / self.voxel_size_real * VOXEL_SIZE
        return dx, dy, dz

    def x_angstrom_to_display(self, x):
        return (x - self.xlo) / self.voxel_size_real * VOXEL_SIZE

    def radius_to_display(self, r):
        return r / self.voxel_size_real * VOXEL_SIZE

    def streamline_seeds(self, picked=None):
        """Seeds in display units: on the frame-0 bubble's wall over the default cap
        (velocity_lines.step0_surface_seeds), and a small sphere around a picked voxel (ix, iy, iz)."""
        parts = []
        if self.cavity_seeds is not None:
            s = self.cavity_seeds
            parts.append(np.column_stack(self.angstrom_to_display(s[:, 0], s[:, 1], s[:, 2])))
        if picked is not None:
            centre = (np.asarray(picked, dtype=np.float64) + 0.5) * VOXEL_SIZE
            parts.append(velocity_lines.sphere_seeds(centre, 1.5 * VOXEL_SIZE, STREAMLINE_PICK_SEEDS))
        return np.concatenate(parts) if parts else np.empty((0, 3))

    def streamlines(self, seeds):
        """Streamlines of the current frame's v_COM (smoothed if smoothing is on), seeds and lines in display
        units. Traced in Å, as velocity_lines.py does, then moved to display units."""
        lo = np.array([self.xlo, self.ylo, self.zlo])
        to_angstrom = self.voxel_size_real / VOXEL_SIZE
        field = velocity_lines.field_from_arrays(self.frame('v_COM'), self.frame('voxel_type'),
                                                 origin=lo + 0.5 * self.voxel_size_real,
                                                 spacing=self.voxel_size_real)
        lines = velocity_lines.streamlines(field, lo + np.asarray(seeds) * to_angstrom,
                                           min_speed_kms=velocity_lines.DEFAULT_MIN_SPEED_KMS,
                                           direction=velocity_lines.DEFAULT_DIRECTION)
        if lines.n_points:
            lines.points = (lines.points - lo) / to_angstrom
        return lines

    def _compute_mask(self):
        vtype = self.frame('voxel_type')
        mask = vtype == 0
        if self.voxel_type_filter is not None:
            mask |= (vtype != self.voxel_type_filter)
        if self.slice_enabled:
            lo = self.slice_center - self.slice_thickness
            hi = self.slice_center + self.slice_thickness
            if self.slice_axis == 'xy':
                iz = np.arange(self.nz)
                mask |= ((iz < lo) | (iz > hi))[np.newaxis, np.newaxis, :]
            elif self.slice_axis == 'xz':
                iy = np.arange(self.ny)
                mask |= ((iy < lo) | (iy > hi))[np.newaxis, :, np.newaxis]
            elif self.slice_axis == 'yz':
                ix = np.arange(self.nx)
                mask |= ((ix < lo) | (ix > hi))[:, np.newaxis, np.newaxis]
        return mask

    @property
    def slice_axis_size(self):
        return {'xy': self.nz, 'xz': self.ny, 'yz': self.nx}[self.slice_axis]

    def _to_scalar(self, prop, arr):
        if prop == 'v_COM':
            return np.linalg.norm(arr, axis=-1)
        return arr

    def _normalize_density(self, arr):
        lo, hi = self.display_ranges['density']
        denom  = (hi - lo) if hi != lo else 1.0
        return np.clip((arr - lo) / denom, 0.0, 1.0)

    def build_mesh(self, pv, crater_colors=False):
        """PyVista PolyData of the visible voxels: (mesh, lo, hi, is_categorical)."""
        t    = self.current_timestep
        prop = self.current_property

        use_categorical = (crater_colors and self.voxel_type_filter == 2
                           and self.si_surface_mask is not None)
        if use_categorical:
            surf_mask = np.asarray(self.si_surface_mask[t])
            crat_mask = np.asarray(self.si_crater_mask[t]) if self.si_crater_mask is not None else None
            color_arr = np.zeros((self.nx, self.ny, self.nz), dtype=np.float32)
            color_arr[surf_mask == 1] = 1.0
            if crat_mask is not None:
                color_arr[(surf_mask == 1) & (crat_mask == 1)] = 2.0
            nan_mask_color = np.zeros((self.nx, self.ny, self.nz), dtype=bool)
            lo, hi = 0.0, 2.0
        else:
            color_arr      = self._to_scalar(prop, self.frame(prop).astype(np.float32))
            nan_mask_color = np.isnan(color_arr)
            lo, hi         = self.display_ranges[prop]

        density_arr = self._normalize_density(self.frame('density').astype(np.float32))
        visible = ~(self._compute_mask() | nan_mask_color | np.isnan(density_arr))

        vox_idx = np.argwhere(visible)
        N = len(vox_idx)
        if N == 0:
            return pv.PolyData(), lo, hi, use_categorical

        half    = VOXEL_SIZE * (1.0 - VOXEL_GAP) / 2.0
        centers = (vox_idx + 0.5) * VOXEL_SIZE
        points = (centers[:, np.newaxis, :] + _CORNERS[np.newaxis, :, :] * (half * 2)).reshape(-1, 3)

        base  = np.arange(N, dtype=np.int32) * 8
        quads = (base[:, np.newaxis, np.newaxis] + _FACES[np.newaxis, :, :]).reshape(-1, 4)
        faces_flat = np.empty(N * 6 * 5, dtype=np.int32)
        faces_flat[0::5] = 4
        faces_flat[1::5] = quads[:, 0]
        faces_flat[2::5] = quads[:, 1]
        faces_flat[3::5] = quads[:, 2]
        faces_flat[4::5] = quads[:, 3]

        mesh = pv.PolyData(points.astype(np.float32), faces_flat)
        ci, cj, ck = vox_idx[:, 0], vox_idx[:, 1], vox_idx[:, 2]
        mesh.cell_data['scalars'] = np.repeat(color_arr[ci, cj, ck], 6)
        mesh.cell_data['alpha']   = np.clip(0.1 + 0.9 * np.repeat(density_arr[ci, cj, ck], 6), 0.0, 1.0)
        return mesh, lo, hi, use_categorical


# -----------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('trajectory_h5', help="trajectory.h5 written by merge_h5.py")
    args = p.parse_args(argv)

    import pyvista as pv

    h5 = h5py.File(args.trajectory_h5, 'r')
    properties = [prop for prop in PROPERTIES if prop in h5]
    info_props = properties + [prop for prop in INFO_EXTRA_PROPERTIES if prop in h5]
    grid = VoxelGrid(h5, properties)

    pl = pv.Plotter(window_size=(1000, 800))
    pl.set_background('white')
    pl.enable_parallel_projection()

    mesh, lo, hi, _ = grid.build_mesh(pv)
    actor = [pl.add_mesh(mesh, scalars='scalars', clim=[lo, hi], cmap='coolwarm',
                         show_scalar_bar=False, opacity='alpha')]

    sbar = pl.add_scalar_bar(title=grid.current_property, n_labels=5, vertical=True,
                             position_x=0.88, position_y=0.1, width=0.05, height=0.8,
                             label_font_size=14, title_font_size=16, color='black')
    pl.show_bounds(color='black', xtitle='X', ytitle='Y', ztitle='Z')

    # face the XZ plane: camera at -Y looking +Y, Z up, so +X points right
    _cx = grid.nx * VOXEL_SIZE / 2.0
    _cy = grid.ny * VOXEL_SIZE / 2.0
    _cz = grid.nz * VOXEL_SIZE / 2.0
    pl.camera.focal_point = (_cx, _cy, _cz)
    pl.camera.position    = (_cx, _cy - max(grid.nx, grid.nz) * VOXEL_SIZE * 3.0, _cz)
    pl.camera.up          = (0.0, 0.0, 1.0)

    # state
    current_timestep  = [0]
    current_prop_idx  = [0]
    voxel_type_filter = [None]
    active_voxel_type = [1]
    playing           = [False]
    play_speed_idx    = [0]
    jump_buffer       = ['']
    timer_id          = [None]
    help_visible      = [True]

    density_opacity    = [True]
    show_mesh          = [True]
    show_surface_plane = [False]
    show_sphere_cap    = [False]
    crater_color_mode  = [False]
    show_velocity_vecs = [False]
    velocity_scale     = [1.0]
    show_streamlines   = [False]

    selected_voxel = [None]

    surface_plane_actor = [None]
    sphere_cap_actor    = [None]
    velocity_actor      = [None]
    streamline_actor    = [None]

    def _info_text():
        speed_ms = PLAY_SPEEDS_MS[play_speed_idx[0]]
        play_str = f"[PLAYING {speed_ms}ms/frame]" if playing[0] else "[paused]"
        jump_str = f"  Jump: {jump_buffer[0]}_" if jump_buffer[0] else ''
        smooth_str = "  [smoothed]" if grid.frames.smoothed else ""
        return (f"Property : {grid.current_property}{smooth_str}\n"
                f"Timestep : {grid.current_timestep} / {grid.ntimesteps - 1}  {play_str}{jump_str}")

    def _voxel_info_text():
        if selected_voxel[0] is None:
            return ""
        ix, iy, iz = selected_voxel[0]
        if not (0 <= ix < grid.nx and 0 <= iy < grid.ny and 0 <= iz < grid.nz):
            return ""
        lines = [f"Voxel ({ix}, {iy}, {iz})"]
        for prop in info_props:
            val = grid.frame(prop)[ix, iy, iz]
            if prop == 'v_COM':
                vx, vy, vz = (float(v) for v in val)
                lines.append(f"v_COM: ({vx:.2f}, {vy:.2f}, {vz:.2f})  |v|={float(np.linalg.norm(val)):.2f}")
            elif prop == 'voxel_type':
                lines.append(f"voxel_type: {int(val)}")
            else:
                lines.append(f"{prop}: {float(val):.4g}")
        return "\n".join(lines)

    info_actor = pl.add_text(_info_text(), position='upper_left', font_size=12, color='black')
    help_actor = pl.add_text(KEY_HELP, position='lower_left', font_size=10, color='black')
    voxel_info_actor = pl.add_text(_voxel_info_text(), position='upper_right', font_size=11, color='black')

    def _render():
        pl.render()
        pl.update()

    def _reference_x(t, allow_median):
        if grid.crater_reference_x is not None:
            val = float(grid.crater_reference_x[t])
            if not np.isnan(val):
                return val
        if allow_median and grid.si_surface is not None:
            val = float(np.nanmedian(grid.si_surface[t]))
            if not np.isnan(val):
                return val
        return None

    def _update_surface_plane():
        if surface_plane_actor[0] is not None:
            pl.remove_actor(surface_plane_actor[0])
            surface_plane_actor[0] = None
        if not show_surface_plane[0]:
            return
        ref_x_real = _reference_x(grid.current_timestep, allow_median=True)
        if ref_x_real is None:
            return
        plane = pv.Plane(center=(grid.x_angstrom_to_display(ref_x_real),
                                 grid.ny * VOXEL_SIZE / 2.0, grid.nz * VOXEL_SIZE / 2.0),
                         direction=(1, 0, 0),
                         i_size=grid.ny * VOXEL_SIZE * 1.5, j_size=grid.nz * VOXEL_SIZE * 1.5)
        surface_plane_actor[0] = pl.add_mesh(plane, color='lightgray', opacity=0.4,
                                             show_scalar_bar=False, pickable=False)

    def _update_sphere_cap():
        if sphere_cap_actor[0] is not None:
            pl.remove_actor(sphere_cap_actor[0])
            sphere_cap_actor[0] = None
        if not show_sphere_cap[0]:
            return
        if grid.crater_sphere_center is None or grid.crater_sphere_radius is None:
            return
        t = grid.current_timestep
        center = np.asarray(grid.crater_sphere_center[t])
        radius = float(grid.crater_sphere_radius[t])
        if np.any(np.isnan(center)) or np.isnan(radius):
            return
        ref_x_real = _reference_x(t, allow_median=False)
        if ref_x_real is None:
            return
        cx_d, cy_d, cz_d = grid.angstrom_to_display(*(float(c) for c in center))
        sphere = pv.Sphere(radius=grid.radius_to_display(radius), center=(cx_d, cy_d, cz_d),
                           theta_resolution=60, phi_resolution=60)
        cap = sphere.clip(normal=(1, 0, 0), origin=(grid.x_angstrom_to_display(ref_x_real), cy_d, cz_d),
                          invert=True)
        if cap.n_points > 0:
            sphere_cap_actor[0] = pl.add_mesh(cap, color='coral', opacity=0.5,
                                              show_scalar_bar=False, pickable=False)

    def _update_velocity_vectors():
        if velocity_actor[0] is not None:
            pl.remove_actor(velocity_actor[0])
            velocity_actor[0] = None
        if not show_velocity_vecs[0]:
            return
        vox_idx = np.argwhere(~grid._compute_mask())
        if len(vox_idx) == 0:
            return
        ci, cj, ck = vox_idx[:, 0], vox_idx[:, 1], vox_idx[:, 2]
        v_com = grid.frame('v_COM')[ci, cj, ck]
        valid_v = ~np.any(np.isnan(v_com), axis=1)
        if not valid_v.any():
            return
        centers = ((vox_idx[valid_v] + 0.5) * VOXEL_SIZE).astype(np.float32)
        v_com   = v_com[valid_v].astype(np.float32)
        magnitudes = np.linalg.norm(v_com, axis=1).astype(np.float32)
        mag_min, mag_max = magnitudes.min(), magnitudes.max()
        if mag_max > mag_min:
            t_norm = (magnitudes - mag_min) / (mag_max - mag_min)
        else:
            t_norm = np.full_like(magnitudes, 0.5)
        arrow_lengths = (ARROW_LENGTH_MIN + t_norm * (ARROW_LENGTH_MAX - ARROW_LENGTH_MIN)).astype(np.float32)
        points = pv.PolyData(centers)
        points['vectors']      = v_com
        points['arrow_length'] = arrow_lengths
        points['magnitude']    = magnitudes
        arrows = points.glyph(orient='vectors', scale='arrow_length', factor=velocity_scale[0])
        velocity_actor[0] = pl.add_mesh(arrows, scalars='magnitude', cmap='coolwarm',
                                        show_scalar_bar=False, pickable=False)

    def _update_streamlines():
        if streamline_actor[0] is not None:
            pl.remove_actor(streamline_actor[0])
            streamline_actor[0] = None
        if not show_streamlines[0]:
            return
        seeds = grid.streamline_seeds(selected_voxel[0])
        if len(seeds) == 0:
            print("Streamlines: no bubble at frame 0 and no picked voxel to seed from")
            return
        lines = grid.streamlines(seeds)
        if lines.n_points == 0:
            return
        streamline_actor[0] = pl.add_mesh(lines, scalars='speed_kms', cmap='turbo',
                                          render_lines_as_tubes=True, line_width=3,
                                          show_scalar_bar=False, pickable=False)

    def refresh():
        mesh, lo, hi, is_cat = grid.build_mesh(pv, crater_colors=crater_color_mode[0])
        pl.remove_actor(actor[0])
        opacity = 'alpha' if density_opacity[0] else 1.0
        if is_cat:
            actor[0] = pl.add_mesh(mesh, scalars='scalars', clim=[0, 2],
                                   cmap=['steelblue', 'orange', 'red'], n_colors=3,
                                   show_scalar_bar=False, opacity=opacity)
        else:
            actor[0] = pl.add_mesh(mesh, scalars='scalars', clim=[lo, hi], cmap='coolwarm',
                                   show_scalar_bar=False, opacity=opacity)
            sbar.SetTitle(grid.current_property)
            sbar.GetLookupTable().SetTableRange(lo, hi)
        actor[0].SetVisibility(show_mesh[0])
        _update_surface_plane()
        _update_sphere_cap()
        _update_velocity_vectors()
        _update_streamlines()
        info_actor.SetText(2, _info_text())
        voxel_info_actor.SetText(3, _voxel_info_text())
        _render()

    def _set_timestep(t):
        current_timestep[0] = max(0, min(t, grid.ntimesteps - 1))
        grid.current_timestep = current_timestep[0]

    vtk_iren = pl.iren.interactor

    def _on_timer(obj, event):
        if playing[0]:
            if current_timestep[0] >= grid.ntimesteps - 1:
                _stop_playback()
                return
            _set_timestep(current_timestep[0] + 1)
            refresh()

    vtk_iren.AddObserver('TimerEvent', _on_timer)

    def _start_playback():
        playing[0] = True
        timer_id[0] = vtk_iren.CreateRepeatingTimer(PLAY_SPEEDS_MS[play_speed_idx[0]])

    def _stop_playback():
        playing[0] = False
        if timer_id[0] is not None:
            vtk_iren.DestroyTimer(timer_id[0])
            timer_id[0] = None
        info_actor.SetText(2, _info_text())
        _render()

    def _restart_timer_if_playing():
        if playing[0]:
            _stop_playback()
            _start_playback()

    def _show_info():
        info_actor.SetText(2, _info_text())
        _render()

    def next_frame():
        _stop_playback(); _set_timestep(current_timestep[0] + 1); refresh()

    def prev_frame():
        _stop_playback(); _set_timestep(current_timestep[0] - 1); refresh()

    def toggle_play():
        if playing[0]:
            _stop_playback()
        else:
            _start_playback()
        _show_info()

    def faster():
        play_speed_idx[0] = min(play_speed_idx[0] + 1, len(PLAY_SPEEDS_MS) - 1)
        print(f"Playback speed: {PLAY_SPEEDS_MS[play_speed_idx[0]]} ms/frame")
        _restart_timer_if_playing(); _show_info()

    def slower():
        play_speed_idx[0] = max(play_speed_idx[0] - 1, 0)
        print(f"Playback speed: {PLAY_SPEEDS_MS[play_speed_idx[0]]} ms/frame")
        _restart_timer_if_playing(); _show_info()

    def _digit(d):
        def _cb():
            jump_buffer[0] += str(d)
            _show_info()
        return _cb

    def confirm_jump():
        if jump_buffer[0]:
            t = int(jump_buffer[0])
            jump_buffer[0] = ''
            _stop_playback(); _set_timestep(t); refresh()
        else:
            _show_info()

    def cancel_jump():
        jump_buffer[0] = ''
        _show_info()

    def next_prop():
        current_prop_idx[0] = (current_prop_idx[0] + 1) % len(properties)
        grid.current_property = properties[current_prop_idx[0]]
        refresh()

    def prev_prop():
        current_prop_idx[0] = (current_prop_idx[0] - 1) % len(properties)
        grid.current_property = properties[current_prop_idx[0]]
        refresh()

    def toggle_smoothing():
        grid.frames.smoothed = not grid.frames.smoothed
        refresh()

    def toggle_voxel_filter():
        voxel_type_filter[0] = active_voxel_type[0] if voxel_type_filter[0] is None else None
        grid.voxel_type_filter = voxel_type_filter[0]
        refresh()

    def _change_voxel_type(step):
        active_voxel_type[0] += step
        if voxel_type_filter[0] is not None:
            voxel_type_filter[0] = active_voxel_type[0]
            grid.voxel_type_filter = voxel_type_filter[0]
            refresh()

    def toggle_slice():
        grid.slice_enabled = not grid.slice_enabled
        if grid.slice_enabled:
            grid.slice_center = grid.slice_axis_size // 2
        refresh()

    def _slice_axis(axis, n):
        grid.slice_axis = axis
        grid.slice_center = n // 2
        refresh()

    def slice_forward():
        grid.slice_center = min(grid.slice_center + 1, grid.slice_axis_size - 1); refresh()

    def slice_backward():
        grid.slice_center = max(grid.slice_center - 1, 0); refresh()

    def slice_thicker():
        grid.slice_thickness += 1; refresh()

    def slice_thinner():
        grid.slice_thickness = max(0, grid.slice_thickness - 1); refresh()

    def toggle_density_opacity():
        density_opacity[0] = not density_opacity[0]
        refresh()

    def toggle_mesh():
        show_mesh[0] = not show_mesh[0]
        actor[0].SetVisibility(show_mesh[0])
        _render()

    def toggle_surface_plane():
        show_surface_plane[0] = not show_surface_plane[0]
        _update_surface_plane(); _render()

    def toggle_sphere_cap():
        show_sphere_cap[0] = not show_sphere_cap[0]
        _update_sphere_cap(); _render()

    def toggle_crater_colors():
        crater_color_mode[0] = not crater_color_mode[0]
        refresh()

    def toggle_velocity_vectors():
        show_velocity_vecs[0] = not show_velocity_vecs[0]
        _update_velocity_vectors(); _render()

    def toggle_streamlines():
        show_streamlines[0] = not show_streamlines[0]
        _update_streamlines(); _render()

    def _scale_velocity(factor):
        velocity_scale[0] *= factor
        print(f"Velocity arrow scale: {velocity_scale[0]:.3f}")
        if show_velocity_vecs[0]:
            _update_velocity_vectors(); _render()

    def toggle_help():
        help_visible[0] = not help_visible[0]
        help_actor.SetVisibility(help_visible[0])
        _render()

    def _set_camera_view(axis):
        cx = grid.nx * VOXEL_SIZE / 2.0
        cy = grid.ny * VOXEL_SIZE / 2.0
        cz = grid.nz * VOXEL_SIZE / 2.0
        dist = max(grid.nx, grid.ny, grid.nz) * VOXEL_SIZE * 3.0
        offsets = {'+x': (-dist, 0, 0), '-x': (dist, 0, 0), '+y': (0, -dist, 0),
                   '-y': (0, dist, 0), '+z': (0, 0, -dist), '-z': (0, 0, dist)}
        ups = {'+x': (0, 0, 1), '-x': (0, 0, 1), '+y': (0, 0, 1), '-y': (0, 0, 1),
               '+z': (0, 1, 0), '-z': (0, 1, 0)}
        ox, oy, oz = offsets[axis]
        pl.camera.focal_point = (cx, cy, cz)
        pl.camera.position    = (cx + ox, cy + oy, cz + oz)
        pl.camera.up          = ups[axis]
        _render()

    def _on_pick_point(point):
        if point is None:
            return
        ix, iy, iz = (int(point[k] // VOXEL_SIZE) for k in range(3))
        if not (0 <= ix < grid.nx and 0 <= iy < grid.ny and 0 <= iz < grid.nz):
            return
        selected_voxel[0] = (ix, iy, iz)
        voxel_info_actor.SetText(3, _voxel_info_text())
        if show_streamlines[0]:
            _update_streamlines()
        _render()

    def clear_voxel_selection():
        selected_voxel[0] = None
        voxel_info_actor.SetText(3, "")
        if show_streamlines[0]:
            _update_streamlines()
        _render()

    keys = {
        'Right': next_frame, 'Left': prev_frame, 'Up': next_prop, 'Down': prev_prop,
        'space': toggle_play, 'f': faster, 'g': slower, 'Return': confirm_jump,
        'Escape': cancel_jump, 'b': toggle_smoothing,
        't': toggle_voxel_filter, 'bracketright': lambda: _change_voxel_type(+1),
        'bracketleft': lambda: _change_voxel_type(-1),
        'k': toggle_slice, 'w': lambda: None,
        'x': lambda: _slice_axis('yz', grid.nx), 'y': lambda: _slice_axis('xz', grid.ny),
        'z': lambda: _slice_axis('xy', grid.nz),
        'period': slice_forward, 'comma': slice_backward,
        'equal': slice_thicker, 'minus': slice_thinner,
        'a': toggle_density_opacity, 'm': toggle_mesh, 'p': toggle_surface_plane,
        's': toggle_sphere_cap, 'c': toggle_crater_colors, 'v': toggle_velocity_vectors,
        'l': toggle_streamlines,
        'less': lambda: _scale_velocity(0.5), 'greater': lambda: _scale_velocity(2.0),
        'h': toggle_help, 'i': clear_voxel_selection,
        'F1': lambda: _set_camera_view('+x'), 'F2': lambda: _set_camera_view('-x'),
        'F3': lambda: _set_camera_view('+y'), 'F4': lambda: _set_camera_view('-y'),
        'F5': lambda: _set_camera_view('+z'), 'F6': lambda: _set_camera_view('-z'),
    }
    for _d in range(10):
        keys[str(_d)] = _digit(_d)
    for key, cb in keys.items():
        pl.add_key_event(key, cb)

    # use_picker=False avoids passing (point, picker) to the callback (would raise TypeError)
    pl.enable_point_picking(callback=_on_pick_point, use_picker=False,
                            show_message=False, left_clicking=True)
    pl.show()
    h5.close()


if __name__ == '__main__':
    main()
