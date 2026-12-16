# Streamlines of the voxel `v_COM` at chosen frames of a bubble collapse

**State:** approved

## Goal

Figures of a bubble collapse at key frames in the style of the water-nanojet figure in Shekhar et al.: streamlines of
the water velocity, coloured by speed, over a translucent cut through the bubble axis coloured by density or pressure.
Two ways to get them:

- the viewer `shock_vis_pyvista.py` shows them on the frame it is showing, with a key;
- a script renders PNGs of chosen frames without a window, so it runs on CARC.

They come from the `v_COM` already saved, so they work on 0328 with no new run and no new merge. The input is either
`trajectory.h5` or the per-frame `output_<step>.h5` files themselves (17 MB each in 0328), so a few key frames can be
copied off the cluster and drawn on a laptop. At the frames chosen, the streamlines are assumed to exist, that is, there is flow where the seeds are. Nothing
is traced through time.

## Scope

- `analysis/shock/velocity_lines.py` (new: the field, the seeds and the streamlines of one frame)
- `analysis/shock/test_velocity_lines.py` (new)
- `analysis/shock/render_velocity_lines.py` (new: off-screen PNGs of chosen frames)
- `analysis/shock/test_render_velocity_lines.py` (new)
- `analysis/shock/shock_vis_pyvista.py`
- `analysis/shock/README.md`

## Approach

### 1. `velocity_lines.py`

- **Frames.** `open_frames(paths)` takes one `trajectory.h5` or any number of `output_<step>.h5`, and gives the
  frames by MD step, with the grid attributes (`xlo`, `ylo`, `zlo`, `voxel_size`, `nx`, `ny`, `nz`) checked equal
  across files. Frames are chosen by step (`--steps 20000,30000`), not by index.
- **Field.** `frame_field(frame, box=None, smooth=False)` reads one frame's `v_COM`, limited to a sub-box (`box`, in
  Å, default the whole grid). It returns a `pyvista.ImageData` with the velocity as point data at the voxel centres:
  the origin is `lo + voxel_size/2` and the spacing is `voxel_size`.
  - Empty voxels (NaN) get velocity 0. VTK's streamline filter stops a line where the speed falls below
    `terminal_speed`, so lines end at the bubble wall or the piston gap and never cross them.
  - `smooth=True` first applies the viewer's 7³ NaN-aware mean (`smooth_for_display`, imported, not copied).
- **Seeds.** By default they sit on the wall of the bubble as it was at frame 0 (the owner's choice):
  - The cavity at step 0 (the first frame of `trajectory.h5`, or `output_0.h5` beside the per-frame files, or
    `--cavity-frame FILE`) is the largest connected group of empty voxels (`voxel_type` 0) that touches neither x face.
    The gap behind the piston touches one.
  - Its centre is the centroid, and its radius R = (3V/4π)^⅓.
  - **On the wall:** a ray from the centroid in each of `--n-seeds` directions (default 400, a Fibonacci lattice)
    stops where the trilinear interpolation of the cavity's mask crosses ½. That is the surface the lines end on.
    The seed is then moved `--seed-offset` Å (default 1) further out, into the water. The first crossing is taken,
    so a folded wall gives its innermost layer. The same seeds are used for every frame drawn.
  - **A cap, by default (the owner's choice):** `--seed-cap θ` spreads the ray directions over the cap within θ
    of `--cap-axis` (default +x, the side the shock and the jet come from; default θ 45°). All `--n-seeds` are
    placed on the cap as a Fibonacci lattice: cos of the angle is uniform, Archimedes again. The lines from a cap
    form a round bundle about the axis, a cylinder into the jet, instead of a sheet. `--seed-cap 180` is the
    whole sphere, and the viewer uses the same cap.
  - `--seed-band W` keeps only the seeds within W Å of the plane through the axis. It applies to the whole sphere,
    so it needs `--seed-cap 180`.
  - Overrides: `--bubble-center x y z` and `--bubble-radius R` put the seeds on that sphere instead, at
    R + `--seed-offset` Å.
  - Other seeds: a plane (`--seed-plane x`), or a text file of points.
- **Streamlines.** `streamlines(field, seeds, max_length)` calls pyvista's `streamlines_from_source`, integrating both
  ways from each seed with RK4-5. The step is at most a quarter voxel and the length at most `--max-length` (default
  the box diagonal). Speed is stored on the line points in km/s (1 Å/ps = 0.1 km/s).
- **Direction.** Lines are traced forward from each seed, with the flow, by default (the owner's choice), so they
  start on the bubble surface. Traced backward, they would run upstream to the mirror wall. `--direction` takes
  `forward`, `backward` or `both`, and the viewer traces forward.
- **Minimum speed.** A line ends where its speed falls below `--min-speed`, cut at the interpolated crossing as at the
  wall. The default is 0.75 km/s, the owner's choice, to drop the lines that only follow voxel noise in still water. A
  seed slower than that gives no line. The viewer uses the same value.
- **CLI.** `velocity_lines.py trajectory.h5 --steps 20000,30000,40000 --out lines/` writes one `.vtp` per frame, which
  ParaView or OVITO can also open.

### 2. `render_velocity_lines.py`

- **Off-screen pyvista** (`pv.OFF_SCREEN`), so it runs on CARC without a display.
- **The image:** the streamlines as tubes coloured by speed, and the voxels within ±1 voxel of the plane through the
  axis coloured by `density` (default) or `--cut-property`, at opacity 0.5.
- **Text:** the time in ps (`timestep` × `--timestep-size`, as in `plot_trajectory.py`), the colour bars, and
  `--label TEXT` if given.
- **Output:** one PNG per step in `--steps`. `--view` takes a stored camera, so the frames of a series match.
- **The default camera is at an angle:** it starts at the view facing the x-z plane from −y, then turns by `--azimuth`
  about z (default 25°) and is raised by `--elevation` (default 15°), so the cut and the 3D lines both read.

### 3. Viewer

- **Key `l`:** toggles streamlines on the current frame, with the seeds above. They are recomputed when the frame
  changes.
- **Picking:** a picked voxel (picking already exists) adds a small sphere of seeds around it.
- **The arrows (`v`)** stay as they are.

### Rejected

- **Pathlines through the frames:** not needed for chosen frames, and they would mean writing an integrator with time
  interpolation.
- **Our own integrator:** VTK's is standard. The tests check it, and the zero-velocity convention, against analytic
  answers and SciPy.
- **LIC textures on the cut:** they show a plane only, not the 3D lines.

### Decisions for the owner

- **The cut is coloured by density.** The figure's yellow/cyan/blue reads as piston / shocked water / ambient water;
  `pressure` is one flag away.
- **Default seeds** on a 45° cap of the initial bubble's sphere, facing +x.
- **It lives in `analysis/shock/`** beside the viewer and its data, not in `visualization/` (OVITO, per atom).

## Verification

### Known answer

- **Uniform flow:** a straight line along v, ending at the box face.
- **Solid-body rotation** v = Ω × (r − c), voxelised: the streamline from a seed at radius ρ stays on its circle, in the
  plane normal to Ω.
- **A linear field** v = A·r + b: the line matches the analytic solution x(s), since trilinear interpolation is exact
  on it.
- **An empty spherical region** (NaN v) in a uniform flow: lines that hit it end on its surface, within one voxel, and
  none has a point inside.
- **Cavity detection:** a sphere of radius 15 voxels carved in water, with an empty slab at the top x face: the centre
  and R are recovered, and the slab is ignored.
- **Units and placement:** the colour scalar of a 50 Å/ps uniform flow is 5.0 km/s. A seed at a known Å position maps
  to the right voxel for a grid with xlo = −37 Å.
- **Cap seeds:** every seed is at R and within θ of the axis, and the cap is evenly covered (the mean direction is
  the axis, and half the seeds lie within the angle that halves the cap's area). θ = 180° is the whole sphere. In
  a uniform flow along −x, a cap on +x gives straight lines, each at its seed's distance ρ ≤ R sin θ from the
  axis, so the bundle is a cylinder of radius R sin θ.
- **Wall seeds:**
  - A spherical cavity of radius 50 Å, centred on a voxel centre: the ray along +x leaves it midway between the
    last empty centre (+40 Å) and the first water centre (+50 Å), at +45 Å, plus the offset.
  - Every ray stops at a point where the mask's independent trilinear interpolation is ½.
  - The piston gap is not a wall, and a centre outside its cavity is refused.
  - On a cubic cavity, the ray along +x stops on the face.
- **Direction:** in a uniform flow, forward gives one line per seed, starting at the seed and going along v;
  backward gives one going against v; both gives the two.
- **Minimum speed:** in vx = 0.1·x Å/ps, a line traced toward smaller x ends at x = 75 Å, where the speed is
  0.75 km/s. A seed slower than the minimum gives no line.
- **Camera:** at azimuth 0 and elevation 0 it is the x-z view. At (25°, 15°), the direction from the focal point
  has those angles.

### Invariants

- **Translation:** lines do not change when the field is cut to a sub-box that still contains them.
- **Linearity:** scaling v by a constant leaves the line shapes unchanged.
- **Seed order:** reversing the order of the seeds gives the same set of lines.

### Independent implementation

`scipy.integrate.solve_ivp` (RK45, rtol 1e-9) on a trilinear interpolant of the same voxel field, written in the
test, gives the same lines for the rotation and linear fields.

### Reading real data

All comparisons above are on generated data. Real voxel files are used only to check they are read correctly:
`test_real_frames_are_read_correctly` runs when `SHOCK_REAL_VOXELS` names a folder of 0328's `output_<step>.h5`
(on CARC, `/scratch2/lkyamamo/bubble_collapse_20261120/runs/0328/run/voxel_output`) and is skipped otherwise, as in CI.
It checks:

- the field's origin, spacing and dimensions against the file's attributes (0328: 104 × 60 × 60, 10 Å,
  xlo = −1.06 Å);
- `v_COM` at sampled voxels equals the h5 value at that voxel's centre, and is 0 exactly where `voxel_type` is 0;
- the frames come back ordered by step, whatever the order of the paths;
- the cavity found at step 0 is the bubble: centre near (698, 300, 300) Å and R near 144 Å, measured once by hand
  from `output_0.h5` (12,454 empty voxels, x 55–83, y and z 15–43);
- one streamline from a seed in the water has finite points, all inside the box.

### Regression

- **Pinned lines:** the lines of a fixed set of seeds in a small synthetic collapse field (a radial inflow into a
  cavity, with a jet on the axis), pinned by their rounded endpoints. A change means the field building or the filter
  settings changed.
- **The render:** `render_velocity_lines.py` runs off-screen on that case and writes a non-empty PNG of the requested
  size. No pixels are compared, because they change with VTK versions.

### Tolerances and sources

- **The `solve_ivp` comparison and the linear field:** 0.1 Å. This is RK4-5 at a quarter-voxel step on a 10 Å grid.
- **The rotation circle:** 0.5 Å, with the radius within 1 % over one turn.
- **End at an empty region, cavity centre:** half a voxel to one voxel, because the surface is voxelised.
- **Source:** Shekhar, Nomura, Kalia, Nakano, Vashishta, Phys. Rev. Lett. 111, 184503 (2013), for the look (the
  figure number is to be confirmed).

### Slow checks

n/a. A frame of 0328 is 104 × 60 × 60 = 3.7 × 10⁵ voxels, so the streamlines of 400 seeds take seconds. The real-data
test above runs on it.

### Done when

- All tests above pass.
- Streamline PNGs of at least three key frames of 0328's `trajectory.h5` have been rendered on CARC.
- The viewer's `l` works on that file.
- The README's table lists both scripts, and its `## Verification` lists every test above with method, check and
  tolerance.

## Out of scope

- Pathlines through time, and movies.
- New per-voxel data. `v_COM` at 10 Å is all the lines use.
- Vorticity, which `plans/shock-collapse-metrics.md` adds to the viewer. If both change `shock_vis_pyvista.py`,
  whichever lands second rebases.
