# Shock voxel analysis

Per-voxel properties of a bubble-collapse run (density, temperature, pressure, speeds, species, the silica
surface), saved by the LAMMPS run itself, then merged into one file with the jet tip tracked across frames and the
crater geometry. No trajectory has to be kept. Trajectories already on disk are read by `from_trajectory/`, which
makes the same files.

| File | What it is |
|---|---|
| `insitu_voxels.py` | Called by LAMMPS on every rank, every N steps: the atoms in memory → `output_<step>.h5`. |
| `voxel_sums.py` | The per-voxel sums over atoms, and the constants (voxel size, rod, cutoffs). numpy only: every rank loads it. |
| `voxel_frame.py` | The sums of a frame → its h5: raw per-voxel values, the Si surface, and the rod's hydronium counts and water density. |
| `merge_h5.py`, `merge_h5.slurm` | Per-frame h5 files → `trajectory.h5`: the jet tip in every frame (`finalize_jet_tip`), then the crater reference, depth map and sphere fit. |
| `shock_vis_pyvista.py` | Interactive 3D viewer of `trajectory.h5`, one frame in memory at a time. Display-only smoothing (`b`); streamlines of the frame shown (`l`). |
| `velocity_lines.py` | Streamlines of `v_COM` at the steps named, from `trajectory.h5` or `output_<step>.h5` → `.vtp` per step. Seeds on the step-0 bubble's wall, over its upstream cap. |
| `render_velocity_lines.py` | Off-screen PNG per step named: the streamlines coloured by speed over a translucent cut through the bubble's axis. |
| `plot_trajectory.py` | Jet tip, hydronium and crater plots vs time from `trajectory.h5`. |
| `from_trajectory/` | The same analysis of a LAMMPS dump already on disk. |
| `etc/` | Design notes and a hand-driven notebook. |

## Saving voxels during a run

Needs a LAMMPS with the PYTHON package: `lmp_mpi_phonon_2019_20261202_mod` on CARC. The box must be orthogonal,
`units metal`, types 1 Si, 2 O, 3 H.

1. In the input script, after the other fixes and before the main `run` (here a frame every 1000 steps):

   ```
   run     0
   python  save_voxels input 1 SELF format p file ${UTIL}/analysis/shock/insitu_voxels.py
   python  save_voxels invoke          # the starting frame, which the fix skips
   fix     vox all python/invoke 1000 end_of_step save_voxels
   ```

2. In the job script, after `module load usc fftw` (`Y_CENTER`, `Z_CENTER`: the bubble's axis, Å):

   ```
   V=/path/to/struc_analysis                       # venv for Python 3.11 with numpy, scipy, h5py, mpi4py
   export PYTHONPATH=$V/lib/python3.11/site-packages OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
   export Y_CENTER=300 Z_CENTER=300 OUTPUT_DIR=voxel_output
   srun --mpi=pmix_v5 lmp_mpi_phonon_2019_20261202_mod -var UTIL ~/util -in in.run
   ```

3. After the run, merge (in a job, not on the login node), then view and plot:

   ```
   python merge_h5.py voxel_output trajectory.h5 --initial-cutoff 5 --secondary-cutoff 3 \
       --sphere-y-center 300 --sphere-z-center 300 --compressed-density-threshold 1.3
   python shock_vis_pyvista.py trajectory.h5
   python plot_trajectory.py trajectory.h5 --timestep-size 0.0005 --dump-frequency 1000
   ```

- **An error in the analysis stops the run**, because LAMMPS ignores Python errors and would lose frames silently.
  Write periodic restarts. A restarted run overwrites the frames it repeats.
- **Fixed once the run is done:** voxel size, rod position and frame interval. The jet threshold is not: merge again.
- **A frame under its final name is complete:** it is written as `.tmp` first.

## What is computed

Per voxel (raw; empty voxels NaN, `voxel_type` 0):

| Dataset | Definition |
|---|---|
| `density`, `number_density` | Σm / V (g/cm³); N / V (atoms/Å³) |
| `temperature` | Σm\|v − v_COM\|² / ((3N − 3) k_B), NaN for N = 1 |
| `virial_pressure` | Σ(r − r_COM)·f / (3V) over the voxel's atoms, from the total LAMMPS forces (GPa) |
| `pressure` | `virial_pressure` + Σm\|v − v_COM\|² / (3V): thermal kinetic part only (GPa) |
| `flow_pressure` | M\|v_COM\|² / (3V), the bulk-flow (ram) term, reported separately (GPa) |
| `avg_speed`, `avg_O_speed` | mean lab-frame speed of all atoms / of O atoms (Å/ps) |
| `v_COM` | mass-weighted voxel velocity (Å/ps) |
| `voxel_type` | 0 empty, 1 water (no Si), 2 silica |

Per frame: `si_surface` (highest Si x per (y, z) column), `si_surface_mask`, `si_max_x`,
`hydronium_count` (per 10 Å x bin, in the 50 × 50 Å rod on the bubble's axis: O atoms with ≥ 3 H, each H given only to
its nearest O within 1.2 Å), `rod_water_density` (mass of the rod's water atoms per 10 Å x bin / V: H, and O with no Si
within 2.0 Å) and `rod_si_max_x` (the rod's highest Si).

**Jet tip.** Found by `merge_h5.py` in the rod's water density, so changing the threshold only needs the merge to run
again. The jet moves in −x. Each frame is scanned in −x from the top of the box to the rod's highest Si, skipping the
empty bins behind the piston. With a gap (water ≤ 0.3 g/cm³) after the first dense run, the tip is the end of that run:
the bubble's upper wall, still before the shock, then the jet (mode 1). With no gap (the bubble has collapsed), it is
the end of the first run of water above `JET_COMPRESSED_DENSITY_THRESHOLD` (mode 2). The frame that switches from mode 1
to mode 2 reports the previous frame's tip (mode 3). Tracking stops once the tip's bin holds or touches the highest Si
(`jet_tip_x` ≤ `si_max_x` + 1.5 bins): NaN and `jet_collided` from then on. Resolution is ±5 Å.

Choosing `JET_COMPRESSED_DENSITY_THRESHOLD`: read `rod_water_density` in a frame just before the collapse; set the
threshold above the shock-compressed water in the layer below the bubble and below the jet's.

**Limits.**
- `si_surface` is the highest Si in each column, so a structure with Si at the piston face (run 0312's) gives a wrong
  surface, crater and jet-tip stop.
- The voxel pressure has not been compared with LAMMPS's own pressure.

## Streamlines at key frames

Only the steps named are drawn. Per-frame files work, so a few frames can be copied off the cluster:

```
python velocity_lines.py voxel_output/output_{0,30000,40000}.h5 --steps 30000,40000 --out lines/
python render_velocity_lines.py trajectory.h5 --steps 30000,40000 --timestep-size 0.00025 \
    --seed-cap 45 --n-seeds 200 --smooth --out figs/ [--min-speed 0.75] [--azimuth 25 --elevation 15] \
    [--save-view v.json | --view v.json]
```

- **Field:** `v_COM` at the voxel centres, trilinear between them. VTK's RK4-5 tracer, steps of at most a quarter voxel.
- **Walls:** an empty voxel has velocity 0, and a line ends where the interpolated water occupancy crosses ½, so it
  stops on the bubble wall or the piston gap and never crosses either.
- **Seeds:** by default, on the wall of the bubble at step 0, `--seed-offset` (1 Å) outside it, and the same for
  every frame drawn. Rays from the bubble's centre, spread evenly over the cap within 45° (`--seed-cap`) of +x
  (`--cap-axis`, upstream), stop where the trilinear mask of the bubble crosses ½, the surface the lines end on.
  The lines form a round bundle into the jet. On 0328 the seeds sit 140–150 Å from the centre (R 144 Å). On 0328, 30°
  gives a tight cylinder and 60° also wraps the wall flow; `--seed-cap 180` is the whole sphere. The bubble is the
  largest empty region touching neither x face, found in the step-0 frame, or `output_0.h5` beside the inputs.
  - `--seed-band W` (with `--seed-cap 180`) keeps the seeds within W Å of the plane through the axis.
  - Instead: `--bubble-center`/`--bubble-radius` (a sphere at R + `--seed-offset` Å), `--seed-plane X` or
    `--seed-file`.
- **The cut:** the NaN-aware mean of `--cut-property` over the voxels within `--cut-half-width` of the plane
  y = bubble centre.
- **Speeds** are in km/s, in the lab frame.
- **Direction:** lines are traced forward from the seeds, with the flow (`--direction forward`, the default and
  the viewer's), so they start on the bubble surface. `backward` runs upstream to the mirror wall; `both` draws
  the two.
- **Minimum speed:** a line ends where it is slower than `--min-speed` (default 0.75 km/s; 0 for none), cut at the
  crossing. A slower seed gives no line, which drops the lines that only follow voxel noise in still water. The
  viewer uses the same 0.75 km/s.
- **Camera:** the default is the x-z view turned 25° about z toward +x (`--azimuth`) and raised 15°
  (`--elevation`). `--view` overrides it.
- **The renderer** needs an off-screen-capable VTK: the pip wheel's EGL/OSMesa on CARC.

## Verification

`test_velocity_lines.py` tests `velocity_lines.py` and the viewer's streamlines; `test_render_velocity_lines.py`
tests `render_velocity_lines.py`. `test_insitu_voxels.py` tests `insitu_voxels.py` with a stand-in for LAMMPS; `test_merge_h5.py` tests `merge_h5.py`
(and the dump reader followed by the merge); `test_shock_vis_smoothing.py` tests the smoothing in
`shock_vis_pyvista.py`. `voxel_sums.py` and `voxel_frame.py` are tested by
`from_trajectory/test_voxel_analysis.py` (its README). Run from `analysis/`: `python -m pytest -q shock/`.

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_ranks_together_match_the_dump_reader` | independent implementation, invariant | The regression slice split over 1, 2 and 8 pretend ranks (one empty, atoms shuffled, some just past a periodic edge, 64-bit timestep): every dataset and attribute equals `voxel_analysis.py` on the dump | 1e-5 relative (pressures: of the largest value) |
| `test_errors_abort_the_run_and_leave_no_file`, `test_a_write_that_fails_leaves_the_final_name_alone` | known answer | A missing atom, a triclinic box and a disk that fills up mid-write each abort the run; no partial file takes the final name | exact |
| `test_rank_0_on_the_grid_of_a_billion_atoms` (slow) | performance | 10⁷ voxels from 10⁴ ranks: time to add and write < 60 s, peak memory < 6 GB (measured 2 s, 2.9 GB) | — |
| `test_bubble_tip_is_its_upper_wall`, `test_empty_bins_behind_the_piston_are_skipped`, `test_after_collapse_the_tip_is_the_end_of_the_compressed_water` | known answer | `rod_tip` on hand-built rod profiles with xlo = −37 Å: the wall, not the water below the bubble; mode 2 at the end of the compressed run, NaN where gapless but not compressed | exact (bin centres) |
| `test_freeze_reports_the_previous_tip_for_one_frame`, `test_tip_reaching_the_highest_si_stops_tracking` | known answer | `finalize_jet_tip`: one frozen frame (mode 3); NaN and `jet_collided` from the first tip within 1.5 bins of `si_max_x` onward | exact |
| `test_merging_again_with_another_threshold_changes_only_the_jet_tip` | invariant | Two merges of the same frames at thresholds 1.2 and 1.05 g/cm³: only `jet_tip_x` differs | exact |
| `test_crater_fit_recovers_a_carved_spherical_pit` | known answer | A flat surface at 100 Å with a pit carved by R = 30 Å, depth 12 Å: reference 100, R, depth, crater radius 24, centre, crater mask count, timesteps | reference 1e-4 Å; fit half a voxel (5 Å) |
| `test_merge_refuses_frames_on_different_grids` | known answer | Frames with different `nx` are refused | — |
| `test_voxel_frames_merge_into_a_trajectory` | known answer | Two frames through `voxel_analysis.py` then the merge: ordered by timestep, every dataset gains a time axis, jet datasets written | exact |
| `test_uniform_field_is_unchanged_including_the_edges`, `test_a_single_value_spreads_over_the_kernel_box`, `test_nan_voxels_are_skipped_and_isolated_ones_stay_nan`, `test_density_counts_empty_voxels_as_zero`, `test_voxel_type_is_never_smoothed_and_v_com_is_per_component`, `test_frame_source_reads_one_frame_and_toggles_smoothing` | known answer | Display smoothing: a uniform field is kept; a point spreads to 1/343 over 7³; NaN-aware; density next to a void is 4/7 at the boundary (empty = 0), temperature stays 300; voxel type untouched; `FrameSource` reads one frame and smooths on toggle | 1e-8 |

**Streamlines.** Every comparison is on generated voxel files. Real frames are only read.

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_direction_chooses_the_lines_from_each_seed[forward, backward, both]` | known answer | Flow along −x: forward gives one line per seed going −x, backward one going +x, both the two; each starts at its seed; another direction is refused | 1e-8 Å |
| `test_uniform_flow_gives_a_straight_line_to_the_box_face` | known answer | 50 Å/ps along x: both ways straight, ending within one step of the last voxel centre, speed 5.0 km/s | 1e-6 Å off-line; one step (2.5 Å) at the end |
| `test_solid_body_rotation_stays_on_its_circle` | known answer | v = Ω × (r − c), ρ = 80 Å: on the circle, in the plane normal to Ω, one turn in 2πρ | 0.5 Å and 1 % in radius; 0.02 rad |
| `test_linear_field_line_is_the_analytic_parabola` | known answer | v = (u₀, kx, 0) gives y = y₀ + k(x² − x₀²)/2u₀ (trilinear is exact on a linear field) | 0.1 Å |
| `test_lines_end_on_an_empty_sphere_and_never_enter_it` | known answer | R = 50 Å empty sphere in a uniform flow: every point at occupancy ≥ ½ (independent trilinear interpolant), ends on the wall, the on-axis line at 200 Å, midway between the last water centre and the first empty one | 1e-6 occupancy; one voxel; 1e-3 Å |
| `test_seeds_inside_the_cavity_give_no_lines` | known answer | Seeds in the empty region give no line | exact |
| `test_cavity_is_found_and_the_piston_gap_ignored` | known answer | Carved R = 150 Å sphere with an empty slab at the top x face, xlo = −37 Å: centre, R, voxel count | half a voxel; one voxel; exact |
| `test_no_cavity_is_an_error` | known answer | Only the piston gap empty: refused | — |
| `test_seed_positions_in_angstrom_map_to_the_right_voxel` | known answer | vx = 0.1(x + 100) on a grid with xlo = −37 Å: origin, spacing and dimensions, and the speed at a seed equal to 0.01(x + 100) km/s | 1e-5 relative |
| `test_lines_end_at_the_minimum_speed` | known answer | vx = 0.1x Å/ps: traced toward smaller x, the line ends at x = 75 Å (0.75 km/s), its slowest point is 0.75 km/s, a 0.5 km/s seed gives no line, and with no minimum it goes further | 1e-3 Å; 1e-4 km/s |
| `test_cap_seeds_cover_the_cap_evenly[3 axes]` | known answer | θ = 40°, 2000 seeds: all at R and within θ of the axis, mean direction on the axis, half within the angle that halves the cap's area; 180° is the whole sphere | 1e-9; 0.5°; 1 % |
| `test_wall_seeds_on_a_spherical_cavity` | known answer | R = 50 Å cavity centred on a voxel: the +x ray stops at +45 Å (midway between +40 empty and +50 water), +46 with a 1 Å offset; every ray of 300 at mask occupancy ½ (independent interpolant), within half a voxel diagonal of R; default seeds on the 45° cap each give a line | 1e-6 Å; 8.7 Å |
| `test_wall_seeds_on_a_cubic_cavity_meet_the_face_and_round_the_edge` | known answer | Cube cavity, centres 105–195 Å: the +x ray stops on the face at 200 Å; the (1, 1, 0) ray where (1 − f)² = ½, at 197.93 Å | 1e-6 Å |
| `test_wall_seeds_ignore_the_piston_gap_and_need_the_centre_inside` | invariant, known answer | An empty slab at the top x face leaves the seeds unchanged; a centre outside its cavity is refused | exact |
| `test_cap_in_a_uniform_flow_gives_a_cylinder` | known answer | A 45° cap on +x in a flow along −x: seeds within R sin θ of the axis, and every line straight at its seed's distance from the axis | 1e-6 Å |
| `test_sphere_seeds_lie_on_the_sphere_and_in_the_band` | known answer | Seeds on the sphere, evenly spread; all n within the band | 1e-8; 1 Å |
| `test_cutting_the_box_leaves_the_lines_unchanged` | invariant | A sub-box holding the line gives the same points | 1e-4 Å |
| `test_scaling_the_velocity_leaves_the_line_shapes_unchanged` | invariant | v × 7.5 in the synthetic collapse: the same curves and wall end points | 0.1 Å (curve to curve) |
| `test_seed_order_does_not_change_the_lines` | invariant | Seeds reversed: the same line per seed and direction | 1e-6 Å |
| `test_lines_match_solve_ivp_on_a_trilinear_interpolant[rotation, linear]` | independent implementation | scipy `solve_ivp` (RK45, rtol 1e-9) in arc length on `RegularGridInterpolator` of the same voxels | 0.1 Å (point to curve) |
| `test_per_frame_files_are_ordered_by_step_and_checked_for_one_grid`, `test_trajectory_frames_are_read_by_step` | known answer | Both inputs read by MD step whatever the path order; a file on another grid refused; a missing step a `KeyError` | exact |
| `test_cli_writes_only_the_steps_asked_and_finds_the_bubble_beside_them` | known answer | Only the step asked is written; a step not in the inputs is refused before any is written; `--seed-band` without `--seed-cap 180` refused; the bubble comes from `output_0.h5` beside the inputs; seeds 1 Å outside the wall (mask occupancy ½ 1 Å back along the ray), on the 45° cap about +x; forward lines only | 1e-4 occupancy |
| `test_viewer_lines_are_the_angstrom_lines_in_display_units` | independent implementation | The viewer's cavity, cap seeds (plus 50 around a picked voxel) and lines (0.75 km/s minimum, forward) equal `velocity_lines.py`'s in Å | 1e-3 Å |
| `test_pinned_collapse_lines` | regression | The forward ends of five seeds in the synthetic collapse (pyvista 0.49.2, VTK 9.7.2), each on the wall; a change means the field building or tracer settings changed | 0.5 Å |
| `test_real_frames_are_read_correctly` | known answer on real data | Runs only when `SHOCK_REAL_VOXELS` names 0328's `voxel_output` (skipped in CI). 104 × 60 × 60 at 10 Å, xlo = −1.064 Å; 200 random voxels sit at their centres with their `v_COM` (0 where empty, and empty is exactly NaN `v_COM`); steps ordered; the step-0 bubble is 12,454 voxels at (697.9, 300, 300) Å, R 143.8 Å, measured by hand; a line from a water voxel stays in the box | 1e-6; 5 Å; 10 Å |
| `test_render_writes_a_png_per_step_asked_at_the_size_asked` | known answer | Off-screen: one PNG per step asked, at the window size; `--save-view` writes a camera and `--view` reads it back; a missing step draws nothing. No pixels compared (they change with VTK) | exact |
| `test_render_traces_forward_by_default_and_passes_the_direction_on` | known answer | The renderer draws the same lines by default as with `--direction forward`, and more with `both` | exact counts |
| `test_default_camera_is_the_xz_view_turned_and_raised` | known answer | At (0°, 0°), the x-z view from −y with z up. At (25°, 15°), the view direction has those angles at the same distance, with up normal to it and near +z | 1e-9 |
| `test_cut_is_the_nan_aware_mean_of_the_voxels_beside_the_plane` | known answer | Density = y index: the cut's mean over 3 layers is 4, 4 with the centre layer empty, NaN when all are | 1e-8 |

- **Mutation check** (done once, by hand):
  - Writing the voxels to VTK in C order fails 7 tests.
  - Turning off the wall cut-off fails 3, the wall test among them.
- **On real data** (2026-12-16, 0328 steps 20000 and 40000 on a laptop): 400 seeds trace in about 2 s per frame.

- **Inside a real run, on CARC** (2026-12-04, `lmp_mpi_phonon_2019_20261202_mod`):
  - 18,144 atoms (run 0313's system), 64 ranks, 6 frames: every dataset equals `voxel_analysis.py` on a full dump of
    the same steps to 4e-9, the dumped trajectory is byte-identical with and without the fix, and a Python error stops
    the run.
  - Cost per frame, on that system replicated:

    | Atoms | Ranks | Time per frame | Peak memory, rank 0 | Other ranks | h5 |
    |---|---|---|---|---|---|
    | 3.1 × 10⁷ | 2048 | 0.5 s | 0.5 GB | 0.2 GB | 19 MB |
    | 1.02 × 10⁹ | 1920 | 3.5 s | 3.9 GB | 0.5 GB | 587 MB |

- **Mutation check** (done once, by hand): removing the freeze, and dropping `xlo` from the silica bin, each fail at
  least one test.
- `plot_trajectory.py` draws figures and has no tests. `merge_h5.slurm` runs on the cluster only; it has no
  test beyond the gate's `bash -n`.

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-12-16 on top of `cd99b63`: `python -m pytest -q -p no:anyio` in `analysis/`: 91 passed, 1 skipped, 2 deselected (37.0 s)
- Slow: none defined
