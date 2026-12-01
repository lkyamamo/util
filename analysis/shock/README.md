# Shock voxel analysis

Per-voxel properties of a bubble-collapse trajectory (density, temperature, pressure, speeds,
species, the silica surface, water-only density), then a merged trajectory with the jet tip
tracked across frames and the crater geometry.

| File | What it is |
|---|---|
| `voxel_analysis.py` | One frame of a LAMMPS text dump → one h5 of raw per-voxel values (10 Å voxels), the Si surface, hydronium counts and each rod stack's jet tip. `--index` writes the frame index of a single-file trajectory. |
| `merge_h5.py` | Per-frame h5 files → `trajectory.h5`: the jet tip across frames (`finalize_jet_tip`), then the crater reference, depth map and sphere fit. |
| `shock_vis_pyvista.py` | Interactive 3D viewer of `trajectory.h5`, one frame in memory at a time. Display-only smoothing (`b`). |
| `plot_trajectory.py` | Jet tip, hydronium and crater plots vs time from `trajectory.h5`. |
| `submit_voxel_pipeline.sh` | Submits the index job (if needed), one array task per frame (`voxel_analysis.slurm`) and the merge (`merge_h5.slurm`). Reads `submit_voxel_pipeline.conf` from the directory you run it in. |
| `submit_voxel_pipeline.conf.example` | Template for that conf: trajectory, bubble geometry, jet threshold, crater cutoffs, job sizes. |
| `etc/` | Design notes and a hand-driven notebook. |

## Running it

1. The trajectory is one LAMMPS text dump with every frame. Required columns, found by name:
   `type x y z vx vy vz` (metal units, unscaled, orthogonal box, types 1 Si, 2 O, 3 H). For
   pressure, dump the per-atom virial as well:

   ```
   compute s all stress/atom NULL virial
   dump    d all custom N traj.lammpstrj id type x y z vx vy vz c_s[1] c_s[2] c_s[3]
   ```

   The atoms may be in any order.
2. In the run's analysis directory: `cp ~/util/analysis/shock/submit_voxel_pipeline.conf.example
   submit_voxel_pipeline.conf`, fill it in, and run `~/util/analysis/shock/submit_voxel_pipeline.sh`.
   Everything (frame index, `voxel_output/`, `trajectory.h5`, `logs/`) is written there. Re-running it
   submits only the frames without output.
3. View: `python shock_vis_pyvista.py trajectory.h5`. Plot: `python plot_trajectory.py trajectory.h5
   --timestep-size 0.0005 --dump-frequency 100`.

## What is computed

Per voxel (raw; empty voxels NaN, `voxel_type` 0):

| Dataset | Definition |
|---|---|
| `density`, `number_density` | Σm / V (g/cm³); N / V (atoms/Å³) |
| `temperature` | Σm\|v − v_COM\|² / ((3N − 3) k_B), NaN for N = 1 |
| `virial_pressure` | −Σ(s_xx + s_yy + s_zz) / (3V) from LAMMPS `stress/atom` (GPa) |
| `pressure` | `virial_pressure` + Σm\|v − v_COM\|² / (3V): thermal kinetic part only (GPa) |
| `flow_pressure` | M\|v_COM\|² / (3V), the bulk-flow (ram) term, reported separately (GPa) |
| `avg_speed`, `avg_O_speed` | mean lab-frame speed of all atoms / of O atoms (Å/ps) |
| `v_COM` | mass-weighted voxel velocity (Å/ps) |
| `voxel_type` | 0 empty, 1 water (no Si), 2 silica |
| `water_density` | mass of water atoms only (H, and O with no Si within 2.0 Å) / V, on the jet rod's stacks; NaN elsewhere |

Per frame: `si_surface` (highest Si x per (y, z) column), `si_surface_mask`, `si_max_x`,
`hydronium_count` (per 10 Å x bin, in the 50 × 50 Å rod: O atoms with ≥ 3 H, each H given only to
its nearest O within 1.2 Å), and the jet stacks (`jet_stack_*`, `jet_tip_raw_*`).

**Jet tip.** The jet moves in −x. The rod is the voxel stacks (columns along x) whose (y, z) centre is
within `BUBBLE_RADIUS` of the axis. Each stack is scanned in −x from 20 Å above the bubble top down
to its Si-surface voxel, on water density. With a gap (water ≤ 0.3 g/cm³) after the first dense run,
the stack's tip is the end of that run: the bubble's upper wall, still before the shock, then the jet
(mode 1). With no gap (the bubble has collapsed there), the tip is the end of the first run of water
above `JET_COMPRESSED_DENSITY_THRESHOLD` (mode 2). `merge_h5.py` then uses only the stacks that show
the bubble in the first frame, freezes each stack's tip for the one frame where it switches from mode 1
to mode 2 (mode 3), takes the lowest stack tip as `jet_tip_x`, and stops once the tip's voxel holds or
touches the highest Si (`jet_tip_x` ≤ `si_max_x` + 1.5 voxels): NaN and `jet_collided` from then on.
Resolution is ±5 Å.

Choosing `JET_COMPRESSED_DENSITY_THRESHOLD`: open a frame just before the collapse in the viewer
(info panel, `water_density`) or read `water_density` from its `output_<step>.h5`; set the threshold
above the shock-compressed water in the layer below the bubble and below the jet's.

**Known limit of the pressure.** The modified Vashishta pair style (`PairUSC`,
`simulation/lammps/lammps_src_mod/two_body_force_code.cpp`) adds its coordination-gradient forces
(`twobodyGradF`) to `f` without a virial tally, so `stress/atom` likely misses them. Until a small run
shows Σ stress/atom = the virial-only thermo pressure × volume, treat `pressure` and `virial_pressure`
as not validated.

## Verification

`test_voxel_analysis.py` tests `voxel_analysis.py`; `test_merge_h5.py` tests `merge_h5.py` (and the two
together end to end); `test_shock_vis_smoothing.py` tests the smoothing in `shock_vis_pyvista.py`.
Run from `analysis/`: `python -m pytest -q shock/`.

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_raw_voxel_properties` | known answer | Five hand-built voxels: density, number density, temperature (3N − 3), virial, pressure and flow pressure from hand sums of the given velocities and stresses, speeds, types; empty voxel NaN and type 0; a co-moving O+H has T = 0 and flow > 0; Si surface, `si_max_x`, surface mask, one hydronium | 1e-5 relative (float32 storage) |
| `test_without_stress_columns_pressure_is_left_out` | known answer | No stress columns: warning, no pressure datasets, everything else identical | exact |
| `test_single_hydronium`, `test_shared_hydrogen_goes_to_the_nearer_oxygen_only`, `test_hydronium_with_an_h_in_the_padding_is_found` | known answer | One H3O+ → 1; an H 1.15 / 1.19 Å from two O goes to the nearer only (old rule: 2, new: 1); an O 0.2 Å inside the rod with its third H outside it is still found (full run, so the collection boxes are tested) | exact |
| `test_rod_is_the_circle_not_the_square`, `test_bubble_at_rest_reports_its_top_wall_not_the_water_layer`, `test_advanced_wall_in_the_middle_stack_is_the_lowest_tip`, `test_corner_stack_outside_the_circle_is_ignored`, `test_after_collapse_the_tip_is_the_end_of_the_compressed_water` | known answer | `stack_tips` on hand-built water-density grids with xlo = −37 Å: the wall, not the water layer; the advanced middle stack; corner stacks excluded; mode 2 at the end of the compressed run, NaN where gapless but not compressed | exact (voxel centres) |
| `test_water_density_excludes_silica_atoms`, `test_jet_tip_end_to_end_with_a_bubble` | known answer | Full runs: silica O (1.6 Å from Si) and Si left out of water density, empty rod voxel 0, outside the rod NaN; a random water slab with a bubble-shaped void gives every stack's tip at the void's top wall (58 Å) | 1e-5 relative; exact |
| `test_frame_index_and_frame_selection` | known answer | Three frames of different sizes in one file: index offsets = `bytes.find`, timesteps, lengths sum to the file, same index when matches straddle read blocks; `--frame K` output identical to frame K alone; multi-frame file without `--frame` refused | exact |
| `test_atom_order_does_not_matter`, `test_workers_and_chunks_do_not_matter` | invariant | Shuffled atoms; 1–4 workers with chunks of 1 to 1000 lines: identical output on the regression slice | 1e-6 relative (float32 last bit) |
| `test_translation_shifts_positions_only`, `test_galilean_boost_changes_only_the_flow_term` | invariant | Shift (+20, −10, +30) Å: voxel values unchanged, Si surface, `si_max_x` and jet tips shifted by +20; uniform boost: T, pressure, virial, density unchanged, flow pressure = hand value | 2e-4 Å; 1e-5 relative |
| `test_reader_matches_a_direct_per_voxel_loop` | independent implementation, invariant | 2000 random atoms (partial edge voxels, 2 workers, small chunks) vs a per-voxel NumPy loop for every property and `v_COM`; Σ density·V = total mass; Σ virial·V = −Σ trace / 3 | 1e-5 relative; 1e-4 for the virial sum |
| `test_header_mismatch_and_bad_types_are_refused` | known answer | Header atom count ≠ atoms read, and type 4, are refused | — |
| `test_regression_against_the_pre_rework_code` | regression | New raw output smoothed with the old `_smooth_3d` equals `testkit/data/shock_SiOH0_interface_slice_baseline.h5`, made by the code before this rework: density, number density, temperature, speeds, `v_COM`, types, Si surface and mask. Pressure, jet tip and hydronium changed on purpose and are not compared | 1e-5 relative |
| `test_throughput_and_memory` (slow) | performance | 10⁷ synthetic atoms at 1 and 8 workers: peak RSS ≤ (workers + 1) × (accumulators + 1.5 GB), throughput ≥ 2×10⁶ atoms/s per worker | — |
| `test_freeze_reports_the_previous_tip_for_one_frame`, `test_pierced_middle_stack_keeps_the_frame_tip_at_its_frozen_wall`, `test_stack_without_a_gap_in_the_first_frame_is_ignored`, `test_tip_reaching_the_highest_si_stops_tracking` | known answer | `finalize_jet_tip` on hand-built stack histories: freeze for one frame (mode 3); the frame tip stays at the pierced stack's frozen wall; stacks without the bubble in frame 0 ignored; NaN and `jet_collided` from the first tip within 1.5 voxels of `si_max_x` onward | exact |
| `test_crater_fit_recovers_a_carved_spherical_pit` | known answer | A flat surface at 100 Å with a pit carved by R = 30 Å, depth 12 Å: reference 100, R, depth, crater radius 24, centre, crater mask count, timesteps | reference 1e-4 Å; fit half a voxel (5 Å) |
| `test_merge_refuses_frames_on_different_grids` | known answer | Frames with different `nx` are refused | — |
| `test_voxel_frames_merge_into_a_trajectory` | known answer | Two frames through `voxel_analysis.py` then the merge: ordered by timestep, every dataset gains a time axis, jet datasets written | exact |
| `test_uniform_field_is_unchanged_including_the_edges`, `test_a_single_value_spreads_over_the_kernel_box`, `test_nan_voxels_are_skipped_and_isolated_ones_stay_nan`, `test_density_counts_empty_voxels_as_zero`, `test_voxel_type_is_never_smoothed_and_v_com_is_per_component`, `test_frame_source_reads_one_frame_and_toggles_smoothing` | known answer | Display smoothing: a uniform field is kept; a point spreads to 1/343 over 7³; NaN-aware; density next to a void is 4/7 at the boundary (empty = 0), temperature stays 300; voxel type untouched; `FrameSource` reads one frame and smooths on toggle | 1e-8 |

- **Mutation check** (done once, by hand): dropping `xlo` from the jet tip fails 4 tests; a hydronium
  threshold of 2 H fails the shared-H test; flipping the virial sign fails the per-voxel tests; removing
  the freeze fails 3 merge tests; turning off empty-as-zero fails the void test.
- **Not yet done:** the independent check of the pressure against LAMMPS (Σ stress/atom vs the
  virial-only thermo pressure, on a small run with the shock binary) waits for that run; see the known
  limit above. The slow check has not been run on a CARC node yet.
- `plot_trajectory.py` draws figures and has no tests. `submit_voxel_pipeline.sh` and the SLURM scripts
  only submit jobs; they have no test beyond the gate's `bash -n`.

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-11-30 on top of `838c530`: `python -m pytest -q -p no:anyio` in `analysis/`: 82 passed, 1 deselected, 3 xfailed (33.5 s)
- Slow: none defined
