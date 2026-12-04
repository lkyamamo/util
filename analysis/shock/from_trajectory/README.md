# Shock voxels from a trajectory on disk

The shock voxel analysis (`../README.md`) of a run that was dumped as one LAMMPS text trajectory. New runs save
their voxels themselves and need none of this.

| File | What it is |
|---|---|
| `voxel_analysis.py` | One frame of the dump → one h5 of raw per-voxel values, through `../voxel_sums.py` and `../voxel_frame.py`. `--index` writes the frame index. |
| `submit_voxel_pipeline.sh` | Submits the index job (if needed), one array task per frame (`voxel_analysis.slurm`) and the merge (`../merge_h5.slurm`). Reads `submit_voxel_pipeline.conf` from the directory you run it in. |
| `submit_voxel_pipeline.conf.example` | Template for that conf: trajectory, rod centre, jet threshold, crater cutoffs, job sizes. |

## Running it

1. The trajectory is one LAMMPS text dump with every frame, atoms in any order. Required columns, found by name:
   `type x y z vx vy vz` (metal units, unscaled, orthogonal box, types 1 Si, 2 O, 3 H), and the forces for the
   pressure:

   ```
   dump    d all custom N traj.lammpstrj id type x y z vx vy vz fx fy fz
   ```

2. In the run's analysis directory: `cp ~/util/analysis/shock/from_trajectory/submit_voxel_pipeline.conf.example
   submit_voxel_pipeline.conf`, fill it in, and run
   `~/util/analysis/shock/from_trajectory/submit_voxel_pipeline.sh`. Everything (frame index, `voxel_output/`,
   `trajectory.h5`, `logs/`) is written there. Re-running it submits only the frames without output.

## Verification

`test_voxel_analysis.py` tests `voxel_analysis.py`, `../voxel_sums.py` and `../voxel_frame.py`;
`test_submit_voxel_pipeline.py` tests `submit_voxel_pipeline.sh`. `../test_insitu_voxels.py`
and `../test_merge_h5.py` also run `voxel_analysis.py`, as the reference for the in-run voxels and the input of the merge. Run from `analysis/`:
`python -m pytest -q shock/from_trajectory/`.

| Test | Method | Checked | Tolerance |
|---|---|---|---|
| `test_raw_voxel_properties` | known answer | Five hand-built voxels: density, number density, temperature (3N − 3), virial from the given forces, pressure and flow pressure, speeds, types; empty voxel NaN and type 0; a co-moving O+H has T = 0 and flow > 0; Si surface, `si_max_x`, surface mask, one hydronium | 1e-5 relative (float32 storage) |
| `test_without_forces_pressure_is_left_out` | known answer | No force columns: warning, no pressure datasets, everything else identical | exact |
| `test_one_voxel_virial_is_the_direct_sum` | independent implementation | 300 atoms in one voxel 1000 Å from the origin: the virial equals Σ(r − r_COM)·f summed directly | 1e-5 relative |
| `test_single_hydronium`, `test_shared_hydrogen_goes_to_the_nearer_oxygen_only`, `test_hydronium_with_an_h_in_the_padding_is_found` | known answer | One H3O+ → 1; an H 1.15 / 1.19 Å from two O goes to the nearer only (old rule: 2, new: 1); an O 0.2 Å inside the rod with its third H outside it is still found (full run, so the collection boxes are tested) | exact |
| `test_rod_water_density_counts_only_water_in_the_rod`, `test_rod_water_density_uses_the_volume_inside_the_box` | known answer | Silica O, Si and a molecule outside the rod left out; the rod's highest Si; a rod wider than the box and a partial last bin use their real volume | 1e-9 relative |
| `test_frame_index_and_frame_selection` | known answer | Three frames of different sizes in one file: index offsets = `bytes.find`, timesteps, lengths sum to the file, same index when matches straddle read blocks; `--frame K` output identical to frame K alone; multi-frame file without `--frame` refused | exact |
| `test_atom_order_does_not_matter`, `test_workers_and_chunks_do_not_matter` | invariant | Shuffled atoms; 1–4 workers with chunks of 1 to 1000 lines: identical output on the regression slice | 1e-6 relative (float32 last bit) |
| `test_translation_shifts_positions_only`, `test_galilean_boost_changes_only_the_flow_term` | invariant | Shift (+20, −10, +30) Å: voxel values unchanged, Si surface, `si_max_x` and `rod_si_max_x` shifted by +20; uniform boost: T, pressure, virial, density unchanged, flow pressure = hand value | 2e-4 Å; 1e-5 relative |
| `test_reader_matches_a_direct_per_voxel_loop` | independent implementation, invariant | 2000 random atoms (partial edge voxels, 2 workers, small chunks) vs a per-voxel NumPy loop for every property and `v_COM`; Σ density·V = total mass | 1e-5 relative |
| `test_header_mismatch_and_bad_types_are_refused` | known answer | Header atom count ≠ atoms read, and type 4, are refused | — |
| `test_regression_against_the_pre_rework_code` | regression | New raw output smoothed with the old `_smooth_3d` equals `testkit/data/shock_SiOH0_interface_slice_baseline.h5`, made by the code before this rework: density, number density, temperature, virial pressure, speeds, `v_COM`, types, Si surface and mask. Total pressure, jet tip and hydronium changed on purpose and are not compared | 1e-5 relative |
| `test_throughput_and_memory` (slow) | performance | 10⁷ synthetic atoms at 1 and 8 workers: peak RSS ≤ (workers + 1) × (accumulators + 1.5 GB), throughput ≥ 2×10⁶ atoms/s per worker | — |
| `test_submit_refuses_a_missing_conf_and_placeholder_values`, `test_submit_indexes_first_when_the_index_is_missing`, `test_submit_runs_pending_frames_then_the_merge_with_the_trajectory_dir`, `test_merge_only_path_also_gives_the_ledger_the_trajectory_dir` | known answer | `submit_voxel_pipeline.sh` run for real with a stub `sbatch` that records each call: no conf, an empty or zero jet threshold are refused; a missing index submits only the index job, which re-runs the script; pending frames are exactly those without output, the array and its sizes, the merge after it; both merge paths hand the job `TRAJ_DIR` (the ledger bug) | exact |

- **Mutation check** (done once, by hand): taking the virial about the voxel corner instead of r_COM and counting
  silica O as water each fail at least one test.
- **Not yet done:** the slow check has not been run on a CARC node.
- `voxel_analysis.slurm` runs on the cluster only; it has no test beyond the gate's `bash -n`.

### Last verified

<!-- Rewritten by tools/repo_check.py on every run that verifies this folder; never appended. -->
- Fast: 2026-12-04 on top of `5684c4c`: `python -m pytest -q -p no:anyio` in `analysis/`: 85 passed, 2 deselected, 3 xfailed (35.1 s)
- Slow: none defined
