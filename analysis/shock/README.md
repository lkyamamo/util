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
| `shock_vis_pyvista.py` | Interactive 3D viewer of `trajectory.h5`, one frame in memory at a time. Display-only smoothing (`b`). |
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

## Verification

`test_insitu_voxels.py` tests `insitu_voxels.py` with a stand-in for LAMMPS; `test_merge_h5.py` tests `merge_h5.py`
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
- Fast: 2026-12-04 on top of `5684c4c`: `python -m pytest -q -p no:anyio` in `analysis/`: 85 passed, 2 deselected, 3 xfailed (35.1 s)
- Slow: none defined
